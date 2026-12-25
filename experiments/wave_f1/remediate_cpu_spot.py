#!/usr/bin/env python3
"""Scan Wave F1 Batch arms and submit only terminally failed indexes for repair."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.ecr_guard import verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

from wave_f1.collect_cpu_spot import describe_jobs
from wave_f1.repair_cpu_spot import clients, load_repair_record, submit_repair
from wave_f1.submit_cpu_spot import validate_cpu_queue, validate_job_definition

ACTIVE_STATUSES = {"SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", required=True)
    parser.add_argument("--manifest", action="append", required=True)
    parser.add_argument("--repair-record", required=True)
    parser.add_argument("--job-definition", required=True)
    parser.add_argument("--execution-sha", required=True)
    parser.add_argument("--retry-attempts", type=int, default=3)
    parser.add_argument("--apply", action="store_true", help="Submit needed repair jobs; default is scan only")
    parser.add_argument("--report", help="Optional scan/report JSON output path")
    return parser.parse_args(argv)


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def indexes_requiring_repair(
    base_statuses: dict[int, str],
    latest_repair_statuses: dict[int, str],
) -> list[int]:
    """Return indexes whose latest effective job is terminally FAILED."""
    needing = []
    for index, base_status in base_statuses.items():
        effective = latest_repair_statuses.get(index, base_status)
        if effective == "FAILED":
            needing.append(index)
    return sorted(needing)


def chunked(values: list[str], size: int) -> list[list[str]]:
    return [values[start:start + size] for start in range(0, len(values), size)]


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    batch, s3, ecr = clients()
    launch = load_json(args.record)
    if launch.get("execution_sha") != args.execution_sha:
        raise ValueError("launch record execution SHA mismatch")
    image = str(launch.get("ecr_image"))
    verify_archival_ecr_image(ecr, image)
    validate_cpu_queue(batch)
    validate_job_definition(batch, args.job_definition, image)
    manifests = {str(m["sub_wave"]): m for m in (load_json(path) for path in args.manifest)}
    repair_path = Path(args.repair_record)
    repair_record = load_repair_record(repair_path, launch, args.job_definition)
    existing_repairs = list(repair_record.get("repairs", []))

    base_job_ids: list[str] = []
    repair_job_ids = [str(r["job_id"]) for r in existing_repairs if r.get("job_id")]
    subwave_arm_maps: dict[str, dict[int, dict[str, Any]]] = {}
    sub_records: dict[str, dict[str, Any]] = {}
    for sub_record in launch.get("sub_waves", []):
        sub_wave = str(sub_record["sub_wave"])
        manifest = manifests.get(sub_wave)
        if manifest is None:
            raise ValueError(f"missing manifest for {sub_wave}")
        sub_records[sub_wave] = sub_record
        arms = {int(arm["index"]): arm for arm in manifest.get("arms", [])}
        subwave_arm_maps[sub_wave] = arms
        parent = str(sub_record["parent_job_id"])
        base_job_ids.extend(f"{parent}:{index}" for index in sorted(arms))

    all_jobs: dict[str, dict[str, Any]] = {}
    for chunk in chunked(base_job_ids + repair_job_ids, 100):
        all_jobs.update(describe_jobs(batch, chunk))

    latest_repair_by_key: dict[tuple[str, int], dict[str, Any]] = {}
    for repair in existing_repairs:
        key = (str(repair.get("sub_wave")), int(repair.get("index", -1)))
        current = latest_repair_by_key.get(key)
        if current is None or int(repair.get("repair_iteration", 0)) > int(current.get("repair_iteration", 0)):
            latest_repair_by_key[key] = repair

    scan_rows: list[dict[str, Any]] = []
    submissions: list[dict[str, Any]] = []
    for sub_wave, arms in subwave_arm_maps.items():
        sub_record = sub_records[sub_wave]
        parent = str(sub_record["parent_job_id"])
        base_statuses: dict[int, str] = {}
        latest_repair_statuses: dict[int, str] = {}
        for index in sorted(arms):
            base_job = all_jobs.get(f"{parent}:{index}", {"status": "MISSING"})
            base_statuses[index] = str(base_job.get("status"))
            repair = latest_repair_by_key.get((sub_wave, index))
            if repair:
                repair_job = all_jobs.get(str(repair["job_id"]), {"status": "MISSING"})
                latest_repair_statuses[index] = str(repair_job.get("status"))
        needing = indexes_requiring_repair(base_statuses, latest_repair_statuses)
        scan_rows.append(
            {
                "sub_wave": sub_wave,
                "arm_count": len(arms),
                "base_status_counts": {
                    status: sum(1 for value in base_statuses.values() if value == status)
                    for status in sorted(set(base_statuses.values()))
                },
                "repair_status_counts": {
                    status: sum(1 for value in latest_repair_statuses.values() if value == status)
                    for status in sorted(set(latest_repair_statuses.values()))
                },
                "indexes_requiring_repair": needing,
            }
        )
        if not args.apply:
            continue
        for index in needing:
            arm = arms[index]
            prior_iterations = [
                int(r.get("repair_iteration", 0))
                for r in repair_record.get("repairs", [])
                if str(r.get("sub_wave")) == sub_wave and int(r.get("index", -1)) == index
            ]
            result = submit_repair(
                batch,
                s3,
                launch=launch,
                sub_record=sub_record,
                arm=arm,
                repair_iteration=max(prior_iterations, default=0) + 1,
                job_definition=args.job_definition,
                retry_attempts=args.retry_attempts,
                dry_run=False,
            )
            repair_record["repairs"].append(result)
            submissions.append(result)
            write_text_file(repair_path, json.dumps(repair_record, indent=2, sort_keys=True) + "\n", allow_external=True)

    report = {
        "schema": "wave_f1_cpu_spot_remediation_scan.v1",
        "created_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "apply": bool(args.apply),
        "sub_waves": scan_rows,
        "submitted_repairs": submissions,
        "submitted_repair_count": len(submissions),
    }
    if args.report:
        write_text_file(Path(args.report), json.dumps(report, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
