#!/usr/bin/env python3
"""Write measured AWS Batch execution/cost-usage ledgers for post-fix campaigns."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _p in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from wave_f1.collect_cpu_spot import describe_jobs

REGION = "us-east-1"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launch-record", action="append", required=True)
    parser.add_argument("--ledger", required=True)
    parser.add_argument("--schema", default="wave_f2_postfix_aws_execution_ledger_v1")
    return parser.parse_args(argv)


def _duration_s(attempt: dict[str, Any]) -> float:
    start = attempt.get("startedAt")
    stop = attempt.get("stoppedAt")
    if start is None or stop is None:
        return 0.0
    return max(0.0, (float(stop) - float(start)) / 1000.0)


def _interrupted(attempt: dict[str, Any]) -> bool:
    reason = str(attempt.get("statusReason", "")).lower()
    return "spot" in reason or "host ec2" in reason or "instance" in reason and "terminat" in reason


def measure_record(batch: Any, path: str) -> dict[str, Any]:
    launch = json.loads(validate_input_path(Path(path)).read_text(encoding="utf-8"))
    arrays = []
    totals = {
        "arms": 0,
        "succeeded": 0,
        "failed": 0,
        "attempts": 0,
        "retried_arms": 0,
        "interrupted_attempts": 0,
        "instance_hours": 0.0,
        "vcpu_hours": 0.0,
    }
    for array_job in launch.get("array_jobs", []):
        parent = str(array_job.get("parent_job_id", ""))
        size = int(array_job.get("array_size", 0))
        child_ids = [f"{parent}:{idx}" for idx in range(size)] if parent else []
        jobs = describe_jobs(batch, child_ids) if child_ids else {}
        status_counts: dict[str, int] = {}
        attempts = 0
        retried = 0
        interrupted = 0
        runtime_s = 0.0
        for child_id in child_ids:
            job = jobs.get(child_id, {})
            status = str(job.get("status", "MISSING"))
            status_counts[status] = status_counts.get(status, 0) + 1
            job_attempts = list(job.get("attempts", []))
            attempts += len(job_attempts)
            retried += int(len(job_attempts) > 1)
            interrupted += sum(1 for attempt in job_attempts if _interrupted(attempt))
            runtime_s += sum(_duration_s(attempt) for attempt in job_attempts)
        row = {
            "batch_id": array_job.get("batch_id"),
            "env_class": array_job.get("env_class"),
            "parent_job_id": parent,
            "array_size": size,
            "status_counts": status_counts,
            "attempts": attempts,
            "retried_arms": retried,
            "interrupted_attempts": interrupted,
            "instance_hours": runtime_s / 3600.0,
            "vcpu_hours": runtime_s * 2.0 / 3600.0,
        }
        arrays.append(row)
        totals["arms"] += size
        totals["succeeded"] += status_counts.get("SUCCEEDED", 0)
        totals["failed"] += status_counts.get("FAILED", 0)
        totals["attempts"] += attempts
        totals["retried_arms"] += retried
        totals["interrupted_attempts"] += interrupted
        totals["instance_hours"] += row["instance_hours"]
        totals["vcpu_hours"] += row["vcpu_hours"]
    return {
        "launch_record": path,
        "launch_id": launch.get("launch_id"),
        "execution_sha": launch.get("execution_sha"),
        "candidate_image": launch.get("candidate_image"),
        "arrays": arrays,
        "totals": totals,
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    import boto3

    batch = boto3.client("batch", region_name=REGION)
    records = [measure_record(batch, path) for path in args.launch_record]
    combined = {
        "schema": args.schema,
        "measured_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "measurement_note": "Instance-hours are summed container attempt runtime; each arm requests 2 vCPUs. Exact dollar cost is not asserted.",
        "records": records,
        "totals": {
            key: sum(float(record["totals"].get(key, 0.0)) for record in records)
            for key in ("arms", "succeeded", "failed", "attempts", "retried_arms", "interrupted_attempts", "instance_hours", "vcpu_hours")
        },
    }
    combined["totals"]["arms"] = int(combined["totals"]["arms"])
    combined["totals"]["succeeded"] = int(combined["totals"]["succeeded"])
    combined["totals"]["failed"] = int(combined["totals"]["failed"])
    combined["totals"]["attempts"] = int(combined["totals"]["attempts"])
    combined["totals"]["retried_arms"] = int(combined["totals"]["retried_arms"])
    combined["totals"]["interrupted_attempts"] = int(combined["totals"]["interrupted_attempts"])
    write_text_file(Path(args.ledger), json.dumps(combined, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps(combined["totals"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
