#!/usr/bin/env python3
"""Submit targeted no-checkpoint Wave F1 CPU-Spot repair jobs by arm index."""

from __future__ import annotations

import argparse
import json
import sys
import time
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

from wave_f1.submit_cpu_spot import (
    OUTPUT_BUCKET,
    QUEUE,
    REGION,
    sanitize_job_fragment,
    validate_cpu_queue,
    validate_job_definition,
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launch-record", required=True)
    parser.add_argument("--manifest", action="append", required=True)
    parser.add_argument("--repair-record", required=True)
    parser.add_argument("--sub-wave", required=True)
    parser.add_argument("--index", action="append", type=int, required=True)
    parser.add_argument("--job-definition", required=True)
    parser.add_argument("--execution-sha", required=True)
    parser.add_argument("--retry-attempts", type=int, default=3)
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return (
        boto3.client("batch", region_name=REGION),
        boto3.client("s3", region_name=REGION),
        boto3.client("ecr", region_name=REGION),
    )


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def s3_object_exists(s3: Any, uri: str) -> bool:
    from botocore.exceptions import ClientError

    without = uri.removeprefix("s3://")
    bucket, key = without.split("/", 1)
    try:
        s3.head_object(Bucket=bucket, Key=key)
    except ClientError:
        return False
    return True


def load_repair_record(path: Path, launch: dict[str, Any], job_definition: str) -> dict[str, Any]:
    if path.is_file():
        record = load_json(path)
        if record.get("schema_version") != "wave_f1_cpu_spot_repair_record.v1":
            raise ValueError(f"unsupported repair record schema in {path}")
        return record
    return {
        "schema_version": "wave_f1_cpu_spot_repair_record.v1",
        "created_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "launch_id": launch.get("launch_id"),
        "execution_sha": launch.get("execution_sha"),
        "ecr_image": launch.get("ecr_image"),
        "job_definition": job_definition,
        "checkpointing_enabled": False,
        "repairs": [],
    }


def submit_repair(
    batch: Any,
    s3: Any,
    *,
    launch: dict[str, Any],
    sub_record: dict[str, Any],
    arm: dict[str, Any],
    repair_iteration: int,
    job_definition: str,
    retry_attempts: int,
    dry_run: bool,
) -> dict[str, Any]:
    sub_wave = str(sub_record["sub_wave"])
    index = int(arm["index"])
    input_uri = f"{str(sub_record['input_prefix']).rstrip('/')}/{index}/input.json"
    if not dry_run and not s3_object_exists(s3, input_uri):
        raise ValueError(f"missing original input object: {input_uri}")
    root = f"wavef1/{str(launch.get('execution_sha'))[:8]}/{launch.get('launch_id')}/repairs/{sub_wave.lower()}"
    output_uri = (
        f"s3://{OUTPUT_BUCKET}/{root}/{index:03d}/r{repair_iteration:02d}/output.h5.gz"
    )
    if not dry_run and s3_object_exists(s3, output_uri):
        raise ValueError(f"repair output already exists: {output_uri}")
    environment = [
        {"name": "INPUT_S3_URI", "value": input_uri},
        {"name": "OUTPUT_S3_URI", "value": output_uri},
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": "1"},
        {"name": "REQUIRE_GPU", "value": "0"},
        {"name": "BATCH_JOB_QUEUE", "value": QUEUE},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
    ]
    job_name = (
        f"wavef1-repair-{sanitize_job_fragment(sub_wave)}-i{index}-r{repair_iteration}-"
        f"{sanitize_job_fragment(str(launch.get('launch_id')))}"
    )[:128]
    record = {
        "sub_wave": sub_wave,
        "index": index,
        "arm_id": str(arm["arm_id"]),
        "repair_iteration": repair_iteration,
        "job_name": job_name,
        "job_queue": QUEUE,
        "job_definition": job_definition,
        "input_uri": input_uri,
        "output_uri": output_uri,
        "checkpointing_enabled": False,
        "retry_attempts": retry_attempts,
    }
    if dry_run:
        record["submitted"] = False
        record["dry_run"] = True
        return record
    response = batch.submit_job(
        jobName=job_name,
        jobQueue=QUEUE,
        jobDefinition=job_definition,
        containerOverrides={"environment": environment},
        retryStrategy={"attempts": retry_attempts},
    )
    record.update(
        {
            "submitted": True,
            "dry_run": False,
            "job_id": response["jobId"],
            "submitted_at_epoch": int(time.time()),
        }
    )
    return record


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    batch, s3, ecr = clients()
    launch = load_json(args.launch_record)
    if launch.get("execution_sha") != args.execution_sha:
        raise ValueError("launch record execution SHA mismatch")
    image = str(launch.get("ecr_image"))
    verify_archival_ecr_image(ecr, image)
    validate_cpu_queue(batch)
    validate_job_definition(batch, args.job_definition, image)

    manifests = [load_json(path) for path in args.manifest]
    manifest = next((m for m in manifests if str(m.get("sub_wave")) == args.sub_wave), None)
    if manifest is None:
        raise ValueError(f"missing manifest for {args.sub_wave}")
    sub_record = next(
        (s for s in launch.get("sub_waves", []) if str(s.get("sub_wave")) == args.sub_wave),
        None,
    )
    if sub_record is None:
        raise ValueError(f"launch record missing {args.sub_wave}")

    repair_path = Path(args.repair_record)
    repair_record = load_repair_record(repair_path, launch, args.job_definition)
    submitted = []
    for index in sorted(set(args.index)):
        arm = next((a for a in manifest.get("arms", []) if int(a.get("index")) == index), None)
        if arm is None:
            raise ValueError(f"{args.sub_wave}: manifest missing index {index}")
        prior_iterations = [
            int(r.get("repair_iteration", 0))
            for r in repair_record.get("repairs", [])
            if str(r.get("sub_wave")) == args.sub_wave and int(r.get("index", -1)) == index
        ]
        iteration = max(prior_iterations, default=0) + 1
        result = submit_repair(
            batch,
            s3,
            launch=launch,
            sub_record=sub_record,
            arm=arm,
            repair_iteration=iteration,
            job_definition=args.job_definition,
            retry_attempts=args.retry_attempts,
            dry_run=args.dry_run,
        )
        submitted.append(result)
        if not args.dry_run:
            repair_record["repairs"].append(result)
            write_text_file(repair_path, json.dumps(repair_record, indent=2, sort_keys=True) + "\n", allow_external=True)

    print(json.dumps({"repairs": submitted, "count": len(submitted), "dry_run": args.dry_run}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
