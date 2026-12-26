#!/usr/bin/env python3
"""Targeted repair submissions for Cycle 8 Batch arrays.

This command mutates AWS only when invoked without ``--dry-run``. Repair
authorization is external to the tool; the tool refuses duplicate repair output
paths and never resubmits succeeded array children implicitly.
"""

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

from cycle8_ops.batch_ops import (
    ARCHIVAL_IMAGE,
    OUTPUT_BUCKET,
    clients,
    load_json,
    strict_json,
    validate_job_definition,
    validate_queue,
    wave_spec,
)
from gut_ibm_tools.ecr_guard import verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_path_syntax, write_text_file
from wave_f1.submit_cpu_spot import sanitize_job_fragment


def utc_now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wave", choices=("f2", "f4"), required=True)
    parser.add_argument("--launch-record", required=True)
    parser.add_argument("--repair-record", required=True)
    parser.add_argument("--sub-wave", required=True)
    parser.add_argument("--index", action="append", type=int, required=True)
    parser.add_argument("--job-definition", required=True)
    parser.add_argument("--retry-attempts", type=int)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--no-aws-validation", action="store_true")
    return parser.parse_args(argv)


def write_json(path: str | Path, payload: dict[str, Any]) -> None:
    write_text_file(path, strict_json(payload), allow_external=True)


def s3_object_exists(s3: Any, uri: str) -> bool:
    from botocore.exceptions import ClientError

    bucket, key = uri.removeprefix("s3://").split("/", 1)
    try:
        s3.head_object(Bucket=bucket, Key=key)
    except ClientError:
        return False
    return True


def load_repair_record(path: Path, launch: dict[str, Any], job_definition: str) -> dict[str, Any]:
    path = Path(validate_path_syntax(path))
    if path.is_file():
        record = load_json(path)
        if record.get("schema_version") != "cycle8_batch_repair_record.v1":
            raise ValueError(f"unsupported repair record schema in {path}")
        return record
    return {
        "schema_version": "cycle8_batch_repair_record.v1",
        "created_at_utc": utc_now(),
        "launch_id": launch.get("launch_id"),
        "wave": launch.get("wave"),
        "execution_sha": launch.get("execution_sha"),
        "ecr_image": launch.get("ecr_image"),
        "job_definition": job_definition,
        "checkpointing_enabled": False,
        "repairs": [],
    }


def repair_environment(
    spec: dict[str, Any],
    input_uri: str,
    output_uri: str,
    job_definition: str,
    checkpoint_prefix: str | None,
    checkpoint_options: dict[str, str] | None = None,
) -> list[dict[str, str]]:
    environment = [
        {"name": "INPUT_S3_URI", "value": input_uri},
        {"name": "OUTPUT_S3_URI", "value": output_uri},
        {"name": "MPI_RANKS", "value": str(spec["mpi_ranks"])},
        {"name": "OMP_NUM_THREADS", "value": str(spec["omp_threads"])},
        {"name": "REQUIRE_GPU", "value": str(spec["require_gpu"])},
        {"name": "BATCH_JOB_QUEUE", "value": str(spec["queue"])},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
    ]
    if checkpoint_prefix is not None:
        environment.insert(2, {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix})
        for name, value in (checkpoint_options or {}).items():
            environment.append({"name": name, "value": value})
    return environment


def submit_repair(
    batch: Any,
    s3: Any,
    *,
    launch: dict[str, Any],
    sub_record: dict[str, Any],
    index: int,
    repair_iteration: int,
    spec: dict[str, Any],
    job_definition: str,
    retry_attempts: int | None,
    dry_run: bool,
) -> dict[str, Any]:
    sub_wave = str(sub_record["sub_wave"])
    input_uri = f"{str(sub_record['input_prefix']).rstrip('/')}/{index}/input.json"
    if not dry_run and not s3_object_exists(s3, input_uri):
        raise ValueError(f"missing original input object: {input_uri}")
    root = (
        f"{spec['prefix']}/{str(launch.get('execution_sha'))[:8]}/"
        f"{launch.get('launch_id')}/repairs/{sub_wave.lower()}"
    )
    output_uri = f"s3://{OUTPUT_BUCKET}/{root}/{index:03d}/r{repair_iteration:02d}/output.h5.gz"
    if not dry_run and s3_object_exists(s3, output_uri):
        raise ValueError(f"repair output already exists: {output_uri}")
    checkpoint_prefix = None
    checkpoint_options: dict[str, str] = {}
    if sub_record.get("checkpointing_enabled") and sub_record.get("checkpoint_prefix"):
        checkpoint_prefix = f"{str(sub_record['checkpoint_prefix']).rstrip('/')}/{index}/"
        raw_options = sub_record.get("checkpoint_options", {})
        if isinstance(raw_options, dict):
            checkpoint_options = {str(key): str(value) for key, value in raw_options.items()}
    job_name = (
        f"{spec['prefix']}-repair-{sanitize_job_fragment(sub_wave)}-i{index}-"
        f"r{repair_iteration}-{sanitize_job_fragment(str(launch.get('launch_id')))}"
    )[:128]
    arm_ids = sub_record.get("arm_ids", [])
    record = {
        "sub_wave": sub_wave,
        "index": index,
        "arm_id": arm_ids[index] if index < len(arm_ids) else None,
        "repair_iteration": repair_iteration,
        "job_name": job_name,
        "job_queue": spec["queue"],
        "job_definition": job_definition,
        "input_uri": input_uri,
        "output_uri": output_uri,
        "checkpointing_enabled": checkpoint_prefix is not None,
        "checkpoint_prefix": checkpoint_prefix,
        "checkpoint_options": checkpoint_options,
        "retry_attempts": retry_attempts,
    }
    if dry_run:
        record["submitted"] = False
        record["dry_run"] = True
        return record
    submit_kwargs: dict[str, Any] = {
        "jobName": job_name,
        "jobQueue": spec["queue"],
        "jobDefinition": job_definition,
        "containerOverrides": {
            "environment": repair_environment(spec, input_uri, output_uri, job_definition, checkpoint_prefix, checkpoint_options)
        },
    }
    if retry_attempts is not None:
        submit_kwargs["retryStrategy"] = {"attempts": retry_attempts}
    response = batch.submit_job(**submit_kwargs)
    record.update(
        {
            "submitted": True,
            "dry_run": False,
            "job_id": response["jobId"],
            "submitted_at_epoch": int(time.time()),
        }
    )
    return record


def validate_repair_request(args: argparse.Namespace, launch: dict[str, Any]) -> dict[str, Any]:
    spec = wave_spec(args.wave)
    if launch.get("wave") != args.wave:
        raise ValueError("launch record wave mismatch")
    sub_record = next(
        (s for s in launch.get("sub_waves", []) if str(s.get("sub_wave")) == args.sub_wave),
        None,
    )
    if sub_record is None:
        raise ValueError(f"launch record missing {args.sub_wave}")
    for index in sorted(set(args.index)):
        if index < 0 or index >= int(sub_record["array_size"]):
            raise ValueError(f"{args.sub_wave}: index {index} outside array bounds")
    if args.retry_attempts is not None and args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    return spec | {"sub_record": sub_record}


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.no_aws_validation and not args.dry_run:
        raise ValueError("--no-aws-validation is only permitted with --dry-run")
    launch = load_json(args.launch_record)
    context = validate_repair_request(args, launch)
    spec = {key: context[key] for key in context if key != "sub_record"}
    sub_record = context["sub_record"]
    batch = s3 = None
    if not args.no_aws_validation:
        batch, s3, _ecr_client = clients()
        verify_archival_ecr_image(_ecr_client, ARCHIVAL_IMAGE)
        validate_queue(batch, args.wave)
        validate_job_definition(batch, args.wave, args.job_definition, ARCHIVAL_IMAGE)
    repair_path = Path(args.repair_record)
    repair_record = load_repair_record(repair_path, launch, args.job_definition)
    submitted = []
    for index in sorted(set(args.index)):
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
            index=index,
            repair_iteration=iteration,
            spec=spec,
            job_definition=args.job_definition,
            retry_attempts=args.retry_attempts,
            dry_run=args.dry_run,
        )
        submitted.append(result)
        if not args.dry_run:
            repair_record["repairs"].append(result)
            write_json(repair_path, repair_record)
    result = {"repairs": submitted, "count": len(submitted), "dry_run": args.dry_run}
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
