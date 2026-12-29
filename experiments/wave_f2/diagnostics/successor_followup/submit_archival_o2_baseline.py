#!/usr/bin/env python3
"""Submit the scoped archival-default-off O2 contrast array without touching the archival image."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[4]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
for path in (str(REPO_ROOT), str(EXPERIMENTS_DIR)):
    if path not in sys.path:
        sys.path.insert(0, path)

from gut_ibm_tools.path_utils import validate_input_path, write_json_file
from wave_f1.submit_cpu_spot import (
    assert_s3_prefix_empty,
    base_job_definition_checks,
    put_text,
    sanitize_job_fragment,
    validate_cpu_queue,
)

QUEUE = "gutibm-cpu-spot"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
ARCHIVAL_IMAGE = (
    "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
    "@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
)
ARCHIVAL_SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
JOB_DEFINITION = "gutibm-stage0-cpu-5cef4d36:2"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-manifest", type=Path, required=True)
    parser.add_argument("--config-root", type=Path, required=True)
    parser.add_argument("--launch-id", required=True)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args()


def clients() -> tuple[Any, Any]:
    import boto3
    import botocore.session

    botocore_session = botocore.session.get_session()
    region = botocore_session.get_scoped_config().get("region") or botocore_session.get_config_variable("region")
    if not region:
        raise RuntimeError("configure an AWS region in the selected profile or AWS_REGION/AWS_DEFAULT_REGION")
    return boto3.client("batch", region_name=region), boto3.client("s3", region_name=region)


def validated_job_definition(batch: Any) -> dict[str, Any]:
    definitions = batch.describe_job_definitions(jobDefinitions=[JOB_DEFINITION]).get("jobDefinitions", [])
    if len(definitions) != 1:
        raise RuntimeError(f"{JOB_DEFINITION} did not resolve exactly once")
    container, problems = base_job_definition_checks(definitions[0], ARCHIVAL_IMAGE, 2, 3500)
    if problems:
        raise ValueError(f"unsafe archival job definition: {', '.join(problems)}")
    return container


def validate_payloads(config_root: Path, rows: list[dict[str, Any]]) -> dict[str, str]:
    payloads: dict[str, str] = {}
    for index, arm in enumerate(rows):
        rel = arm["relative_config_path"]
        if rel.startswith("/") or ".." in Path(rel).parts:
            raise ValueError(f"unsafe config path {rel!r}")
        text = validate_input_path(config_root / rel).read_text(encoding="utf-8")
        if hashlib.sha256(text.encode()).hexdigest() != arm["config_sha256"]:
            raise ValueError(f"{arm['arm_id']}: config sha mismatch")
        if any(key in text for key in ("mucosal_adhesion", "mucosal_retention", "space_limited_growth")):
            raise ValueError(f"{arm['arm_id']}: successor mechanism key leaked into archival baseline")
        payloads[str(index)] = text
    return payloads


def main() -> int:
    args = parse_args()
    batch, s3 = clients()
    manifest = json.loads(validate_input_path(args.batch_manifest).read_text(encoding="utf-8"))
    rows = manifest.get("arms", [])
    if not rows or len(rows) > 150:
        raise ValueError("baseline diagnostic batch must contain 1..150 arms")
    queue_validation = validate_cpu_queue(batch, queue_name=QUEUE, expected_instance_types=["c6i.large"], label="archival-o2")
    container = validated_job_definition(batch)

    batch_id = manifest["batch_id"]
    root = f"cycle8/wave_f2_successor_followup/archival_5cef4d36/{args.launch_id}/{batch_id.lower()}"
    input_prefix = f"s3://{INPUT_BUCKET}/{root}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{root}/outputs"
    payloads = validate_payloads(args.config_root, rows)
    if not args.dry_run:
        assert_s3_prefix_empty(s3, input_prefix, "baseline input prefix")
        assert_s3_prefix_empty(s3, output_prefix, "baseline output prefix")
        for index, text in payloads.items():
            put_text(s3, f"{input_prefix}/{index}/input.json", text)

    environment = [
        {"name": "INPUT_S3_PREFIX", "value": input_prefix},
        {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": "1"},
        {"name": "REQUIRE_GPU", "value": "0"},
        {"name": "BATCH_JOB_QUEUE", "value": QUEUE},
        {"name": "BATCH_JOB_DEFINITION", "value": JOB_DEFINITION},
        {"name": "GUTIBM_IMAGE_DIGEST", "value": ARCHIVAL_IMAGE.split("@", 1)[-1]},
        {"name": "GUTIBM_EXECUTION_SHA", "value": ARCHIVAL_SHA},
    ]
    job_name = f"f2o2base-{sanitize_job_fragment(batch_id)}-{sanitize_job_fragment(args.launch_id)}"[:128]
    submission = {
        "jobName": job_name,
        "jobQueue": QUEUE,
        "jobDefinition": JOB_DEFINITION,
        "arrayProperties": {"size": len(rows)},
        "containerOverrides": {"environment": environment},
    }
    parent_job_id = None
    if not args.dry_run:
        parent_job_id = batch.submit_job(**submission)["jobId"]
    record = {
        "schema": "wave_f2_successor_followup_archival_o2_launch_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "dry_run": args.dry_run,
        "batch_id": batch_id,
        "array_size": len(rows),
        "arm_ids": [row["arm_id"] for row in rows],
        "input_prefix": input_prefix,
        "output_prefix": output_prefix,
        "job_name": job_name,
        "parent_job_id": parent_job_id,
        "job_queue": QUEUE,
        "job_definition": JOB_DEFINITION,
        "archival_image": ARCHIVAL_IMAGE,
        "archival_git_sha": ARCHIVAL_SHA,
        "queue_validation": queue_validation,
        "job_definition_image": container["image"],
    }
    write_json_file(args.record, record, indent=2, allow_external=True)
    print(json.dumps({"parent_job_id": parent_job_id, "dry_run": args.dry_run, "array_size": len(rows)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
