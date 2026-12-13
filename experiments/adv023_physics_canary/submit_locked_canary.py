#!/usr/bin/env python3
"""Upload and submit the bounded ADV-023 locked-physics canary array."""
from __future__ import annotations

import argparse
import json
import sys
import time
import uuid
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments/prophage_biocontainment"))

import submit_canary
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

PACKAGE = "adv023_locked_physics_operating_point_canary"
JOB_DEFINITION_NAME = "gutibm-adv023-locked-canary"
JOB_QUEUE = "gutibm-gpu-campaign"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
ATTEMPT_TIMEOUT_SECONDS = 21600
MAX_ARRAY_SIZE = 150


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "locked_canary_package")
    parser.add_argument("--image", required=True, help="immutable ECR image digest reference")
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--aws-record", type=Path, default=ROOT / "LOCKED_CANARY_AWS_RECORD.json")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def validate_manifest(manifest: dict[str, Any]) -> int:
    if manifest.get("package") != PACKAGE:
        raise ValueError(f"unexpected package: {manifest.get('package')}")
    if manifest.get("bounded_canary_only") is not True or manifest.get("full_campaign_authorized") is not False:
        raise ValueError("manifest does not preserve bounded-canary/full-campaign guards")
    if manifest.get("stop_after_canary") is not True:
        raise ValueError("manifest does not preserve stop_after_canary")
    size = int(manifest.get("array_size") or 0)
    if size < 1 or size > MAX_ARRAY_SIZE:
        raise ValueError(f"array size outside bounded canary 1..{MAX_ARRAY_SIZE}: {size}")
    if len(manifest.get("arms", [])) != size:
        raise ValueError("manifest array_size does not match arm rows")
    return size


def job_definition_container(image: str) -> dict[str, Any]:
    container = submit_canary.job_definition_container(image)
    container["vcpus"] = 8
    container["memory"] = 28000
    container["resourceRequirements"] = [{"type": "GPU", "value": "1"}]
    return container


def ensure_job_definition(batch: Any, image: str, dry_run: bool) -> str:
    for definition in submit_canary.active_job_definitions(batch, JOB_DEFINITION_NAME):
        container = definition.get("containerProperties", {})
        timeout = definition.get("timeout", {})
        if container.get("image") == image and timeout.get("attemptDurationSeconds") == ATTEMPT_TIMEOUT_SECONDS:
            return str(definition["jobDefinitionArn"])
    if dry_run:
        return f"dry-run-new-revision-of:{JOB_DEFINITION_NAME}"
    response = batch.register_job_definition(
        jobDefinitionName=JOB_DEFINITION_NAME,
        type="container",
        platformCapabilities=["EC2"],
        containerProperties=job_definition_container(image),
        retryStrategy={
            "attempts": 5,
            "evaluateOnExit": [
                {"onStatusReason": "Host EC2*", "action": "RETRY"},
                {"onReason": "*", "action": "EXIT"},
            ],
        },
        timeout={"attemptDurationSeconds": ATTEMPT_TIMEOUT_SECONDS},
    )
    return str(response["jobDefinitionArn"])


def run(args: argparse.Namespace) -> dict[str, Any]:
    if not submit_canary.SHA256_IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be an immutable image@sha256:<64 lowercase hex> reference")
    manifest = json.loads(validate_input_path(args.package_dir / "manifest.json").read_text())
    array_size = validate_manifest(manifest)
    sha = submit_canary.verify_clean_execution_sha(manifest)
    batch, s3, ecr = submit_canary.aws_clients()
    run_id = uuid.uuid4().hex[:12]
    short_sha = sha[:8]
    base = f"adv023_locked_physics_canary/{short_sha}/{run_id}"
    input_prefix = f"s3://{INPUT_BUCKET}/{base}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{base}/outputs"
    checkpoint_prefix = f"s3://{OUTPUT_BUCKET}/{base}/checkpoints"
    job_definition = ensure_job_definition(batch, args.image, args.dry_run)
    record = {
        "array_job_id": None,
        "array_size": array_size,
        "attempt_timeout_seconds": ATTEMPT_TIMEOUT_SECONDS,
        "bounded_canary_only": True,
        "checkpoint_s3_prefix": checkpoint_prefix,
        "execution_source_sha": sha,
        "full_campaign_authorized": False,
        "image": args.image,
        "input_s3_prefix": input_prefix,
        "job_definition": job_definition,
        "job_queue": args.job_queue,
        "output_s3_prefix": output_prefix,
        "package": PACKAGE,
        "run_id": run_id,
        "stop_after_canary": True,
        "submitted_at_epoch": None,
    }
    if not args.dry_run:
        submit_canary.verify_image_revision(ecr, args.image, sha)
        uploaded = submit_canary.upload_inputs(s3, args.package_dir, input_prefix, manifest)
        manifest_bucket, manifest_base = submit_canary.parse_s3_prefix(input_prefix)
        s3.put_object(
            Bucket=manifest_bucket,
            Key=f"{manifest_base}/manifest.json",
            Body=(json.dumps(manifest, indent=1, sort_keys=True) + "\n").encode(),
        )
        verified = submit_canary.count_inputs(s3, input_prefix)
        if uploaded != array_size or verified != array_size:
            raise RuntimeError(f"input upload incomplete: uploaded={uploaded} visible={verified} expected={array_size}")
        record["array_job_id"] = submit_canary.submit_array(
            batch,
            job_name=f"adv023-locked-canary-{short_sha}",
            job_queue=args.job_queue,
            job_definition=job_definition,
            array_size=array_size,
            environment=submit_canary.container_environment(input_prefix, output_prefix, checkpoint_prefix),
        )
        record["submitted_at_epoch"] = int(time.time())
    write_text_file(args.aws_record, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
    return record


def main(argv: list[str] | None = None) -> int:
    record = run(parse_args(argv))
    print(json.dumps({"array_job_id": record["array_job_id"], "job_definition": record["job_definition"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
