#!/usr/bin/env python3
"""CPU-Spot-only AWS Batch submitter for the B4 48 h Layer-2 ensemble sweep.

Enforces the strict compute rule:
  - ONLY submits to CPU Spot (c6i.large, ~0.28 USD/cell) via ``gutibm-cpu-spot``.
  - Hard-refuses any GPU queue name so the 16-vCPU GPU Spot quota remains free.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

DEFAULT_CPU_SPOT_QUEUE = "gutibm-cpu-spot"
DEFAULT_REGION = "us-east-1"
DEFAULT_PROFILE = "gutibm"
_SAFE_AWS_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_SAFE_JOB_DEF_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.:/-]{0,255}$")
_SAFE_S3_PREFIX = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._/-]{1,255}$")

CLOUDSHELL_PROVISION_CMD = (
    "aws batch create-compute-environment --region us-east-1 "
    "--compute-environment-name gutibm-cpu-spot-ce --type MANAGED --state ENABLED "
    "--service-role arn:aws:iam::994254241749:role/aws-service-role/batch.amazonaws.com/AWSServiceRoleForBatch "
    "--compute-resources 'type=SPOT,allocationStrategy=SPOT_CAPACITY_OPTIMIZED,"
    "minvCpus=0,maxvCpus=64,instanceTypes=[c6i.large,c6i.xlarge],"
    "subnets=[subnet-0dfd15e585b9b7e84,subnet-013e6340c89680943,subnet-05c53fe19c7c50781,"
    "subnet-0cdb5a8652bb8f0c6,subnet-019f9335170c600d9,subnet-0e6e3008d9fa8cf5d],"
    "securityGroupIds=[sg-0842264e2d23e6b5d],"
    "instanceRole=arn:aws:iam::994254241749:instance-profile/ecsInstanceRole,"
    "spotIamFleetRole=arn:aws:iam::994254241749:role/AmazonEC2SpotFleetTaggingRole,"
    "ec2Configuration=[{imageType=ECS_AL2023}]' && "
    "until [ \"$(aws batch describe-compute-environments --region us-east-1 "
    "--compute-environments gutibm-cpu-spot-ce --query 'computeEnvironments[0].status' "
    "--output text)\" = \"VALID\" ]; do sleep 5; done && "
    "aws batch create-job-queue --region us-east-1 --job-queue-name gutibm-cpu-spot "
    "--state ENABLED --priority 1 "
    "--compute-environment-order order=1,computeEnvironment=gutibm-cpu-spot-ce"
)


def validate_cpu_spot_queue_name(queue_name: str) -> None:
    """Fail closed if a caller attempts to submit to any GPU or non-CPU queue."""
    lower = queue_name.strip().lower()
    if not lower:
        raise ValueError("job queue name must be non-empty")
    if "gpu" in lower or "g4dn" in lower or "g5" in lower:
        raise ValueError(
            f"GPU Batch submission is strictly forbidden for B4 Layer-2 sweep: {queue_name!r}"
        )
    if "cpu" not in lower:
        raise ValueError(
            f"B4 Layer-2 sweep must target a dedicated CPU Spot queue (e.g. gutibm-cpu-spot), got {queue_name!r}"
        )


def _require_safe_token(value: str, name: str) -> str:
    cleaned = value.strip()
    if not _SAFE_AWS_TOKEN.match(cleaned):
        raise ValueError(f"invalid {name}: {value!r}")
    return cleaned


def check_queue_ready(
    queue_name: str,
    *,
    region: str = DEFAULT_REGION,
    profile: str = DEFAULT_PROFILE,
) -> dict[str, Any]:
    validate_cpu_spot_queue_name(queue_name)
    safe_queue = _require_safe_token(queue_name, "job_queue")
    safe_region = _require_safe_token(region, "region")
    safe_profile = _require_safe_token(profile, "profile")
    cp = subprocess.run(
        [
            "aws",
            "--profile",
            safe_profile,
            "batch",
            "describe-job-queues",
            "--region",
            safe_region,
            "--job-queues",
            safe_queue,
            "--output",
            "json",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if cp.returncode != 0:
        return {"ready": False, "error": cp.stderr.strip()}
    payload = json.loads(cp.stdout)
    queues = payload.get("jobQueues", [])
    if not queues:
        return {"ready": False, "error": f"queue {queue_name!r} does not exist"}
    q = queues[0]
    ready = q.get("state") == "ENABLED" and q.get("status") == "VALID"
    return {
        "ready": ready,
        "state": q.get("state"),
        "status": q.get("status"),
        "queue_arn": q.get("jobQueueArn"),
    }


def _require_safe_job_def(value: str) -> str:
    cleaned = value.strip()
    if not _SAFE_JOB_DEF_TOKEN.match(cleaned):
        raise ValueError(f"invalid job_definition: {value!r}")
    return cleaned


def _require_safe_s3_prefix(value: str) -> str:
    cleaned = value.strip().rstrip("/")
    if not _SAFE_S3_PREFIX.match(cleaned) or ".." in cleaned:
        raise ValueError(f"invalid s3_prefix (expected s3://bucket/prefix): {value!r}")
    return cleaned


def submit_manifest_jobs(
    manifest_path: Path,
    *,
    queue_name: str = DEFAULT_CPU_SPOT_QUEUE,
    job_definition: str,
    s3_prefix: str,
    region: str = DEFAULT_REGION,
    profile: str = DEFAULT_PROFILE,
    dry_run: bool = False,
) -> list[dict[str, Any]]:
    """Submit all cells in a prepared manifest to the validated CPU Spot Batch queue."""
    validate_cpu_spot_queue_name(queue_name)
    safe_queue = _require_safe_token(queue_name, "job_queue")
    safe_def = _require_safe_job_def(job_definition)
    safe_s3 = _require_safe_s3_prefix(s3_prefix)
    safe_region = _require_safe_token(region, "region")
    safe_profile = _require_safe_token(profile, "profile")
    if ".." in manifest_path.parts:
        raise ValueError(f"path traversal component '..' is disallowed: {manifest_path}")
    manifest = json.loads(manifest_path.resolve().read_text(encoding="utf-8"))

    submitted: list[dict[str, Any]] = []
    for cell in manifest.get("cells", []):
        tag = _require_safe_token(str(cell["tag"]), "cell_tag")
        job_name = f"b4_layer2_{tag}"
        overrides = json.dumps(
            {
                "environment": [
                    {"name": "INPUT_S3_URI", "value": f"{safe_s3}/{tag}/input.json"},
                    {"name": "OUTPUT_S3_URI", "value": f"{safe_s3}/{tag}/output.h5.gz"},
                    {"name": "CHECKPOINT_S3_PREFIX", "value": f"{safe_s3}/{tag}/checkpoints/"},
                ]
            }
        )
        cmd = [
            "aws",
            "--profile",
            safe_profile,
            "batch",
            "submit-job",
            "--region",
            safe_region,
            "--job-name",
            job_name,
            "--job-queue",
            safe_queue,
            "--job-definition",
            safe_def,
            "--container-overrides",
            overrides,
            "--output",
            "json",
        ]
        if dry_run:
            submitted.append({"job_name": job_name, "command": cmd, "dry_run": True})
            continue
        cp = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if cp.returncode != 0:
            raise RuntimeError(f"submit-job failed for {job_name}: {cp.stderr.strip()}")
        payload = json.loads(cp.stdout)
        submitted.append({"job_name": job_name, "job_id": payload.get("jobId")})
    return submitted


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--job-queue", default=DEFAULT_CPU_SPOT_QUEUE)
    parser.add_argument("--job-definition", default=None)
    parser.add_argument("--s3-prefix", default=None)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path(__file__).resolve().parent / "manifest.json",
    )
    parser.add_argument("--region", default=DEFAULT_REGION)
    parser.add_argument("--profile", default=DEFAULT_PROFILE)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    validate_cpu_spot_queue_name(args.job_queue)
    if not args.dry_run:
        status = check_queue_ready(args.job_queue, region=args.region, profile=args.profile)
        print(json.dumps(status, indent=2))
        if not status["ready"]:
            print("\nCPU Spot Batch queue is not provisioned yet. Provision in CloudShell:\n", file=sys.stderr)
            print(CLOUDSHELL_PROVISION_CMD, file=sys.stderr)
            sys.exit(2)
        if args.check_only:
            return
    if not args.job_definition or not args.s3_prefix:
        print(
            "Error: --job-definition and --s3-prefix are required when submitting or previewing sweep jobs.",
            file=sys.stderr,
        )
        sys.exit(2)
    submitted = submit_manifest_jobs(
        args.manifest,
        queue_name=args.job_queue,
        job_definition=args.job_definition,
        s3_prefix=args.s3_prefix,
        region=args.region,
        profile=args.profile,
        dry_run=args.dry_run,
    )
    print(json.dumps({"submitted_count": len(submitted), "jobs": submitted}, indent=2))


if __name__ == "__main__":
    main()
