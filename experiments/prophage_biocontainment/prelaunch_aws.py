"""Shared fail-closed AWS/artifact checks for dry-run pre-launch validators."""
from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Any

import submit_canary

REPO = Path(__file__).resolve().parents[2]
GPU_JOB_QUEUE = "gutibm-gpu-campaign"
AWS_REGION_RE = re.compile(r"^[a-z0-9-]+$")
SCOPED_EXPERIMENT_PATHS = [
    "experiments/spec14_sec8",
    "experiments/prophage_biocontainment",
    "experiments/layer2_48h_sweep",
    "experiments/adv023_vitro_calibration",
]


def committed_hdf5_paths() -> list[str]:
    output = subprocess.check_output(
        ["git", "ls-files", *SCOPED_EXPERIMENT_PATHS],
        cwd=REPO,
        text=True,
    )
    return sorted(line for line in output.splitlines() if line.endswith((".h5", ".hdf5", ".h5.gz")))


def validate_gpu_campaign_queue(skip_aws: bool, errors: list[str], aws_region: str) -> dict[str, Any]:
    """Validate the exact enabled/VALID SPOT g5.2xlarge queue shape.

    ``--skip-aws`` is diagnostic-only: it records an incomplete validation
    error rather than reporting an unchecked queue as a pass.
    """
    aws_error_count = len(errors)
    if not AWS_REGION_RE.fullmatch(aws_region):
        errors.append(f"manifest AWS region is missing or invalid: {aws_region!r}")
        return {"checked": False, "valid": False, "reason": "invalid_manifest_region"}
    if skip_aws:
        errors.append("AWS Batch validation skipped; dry-run validation is incomplete")
        return {"checked": False, "valid": False, "reason": "skip_aws"}
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        errors.append("boto3 unavailable for AWS Batch dry-run validation")
        return {"checked": False, "valid": False, "error": str(exc)}
    try:
        batch = boto3.client("batch", region_name=aws_region)
        shape = submit_canary.validate_g52x_packing_queue(batch, GPU_JOB_QUEUE)
        details = shape["compute_environments"]
        if len(details) != 1:
            raise ValueError(f"GPU campaign queue must have exactly one compute environment, got {len(details)}")
        first = details[0]
        if first.get("type") != "SPOT":
            raise ValueError(f"GPU campaign compute environment is not SPOT: {first.get('type')}")
        report = {
            "checked": True,
            "aws_region": aws_region,
            "job_queue": GPU_JOB_QUEUE,
            "queue_state": shape["queue_state"],
            "queue_status": shape["queue_status"],
            "compute_environments": [str(item["name"]) for item in details],
            "compute_environment_type": first["type"],
            "allocation_strategy": first["allocationStrategy"],
            "instance_types": first["instanceTypes"],
            "maxvcpus": first["maxvCpus"],
            "job_vcpus": shape["job_vcpus"],
            "g5_2xlarge_packing_concurrency": shape["g5_2xlarge_packing_concurrency_per_environment"],
        }
    except (BotoCoreError, ClientError, ValueError) as exc:
        errors.append(f"AWS Batch dry-run validation failed: {exc}")
        return {"checked": True, "valid": False, "error": str(exc)}
    report["valid"] = len(errors) == aws_error_count
    return report
