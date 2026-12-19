#!/usr/bin/env python3
"""Submit the ADV-013 campaign as one CPU-Spot-only AWS Batch array."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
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
from gut_ibm_tools.ecr_guard import CANONICAL_ECR_IMAGE_RE, verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

QUEUE = "gutibm-cpu-spot"


def campaign_region() -> str:
    # Campaign queues and images live in us-east-1. Honor AWS_REGION, which the
    # runbooks set explicitly, and ignore AWS_DEFAULT_REGION from unrelated work.
    return os.environ.get("AWS_REGION") or "us-east-1"


REGION = campaign_region()
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PACKAGE = "adv013_host_colicin_selection"
JOB_DEFINITION_NAME = "gutibm-adv013-cpu-chemostat"
JOB_VCPUS = 2
JOB_MEMORY_MB = 3500
ATTEMPT_TIMEOUT_SECONDS = 7200
IMAGE_RE = CANONICAL_ECR_IMAGE_RE
RUNTIME_EQUIVALENCE_PATHS = [
    "CMakeLists.txt",
    "cmake",
    "src",
    "experiments/adv013_host_colicin_selection/Dockerfile.cpu",
    "experiments/adv013_host_colicin_selection/adv013_batch_entry.sh",
]


def git_output(args: list[str]) -> str:
    import subprocess

    return subprocess.check_output(["git", *args], cwd=REPO, text=True).strip()


def execution_sha() -> str:
    if git_output(["status", "--porcelain", "--untracked-files=no"]):
        raise RuntimeError("tracked working tree is dirty; commit the ADV-013 harness before submission")
    return git_output(["rev-parse", "HEAD"])


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return boto3.client("batch", region_name=REGION), boto3.client("s3", region_name=REGION), boto3.client("ecr", region_name=REGION)


def validate_queue(batch: Any) -> dict[str, Any]:
    if "gpu" in QUEUE.lower() or "g5" in QUEUE.lower() or "cpu" not in QUEUE.lower():
        raise ValueError(f"unsafe queue {QUEUE}")
    queues = batch.describe_job_queues(jobQueues=[QUEUE]).get("jobQueues", [])
    if len(queues) != 1:
        raise RuntimeError(f"queue {QUEUE} missing")
    queue = queues[0]
    if queue.get("state") != "ENABLED" or queue.get("status") != "VALID":
        raise RuntimeError(f"queue {QUEUE} is {queue.get('state')}/{queue.get('status')}")
    ce_names = [item["computeEnvironment"] for item in queue.get("computeEnvironmentOrder", [])]
    environments = batch.describe_compute_environments(computeEnvironments=ce_names).get("computeEnvironments", [])
    details = []
    for environment in environments:
        resources = environment.get("computeResources", {})
        instance_types = sorted(resources.get("instanceTypes", []))
        details.append({"name": environment.get("computeEnvironmentName"), "type": resources.get("type"), "instanceTypes": instance_types, "maxvCpus": resources.get("maxvCpus")})
        if resources.get("type") != "SPOT" or instance_types != ["c6i.large"]:
            raise ValueError(f"ADV-013 queue is not exactly SPOT c6i.large: {details[-1]}")
    return {"queue": queue, "compute_environments": details}


def verify_image(ecr: Any, image: str, sha: str) -> dict[str, Any]:
    archival = verify_archival_ecr_image(ecr, image)
    revision = submit_canary.image_revision(ecr, image)
    exact = revision == sha
    equivalent = exact or submit_canary.runtime_binary_equivalent(revision, sha, RUNTIME_EQUIVALENCE_PATHS)
    if not equivalent:
        raise ValueError(f"image revision {revision or 'missing'} is neither {sha} nor runtime-equivalent")
    return {
        "image": image,
        "image_revision": revision,
        "exact_execution_sha": exact,
        "runtime_equivalent": True,
        "archival_tags": archival["archival_tags"],
    }


def upload_inputs(s3: Any, cells: list[dict[str, Any]], prefix: str) -> dict[str, str]:
    bucket_key = prefix.removeprefix("s3://")
    bucket, base_key = bucket_key.split("/", 1)
    hashes = {}
    for cell in cells:
        payload = (json.dumps(cell["config"], indent=1, sort_keys=True) + "\n").encode("utf-8")
        digest = hashlib.sha256(payload).hexdigest()
        s3.put_object(Bucket=bucket, Key=f"{base_key}/{cell['index']}/input.json", Body=payload)
        hashes[str(cell["index"])] = digest
    return hashes


def ensure_job_definition(batch: Any, image: str) -> str:
    for definition in submit_canary.active_job_definitions(batch, JOB_DEFINITION_NAME):
        container = definition.get("containerProperties", {})
        timeout = definition.get("timeout", {})
        if container.get("image") == image and int(container.get("vcpus", 0)) == JOB_VCPUS and int(container.get("memory", 0)) == JOB_MEMORY_MB and int(timeout.get("attemptDurationSeconds", 0)) == ATTEMPT_TIMEOUT_SECONDS:
            return str(definition["jobDefinitionArn"])
    response = batch.register_job_definition(
        jobDefinitionName=JOB_DEFINITION_NAME,
        type="container",
        platformCapabilities=["EC2"],
        containerProperties={
            "image": image,
            "vcpus": JOB_VCPUS,
            "memory": JOB_MEMORY_MB,
            "jobRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-job-role",
            "executionRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-execution-role",
            "privileged": False,
        },
        retryStrategy={"attempts": 3, "evaluateOnExit": [{"onStatusReason": "Host EC2*", "action": "RETRY"}, {"onReason": "*", "action": "EXIT"}]},
        timeout={"attemptDurationSeconds": ATTEMPT_TIMEOUT_SECONDS},
    )
    return str(response["jobDefinitionArn"])



def enforce_full_cost_gate(cells: list[dict[str, Any]], canary_record_path: Path) -> dict[str, Any]:
    """Conservative hard-cap gate using measured canary child wall time.

    The canary cell is a 24 h producer.  Scaling that worst-case measurement by
    each cell's total simulated horizon is deliberately conservative: cheaper
    kill-null/shared-null and early-guarded low-dilution cells are priced as if
    they cost the producer rate.  A full campaign that cannot pass even this
    bounding measurement is not submission-eligible under the hard cap.
    """
    if not canary_record_path.is_file():
        raise RuntimeError(f"full submission requires a completed canary record: {canary_record_path}")
    record = json.loads(validate_input_path(canary_record_path).read_text(encoding="utf-8"))
    children = record.get("child_jobs", [])
    succeeded = [row for row in children if row.get("status") == "SUCCEEDED" and float(row.get("wall_seconds", 0.0)) > 0.0]
    if record.get("mode") != "canary" or len(succeeded) < 20:
        raise RuntimeError("full submission requires at least 20 succeeded measured canary children")
    mean_canary_hours = sum(float(row["wall_seconds"]) for row in succeeded) / len(succeeded) / 3600.0
    equivalent_24h_cells = sum(float(cell["config"].get("total_time", 86400.0)) / 86400.0 for cell in cells)
    projected_instance_hours = mean_canary_hours * equivalent_24h_cells
    spot_record = record.get("spot_price", {}) if isinstance(record.get("spot_price"), dict) else {}
    planning_price = float(spot_record.get("usd_per_instance_hour") or 0.034)
    projected_cost = projected_instance_hours * planning_price
    evidence = {
        "canary_record": str(canary_record_path), "canary_succeeded_children": len(succeeded),
        "mean_canary_child_hours": mean_canary_hours, "equivalent_24h_cells": equivalent_24h_cells,
        "projected_instance_hours_upper_bound": projected_instance_hours,
        "planning_price_usd_per_instance_hour": planning_price,
        "projected_cost_usd_upper_bound": projected_cost,
    }
    if projected_cost > 15.0:
        raise RuntimeError(f"hard CPU Spot cap refusal: conservative projected cost {projected_cost:.2f} USD exceeds 15.00 USD; redesign protocol after canary")
    return evidence

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=ROOT / "out/generated/manifest.full.json")
    parser.add_argument("--image", required=True)
    parser.add_argument("--record", type=Path, default=ROOT / "ADV013_CPU_SPOT_AWS_RECORD.json")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--canary", action="store_true", help="submit 20 fresh seeds at one representative producer cell")
    parser.add_argument("--canary-record", type=Path, default=ROOT / "ADV013_CPU_SPOT_CANARY_RECORD.json")
    args = parser.parse_args(argv)
    if not IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be immutable repo@sha256 digest")
    sha = execution_sha()
    manifest = json.loads(validate_input_path(args.manifest).read_text(encoding="utf-8"))
    cells = manifest.get("cells", [])
    if len(cells) != 540 or int(manifest.get("n_cells", 0)) != 540:
        raise ValueError(f"ADV-013 authorization is exactly 540 deduplicated cells, got {len(cells)}")
    canary_base_index = None
    if args.canary:
        base = next((cell for cell in cells if cell["index"] == 7), None)
        if base is None or base["arm"] != "cole2_producer" or base["block"] != "tr12_turnover":
            raise ValueError("canary base index 7 is not the intended TR-12 producer cell")
        canary_base_index = int(base["index"])
        canary_cells = []
        for idx in range(20):
            clone = dict(base)
            clone["config"] = dict(base["config"])
            clone["seed"] = 20261301 + idx
            clone["config"]["seed"] = clone["seed"]
            clone["index"] = idx
            clone["tag"] = f"canary_tr12_producer_s{clone['seed']}"
            canary_cells.append(clone)
        cells = canary_cells
    if manifest.get("execution_source_sha") != sha:
        raise ValueError(f"manifest execution_source_sha {manifest.get('execution_source_sha')} != clean HEAD {sha}; regenerate")
    batch, s3, ecr = clients()
    queue_evidence = validate_queue(batch)
    image_evidence = verify_image(ecr, args.image, sha)
    run_id = uuid.uuid4().hex[:12]
    short_sha = sha[:8]
    input_prefix = f"s3://{INPUT_BUCKET}/{PACKAGE}/{short_sha}/{run_id}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{PACKAGE}/{short_sha}/{run_id}/outputs"
    record: dict[str, Any] = {
        "schema": "adv013_cpu_spot_aws_record.v1", "run_id": run_id, "execution_sha": sha,
        "input_s3_prefix": input_prefix, "output_s3_prefix": output_prefix,
        "job_queue": QUEUE, "queue_evidence": queue_evidence, **image_evidence,
        "job_vcpus": JOB_VCPUS, "job_memory_mb": JOB_MEMORY_MB, "gpu_hours": 0.0,
        "spot_cost_cap_usd": 15.0, "instance_type": "c6i.large", "submitted": False,
        "mode": "canary" if args.canary else "full", "canary_base_index": canary_base_index,
        "cost_gate": None if args.canary else enforce_full_cost_gate(cells, args.canary_record),
        "submitted_at_epoch": None, "array_size": len(cells),
    }
    if args.check_only:
        record["dry_run"] = True
        write_text_file(args.record, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
        print(json.dumps({"check": "pass", "run_id": run_id, "array_size": len(cells)}, sort_keys=True))
        return 0
    record["input_sha256"] = upload_inputs(s3, cells, input_prefix)
    record["job_definition"] = ensure_job_definition(batch, args.image)
    mode_slug = "canary" if args.canary else "full"
    response = batch.submit_job(
        jobName=f"adv013-host-colicin-{mode_slug}-{short_sha}-{run_id}",
        jobQueue=QUEUE,
        jobDefinition=record["job_definition"],
        arrayProperties={"size": len(cells)},
        containerOverrides={"environment": [
            {"name": "INPUT_S3_PREFIX", "value": input_prefix},
            {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        ]},
    )
    record.update({"submitted": True, "submitted_at_epoch": int(time.time()), "parent_job_id": response["jobId"]})
    write_text_file(args.record, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"parent_job_id": response["jobId"], "run_id": run_id, "array_size": len(cells)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
