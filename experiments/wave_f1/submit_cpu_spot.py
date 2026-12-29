#!/usr/bin/env python3
"""Submit signed Wave F1 manifests as bounded CPU-Spot AWS Batch arrays.

The submitter is fail-closed: it revalidates the signed manifest prelaunch gate,
requires the canonical digest-pinned archival ECR image, requires the dedicated
CPU Spot queue to be exactly c6i.large Spot, uploads every arm input by array
index, and records all parent Batch IDs in one immutable JSON launch record.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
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

from wave_f1.evaluators import validate_f1_prelaunch
from wave_f1.manifests import dumps_strict_json

QUEUE = "gutibm-cpu-spot"
REGION = "us-east-1"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
EXPECTED_INSTANCE_TYPES = ["c6i.large"]
EXPECTED_VCPUS = 2
EXPECTED_MEMORY_MB = 3500
FULL_SHA_RE = re.compile(r"[0-9a-f]{40}")
SAFE_LAUNCH_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,80}")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", action="append", required=True, help="Signed Wave F1 manifest JSON; repeat for each bounded sub-wave")
    parser.add_argument("--config-root", required=True, help="Directory containing manifest-relative arm config JSONs")
    parser.add_argument("--job-definition", required=True, help="Exact digest-pinned CPU Batch job definition name:revision or ARN")
    parser.add_argument("--execution-sha", required=True, help="Exact 40-hex upstream execution Git SHA")
    parser.add_argument("--launch-id", default=None, help="Safe launch identifier used in S3 prefixes and job names")
    parser.add_argument("--record", required=True, help="Output JSON launch record path")
    parser.add_argument("--disable-checkpoints", action="store_true", help="Omit CHECKPOINT_S3_PREFIX so retries restart cleanly from step 0")
    parser.add_argument("--retry-attempts", type=int, default=2, help="Batch retryStrategy attempts override")
    parser.add_argument("--dry-run", action="store_true", help="Validate and render without S3 uploads or Batch submission")
    return parser.parse_args(argv)


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return (
        boto3.client("batch", region_name=REGION),
        boto3.client("s3", region_name=REGION),
        boto3.client("ecr", region_name=REGION),
    )


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    if not prefix.startswith("s3://") or ".." in prefix or prefix.endswith("/"):
        raise ValueError(f"unsafe S3 prefix: {prefix}")
    without_scheme = prefix.removeprefix("s3://")
    bucket, separator, key = without_scheme.partition("/")
    if not bucket or not separator or not key:
        raise ValueError(f"unsafe S3 prefix: {prefix}")
    return bucket, key


def put_text(s3: Any, uri: str, text: str) -> None:
    bucket, key = parse_s3_prefix(uri)
    s3.put_object(Bucket=bucket, Key=key, Body=text.encode("utf-8"))


def assert_s3_prefix_empty(s3: Any, prefix: str, label: str) -> None:
    bucket, key = parse_s3_prefix(prefix)
    response = s3.list_objects_v2(Bucket=bucket, Prefix=f"{key}/", MaxKeys=1)
    if response.get("KeyCount", 0):
        raise ValueError(f"{label} already contains objects; refusing to reuse launch paths: {prefix}")


def validate_cpu_queue(
    batch: Any,
    queue_name: str = QUEUE,
    expected_instance_types: list[str] | None = None,
    label: str = "Wave F1",
) -> dict[str, Any]:
    expected_instance_types = list(EXPECTED_INSTANCE_TYPES if expected_instance_types is None else expected_instance_types)
    queues = batch.describe_job_queues(jobQueues=[queue_name]).get("jobQueues", [])
    if len(queues) != 1:
        raise RuntimeError(f"queue {queue_name} missing")
    queue = queues[0]
    if queue.get("state") != "ENABLED" or queue.get("status") != "VALID":
        raise RuntimeError(f"queue {queue_name} is {queue.get('state')}/{queue.get('status')}")
    ce_names = [item["computeEnvironment"] for item in queue.get("computeEnvironmentOrder", [])]
    environments = batch.describe_compute_environments(computeEnvironments=ce_names).get("computeEnvironments", [])
    details = []
    for environment in environments:
        resources = environment.get("computeResources", {})
        instance_types = sorted(resources.get("instanceTypes", []))
        detail = {
            "name": environment.get("computeEnvironmentName"),
            "type": resources.get("type"),
            "allocationStrategy": resources.get("allocationStrategy"),
            "instanceTypes": instance_types,
            "maxvCpus": resources.get("maxvCpus"),
            "state": environment.get("state"),
            "status": environment.get("status"),
        }
        details.append(detail)
        if resources.get("type") != "SPOT" or instance_types != expected_instance_types:
            raise ValueError(f"{label} queue is not exactly SPOT c6i.large: {detail}")
    return {"queue": queue_name, "compute_environments": details}


def base_job_definition_checks(
    definition: dict[str, Any],
    image: str,
    expected_vcpus: int,
    expected_memory_mb: int,
) -> tuple[dict[str, Any], list[str]]:
    container = definition.get("containerProperties", {})
    problems = []
    if definition.get("status") != "ACTIVE":
        problems.append(f"status={definition.get('status')}")
    if container.get("image") != image:
        problems.append("image mismatch")
    if int(container.get("vcpus", 0)) != expected_vcpus:
        problems.append(f"vcpus={container.get('vcpus')}")
    if int(container.get("memory", 0)) != expected_memory_mb:
        problems.append(f"memory={container.get('memory')}")
    return container, problems


def validate_job_definition(batch: Any, job_definition: str, image: str) -> dict[str, Any]:
    definitions = batch.describe_job_definitions(jobDefinitions=[job_definition]).get("jobDefinitions", [])
    if len(definitions) != 1:
        raise RuntimeError(f"job definition {job_definition} did not resolve exactly once")
    definition = definitions[0]
    container, problems = base_job_definition_checks(definition, image, EXPECTED_VCPUS, EXPECTED_MEMORY_MB)
    if problems:
        raise ValueError(f"unsafe Wave F1 job definition {job_definition}: {', '.join(problems)}")
    return {
        "job_definition_arn": definition["jobDefinitionArn"],
        "job_definition_name": definition["jobDefinitionName"],
        "revision": definition["revision"],
        "image": container["image"],
        "vcpus": container["vcpus"],
        "memory": container["memory"],
    }


def load_signed_manifest(path: Path, execution_sha: str) -> dict[str, Any]:
    manifest = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    if manifest.get("schema_version") != "wave_f1_batch_manifest.v2":
        raise ValueError(f"{path}: unsupported schema_version {manifest.get('schema_version')!r}")
    if manifest.get("pending_wave_f0_lock") is not False:
        raise ValueError(f"{path}: signed Wave F0 bio_dt lock is pending")
    if manifest.get("upstream_git_sha") != execution_sha:
        raise ValueError(f"{path}: upstream_git_sha {manifest.get('upstream_git_sha')!r} != {execution_sha}")
    compute = manifest.get("compute", {})
    if compute.get("job_queue") != QUEUE or compute.get("instance_type") != EXPECTED_INSTANCE_TYPES[0]:
        raise ValueError(f"{path}: compute target is not gutibm-cpu-spot c6i.large")
    if int(manifest.get("total_arms", 0)) != len(manifest.get("arms", [])):
        raise ValueError(f"{path}: total_arms does not match arm entries")
    return manifest


def render_input(config: dict[str, Any], expected_sha256: str, arm_id: str) -> tuple[str, str]:
    canonical = dumps_strict_json(config)
    actual_sha = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    if actual_sha != expected_sha256:
        raise ValueError(f"{arm_id}: config sha256 mismatch {actual_sha} != {expected_sha256}")
    submitted = dict(config)
    submitted["gpu_enabled"] = False
    payload = json.dumps(submitted, indent=1, sort_keys=True) + "\n"
    return payload, hashlib.sha256(payload.encode("utf-8")).hexdigest()


def sanitize_job_fragment(value: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in "-_" else "-" for ch in value.lower())
    return cleaned.strip("-_") or "wave"


def submit_sub_wave(
    batch: Any,
    s3: Any,
    manifest: dict[str, Any],
    *,
    config_root: Path,
    launch_id: str,
    job_definition: str,
    dry_run: bool,
    disable_checkpoints: bool,
    retry_attempts: int,
) -> dict[str, Any]:
    sub_wave = str(manifest["sub_wave"])
    prelaunch = validate_f1_prelaunch(
        manifest,
        config_root=config_root,
        require_config_root=True,
        ecr=None,
        skip_aws=True,
        allow_pending_wave_f0_lock=False,
    )
    if not prelaunch.get("passed"):
        raise ValueError(f"{sub_wave}: prelaunch validation failed: {prelaunch.get('failures')}")

    root = f"wavef1/{str(manifest.get('upstream_git_sha'))[:8]}/{launch_id}/{sub_wave.lower()}"
    input_prefix = f"s3://{INPUT_BUCKET}/{root}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{root}/outputs"
    checkpoint_prefix = None if disable_checkpoints else f"s3://{OUTPUT_BUCKET}/{root}/checkpoints"
    if not dry_run:
        assert_s3_prefix_empty(s3, input_prefix, f"{sub_wave} input prefix")
        assert_s3_prefix_empty(s3, output_prefix, f"{sub_wave} output prefix")
        if checkpoint_prefix is not None:
            assert_s3_prefix_empty(s3, checkpoint_prefix, f"{sub_wave} checkpoint prefix")
    input_hashes: dict[str, str] = {}
    arm_ids: list[str] = []

    for position, arm in enumerate(manifest["arms"]):
        if int(arm["index"]) != position:
            raise ValueError(f"{sub_wave}: manifest arm indexes are not contiguous array positions")
        arm_id = str(arm["arm_id"])
        rel_path = str(arm["relative_config_path"])
        if rel_path.startswith("/") or ".." in Path(rel_path).parts:
            raise ValueError(f"{arm_id}: unsafe relative_config_path {rel_path!r}")
        config_path = validate_input_path(config_root / rel_path)
        config = json.loads(config_path.read_text(encoding="utf-8"))
        payload, payload_sha = render_input(config, str(arm["config_sha256"]), arm_id)
        arm_ids.append(arm_id)
        input_hashes[str(position)] = payload_sha
        if not dry_run:
            put_text(s3, f"{input_prefix}/{position}/input.json", payload)

    manifest_text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    if not dry_run:
        put_text(s3, f"{input_prefix}/manifest.json", manifest_text)

    environment = [
        {"name": "INPUT_S3_PREFIX", "value": input_prefix},
        {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": "1"},
        {"name": "REQUIRE_GPU", "value": "0"},
        {"name": "BATCH_JOB_QUEUE", "value": QUEUE},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
    ]
    if checkpoint_prefix is not None:
        environment.insert(2, {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix})
    job_name = f"wavef1-{sanitize_job_fragment(sub_wave)}-{sanitize_job_fragment(launch_id)}"[:128]
    record: dict[str, Any] = {
        "sub_wave": sub_wave,
        "array_size": len(arm_ids),
        "arm_ids": arm_ids,
        "job_name": job_name,
        "job_queue": QUEUE,
        "job_definition": job_definition,
        "input_prefix": input_prefix,
        "output_prefix": output_prefix,
        "checkpoint_prefix": checkpoint_prefix,
        "checkpointing_enabled": checkpoint_prefix is not None,
        "retry_attempts": retry_attempts,
        "input_sha256": input_hashes,
        "manifest_sha256": hashlib.sha256(dumps_strict_json(manifest).encode("utf-8")).hexdigest(),
        "prelaunch": {
            "passed": bool(prelaunch.get("passed")),
            "total_arms": prelaunch.get("total_arms"),
            "estimated_cpu_hours": prelaunch.get("estimated_cpu_hours"),
        },
    }
    if dry_run:
        record["submitted"] = False
        record["dry_run"] = True
        return record

    response = batch.submit_job(
        jobName=job_name,
        jobQueue=QUEUE,
        jobDefinition=job_definition,
        arrayProperties={"size": len(arm_ids)},
        containerOverrides={"environment": environment},
        retryStrategy={"attempts": retry_attempts},
    )
    record.update(
        {
            "submitted": True,
            "dry_run": False,
            "parent_job_id": response["jobId"],
            "submitted_at_epoch": int(time.time()),
        }
    )
    return record


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not FULL_SHA_RE.fullmatch(args.execution_sha):
        raise ValueError("--execution-sha must be a full 40-hex Git SHA")
    if args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    launch_id = args.launch_id or datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    if not SAFE_LAUNCH_RE.fullmatch(launch_id):
        raise ValueError(f"unsafe launch id {launch_id!r}")
    config_root = Path(args.config_root)
    batch, s3, ecr = clients()

    manifests = [load_signed_manifest(Path(path), args.execution_sha) for path in args.manifest]
    images = {str(manifest.get("ecr_image", {}).get("image")) for manifest in manifests}
    if len(images) != 1:
        raise ValueError(f"Wave F1 manifests do not share exactly one canonical image: {sorted(images)}")
    image = next(iter(images))
    archival = verify_archival_ecr_image(ecr, image)
    queue_record = validate_cpu_queue(batch)
    jobdef_record = validate_job_definition(batch, args.job_definition, image)

    record: dict[str, Any] = {
        "schema_version": "wave_f1_cpu_spot_launch_record.v1",
        "launch_id": launch_id,
        "execution_sha": args.execution_sha,
        "ecr_image": image,
        "ecr_archival_tags": archival["archival_tags"],
        "queue_validation": queue_record,
        "job_definition_validation": jobdef_record,
        "sub_waves": [],
    }
    for manifest in manifests:
        sub_record = submit_sub_wave(
            batch,
            s3,
            manifest,
            config_root=config_root,
            launch_id=launch_id,
            job_definition=args.job_definition,
            dry_run=args.dry_run,
            disable_checkpoints=args.disable_checkpoints,
            retry_attempts=args.retry_attempts,
        )
        record["sub_waves"].append(sub_record)
        write_text_file(args.record, json.dumps(record, indent=2, sort_keys=True) + "\n", allow_external=True)

    write_text_file(args.record, json.dumps(record, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(
        json.dumps(
            {
                "launch_id": launch_id,
                "sub_waves": {
                    item["sub_wave"]: item.get("parent_job_id") for item in record["sub_waves"]
                },
                "total_arms": sum(int(item["array_size"]) for item in record["sub_waves"]),
                "dry_run": args.dry_run,
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
