#!/usr/bin/env python3
"""Upload and submit the authorized prioritized 20-seed prophage core.

Submission is split by logical shard so vivo, targeted-probe, vitro, and acute
stress arms keep separate array identities while sharing one immutable image,
execution SHA, run id, queue, and digest-pinned job definition.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
import uuid
from pathlib import Path
from typing import Any

from gut_ibm_tools.ecr_guard import verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare_core_factorial import PACKAGE, SHARD_ORDER
from submit_canary import (
    REPO as CANARY_REPO,
)
from submit_canary import (
    SHA256_IMAGE_RE,
    aws_clients,
    checked_prefix,
    container_environment,
    count_inputs,
    ensure_job_definition,
    git_output,
    parse_s3_prefix,
    submit_array,
    verify_image_revision,
)

ROOT = Path(__file__).resolve().parent


def campaign_region() -> str:
    # Campaign queues and images live in us-east-1. Honor AWS_REGION, which the
    # runbooks set explicitly, and ignore AWS_DEFAULT_REGION from unrelated work.
    return os.environ.get("AWS_REGION") or "us-east-1"


AWS_REGION = campaign_region()
JOB_DEFINITION_NAME = "gutibm-prophage-core"
JOB_QUEUE = "gutibm-gpu-campaign"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PACKAGE_PREFIX = "spec14_prophage_biocontainment_prioritized_core"
MAX_BATCH_ARRAY_SIZE = 10000
SPOT_G_VT_QUOTA_CODE = "L-3819A6DF"
JOB_VCPUS = 8


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "core_factorial_package")
    parser.add_argument("--image", required=True, help="immutable ECR image digest reference")
    parser.add_argument("--aws-record", type=Path, default=None)
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--job-definition-name", default=JOB_DEFINITION_NAME)
    parser.add_argument("--shards", nargs="*", choices=SHARD_ORDER, default=None)
    parser.add_argument("--input-s3-prefix", default=None, help="override root input prefix; shard names are appended")
    parser.add_argument("--output-s3-prefix", default=None, help="override root output prefix; shard names are appended")
    parser.add_argument("--checkpoint-s3-prefix", default=None, help="override root checkpoint prefix; shard names are appended")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def manifest_sha256(package_dir: Path) -> str:
    return hashlib.sha256(validate_input_path(package_dir / "manifest.json").read_bytes()).hexdigest()


def default_record_path(dry_run: bool) -> Path:
    if dry_run:
        return ROOT / "core_factorial_run" / "CORE_FACTORIAL_AWS_RECORD.dryrun.json"
    return ROOT / "CORE_FACTORIAL_AWS_RECORD.json"


def working_record_path(record_path: Path) -> Path:
    digest = hashlib.sha256(str(record_path.resolve()).encode()).hexdigest()[:12]
    return ROOT / "core_factorial_run" / f"{record_path.stem}.{digest}.working.json"


def write_record(path: Path, record: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)


def matching_existing_record(path: Path, manifest: dict[str, Any], manifest_hash: str, dry_run: bool) -> dict[str, Any]:
    if dry_run or not path.exists():
        return {}
    existing = json.loads(validate_input_path(path).read_text())
    if (
        existing.get("package") != manifest.get("package")
        or existing.get("execution_source_sha") != manifest.get("execution_source_sha")
    ):
        return {}
    if existing.get("manifest_sha256") not in {None, manifest_hash}:
        raise ValueError("existing AWS record was written for a different manifest byte hash")
    return existing


def verify_core_execution_sha(manifest: dict[str, Any], record_path: Path, resumed: bool) -> str:
    head = git_output(["rev-parse", "HEAD"])
    status = git_output(["status", "--porcelain", "--untracked-files=no"])
    try:
        record_relative = str(record_path.resolve().relative_to(CANARY_REPO))
    except ValueError:
        record_relative = ""
    disallowed = []
    for line in status.splitlines():
        if record_relative and line.endswith(f" {record_relative}"):
            continue
        disallowed.append(line)
    if disallowed:
        raise RuntimeError("tracked working tree is dirty; commit the core harness before submission")
    sha = str(manifest.get("execution_source_sha") or "")
    if not resumed and sha != head:
        raise ValueError(f"manifest execution_source_sha {sha} != clean HEAD {head}")
    return sha


def choose_prefix_root(override: str | None, existing: dict[str, Any], key: str, default: str, label: str) -> str:
    checked_override = checked_prefix(override, label) if override else None
    existing_root = str(existing.get(key) or "")
    if existing_root:
        if checked_override and checked_override != existing_root:
            raise ValueError(f"{label} does not match the existing AWS record")
        return existing_root
    return checked_override or default


def validate_existing_execution_settings(
    existing: dict[str, Any],
    image: str,
    job_queue: str,
    job_definition: str,
    *,
    ecr: Any | None = None,
) -> dict[str, Any] | None:
    if not existing:
        return None
    expected = {
        "image": image,
        "job_queue": job_queue,
        "job_definition": job_definition,
    }
    mismatched = sorted(key for key, value in expected.items() if existing.get(key) != value)
    if mismatched:
        raise ValueError(
            "submission settings differ from the existing AWS record: "
            + ",".join(mismatched)
            + "; use a distinct --aws-record for a separate campaign"
        )
    if ecr is not None:
        return verify_archival_ecr_image(ecr, str(existing["image"]))
    return None


def default_prefixes(short_sha: str, run_id: str) -> tuple[str, str, str]:
    base = f"{PACKAGE_PREFIX}/{short_sha}/{run_id}"
    return (
        f"s3://{INPUT_BUCKET}/{base}/inputs",
        f"s3://{OUTPUT_BUCKET}/{base}/outputs",
        f"s3://{OUTPUT_BUCKET}/{base}/checkpoints",
    )


def shard_manifest(root_manifest: dict[str, Any], shard_name: str) -> dict[str, Any]:
    shard = root_manifest["shards"][shard_name]
    return {
        "array_size": shard["array_size"],
        "arms": shard["arms"],
    }


def validated_core_array_size(shard: dict[str, Any]) -> int:
    size = int(shard.get("array_size") or 0)
    if size < 1 or size > MAX_BATCH_ARRAY_SIZE:
        raise ValueError(f"Batch array size outside supported bound 1..{MAX_BATCH_ARRAY_SIZE}: {size}")
    arms = shard.get("arms", [])
    if len(arms) != size:
        raise ValueError("shard array_size does not match its arm rows")
    indexes = sorted(int(arm["array_index"]) for arm in arms)
    if indexes != list(range(size)):
        raise ValueError("shard array indexes are not contiguous")
    return size


def upload_core_inputs(s3: Any, package_shard_dir: Path, input_prefix: str, shard: dict[str, Any]) -> int:
    bucket, base_key = parse_s3_prefix(input_prefix)
    uploaded = 0
    array_size = validated_core_array_size(shard)
    arms = sorted(shard["arms"], key=lambda row: int(row["array_index"]))
    for index in range(array_size):
        arm = arms[index]
        if int(arm["array_index"]) != index:
            raise ValueError(f"shard array indexes are not ordered at {index}")
        local = validate_input_path(package_shard_dir / "jobs" / str(index) / "input.json")
        content = local.read_bytes()
        if hashlib.sha256(content).hexdigest() != arm["input_sha256"]:
            raise ValueError(f"input hash changed after packaging at array index {index}")
        s3.put_object(Bucket=bucket, Key=f"{base_key}/{index}/input.json", Body=content)
        uploaded += 1
    return uploaded


def selected_shards(manifest: dict[str, Any], requested: list[str] | None) -> list[str]:
    available = list(manifest["shards"])
    if requested is None:
        return [name for name in SHARD_ORDER if name in available]
    missing = sorted(set(requested) - set(available))
    if missing:
        raise ValueError(f"requested shards absent from package: {missing}")
    return [name for name in SHARD_ORDER if name in requested]


def service_quota_value(session: Any, quota_code: str) -> float | None:
    try:
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError:
        return None
    try:
        quotas = session.client("service-quotas", region_name=AWS_REGION)
        return float(quotas.get_service_quota(ServiceCode="ec2", QuotaCode=quota_code)["Quota"]["Value"])
    except (BotoCoreError, ClientError, KeyError, TypeError, ValueError):
        return None


def capacity_observation(session: Any, job_queue: str) -> dict[str, Any]:
    batch = session.client("batch", region_name=AWS_REGION)
    queues = batch.describe_job_queues(jobQueues=[job_queue]).get("jobQueues", [])
    if len(queues) != 1:
        return {"job_queue": job_queue, "error": "queue_not_unique"}
    order = queues[0].get("computeEnvironmentOrder", [])
    ce_names = [
        str(item.get("computeEnvironment", "")).rsplit("/", 1)[-1]
        for item in order
    ]
    environments = batch.describe_compute_environments(computeEnvironments=ce_names).get("computeEnvironments", []) if ce_names else []
    first = environments[0] if environments else {}
    resources = first.get("computeResources", {})
    quota_vcpus = service_quota_value(session, SPOT_G_VT_QUOTA_CODE)
    maxvcpus = resources.get("maxvCpus")
    concurrency_bound = None
    if quota_vcpus is not None:
        concurrency_bound = int(min(float(maxvcpus or quota_vcpus), quota_vcpus) // JOB_VCPUS)
    return {
        "job_queue": job_queue,
        "compute_environments": ce_names,
        "compute_environment_type": resources.get("type"),
        "allocation_strategy": resources.get("allocationStrategy"),
        "maxvcpus": maxvcpus,
        "instance_types": resources.get("instanceTypes", []),
        "spot_g_vt_quota_code": SPOT_G_VT_QUOTA_CODE,
        "spot_g_vt_quota_vcpus": quota_vcpus,
        "job_vcpus": JOB_VCPUS,
        "single_gpu_concurrency_bound_at_job_vcpus": concurrency_bound,
        "interpretation": (
            "AWS Batch maxvCpus is not the effective concurrency cap when the account-level "
            "G/VT Spot vCPU quota is lower; larger one-GPU instance types can reduce packing further."
        ),
    }


def boto_session() -> Any:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("submit_core_factorial requires boto3; install the python aws extra") from exc
    return boto3.session.Session()


def _submit_core_shard(
    *,
    args: argparse.Namespace,
    batch: Any,
    s3: Any,
    manifest: dict[str, Any],
    shard_name: str,
    short_sha: str,
    job_definition: Any,
    input_root: str,
    output_root: str,
    checkpoint_root: str,
) -> dict[str, Any]:
    shard_view = shard_manifest(manifest, shard_name)
    array_size = validated_core_array_size(shard_view)
    input_prefix = f"{input_root}/{shard_name}"
    output_prefix = f"{output_root}/{shard_name}"
    checkpoint_prefix = f"{checkpoint_root}/{shard_name}"
    shard_record = {
        "array_job_id": None,
        "array_size": array_size,
        "input_s3_prefix": input_prefix,
        "output_s3_prefix": output_prefix,
        "checkpoint_s3_prefix": checkpoint_prefix,
        "job_name": f"spec14-prophage-core-{shard_name.replace('_', '-')}-{short_sha}",
    }
    if args.dry_run:
        return shard_record
    package_shard_dir = args.package_dir / shard_name
    uploaded = upload_core_inputs(s3, package_shard_dir, input_prefix, shard_view)
    verified = count_inputs(s3, input_prefix)
    if uploaded != array_size or verified != array_size:
        raise RuntimeError(
            f"{shard_name} input upload incomplete or contaminated: "
            f"uploaded={uploaded} visible={verified} expected={array_size}"
        )
    shard_record["array_job_id"] = submit_array(
        batch,
        job_name=shard_record["job_name"],
        job_queue=args.job_queue,
        job_definition=job_definition,
        array_size=array_size,
        environment=container_environment(input_prefix, output_prefix, checkpoint_prefix),
    )
    return shard_record


def _validate_core_submit_manifest(manifest: dict[str, Any], image: str) -> None:
    if manifest.get("package") != PACKAGE:
        raise ValueError("submit_core_factorial only accepts the prioritized core package")
    if manifest.get("full_288x20_factorial_authorized") is not False:
        raise ValueError("core manifest does not explicitly refuse the full 288x20 factorial")
    if not SHA256_IMAGE_RE.fullmatch(image):
        raise ValueError("--image must be an immutable @sha256 digest reference")


def _reject_live_shard_overlap(shards: list[str], existing: dict[str, Any]) -> None:
    overlap = sorted(
        name for name in shards
        if existing.get("shards", {}).get(name, {}).get("array_job_id")
    )
    if overlap:
        raise ValueError(
            "AWS record already contains live array IDs for "
            + ",".join(overlap)
            + "; select only unsubmitted shards or use a distinct --aws-record"
        )


def run(args: argparse.Namespace) -> dict[str, Any]:
    manifest = load_manifest(args.package_dir)
    _validate_core_submit_manifest(manifest, args.image)
    manifest_hash = manifest_sha256(args.package_dir)
    record_path = args.aws_record or default_record_path(args.dry_run)
    state_path = record_path if args.dry_run else working_record_path(record_path)
    existing = matching_existing_record(state_path, manifest, manifest_hash, args.dry_run)
    if not existing:
        existing = matching_existing_record(record_path, manifest, manifest_hash, args.dry_run)
    sha = verify_core_execution_sha(manifest, record_path, bool(existing))
    short_sha = sha[:8]
    run_id = str(existing.get("run_id") or uuid.uuid4().hex[:12])
    default_input, default_output, default_checkpoint = default_prefixes(short_sha, run_id)
    input_root = choose_prefix_root(args.input_s3_prefix, existing, "input_s3_root", default_input, "input prefix")
    output_root = choose_prefix_root(args.output_s3_prefix, existing, "output_s3_root", default_output, "output prefix")
    checkpoint_root = choose_prefix_root(args.checkpoint_s3_prefix, existing, "checkpoint_s3_root", default_checkpoint, "checkpoint prefix")
    batch, _s3, ecr = aws_clients()
    session = boto_session()
    capacity = capacity_observation(session, args.job_queue)
    shards = selected_shards(manifest, args.shards)
    _reject_live_shard_overlap(shards, existing)
    prior_shards = dict(existing.get("shards", {}))
    initial_shard_names = set(prior_shards) | set(shards)
    if args.dry_run:
        archival = verify_archival_ecr_image(ecr, args.image)
    else:
        archival = verify_image_revision(ecr, args.image, sha)
    job_definition = ensure_job_definition(batch, args.job_definition_name, args.image, args.dry_run)
    validate_existing_execution_settings(existing, args.image, args.job_queue, job_definition, ecr=ecr)
    record = {
        "archival_tags": archival["archival_tags"],
        "array_job_id": None,
        "array_size": sum(int(manifest["shards"][name]["array_size"]) for name in initial_shard_names),
        "authorization": manifest.get("authorization"),
        "capacity_observation": capacity,
        "checkpoint_s3_root": checkpoint_root,
        "execution_source_sha": sha,
        "full_288x20_factorial_authorized": False,
        "image": args.image,
        "job_definition": job_definition,
        "job_queue": args.job_queue,
        "manifest_sha256": manifest_hash,
        "output_s3_root": output_root,
        "input_s3_root": input_root,
        "package": manifest["package"],
        "paired_seed_count": manifest["paired_seed_count"],
        "run_id": run_id,
        "shards": prior_shards,
        "submitted_at_epoch": existing.get("submitted_at_epoch"),
    }
    for shard_name in shards:
        record["shards"][shard_name] = _submit_core_shard(
            args=args,
            batch=batch,
            s3=_s3,
            manifest=manifest,
            shard_name=shard_name,
            short_sha=short_sha,
            job_definition=job_definition,
            input_root=input_root,
            output_root=output_root,
            checkpoint_root=checkpoint_root,
        )
        record["array_size"] = sum(int(manifest["shards"][name]["array_size"]) for name in record["shards"])
        write_record(state_path, record)
    if not args.dry_run and record["submitted_at_epoch"] is None:
        record["submitted_at_epoch"] = int(time.time())
    write_record(state_path, record)
    if state_path != record_path:
        write_record(record_path, record)
    return record


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    record = run(args)
    print(json.dumps({
        "array_size": record["array_size"],
        "job_definition": record["job_definition"],
        "shards": {name: row["array_job_id"] for name, row in record["shards"].items()},
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
