#!/usr/bin/env python3
"""Upload and submit bounded ADV-023 bridge jobs to AWS Batch.

This script is intentionally narrow: it submits one package as either a single
smoke job or the complete bounded array, writes an immutable run record, and
never terminates or mutates any pre-existing job.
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

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_path_syntax,
    write_text_file,
)

ROOT = Path(__file__).resolve().parent
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PREFIX_ROOT = "adv023_intercept_bridge"
JOB_QUEUE = "gutibm-gpu-practice"
MAX_ARRAY_SIZE = 10000
JOB_ROLE = "arn:aws:iam::994254241749:role/gutibm-batch-job-role"
EXECUTION_ROLE = "arn:aws:iam::994254241749:role/gutibm-batch-execution-role"

RESOURCE_SHAPES = {
    "cpu": {
        "job_definition_name": "gutibm-adv023-cpu-bridge",
        "vcpus": 1,
        "memory": 1536,
        "gpu": False,
        "omp_threads": "1",
        "memory_floor_mb": "512",
        "gpu_floor_mb": "0",
        "timeout": 21600,
        "attempts": 4,
    },
    "gpu": {
        "job_definition_name": "gutibm-adv023-gpu-bridge",
        "vcpus": 2,
        "memory": 12288,
        "gpu": True,
        "omp_threads": "2",
        "memory_floor_mb": "2048",
        "gpu_floor_mb": "512",
        "timeout": 21600,
        "attempts": 4,
    },
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument("--kind", choices=sorted(RESOURCE_SHAPES), required=True)
    parser.add_argument("--image", required=True, help="immutable image digest reference")
    parser.add_argument("--mode", choices=("smoke", "array"), required=True)
    parser.add_argument("--smoke-index", type=int, default=0)
    parser.add_argument("--run-id", default=None)
    parser.add_argument("--record", type=Path, default=None)
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--aws-profile", default=os.environ.get("AWS_PROFILE", "gutibm"))
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def session(profile: str) -> Any:
    import boto3

    # Campaign queues and images live in us-east-1. Honor AWS_REGION, which the
    # runbooks set explicitly, and ignore AWS_DEFAULT_REGION from unrelated work.
    region = os.environ.get("AWS_REGION") or "us-east-1"
    return boto3.session.Session(profile_name=profile, region_name=region)


def parse_s3_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://") or ".." in uri or uri.endswith("/"):
        raise ValueError(f"unsafe S3 URI: {uri}")
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    return bucket, key


def put_bytes(s3: Any, uri: str, content: bytes) -> None:
    bucket, key = parse_s3_uri(uri)
    s3.put_object(Bucket=bucket, Key=key, Body=content)


def s3_namespace_has_objects(s3: Any, uri: str) -> bool:
    is_prefix = uri.endswith("/")
    bucket, key = parse_s3_uri(uri.rstrip("/"))
    response = s3.list_objects_v2(Bucket=bucket, Prefix=f"{key}/" if is_prefix else key, MaxKeys=1)
    return bool(response.get("KeyCount", 0))


def reject_reused_namespace(s3: Any, run_id: str, namespaces: list[str]) -> None:
    existing = [uri for uri in namespaces if s3_namespace_has_objects(s3, uri)]
    if existing:
        raise ValueError(
            f"run-id {run_id!r} already has output/checkpoint objects; use a fresh --run-id: {existing}"
        )


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def validated_rows(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    rows = sorted(manifest.get("arms", []), key=lambda row: int(row["array_index"]))
    array_size = int(manifest["array_size"])
    if not 0 < array_size <= MAX_ARRAY_SIZE or len(rows) > MAX_ARRAY_SIZE:
        raise ValueError("manifest array size is outside the bounded bridge limit")
    expected = list(range(array_size))
    if [int(row["array_index"]) for row in rows] != expected:
        raise ValueError("manifest array indexes are not contiguous")
    return rows


def image_revision(ecr: Any, image: str) -> str:
    repository_part, digest = image.split("@sha256:", 1)
    repository = repository_part.split("/", 1)[1]
    response = ecr.batch_get_image(repositoryName=repository, imageIds=[{"imageDigest": f"sha256:{digest}"}])
    images = response.get("images", [])
    if len(images) != 1:
        raise ValueError(f"ECR did not return exactly one image manifest for {image}")
    manifest = json.loads(images[0]["imageManifest"])
    if "config" not in manifest:
        amd64 = next((row["digest"] for row in manifest.get("manifests", []) if row.get("platform", {}).get("architecture") == "amd64"), None)
        if amd64 is None:
            raise ValueError("image index lacks an amd64 manifest")
        response = ecr.batch_get_image(repositoryName=repository, imageIds=[{"imageDigest": amd64}])
        manifest = json.loads(response["images"][0]["imageManifest"])
    config_digest = manifest.get("config", {}).get("digest")
    if not config_digest:
        raise ValueError("image manifest lacks a config digest")
    url = ecr.get_download_url_for_layer(repositoryName=repository, layerDigest=config_digest)["downloadUrl"]
    import urllib.request

    with urllib.request.urlopen(url, timeout=30) as response_obj:
        config = json.loads(response_obj.read().decode("utf-8"))
    return str((config.get("config", {}).get("Labels") or {}).get("org.opencontainers.image.revision") or "")


def jobdef_container(shape: dict[str, Any], image: str) -> dict[str, Any]:
    container = {
        "image": image,
        "vcpus": int(shape["vcpus"]),
        "memory": int(shape["memory"]),
        "jobRoleArn": JOB_ROLE,
        "executionRoleArn": EXECUTION_ROLE,
        "privileged": True,
        "linuxParameters": {"sharedMemorySize": 1024},
    }
    if shape["gpu"]:
        container["resourceRequirements"] = [{"type": "GPU", "value": "1"}]
    return container


def ensure_jobdef(batch: Any, shape: dict[str, Any], image: str, dry_run: bool) -> str:
    token = None
    while True:
        kwargs: dict[str, Any] = {"jobDefinitionName": shape["job_definition_name"], "status": "ACTIVE"}
        if token:
            kwargs["nextToken"] = token
        response = batch.describe_job_definitions(**kwargs)
        for definition in response.get("jobDefinitions", []):
            container = definition.get("containerProperties", {})
            timeout = definition.get("timeout", {})
            if container.get("image") == image and timeout.get("attemptDurationSeconds") == int(shape["timeout"]):
                return str(definition["jobDefinitionArn"])
        token = response.get("nextToken")
        if not token:
            break
    if dry_run:
        return f"dry-run:{shape['job_definition_name']}"
    response = batch.register_job_definition(
        jobDefinitionName=shape["job_definition_name"],
        type="container",
        platformCapabilities=["EC2"],
        containerProperties=jobdef_container(shape, image),
        retryStrategy={
            "attempts": int(shape["attempts"]),
            "evaluateOnExit": [
                {"onStatusReason": "Host EC2*", "action": "RETRY"},
                {"onReason": "*", "action": "EXIT"},
            ],
        },
        timeout={"attemptDurationSeconds": int(shape["timeout"])},
    )
    return str(response["jobDefinitionArn"])


def environment(shape: dict[str, Any], input_uri: str, output_uri: str, checkpoint_prefix: str, array_mode: bool) -> dict[str, Any]:
    values = [
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": str(shape["omp_threads"])},
        {"name": "REQUIRE_GPU", "value": "1" if shape["gpu"] else "0"},
        {"name": "RESTART_INTERVAL_STEPS", "value": "60"},
        {"name": "MEMORY_MIN_AVAILABLE_MB", "value": str(shape["memory_floor_mb"])},
        {"name": "GPU_MIN_FREE_MB", "value": str(shape["gpu_floor_mb"])},
        {"name": "CHECKPOINT_INTERVAL_SECONDS", "value": "300"},
        {"name": "CHECKPOINT_ARCHIVE_INTERVAL_STEPS", "value": "1440"},
        {"name": "CHECKPOINT_RETAIN_NEWEST_K", "value": "2"},
    ]
    if array_mode:
        values.extend([
            {"name": "INPUT_S3_PREFIX", "value": input_uri},
            {"name": "OUTPUT_S3_PREFIX", "value": output_uri},
            {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix},
        ])
    else:
        values.extend([
            {"name": "INPUT_S3_URI", "value": input_uri},
            {"name": "OUTPUT_S3_URI", "value": output_uri},
            {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix},
        ])
    return {"environment": values}


def upload_array_inputs(s3: Any, package_dir: Path, rows: list[dict[str, Any]], input_prefix: str) -> None:
    for row in rows:
        index = int(row["array_index"])
        path = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
        content = path.read_bytes()
        if hashlib.sha256(content).hexdigest() != row["input_sha256"]:
            raise ValueError(f"input hash changed at array index {index}")
        put_bytes(s3, f"{input_prefix}/{index}/input.json", content)


def upload_smoke_input(s3: Any, package_dir: Path, rows: list[dict[str, Any]], input_uri: str, smoke_index: int) -> dict[str, Any]:
    row = rows[smoke_index]
    path = validate_input_path(package_dir / "jobs" / str(smoke_index) / "input.json")
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != row["input_sha256"]:
        raise ValueError("smoke input hash changed after packaging")
    put_bytes(s3, input_uri, content)
    return row


def submit(args: argparse.Namespace) -> dict[str, Any]:
    validate_path_syntax(str(args.package_dir))
    package_dir = args.package_dir.resolve()
    manifest = load_manifest(package_dir)
    rows = validated_rows(manifest)
    shape = RESOURCE_SHAPES[args.kind]
    run_id = args.run_id or uuid.uuid4().hex[:12]
    base = f"{PREFIX_ROOT}/{run_id}/{manifest['package']}"
    input_root = f"s3://{INPUT_BUCKET}/{base}/inputs"
    output_root = f"s3://{OUTPUT_BUCKET}/{base}/outputs"
    checkpoint_root = f"s3://{OUTPUT_BUCKET}/{base}/checkpoints"
    aws = session(args.aws_profile)
    batch = aws.client("batch")
    s3 = aws.client("s3")
    ecr = aws.client("ecr")
    revision = image_revision(ecr, args.image) if not args.dry_run else "dry-run"
    jobdef = ensure_jobdef(batch, shape, args.image, args.dry_run)
    job_name = f"adv023-{args.kind}-{args.mode}-{run_id}"
    record: dict[str, Any] = {
        "run_id": run_id,
        "package": manifest["package"],
        "package_dir": str(package_dir),
        "kind": args.kind,
        "mode": args.mode,
        "image": args.image,
        "image_revision": revision,
        "job_definition": jobdef,
        "job_queue": args.job_queue,
        "input_s3_root": input_root,
        "output_s3_root": output_root,
        "checkpoint_s3_root": checkpoint_root,
        "submitted_at_epoch": int(time.time()),
    }
    if args.mode == "smoke":
        if not 0 <= args.smoke_index < len(rows):
            raise ValueError("smoke index outside package")
        row = rows[args.smoke_index]
        input_uri = f"{input_root}/smoke/{args.smoke_index}/input.json"
        output_uri = f"{output_root}/smoke/{args.smoke_index}/output.h5.gz"
        checkpoint_prefix = f"{checkpoint_root}/smoke/{args.smoke_index}/"
        if not args.dry_run:
            reject_reused_namespace(s3, run_id, [output_uri, checkpoint_prefix])
            upload_smoke_input(s3, package_dir, rows, input_uri, args.smoke_index)
            response = batch.submit_job(
                jobName=job_name,
                jobQueue=args.job_queue,
                jobDefinition=jobdef,
                containerOverrides=environment(shape, input_uri, output_uri, checkpoint_prefix, array_mode=False),
            )
            record["job_id"] = response["jobId"]
        record["array_size"] = 1
        record["smoke_row"] = row
    else:
        input_prefix = f"{input_root}/array"
        output_prefix = f"{output_root}/array"
        checkpoint_prefix = f"{checkpoint_root}/array"
        if not args.dry_run:
            reject_reused_namespace(s3, run_id, [f"{output_prefix}/", f"{checkpoint_prefix}/"])
            upload_array_inputs(s3, package_dir, rows, input_prefix)
            response = batch.submit_job(
                jobName=job_name,
                jobQueue=args.job_queue,
                jobDefinition=jobdef,
                arrayProperties={"size": len(rows)},
                containerOverrides=environment(shape, input_prefix, output_prefix, checkpoint_prefix, array_mode=True),
            )
            record["array_job_id"] = response["jobId"]
        record["array_size"] = len(rows)
    record_path = args.record or ROOT / "aws_records" / f"{manifest['package']}_{args.mode}_{run_id}.json"
    if not args.dry_run:
        prepare_output_directory(record_path.parent)
        write_text_file(record_path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
    return record


def main(argv: list[str] | None = None) -> int:
    record = submit(parse_args(argv))
    print(json.dumps({key: record.get(key) for key in ("run_id", "job_id", "array_job_id", "array_size", "job_definition")}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
