#!/usr/bin/env python3
"""Upload and submit the bounded two-cell Spec 14 prophage canary.

This script is limited to the reviewed canary package manifest in this
directory.  It verifies a clean execution SHA, uses an immutable image digest,
uploads exactly the manifest's numbered inputs, submits one Batch array, and
writes the lightweight AWS identity record used by ``collect_canary.py``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import time
import urllib.request
import uuid
from pathlib import Path
from typing import Any

from gut_ibm_tools.ecr_guard import CANONICAL_ECR_IMAGE_RE, verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
JOB_DEFINITION_NAME = "gutibm-prophage-canary"
JOB_QUEUE = "gutibm-gpu-campaign"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PACKAGE_PREFIX = "prophage_biocontainment_two_cell_canary"
VIVO_VERIFICATION_PACKAGE = "spec14_prophage_biocontainment_vivo_verification"
HUMAN_VIVO_RUNTIME_PACKAGE = "spec14_prophage_biocontainment_human_vivo_runtime_canary"
ACCEPTED_PACKAGES = {
    "spec14_prophage_biocontainment_two_cell_canary",
    VIVO_VERIFICATION_PACKAGE,
    HUMAN_VIVO_RUNTIME_PACKAGE,
}
ATTEMPT_TIMEOUT_SECONDS = 21600
MAX_CANARY_ARRAY_SIZE = 1000
SHA256_IMAGE_RE = CANONICAL_ECR_IMAGE_RE


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--image", required=True, help="immutable ECR image digest reference")
    parser.add_argument("--aws-record", type=Path, default=None)
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--job-definition-name", default=JOB_DEFINITION_NAME)
    parser.add_argument("--input-s3-prefix", default=None)
    parser.add_argument("--output-s3-prefix", default=None)
    parser.add_argument("--checkpoint-s3-prefix", default=None)
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def aws_clients() -> tuple[Any, Any, Any]:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("submit_canary requires boto3; install the python aws extra") from exc
    return boto3.client("batch"), boto3.client("s3"), boto3.client("ecr")


def git_output(args: list[str]) -> str:
    return subprocess.check_output(["git", *args], cwd=REPO, text=True).strip()


def paths_unchanged(old_sha: str, new_sha: str, paths: list[str]) -> bool:
    if not re.fullmatch(r"[0-9a-f]{40}", old_sha):
        return False
    diff = subprocess.run(
        ["git", "diff", "--name-only", old_sha, new_sha, "--", *paths],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=False,
    )
    return diff.returncode == 0 and not diff.stdout.strip()


def runtime_binary_equivalent(image_revision: str, execution_sha: str, runtime_paths: list[str]) -> bool:
    return paths_unchanged(image_revision, execution_sha, runtime_paths)


def verify_clean_execution_sha(manifest: dict[str, Any]) -> str:
    head = git_output(["rev-parse", "HEAD"])
    if git_output(["status", "--porcelain", "--untracked-files=no"]):
        raise RuntimeError("tracked working tree is dirty; commit the canary harness before submission")
    if manifest.get("execution_source_sha") != head:
        raise ValueError(f"manifest execution_source_sha {manifest.get('execution_source_sha')} != clean HEAD {head}")
    return head


def checked_prefix(prefix: str, label: str) -> str:
    if not prefix.startswith("s3://") or ".." in prefix or prefix.endswith("/"):
        raise ValueError(f"unsafe {label}: {prefix}")
    return prefix


def default_prefixes(short_sha: str, run_id: str, package: str | None = None) -> tuple[str, str, str]:
    if package == VIVO_VERIFICATION_PACKAGE:
        prefix = "prophage_biocontainment_vivo_verification"
    elif package == HUMAN_VIVO_RUNTIME_PACKAGE:
        prefix = "prophage_biocontainment_human_vivo_runtime_canary"
    else:
        prefix = PACKAGE_PREFIX
    base = f"{prefix}/{short_sha}/{run_id}"
    return (
        f"s3://{INPUT_BUCKET}/{base}/inputs",
        f"s3://{OUTPUT_BUCKET}/{base}/outputs",
        f"s3://{OUTPUT_BUCKET}/{base}/checkpoints",
    )


def validated_array_size(manifest: dict[str, Any]) -> int:
    array_size = int(manifest.get("array_size") or 0)
    if array_size < 1 or array_size > MAX_CANARY_ARRAY_SIZE:
        raise ValueError(f"canary array_size outside supported bound 1..{MAX_CANARY_ARRAY_SIZE}: {array_size}")
    if len(manifest.get("arms", [])) != array_size:
        raise ValueError("manifest array_size does not match its arm rows")
    return array_size


def image_reference_parts(image: str) -> tuple[str, str]:
    repository_part, digest = image.split("@sha256:", 1)
    repository = repository_part.split("/", 1)[1]
    return repository, f"sha256:{digest}"


def fetch_image_manifest(ecr: Any, repository: str, digest: str) -> dict[str, Any]:
    response = ecr.batch_get_image(repositoryName=repository, imageIds=[{"imageDigest": digest}])
    images = response.get("images", [])
    if len(images) != 1:
        raise ValueError(f"ECR did not return exactly one image manifest for {digest}")
    return json.loads(images[0]["imageManifest"])


def platform_manifest_digest(index: dict[str, Any]) -> str:
    for candidate in index.get("manifests", []):
        platform = candidate.get("platform", {})
        if platform.get("os") == "linux" and platform.get("architecture") == "amd64":
            return str(candidate["digest"])
    raise ValueError("image index lacks a linux/amd64 image manifest")


def image_revision(ecr: Any, image: str) -> str:
    repository, digest = image_reference_parts(image)
    manifest = fetch_image_manifest(ecr, repository, digest)
    if "config" not in manifest:
        manifest = fetch_image_manifest(ecr, repository, platform_manifest_digest(manifest))
    config_digest = manifest.get("config", {}).get("digest")
    if not config_digest:
        raise ValueError(f"image manifest for {image} lacks a config digest")
    download = ecr.get_download_url_for_layer(repositoryName=repository, layerDigest=config_digest)
    with urllib.request.urlopen(download["downloadUrl"], timeout=30) as response_obj:
        config = json.loads(response_obj.read().decode("utf-8"))
    labels = config.get("config", {}).get("Labels") or {}
    return str(labels.get("org.opencontainers.image.revision") or "")


def verify_image_revision(ecr: Any, image: str, execution_sha: str) -> dict[str, Any]:
    archival = verify_archival_ecr_image(ecr, image)
    revision = image_revision(ecr, image)
    if revision != execution_sha:
        raise ValueError(f"image revision {revision or 'missing'} does not match execution SHA {execution_sha}")
    return archival


def active_job_definitions(batch: Any, name: str) -> list[dict[str, Any]]:
    definitions = []
    token = None
    while True:
        kwargs: dict[str, Any] = {"jobDefinitionName": name, "status": "ACTIVE"}
        if token:
            kwargs["nextToken"] = token
        response = batch.describe_job_definitions(**kwargs)
        definitions.extend(response.get("jobDefinitions", []))
        token = response.get("nextToken")
        if not token:
            return definitions


def matching_job_definition(definitions: list[dict[str, Any]], image: str) -> dict[str, Any] | None:
    for definition in definitions:
        container = definition.get("containerProperties", {})
        timeout = definition.get("timeout", {})
        if container.get("image") == image and timeout.get("attemptDurationSeconds") == ATTEMPT_TIMEOUT_SECONDS:
            return definition
    return None


def job_definition_container(image: str) -> dict[str, Any]:
    return {
        "image": image,
        "vcpus": 8,
        "memory": 28000,
        "resourceRequirements": [{"type": "GPU", "value": "1"}],
        "jobRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-job-role",
        "executionRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-execution-role",
        "privileged": True,
        "linuxParameters": {"sharedMemorySize": 2048},
    }


def ensure_job_definition(batch: Any, name: str, image: str, dry_run: bool) -> str:
    existing = matching_job_definition(active_job_definitions(batch, name), image)
    if existing:
        return str(existing["jobDefinitionArn"])
    if dry_run:
        return f"dry-run-new-revision-of:{name}"
    response = batch.register_job_definition(
        jobDefinitionName=name,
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


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    without_scheme = prefix.removeprefix("s3://")
    bucket, _separator, key = without_scheme.partition("/")
    return bucket, key.rstrip("/")


def upload_inputs(s3: Any, package_dir: Path, input_prefix: str, manifest: dict[str, Any]) -> int:
    bucket, base_key = parse_s3_prefix(input_prefix)
    uploaded = 0
    array_size = validated_array_size(manifest)
    arms = sorted(manifest["arms"], key=lambda row: int(row["array_index"]))
    for index in range(array_size):
        arm = arms[index]
        if int(arm["array_index"]) != index:
            raise ValueError(f"manifest array indexes are not contiguous at {index}")
        local = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
        content = local.read_bytes()
        if hashlib.sha256(content).hexdigest() != arm["input_sha256"]:
            raise ValueError(f"input hash changed after packaging at array index {index}")
        s3.put_object(Bucket=bucket, Key=f"{base_key}/{index}/input.json", Body=content)
        uploaded += 1
    return uploaded


def count_inputs(s3: Any, input_prefix: str) -> int:
    bucket, base_key = parse_s3_prefix(input_prefix)
    count = 0
    token = None
    while True:
        kwargs: dict[str, Any] = {"Bucket": bucket, "Prefix": f"{base_key}/"}
        if token:
            kwargs["ContinuationToken"] = token
        response = s3.list_objects_v2(**kwargs)
        count += sum(1 for item in response.get("Contents", []) if item.get("Key", "").endswith("/input.json"))
        token = response.get("NextContinuationToken")
        if not token:
            return count


def container_environment(input_prefix: str, output_prefix: str, checkpoint_prefix: str) -> dict[str, Any]:
    return {
        "environment": [
            {"name": "INPUT_S3_PREFIX", "value": input_prefix},
            {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
            {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix},
            {"name": "MPI_RANKS", "value": "1"},
            {"name": "OMP_NUM_THREADS", "value": "8"},
            {"name": "REQUIRE_GPU", "value": "1"},
            {"name": "RESTART_INTERVAL_STEPS", "value": "60"},
            {"name": "CHECKPOINT_INTERVAL_SECONDS", "value": "300"},
            {"name": "CHECKPOINT_ARCHIVE_INTERVAL_STEPS", "value": "1440"},
            {"name": "CHECKPOINT_RETAIN_NEWEST_K", "value": "2"},
        ]
    }


def compute_environment_name(reference: str) -> str:
    return reference.rsplit("/", 1)[-1]


def described_g52x_queue_environments(batch: Any, job_queue: str) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    queues = batch.describe_job_queues(jobQueues=[job_queue]).get("jobQueues", [])
    if len(queues) != 1:
        raise ValueError(f"Batch queue {job_queue} was not found uniquely")
    queue = queues[0]
    if queue.get("state") != "ENABLED" or queue.get("status") != "VALID":
        raise ValueError(f"Batch queue {job_queue} is not ENABLED/VALID")
    order = queue.get("computeEnvironmentOrder", [])
    if not order:
        raise ValueError(f"Batch queue {job_queue} has no compute environment")
    names = [compute_environment_name(str(item["computeEnvironment"])) for item in order]
    environments = batch.describe_compute_environments(computeEnvironments=names).get("computeEnvironments", [])
    if len(environments) != len(names):
        raise ValueError(f"Batch queue {job_queue} references missing compute environments: {names}")
    return queue, environments


def validated_g52x_environment_detail(environment: dict[str, Any]) -> dict[str, Any]:
    resources = environment.get("computeResources", {})
    instance_types = sorted(resources.get("instanceTypes", []))
    detail = {
        "name": environment.get("computeEnvironmentName"),
        "state": environment.get("state"),
        "status": environment.get("status"),
        "type": resources.get("type"),
        "allocationStrategy": resources.get("allocationStrategy"),
        "instanceTypes": instance_types,
        "maxvCpus": resources.get("maxvCpus"),
    }
    if environment.get("state") != "ENABLED" or environment.get("status") != "VALID":
        raise ValueError(f"compute environment {detail['name']} is not ENABLED/VALID")
    if "type" in resources and resources.get("type") != "SPOT":
        raise ValueError(f"compute environment {detail['name']} is not SPOT")
    if instance_types != ["g5.2xlarge"]:
        raise ValueError(
            f"compute environment {detail['name']} admits instance types {instance_types}; "
            "single-GPU campaign jobs are pinned to exactly ['g5.2xlarge']"
        )
    if int(resources.get("maxvCpus") or 0) != 16:
        raise ValueError(
            f"compute environment {detail['name']} maxvCpus={resources.get('maxvCpus')} is not the 16-vCPU packing bound"
        )
    return detail


def validate_g52x_packing_queue(batch: Any, job_queue: str) -> dict[str, Any]:
    """Require every campaign queue CE to pack 8-vCPU/1-GPU jobs on g5.2xlarge only."""
    queue, environments = described_g52x_queue_environments(batch, job_queue)
    return {
        "queue": job_queue,
        "queue_state": queue.get("state"),
        "queue_status": queue.get("status"),
        "compute_environments": [validated_g52x_environment_detail(environment) for environment in environments],
        "job_vcpus": 8,
        "g5_2xlarge_packing_concurrency_per_environment": 2,
    }


BATCH_JOB_STATUSES = (
    "SUBMITTED",
    "PENDING",
    "RUNNABLE",
    "STARTING",
    "RUNNING",
    "SUCCEEDED",
    "FAILED",
)


def describe_jobs_in_batches(batch: Any, job_ids: list[str]) -> list[dict[str, Any]]:
    jobs = []
    for offset in range(0, len(job_ids), 100):
        jobs.extend(batch.describe_jobs(jobs=job_ids[offset:offset + 100]).get("jobs", []))
    return jobs


def list_array_children(batch: Any, array_job_id: str) -> list[dict[str, Any]]:
    """Describe array children across every Batch status.

    ListJobs applies RUNNING as its implicit filter when jobStatus is omitted,
    so terminal children must be requested explicitly.
    """
    summaries: dict[str, dict[str, Any]] = {}
    for status in BATCH_JOB_STATUSES:
        token = None
        while True:
            kwargs: dict[str, Any] = {"arrayJobId": array_job_id, "jobStatus": status}
            if token:
                kwargs["nextToken"] = token
            response = batch.list_jobs(**kwargs)
            for item in response.get("jobSummaryList", []):
                summaries[str(item["jobId"])] = item
            token = response.get("nextToken")
            if not token:
                break
    jobs = describe_jobs_in_batches(batch, sorted(summaries))
    return sorted(jobs, key=lambda item: int(item.get("arrayProperties", {}).get("index", 0)))


def array_expected_size(batch: Any, array_job_id: str) -> int:
    jobs = batch.describe_jobs(jobs=[array_job_id]).get("jobs", [])
    if len(jobs) != 1:
        raise ValueError(f"array parent {array_job_id} was not found uniquely")
    size = int(jobs[0].get("arrayProperties", {}).get("size") or 0)
    if size < 1:
        raise ValueError(f"array parent {array_job_id} has no positive array size")
    return size


def submit_array(
    batch: Any,
    *,
    job_name: str,
    job_queue: str,
    job_definition: str,
    array_size: int,
    environment: dict[str, Any],
) -> str:
    validate_g52x_packing_queue(batch, job_queue)
    response = batch.submit_job(
        jobName=job_name,
        jobQueue=job_queue,
        jobDefinition=job_definition,
        arrayProperties={"size": array_size},
        containerOverrides=environment,
    )
    return str(response["jobId"])


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def default_aws_record_path(package: str) -> Path:
    if package == VIVO_VERIFICATION_PACKAGE:
        return ROOT / "VIVO_VERIFICATION_AWS_RECORD.json"
    if package == HUMAN_VIVO_RUNTIME_PACKAGE:
        return ROOT / "HUMAN_VIVO_RUNTIME_CANARY_AWS_RECORD.json"
    return ROOT / "CANARY_AWS_RECORD.json"


def write_record(path: Path, record: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)


def aws_record_write_path(record_path: Path, default_path: Path, dry_run: bool) -> Path | None:
    if dry_run and record_path.resolve() == default_path.resolve():
        return None
    return record_path


def canary_job_kind(package: str) -> str:
    if package == VIVO_VERIFICATION_PACKAGE:
        return "vivo-verification"
    if package == HUMAN_VIVO_RUNTIME_PACKAGE:
        return "human-vivo-runtime-canary"
    return "two-cell-canary"


def run(args: argparse.Namespace) -> dict[str, Any]:
    manifest = load_manifest(args.package_dir)
    if manifest.get("package") not in ACCEPTED_PACKAGES:
        raise ValueError("submit_canary only accepts a bounded reviewed canary package")
    if manifest.get("full_factorial_authorized") is not False or manifest.get("stop_after_canary") is not True:
        raise ValueError("canary manifest does not preserve the stop-after-canary/full-factorial guards")
    sha = verify_clean_execution_sha(manifest)
    if not SHA256_IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be an immutable @sha256 digest reference")
    short_sha = sha[:8]
    run_id = uuid.uuid4().hex[:12]
    default_input, default_output, default_checkpoint = default_prefixes(short_sha, run_id, str(manifest.get("package")))
    input_prefix = checked_prefix(args.input_s3_prefix or default_input, "input prefix")
    output_prefix = checked_prefix(args.output_s3_prefix or default_output, "output prefix")
    checkpoint_prefix = checked_prefix(args.checkpoint_s3_prefix or default_checkpoint, "checkpoint prefix")
    batch, s3, ecr = aws_clients()
    array_size = validated_array_size(manifest)
    if args.dry_run:
        archival = verify_archival_ecr_image(ecr, args.image)
    else:
        archival = verify_image_revision(ecr, args.image, sha)
    job_definition = ensure_job_definition(batch, args.job_definition_name, args.image, args.dry_run)
    job_kind = canary_job_kind(str(manifest.get("package")))
    job_name = f"spec14-prophage-{job_kind}-{short_sha}"
    record = {
        "archival_tags": archival["archival_tags"],
        "array_job_id": None,
        "array_size": array_size,
        "attempt_timeout_seconds": ATTEMPT_TIMEOUT_SECONDS,
        "checkpoint_s3_prefix": checkpoint_prefix,
        "execution_source_sha": sha,
        "full_factorial_authorized": False,
        "image": args.image,
        "job_definition": job_definition,
        "job_name": job_name,
        "job_queue": args.job_queue,
        "output_s3_prefix": output_prefix,
        "input_s3_prefix": input_prefix,
        "package": manifest["package"],
        "paired_seed_count": manifest["paired_seed_count"],
        "run_id": run_id,
        "stop_after_canary": True,
        "submitted_at_epoch": None,
    }
    if not args.dry_run:
        uploaded = upload_inputs(s3, args.package_dir, input_prefix, manifest)
        verified = count_inputs(s3, input_prefix)
        if uploaded != array_size or verified != array_size:
            raise RuntimeError(f"input upload incomplete or contaminated: uploaded={uploaded} visible={verified} expected={array_size}")
        record["array_job_id"] = submit_array(
            batch,
            job_name=job_name,
            job_queue=args.job_queue,
            job_definition=job_definition,
            array_size=array_size,
            environment=container_environment(input_prefix, output_prefix, checkpoint_prefix),
        )
        record["submitted_at_epoch"] = int(time.time())
    default_record_path = default_aws_record_path(str(manifest.get("package")))
    record_path = aws_record_write_path(args.aws_record or default_record_path, default_record_path, args.dry_run)
    if record_path is not None:
        write_record(record_path, record)
    return record


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    record = run(args)
    print(json.dumps({"array_job_id": record["array_job_id"], "job_definition": record["job_definition"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
