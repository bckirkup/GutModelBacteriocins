#!/usr/bin/env python3
"""CPU-Spot-only AWS Batch submitter for the B4 48 h Layer-2 ensemble sweep.

Enforces the strict compute rule:
  - ONLY submits to CPU Spot (c6i.large) via ``gutibm-cpu-spot``.
  - Hard-refuses any GPU queue name so the 16-vCPU GPU Spot quota remains free.
  - Uploads the exact manifest JSON inputs, submits at most the authorized 40
    cells, and writes a lightweight immutable execution record.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import subprocess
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

_LAYER2_PREPARE_SPEC = importlib.util.spec_from_file_location("layer2_48h_prepare", ROOT / "prepare.py")
if _LAYER2_PREPARE_SPEC is None or _LAYER2_PREPARE_SPEC.loader is None:
    raise ImportError(f"cannot load Layer-2 prepare module from {ROOT / 'prepare.py'}")
layer2_prepare = importlib.util.module_from_spec(_LAYER2_PREPARE_SPEC)
_LAYER2_PREPARE_SPEC.loader.exec_module(layer2_prepare)
validate_locked_physics_explicit = layer2_prepare.validate_locked_physics_explicit

DEFAULT_CPU_SPOT_QUEUE = "gutibm-cpu-spot"
DEFAULT_REGION = "us-east-1"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PREFIX_ROOT = "layer2_48h_sweep"
JOB_DEFINITION_NAME = "gutibm-b4-layer2-cpu"
AWS_RECORD_JSON = "B4_CPU_SPOT_AWS_RECORD.json"
DRY_RUN_AWS_RECORD_JSON = "B4_CPU_SPOT_AWS_RECORD.dryrun.json"
AUTHORIZED_CELLS = 40
AUTHORIZED_SEEDS = 20
HORIZON_S = 172800.0
ATTEMPT_TIMEOUT_SECONDS = 43200
JOB_VCPUS = 2
JOB_MEMORY_MB = 3500
SHA256_IMAGE_RE = re.compile(r"^.+@sha256:[0-9a-f]{64}$")
SAFE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
RUNTIME_EQUIVALENCE_PATHS = [
    "CMakeLists.txt",
    "cmake",
    "src",
    "deploy/aws/Dockerfile",
    "deploy/aws/entry.sh",
    "deploy/aws/checkpoint_retention.sh",
    "experiments/layer2_48h_sweep/Dockerfile.cpu",
    "experiments/layer2_48h_sweep/layer2_batch_entry.sh",
]
INPUT_GENERATION_EQUIVALENCE_PATHS = [
    "experiments/campaign_numerics.py",
    "experiments/layer2_48h_sweep/prepare.py",
]

CLOUDSHELL_PROVISION_CMD = (
    "aws batch create-compute-environment --region us-east-1 "
    "--compute-environment-name gutibm-cpu-spot-ce --type MANAGED --state ENABLED "
    "--service-role arn:aws:iam::994254241749:role/aws-service-role/batch.amazonaws.com/AWSServiceRoleForBatch "
    "--compute-resources 'type=SPOT,allocationStrategy=SPOT_CAPACITY_OPTIMIZED,"
    "minvCpus=0,maxvCpus=80,instanceTypes=[c6i.large],"
    "subnets=[subnet-0dfd15e585b9b7e84,subnet-013e6340c89680943,subnet-05c53fe19c7c50781,"
    "subnet-0cdb5a8652bb8f0c6,subnet-019f9335170c600d9,subnet-0e6e3008d9fa8cf5d],"
    "securityGroupIds=[sg-0842264e2d23e6b5d],"
    "instanceRole=arn:aws:iam::994254241749:instance-profile/ecsInstanceRole,"
    "spotIamFleetRole=arn:aws:iam::994254241749:role/AmazonEC2SpotFleetTaggingRole,"
    "ec2Configuration=[{imageType=ECS_AL2023}]' && "
    "until [ \"$(aws batch describe-compute-environments --region us-east-1 "
    "--compute-environments gutibm-cpu-spot-ce --query 'computeEnvironments[0].status' "
    "--output text)\" = \"VALID\" ]; do echo waiting-for-gutibm-cpu-spot-ce; sleep 10; done && "
    "aws batch create-job-queue --region us-east-1 --job-queue-name gutibm-cpu-spot "
    "--state ENABLED --priority 1 "
    "--compute-environment-order order=1,computeEnvironment=gutibm-cpu-spot-ce && "
    "aws batch describe-job-queues --region us-east-1 --job-queues gutibm-cpu-spot "
    "--query 'jobQueues[0].[jobQueueName,state,status]' --output text"
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job-queue", default=DEFAULT_CPU_SPOT_QUEUE)
    parser.add_argument("--job-definition-name", default=JOB_DEFINITION_NAME)
    parser.add_argument("--image", default=None, help="immutable derived CPU image @sha256 digest")
    parser.add_argument("--manifest", type=Path, default=ROOT / "out" / "manifest.full.json")
    parser.add_argument("--aws-record", type=Path, default=None)
    parser.add_argument("--region", default=DEFAULT_REGION)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def aws_record_path(args: argparse.Namespace) -> Path:
    if args.aws_record is not None:
        return args.aws_record
    filename = DRY_RUN_AWS_RECORD_JSON if args.dry_run else AWS_RECORD_JSON
    return ROOT / filename


def validate_cpu_spot_queue_name(queue_name: str) -> None:
    lower = queue_name.strip().lower()
    if not lower:
        raise ValueError("job queue name must be non-empty")
    if "gpu" in lower or "g4dn" in lower or "g5" in lower:
        raise ValueError(f"GPU Batch submission is strictly forbidden for B4 Layer-2 sweep: {queue_name!r}")
    if "cpu" not in lower:
        raise ValueError(f"B4 Layer-2 sweep must target a dedicated CPU Spot queue, got {queue_name!r}")


def aws_clients() -> tuple[Any, Any, Any]:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("submit_cpu_spot requires boto3; install the python aws extra") from exc
    return boto3.client("batch"), boto3.client("s3"), boto3.client("ecr")


def validate_cpu_queue(batch: Any, queue_name: str) -> dict[str, Any]:
    validate_cpu_spot_queue_name(queue_name)
    response = batch.describe_job_queues(jobQueues=[queue_name])
    queues = response.get("jobQueues", [])
    if len(queues) != 1:
        raise RuntimeError(f"CPU Spot queue {queue_name!r} does not exist")
    queue = queues[0]
    if queue.get("state") != "ENABLED" or queue.get("status") != "VALID":
        raise RuntimeError(f"CPU Spot queue {queue_name!r} is not ENABLED/VALID: {queue.get('state')}/{queue.get('status')}")
    ce_names = [item.get("computeEnvironment") for item in queue.get("computeEnvironmentOrder", [])]
    ce_response = batch.describe_compute_environments(computeEnvironments=ce_names)
    environments = ce_response.get("computeEnvironments", [])
    if len(environments) != len(ce_names) or not environments:
        raise RuntimeError(f"CPU Spot queue {queue_name!r} has no describable compute environment")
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
            "status": environment.get("status"),
            "state": environment.get("state"),
        }
        details.append(detail)
        if resources.get("type") != "SPOT":
            raise ValueError(f"B4 compute environment is not SPOT: {detail}")
        if instance_types != ["c6i.large"]:
            raise ValueError(f"B4 compute environment must use exactly c6i.large, got {instance_types}")
    return {"queue": queue_name, "compute_environments": details}


def git_output(args: list[str]) -> str:
    return subprocess.check_output(["git", *args], cwd=REPO, text=True).strip()


def execution_sha() -> str:
    if git_output(["status", "--porcelain", "--untracked-files=no"]):
        raise RuntimeError("tracked working tree is dirty; commit the B4 harness before submission")
    return git_output(["rev-parse", "HEAD"])


def runtime_binary_equivalent(image_revision: str, execution_sha: str) -> bool:
    if not re.fullmatch(r"[0-9a-f]{40}", image_revision):
        return False
    diff = subprocess.run(
        [
            "git", "diff", "--name-only", image_revision, execution_sha, "--",
            *RUNTIME_EQUIVALENCE_PATHS,
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=False,
    )
    return diff.returncode == 0 and not diff.stdout.strip()


def verify_image_revision_or_equivalent(ecr: Any, image: str, execution_sha: str) -> dict[str, Any]:
    revision = submit_canary.image_revision(ecr, image)
    exact = revision == execution_sha
    equivalent = exact or runtime_binary_equivalent(revision, execution_sha)
    if not equivalent:
        raise ValueError(
            f"derived CPU image revision {revision or 'missing'} neither matches execution SHA "
            f"{execution_sha} nor has identical runtime/build inputs"
        )
    return {
        "image_revision": revision,
        "image_revision_exact_execution_sha": exact,
        "image_revision_binary_equivalent_to_execution_sha": True,
        "runtime_equivalence_paths": RUNTIME_EQUIVALENCE_PATHS,
    }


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


def verify_manifest_generation(manifest: dict[str, Any], execution_sha: str) -> dict[str, Any]:
    manifest_sha = str(manifest.get("execution_source_sha") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", manifest_sha):
        raise ValueError("B4 manifest lacks a full execution_source_sha; regenerate with prepare.py")
    exact = manifest_sha == execution_sha
    equivalent = exact or paths_unchanged(manifest_sha, execution_sha, INPUT_GENERATION_EQUIVALENCE_PATHS)
    if not equivalent:
        raise ValueError(
            f"manifest generation SHA {manifest_sha} is neither execution SHA {execution_sha} "
            "nor input-generator-equivalent; regenerate with prepare.py"
        )
    return {
        "manifest_execution_source_sha": manifest_sha,
        "manifest_generation_exact_execution_sha": exact,
        "manifest_generation_equivalent_to_execution_sha": True,
        "input_generation_equivalence_paths": INPUT_GENERATION_EQUIVALENCE_PATHS,
    }


def load_manifest(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def require_safe_tag(tag: str) -> str:
    if not SAFE_TAG_RE.fullmatch(tag):
        raise ValueError(f"unsafe cell tag: {tag!r}")
    return tag


def validate_manifest_scope(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    cells = manifest.get("cells", [])
    if len(cells) != AUTHORIZED_CELLS or int(manifest.get("n_cells", 0)) != AUTHORIZED_CELLS:
        raise ValueError(f"B4 authorization is exactly {AUTHORIZED_CELLS} cells, got {len(cells)}")
    if int(manifest.get("n_seeds", 0)) != AUTHORIZED_SEEDS:
        raise ValueError(f"B4 authorization is exactly {AUTHORIZED_SEEDS} paired seeds")
    if abs(float(manifest.get("horizon_s", 0.0)) - HORIZON_S) > 1.0e-9:
        raise ValueError(f"B4 horizon must be {HORIZON_S} s")
    seen_tags = set()
    seed_arms: dict[int, set[str]] = {}
    for cell in cells:
        tag = require_safe_tag(str(cell.get("tag") or cell.get("cell_id") or ""))
        if tag in seen_tags:
            raise ValueError(f"duplicate cell tag {tag}")
        seen_tags.add(tag)
        arm = str(cell.get("arm"))
        seed = int(cell.get("seed"))
        seed_arms.setdefault(seed, set()).add(arm)
        cfg = cell.get("config")
        if not isinstance(cfg, dict):
            raise TypeError(f"{tag} has no config object")
        if abs(float(cfg.get("total_time", 0.0)) - HORIZON_S) > 1.0e-9:
            raise ValueError(f"{tag} does not use the 48 h horizon")
        layer2 = cfg.get("layer2")
        if not isinstance(layer2, dict) or layer2.get("enabled") is not True:
            raise ValueError(f"{tag} is not a layer2-enabled config")
        validate_locked_physics_explicit(cfg, tag)
    incomplete = {seed: sorted(arms) for seed, arms in seed_arms.items() if arms != {"producer", "null"}}
    if len(seed_arms) != AUTHORIZED_SEEDS or incomplete:
        raise ValueError(f"B4 seed pairing is incomplete: {incomplete}")
    return list(cells)


def render_input(cell: dict[str, Any]) -> bytes:
    return (json.dumps(cell["config"], indent=1, sort_keys=True) + "\n").encode("utf-8")


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    if not prefix.startswith("s3://") or ".." in prefix or prefix.endswith("/"):
        raise ValueError(f"unsafe S3 prefix: {prefix}")
    without_scheme = prefix.removeprefix("s3://")
    bucket, _separator, key = without_scheme.partition("/")
    return bucket, key.rstrip("/")


def upload_inputs(s3: Any, cells: list[dict[str, Any]], input_prefix: str) -> dict[str, str]:
    bucket, base_key = parse_s3_prefix(input_prefix)
    hashes = {}
    for cell in cells:
        tag = require_safe_tag(str(cell.get("tag") or cell["cell_id"]))
        payload = render_input(cell)
        digest = hashlib.sha256(payload).hexdigest()
        s3.put_object(Bucket=bucket, Key=f"{base_key}/{tag}/input.json", Body=payload)
        hashes[tag] = digest
    return hashes


def job_definition_container(image: str) -> dict[str, Any]:
    return {
        "image": image,
        "vcpus": JOB_VCPUS,
        "memory": JOB_MEMORY_MB,
        "jobRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-job-role",
        "executionRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-execution-role",
        "privileged": False,
    }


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


def ensure_job_definition(batch: Any, name: str, image: str, dry_run: bool) -> str:
    for definition in active_job_definitions(batch, name):
        container = definition.get("containerProperties", {})
        timeout = definition.get("timeout", {})
        if (
            container.get("image") == image
            and int(container.get("vcpus", 0)) == JOB_VCPUS
            and int(container.get("memory", 0)) == JOB_MEMORY_MB
            and int(timeout.get("attemptDurationSeconds", 0)) == ATTEMPT_TIMEOUT_SECONDS
        ):
            return str(definition["jobDefinitionArn"])
    if dry_run:
        return f"dry-run-new-revision-of:{name}"
    response = batch.register_job_definition(
        jobDefinitionName=name,
        type="container",
        platformCapabilities=["EC2"],
        containerProperties=job_definition_container(image),
        retryStrategy={
            "attempts": 3,
            "evaluateOnExit": [
                {"onStatusReason": "Host EC2*", "action": "RETRY"},
                {"onReason": "*", "action": "EXIT"},
            ],
        },
        timeout={"attemptDurationSeconds": ATTEMPT_TIMEOUT_SECONDS},
    )
    return str(response["jobDefinitionArn"])


def cell_environment(input_prefix: str, artifact_prefix: str, tag: str) -> dict[str, Any]:
    return {
        "environment": [
            {"name": "INPUT_S3_URI", "value": f"{input_prefix}/{tag}/input.json"},
            {"name": "ARTIFACT_S3_PREFIX", "value": f"{artifact_prefix}/{tag}/"},
            {"name": "CELL_TAG", "value": tag},
            {"name": "OMP_NUM_THREADS", "value": str(JOB_VCPUS)},
        ]
    }


def write_record(path: Path, record: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)


def submit_cells(batch: Any, cells: list[dict[str, Any]], record: dict[str, Any], record_path: Path, dry_run: bool) -> None:
    for job in record["jobs"]:
        tag = job["tag"]
        if dry_run:
            continue
        response = batch.submit_job(
            jobName=job["job_name"],
            jobQueue=record["job_queue"],
            jobDefinition=record["job_definition"],
            containerOverrides=cell_environment(record["input_s3_prefix"], record["artifact_s3_prefix"], tag),
        )
        job["job_id"] = str(response["jobId"])
        job["submitted_at_epoch"] = int(time.time())
        write_record(record_path, record)
    if not dry_run:
        missing = [job["tag"] for job in record["jobs"] if not job.get("job_id")]
        if missing:
            raise RuntimeError(f"submission incomplete for cells {missing}")
    elif len(cells) != len(record["jobs"]):
        raise AssertionError("dry-run record job rows do not match manifest cells")



_SAFE_AWS_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_SAFE_JOB_DEF_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.:/-]{0,255}$")
_SAFE_S3_PREFIX = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._/-]{1,255}$")


def _require_aws_token(value: str, name: str) -> str:
    cleaned = value.strip()
    if not _SAFE_AWS_TOKEN.fullmatch(cleaned):
        raise ValueError(f"invalid {name}: {value!r}")
    return cleaned


def _require_safe_job_def(value: str) -> str:
    cleaned = value.strip()
    if not _SAFE_JOB_DEF_TOKEN.fullmatch(cleaned):
        raise ValueError(f"invalid job_definition: {value!r}")
    return cleaned


def _require_safe_s3_prefix(value: str) -> str:
    cleaned = value.strip().rstrip("/")
    if not _SAFE_S3_PREFIX.fullmatch(cleaned) or ".." in cleaned:
        raise ValueError(f"invalid s3_prefix (expected s3://bucket/prefix): {value!r}")
    return cleaned


def submit_manifest_jobs(
    manifest_path: Path,
    *,
    queue_name: str = DEFAULT_CPU_SPOT_QUEUE,
    job_definition: str,
    s3_prefix: str,
    region: str = DEFAULT_REGION,
    profile: str = "gutibm",
    dry_run: bool = False,
) -> list[dict[str, Any]]:
    """Compatibility dry-run planner for the original AWS CLI B4 interface.

    The hardened boto3 submission path in ``run`` is authoritative because it
    uploads hash-checked inputs and records immutable image/artifact identity.
    This planner remains for the pre-existing design-contract tests and manual
    preview use; it includes both the legacy output URI and the artifact prefix
    consumed by ``layer2_batch_entry.sh``.
    """
    validate_cpu_spot_queue_name(queue_name)
    safe_queue = _require_aws_token(queue_name, "job_queue")
    safe_def = _require_safe_job_def(job_definition)
    safe_s3 = _require_safe_s3_prefix(s3_prefix)
    safe_region = _require_aws_token(region, "region")
    safe_profile = _require_aws_token(profile, "profile")
    if ".." in manifest_path.parts:
        raise ValueError(f"path traversal component '..' is disallowed: {manifest_path}")
    manifest = json.loads(validate_input_path(manifest_path).read_text(encoding="utf-8"))

    planned: list[dict[str, Any]] = []
    for cell in manifest.get("cells", []):
        tag = require_safe_tag(str(cell["tag"]))
        job_name = f"b4_layer2_{tag}"
        overrides = json.dumps(
            {
                "environment": [
                    {"name": "INPUT_S3_URI", "value": f"{safe_s3}/{tag}/input.json"},
                    {"name": "OUTPUT_S3_URI", "value": f"{safe_s3}/{tag}/output.h5.gz"},
                    {"name": "ARTIFACT_S3_PREFIX", "value": f"{safe_s3}/{tag}/"},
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
            planned.append({"job_name": job_name, "command": cmd, "dry_run": True})
            continue
        completed = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"submit-job failed for {job_name}: {completed.stderr.strip()}")
        payload = json.loads(completed.stdout)
        planned.append({"job_name": job_name, "job_id": payload.get("jobId")})
    return planned


def run(args: argparse.Namespace) -> dict[str, Any]:
    record_path = aws_record_path(args)
    validate_cpu_spot_queue_name(args.job_queue)
    manifest = load_manifest(args.manifest)
    cells = validate_manifest_scope(manifest)
    sha = execution_sha()
    generation_identity = verify_manifest_generation(manifest, sha)
    batch, s3, ecr = aws_clients()
    queue_validation = validate_cpu_queue(batch, args.job_queue)
    if args.check_only:
        return {"queue_validation": queue_validation, "ready": True}
    if not args.image or not SHA256_IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be an immutable @sha256 digest reference")
    image_identity = {"image_revision": "dry-run"}
    if not args.dry_run:
        image_identity = verify_image_revision_or_equivalent(ecr, args.image, sha)
    image_revision = str(image_identity["image_revision"])
    job_definition = ensure_job_definition(batch, args.job_definition_name, args.image, args.dry_run)
    run_id = uuid.uuid4().hex[:12]
    short_sha = sha[:8]
    input_prefix = f"s3://{INPUT_BUCKET}/{PREFIX_ROOT}/{short_sha}/{run_id}/inputs"
    artifact_prefix = f"s3://{OUTPUT_BUCKET}/{PREFIX_ROOT}/{short_sha}/{run_id}/artifacts"
    input_hashes = {str(cell.get("tag") or cell["cell_id"]): hashlib.sha256(render_input(cell)).hexdigest() for cell in cells}
    record: dict[str, Any] = {
        "artifact_schema": "layer2_cpu_batch_v1",
        "authorized_cells": AUTHORIZED_CELLS,
        "authorized_paired_seeds": AUTHORIZED_SEEDS,
        "campaign": manifest.get("campaign"),
        "compute_policy": manifest.get("compute_policy"),
        "cpu_only": True,
        "execution_source_sha": sha,
        **generation_identity,
        "gpu_allowed": False,
        "horizon_s": HORIZON_S,
        "image": args.image,
        "image_revision": image_revision,
        "image_revision_exact_execution_sha": image_identity.get("image_revision_exact_execution_sha"),
        "image_revision_binary_equivalent_to_execution_sha": image_identity.get("image_revision_binary_equivalent_to_execution_sha"),
        "runtime_equivalence_paths": image_identity.get("runtime_equivalence_paths"),
        "input_s3_prefix": input_prefix,
        "artifact_s3_prefix": artifact_prefix,
        "job_definition": job_definition,
        "job_queue": args.job_queue,
        "queue_validation": queue_validation,
        "run_id": run_id,
        "spot_checkpoint_resume": "unsupported_for_live_audit_layer2_fail_closed",
        "submitted_at_epoch": None,
        "jobs": [],
    }
    for cell in cells:
        tag = require_safe_tag(str(cell.get("tag") or cell["cell_id"]))
        record["jobs"].append({
            "tag": tag,
            "arm": cell["arm"],
            "seed": int(cell["seed"]),
            "job_name": f"b4-layer2-{tag}-{short_sha}-{run_id}",
            "input_sha256": input_hashes[tag],
            "job_id": None,
            "submitted_at_epoch": None,
        })
    if not args.dry_run:
        uploaded = upload_inputs(s3, cells, input_prefix)
        if uploaded != input_hashes:
            raise RuntimeError("uploaded input hashes diverged from manifest render hashes")
    write_record(record_path, record)
    submit_cells(batch, cells, record, record_path, args.dry_run)
    if not args.dry_run:
        record["submitted_at_epoch"] = int(time.time())
        write_record(record_path, record)
    return record


def main(argv: list[str] | None = None) -> int:
    try:
        result = run(parse_args(argv))
    except RuntimeError as exc:
        print(str(exc), file=sys.stderr)
        if "does not exist" in str(exc) or "not ENABLED/VALID" in str(exc):
            print("\nCPU Spot Batch queue is not provisioned yet. Provision in CloudShell:\n", file=sys.stderr)
            print(CLOUDSHELL_PROVISION_CMD, file=sys.stderr)
        return 2
    print(json.dumps({
        "job_count": len(result.get("jobs", [])),
        "job_definition": result.get("job_definition"),
        "run_id": result.get("run_id"),
        "ready": result.get("ready", False),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
