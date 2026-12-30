#!/usr/bin/env python3
"""Submit Wave F2 successor-physics verification batches as bounded CPU-Spot AWS Batch arrays.

Fail-closed submitter for the 248-arm successor verification campaign defined in
``experiments/wave_f2/rfc/PATCHTABLE_V2_SUCCESSOR_PHYSICS_RFC.md`` and partitioned by
``run_successor_verification.py --mode generate-aws-manifest``. It revalidates the
candidate container identity (never the immutable archival image), requires the
dedicated c6i.large CPU-Spot queue, uploads every arm input by array index, and
records all parent Batch IDs in one immutable JSON launch record.

Arm classes within a batch are split into separate array jobs by environment contract:
  - ``plain``: Layer-1 demographic arms and F2b live-audit arms. These must NOT carry
    PATCH_TABLE_V2_* variables (the wrapper fails closed when they are set without
    ``layer2.use_patch_table_v2=true``).
  - ``tabulated``: F2c pure-tabulated arms, which require PATCH_TABLE_V2_S3_URI and
    PATCH_TABLE_V2_SHA256 so the wrapper can inject the reference table.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from wave_f1.submit_cpu_spot import (
    assert_s3_prefix_empty,
    base_job_definition_checks,
    put_text,
    sanitize_job_fragment,
)
from wave_f1.submit_cpu_spot import validate_cpu_queue as validate_cpu_queue_base

SCHEMA_VERSION = "wave_f2_successor_verification_v1"
AMENDED_SCHEMA_VERSION = "wave_f2_successor_amended_verification_v1"
POSTFIX_SCHEMA_VERSION = "wave_f2_postfix_motility_verification_v1"
CRYPT_MOTILITY_SCHEMA_VERSION = "wave_f2_crypt_motility_diagnostic_v1"
SPD010_SCHEMA_VERSION = "wave_f2_spd010_successor_verification_v1"
SUPPORTED_SCHEMA_VERSIONS = {
    SCHEMA_VERSION,
    AMENDED_SCHEMA_VERSION,
    POSTFIX_SCHEMA_VERSION,
    CRYPT_MOTILITY_SCHEMA_VERSION,
    SPD010_SCHEMA_VERSION,
}
QUEUE = "gutibm-cpu-spot"
REGION = "us-east-1"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
EXPECTED_INSTANCE_TYPES = ["c6i.large"]
EXPECTED_VCPUS = 2
EXPECTED_MEMORY_MB = 3500
EXPECTED_TIMEOUT_S = 3600
ARCHIVAL_DIGEST = "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
CANDIDATE_TAG_PREFIX = "candidate-wave-f2-successor-"
FULL_SHA_RE = re.compile(r"[0-9a-f]{40}")
SAFE_LAUNCH_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,80}")
CANONICAL_IMAGE_RE = re.compile(
    r"^(?P<repo>[0-9]{12}\.dkr\.ecr\.[a-z0-9-]+\.amazonaws\.com/[a-z0-9/_-]+)@(?P<digest>sha256:[0-9a-f]{64})$"
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-manifest", action="append", required=True,
                        help="Per-batch manifest JSON (manifest_<batch>.json); repeat per batch")
    parser.add_argument("--config-root", required=True,
                        help="Directory containing manifest-relative arm config JSONs")
    parser.add_argument("--job-definition", required=True,
                        help="Digest-pinned successor wrapper CPU Batch job definition name:revision or ARN")
    parser.add_argument("--candidate-image", required=True,
                        help="Canonical digest-pinned candidate wrapper image URI <repo>@sha256:<64hex>")
    parser.add_argument("--execution-sha", required=True, help="Exact 40-hex candidate execution Git SHA")
    parser.add_argument("--launch-id", default=None, help="Safe launch identifier used in S3 prefixes and job names")
    parser.add_argument("--record", required=True, help="Output JSON launch record path")
    parser.add_argument("--l0-ledger", type=Path, default=None,
                        help="Passing wave_f2_spd010_l0_v1 ledger; required for every SPD010 submission")
    parser.add_argument("--canary-ledger", type=Path, default=None,
                        help="Passing SPD010 canary collection ledger; required before the L1 scan")
    parser.add_argument("--l1-ledger", type=Path, default=None,
                        help="Passing SPD010 L1 scan collection ledger; required before confirmation")
    parser.add_argument("--patch-table-v2-s3-uri", default=None,
                        help="S3 URI of the reference PatchTableV2 for tabulated F2c arms")
    parser.add_argument("--patch-table-v2-sha256", default=None,
                        help="64-hex SHA-256 of the reference PatchTableV2")
    parser.add_argument("--retry-attempts", type=int, default=3)
    parser.add_argument("--dry-run", action="store_true",
                        help="Validate and render without S3 uploads or Batch submission")
    return parser.parse_args(argv)


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return (
        boto3.client("batch", region_name=REGION),
        boto3.client("s3", region_name=REGION),
        boto3.client("ecr", region_name=REGION),
    )


def validate_cpu_queue(batch: Any) -> dict[str, Any]:
    return validate_cpu_queue_base(
        batch,
        queue_name=QUEUE,
        expected_instance_types=EXPECTED_INSTANCE_TYPES,
        label="successor",
    )


def validate_candidate_image(ecr: Any, image: str, *, execution_sha: str) -> dict[str, Any]:
    match = CANONICAL_IMAGE_RE.fullmatch(image)
    if not match:
        raise ValueError(f"--candidate-image must be canonical <repo>@sha256:<64hex>, got {image!r}")
    digest = match.group("digest")
    if digest == ARCHIVAL_DIGEST:
        raise ValueError("candidate image may never be the immutable archival digest")
    repo = match.group("repo").split("/", 1)[-1]
    response = ecr.describe_images(repositoryName=repo, imageIds=[{"imageDigest": digest}])
    details = response.get("imageDetails", [])
    if len(details) != 1:
        raise RuntimeError(f"candidate image digest {digest} not found exactly once in {repo}")
    tags = sorted(details[0].get("imageTags", []))
    expected_tag = f"{CANDIDATE_TAG_PREFIX}{execution_sha[:8]}"
    if not any(tag in (expected_tag, f"{expected_tag}-wrapper") for tag in tags):
        raise ValueError(
            f"candidate image digest carries no {CANDIDATE_TAG_PREFIX}* tag for execution "
            f"revision {execution_sha[:8]} ({expected_tag}[-wrapper]): {tags}"
        )
    return {"image": image, "digest": digest, "repository": repo, "tags": tags}


def validate_job_definition(batch: Any, job_definition: str, image: str) -> dict[str, Any]:
    definitions = batch.describe_job_definitions(jobDefinitions=[job_definition]).get("jobDefinitions", [])
    if len(definitions) != 1:
        raise RuntimeError(f"job definition {job_definition} did not resolve exactly once")
    definition = definitions[0]
    container, problems = base_job_definition_checks(definition, image, EXPECTED_VCPUS, EXPECTED_MEMORY_MB)
    timeout = int(definition.get("timeout", {}).get("attemptDurationSeconds", 0))
    if timeout != EXPECTED_TIMEOUT_S:
        problems.append(f"timeout={timeout}")
    retry = definition.get("retryStrategy", {})
    on_reason_exit = any(
        rule.get("onReason") == "*" and rule.get("action") == "exit"
        for rule in retry.get("evaluateOnExit", [])
    )
    if not on_reason_exit:
        problems.append("retry policy missing onReason=* exit rule (needed so rc=2 dead-key rejections do not retry)")
    if problems:
        raise ValueError(f"unsafe successor job definition {job_definition}: {', '.join(problems)}")
    return {
        "job_definition_arn": definition["jobDefinitionArn"],
        "job_definition_name": definition["jobDefinitionName"],
        "revision": definition["revision"],
        "image": container["image"],
        "vcpus": container["vcpus"],
        "memory": container["memory"],
        "timeout_s": timeout,
    }


def load_batch_manifest(path: Path) -> dict[str, Any]:
    manifest = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    if manifest.get("schema") not in SUPPORTED_SCHEMA_VERSIONS:
        raise ValueError(f"{path}: unsupported schema {manifest.get('schema')!r}")
    batch_id = str(manifest.get("batch_id", ""))
    if not batch_id:
        raise ValueError(f"{path}: missing batch_id")
    arms = manifest.get("arms", [])
    if int(manifest.get("arm_count", 0)) != len(arms):
        raise ValueError(f"{path}: arm_count does not match arm entries")
    if not arms:
        raise ValueError(f"{path}: empty batch")
    if len(arms) > 150:
        raise ValueError(f"{path}: {len(arms)} arms exceeds the 150-arm sub-wave ceiling")
    return manifest


def _load_ledger(path: Path, *, label: str, schema: str, execution_sha: str) -> dict[str, Any]:
    ledger = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    if ledger.get("schema") != schema:
        raise ValueError(f"{label} schema must be {schema}, got {ledger.get('schema')!r}")
    if ledger.get("execution_sha") != execution_sha:
        raise ValueError(
            f"{label} execution_sha {ledger.get('execution_sha')!r} does not match "
            f"the candidate {execution_sha}"
        )
    if ledger.get("overall_pass") is not True:
        raise ValueError(f"{label} overall_pass is not true; refusing AWS submission")
    return ledger


def validate_spd010_prerequisites(
    manifests: list[dict[str, Any]],
    *,
    execution_sha: str,
    l0_ledger: Path | None,
    canary_ledger: Path | None,
    l1_ledger: Path | None,
) -> dict[str, Any] | None:
    spd_manifests = [m for m in manifests if m.get("schema") == SPD010_SCHEMA_VERSION]
    if not spd_manifests:
        return None
    if l0_ledger is None:
        raise ValueError("SPD010 submissions require --l0-ledger with overall_pass=true")
    l0 = _load_ledger(
        l0_ledger,
        label="SPD010 L0 ledger",
        schema="wave_f2_spd010_l0_v1",
        execution_sha=execution_sha,
    )
    stages = {
        str((m.get("spd010_spec") or {}).get("stage", ""))
        for m in spd_manifests
    }
    validation: dict[str, Any] = {
        "l0_ledger": str(l0_ledger),
        "l0_rows": len(l0.get("rows", [])),
        "manifest_stages": sorted(stages),
    }

    if "L1_plateau_horizon_scan" in stages:
        if canary_ledger is None:
            raise ValueError("SPD010 L1 scan submission requires --canary-ledger with overall_pass=true")
        canary = _load_ledger(
            canary_ledger,
            label="SPD010 canary ledger",
            schema="wave_f2_spd010_successor_collection_v1",
            execution_sha=execution_sha,
        )
        canary_eval = (canary.get("stage_evaluation") or {}).get("canary") or {}
        if canary_eval.get("pass") is not True:
            raise ValueError("SPD010 canary stage gate did not pass; refusing L1 scan submission")
        validation["canary_ledger"] = str(canary_ledger)
        validation["canary_passed"] = canary_eval.get("passed")

    if "L2_L3_L4_spd010_confirmation" in stages:
        if l1_ledger is None:
            raise ValueError("SPD010 confirmation submission requires --l1-ledger with overall_pass=true")
        scan = _load_ledger(
            l1_ledger,
            label="SPD010 L1 scan ledger",
            schema="wave_f2_spd010_successor_collection_v1",
            execution_sha=execution_sha,
        )
        stage_eval = scan.get("stage_evaluation") or {}
        selected = (stage_eval.get("L1") or {}).get("selected_pair") or {}
        selected_h = (stage_eval.get("horizon") or {}).get("selected_evaluation_horizon_h")
        selected_c = float(selected["c_site"]) if selected.get("c_site") is not None else float("nan")
        selected_theta = float(selected["theta_arrest"]) if selected.get("theta_arrest") is not None else float("nan")
        selected_horizon = float(selected_h) if selected_h is not None else float("nan")
        for manifest in spd_manifests:
            spec = manifest.get("spd010_spec") or {}
            if spec.get("stage") != "L2_L3_L4_spd010_confirmation":
                continue
            coefficients = spec.get("selected_coefficients") or {}
            expected_c = float(coefficients.get("mucosal_adhesion.site_density_per_m3", "nan"))
            expected_theta = float(coefficients.get("space_limited_growth.arrest_areal_fraction", "nan"))
            if not (
                math.isclose(selected_c, expected_c, rel_tol=1.0e-12, abs_tol=0.0)
                and math.isclose(selected_theta, expected_theta, rel_tol=1.0e-12, abs_tol=0.0)
            ):
                raise ValueError(
                    "confirmation coefficients do not match the passing L1 selected pair: "
                    f"manifest=({expected_c!r}, {expected_theta!r}), ledger={selected!r}"
                )
            expected_horizon = float(spec.get("evaluation_horizon_h", "nan"))
            if not math.isclose(selected_horizon, expected_horizon, rel_tol=0.0, abs_tol=1.0e-9):
                raise ValueError(
                    "confirmation horizon does not match the passing L1 stationary horizon: "
                    f"manifest={expected_horizon!r}, ledger={selected_h!r}"
                )
        validation["l1_ledger"] = str(l1_ledger)
        validation["l1_selected_pair"] = selected
        validation["l1_selected_evaluation_horizon_h"] = selected_h
    return validation


def load_arm_config(config_root: Path, arm: dict[str, Any]) -> tuple[dict[str, Any], str]:
    rel_path = str(arm["relative_config_path"])
    if rel_path.startswith("/") or ".." in Path(rel_path).parts:
        raise ValueError(f"unsafe relative_config_path {rel_path!r}")
    config_path = validate_input_path(config_root / rel_path)
    text = config_path.read_text(encoding="utf-8")
    actual_sha = hashlib.sha256(text.encode()).hexdigest()
    if actual_sha != str(arm["config_sha256"]):
        raise ValueError(
            f"{arm['arm_id']}: config file sha256 mismatch {actual_sha} != {arm['config_sha256']}"
        )
    return json.loads(text), actual_sha


def arm_is_tabulated(config: dict[str, Any]) -> bool:
    layer2 = config.get("layer2")
    if isinstance(layer2, dict) and layer2.get("use_patch_table_v2") is True:
        return True
    return config.get("layer2.use_patch_table_v2") is True


def render_input(config: dict[str, Any]) -> tuple[str, str]:
    submitted = dict(config)
    submitted["gpu_enabled"] = False
    payload = json.dumps(submitted, indent=1, sort_keys=True, allow_nan=False) + "\n"
    return payload, hashlib.sha256(payload.encode()).hexdigest()


def submit_arm_class(
    batch: Any,
    s3: Any,
    *,
    batch_id: str,
    env_class: str,
    arms: list[tuple[dict[str, Any], dict[str, Any], str]],
    launch_id: str,
    execution_sha: str,
    job_definition: str,
    image: str,
    dry_run: bool,
    retry_attempts: int,
    patch_table: dict[str, str] | None,
    campaign_root: str,
) -> dict[str, Any]:
    root = f"cycle8/{campaign_root}/{execution_sha[:8]}/{launch_id}/{batch_id.lower()}_{env_class}"
    input_prefix = f"s3://{INPUT_BUCKET}/{root}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{root}/outputs"
    if not dry_run:
        assert_s3_prefix_empty(s3, input_prefix, f"{batch_id}/{env_class} input prefix")
        assert_s3_prefix_empty(s3, output_prefix, f"{batch_id}/{env_class} output prefix")
    input_hashes: dict[str, str] = {}
    arm_ids: list[str] = []
    for position, (arm, config, cfg_sha) in enumerate(arms):
        arm_id = str(arm["arm_id"])
        payload, payload_sha = render_input(config)
        arm_ids.append(arm_id)
        input_hashes[str(position)] = payload_sha
        if not dry_run:
            put_text(s3, f"{input_prefix}/{position}/input.json", payload)
    environment = [
        {"name": "INPUT_S3_PREFIX", "value": input_prefix},
        {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": "1"},
        {"name": "REQUIRE_GPU", "value": "0"},
        {"name": "BATCH_JOB_QUEUE", "value": QUEUE},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
        {"name": "GUTIBM_IMAGE_DIGEST", "value": image.split("@", 1)[-1]},
        {"name": "GUTIBM_EXECUTION_SHA", "value": execution_sha},
    ]
    if env_class == "tabulated":
        if patch_table is None:
            raise ValueError(f"{batch_id}: tabulated arms require --patch-table-v2-s3-uri/--patch-table-v2-sha256")
        environment.extend([
            {"name": "PATCH_TABLE_V2_S3_URI", "value": patch_table["s3_uri"]},
            {"name": "PATCH_TABLE_V2_SHA256", "value": patch_table["sha256"]},
        ])
    # Checkpoints are never set: short CPU-Spot arms restart cleanly from step 0
    # under the Batch retry policy (measured Wave F1/F2 practice).
    job_name = f"f2succ-{sanitize_job_fragment(batch_id)}-{env_class[:4]}-{sanitize_job_fragment(launch_id)}"[:128]
    record: dict[str, Any] = {
        "batch_id": batch_id,
        "env_class": env_class,
        "array_size": len(arm_ids),
        "arm_ids": arm_ids,
        "job_name": job_name,
        "job_queue": QUEUE,
        "job_definition": job_definition,
        "input_prefix": input_prefix,
        "output_prefix": output_prefix,
        "checkpointing_enabled": False,
        "retry_attempts": retry_attempts,
        "input_sha256": input_hashes,
        "arm_config_sha256": {str(arm["arm_id"]): cfg_sha for arm, _cfg, cfg_sha in arms},
    }
    if env_class == "tabulated" and patch_table is not None:
        record["patch_table_v2"] = dict(patch_table)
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
    record.update({
        "submitted": True,
        "dry_run": False,
        "parent_job_id": response["jobId"],
        "submitted_at_epoch": int(time.time()),
    })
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
    has_tabulated_env = bool(args.patch_table_v2_s3_uri) or bool(args.patch_table_v2_sha256)
    patch_table = None
    if has_tabulated_env:
        if not args.patch_table_v2_s3_uri or not args.patch_table_v2_sha256:
            raise ValueError("--patch-table-v2-s3-uri and --patch-table-v2-sha256 must be given together")
        if not re.fullmatch(r"[0-9a-f]{64}", args.patch_table_v2_sha256):
            raise ValueError("--patch-table-v2-sha256 must be 64 lowercase hex")
        patch_table = {"s3_uri": args.patch_table_v2_s3_uri, "sha256": args.patch_table_v2_sha256}
    config_root = Path(args.config_root)
    manifests = [load_batch_manifest(Path(path)) for path in args.batch_manifest]
    # Fail fast before any AWS client construction, upload, or submission: if ANY arm
    # in ANY batch is tabulated, the reference-table arguments are mandatory.
    needs_table = False
    for manifest in manifests:
        for arm in manifest["arms"]:
            config, _cfg_sha = load_arm_config(config_root, arm)
            if arm_is_tabulated(config):
                needs_table = True
                break
        if needs_table:
            break
    if needs_table and patch_table is None:
        raise ValueError(
            "launch contains tabulated F2c arms but --patch-table-v2-s3-uri/"
            "--patch-table-v2-sha256 were not given; refusing any partial submission"
        )
    spd010_prerequisites = validate_spd010_prerequisites(
        manifests,
        execution_sha=args.execution_sha,
        l0_ledger=args.l0_ledger,
        canary_ledger=args.canary_ledger,
        l1_ledger=args.l1_ledger,
    )
    batch, s3, ecr = clients()

    image_record = validate_candidate_image(ecr, args.candidate_image, execution_sha=args.execution_sha)
    queue_record = validate_cpu_queue(batch)
    jobdef_record = validate_job_definition(batch, args.job_definition, args.candidate_image)

    record: dict[str, Any] = {
        "schema_version": "wave_f2_successor_cpu_spot_launch_record.v1",
        "launch_id": launch_id,
        "execution_sha": args.execution_sha,
        "candidate_image": args.candidate_image,
        "candidate_image_validation": image_record,
        "queue_validation": queue_record,
        "job_definition_validation": jobdef_record,
        "spd010_prerequisite_validation": spd010_prerequisites,
        "array_jobs": [],
    }
    for manifest in manifests:
        batch_id = str(manifest["batch_id"])
        classes: dict[str, list[tuple[dict[str, Any], dict[str, Any], str]]] = {"plain": [], "tabulated": []}
        for arm in manifest["arms"]:
            config, cfg_sha = load_arm_config(config_root, arm)
            env_class = "tabulated" if arm_is_tabulated(config) else "plain"
            classes[env_class].append((arm, config, cfg_sha))
        for env_class in ("plain", "tabulated"):
            arms = classes[env_class]
            if not arms:
                continue
            sub_record = submit_arm_class(
                batch,
                s3,
                batch_id=batch_id,
                env_class=env_class,
                arms=arms,
                launch_id=launch_id,
                execution_sha=args.execution_sha,
                job_definition=args.job_definition,
                image=args.candidate_image,
                dry_run=args.dry_run,
                retry_attempts=args.retry_attempts,
                patch_table=patch_table,
                campaign_root=(
                    "wave_f2_spd010_successor_verify"
                    if manifest.get("schema") == SPD010_SCHEMA_VERSION
                    else "wave_f2_crypt_motility_diag"
                    if manifest.get("schema") == CRYPT_MOTILITY_SCHEMA_VERSION
                    else "wave_f2_postfix_motility_verify"
                    if manifest.get("schema") == POSTFIX_SCHEMA_VERSION
                    else (
                        "wave_f2_successor_amended96"
                        if manifest.get("schema") == AMENDED_SCHEMA_VERSION
                        else "wave_f2_successor_verify"
                    )
                ),
            )
            record["array_jobs"].append(sub_record)
            write_text_file(args.record, json.dumps(record, indent=2, sort_keys=True) + "\n", allow_external=True)

    write_text_file(args.record, json.dumps(record, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({
        "launch_id": launch_id,
        "array_jobs": {
            f"{item['batch_id']}/{item['env_class']}": item.get("parent_job_id")
            for item in record["array_jobs"]
        },
        "total_arms": sum(int(item["array_size"]) for item in record["array_jobs"]),
        "dry_run": args.dry_run,
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
