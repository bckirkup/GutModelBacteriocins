#!/usr/bin/env python3
"""Generic immutable-image AWS Batch operations for Cycle 8 Wave F2/F3/F4 campaigns.

All mutating operations are explicit subcommands; importing this module never
submits or mutates AWS resources. Layer-1 waves keep the immutable output.h5
contract; Layer-2/3 waves require an explicit wrapper image/job-definition and
use the wrapper's hash-pinned artifact-manifest contract.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import tempfile
import time
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import wave_f2 as _wave_f2_pkg
import wave_f2.configs as _wave_f2_configs
import wave_f3 as _wave_f3_pkg
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_input_path_within,
    validate_path_syntax,
    write_text_file,
)
from wave_f1.collect_cpu_spot import (
    describe_jobs,
    job_run_ms,
    list_array_children,
    parse_s3_uri,
    read_execution_metadata,
    runtime_inventory,
    s3_exists,
    s3_prefix_inventory,
    sha256_file,
)
from wave_f1.evaluators import inspect_arm_hdf5
from wave_f1.submit_cpu_spot import (
    assert_s3_prefix_empty,
    put_text,
    sanitize_job_fragment,
)
from wave_f2 import WAVE_F2_SUB_WAVES, WAVE_F2B_SUB_WAVE, WAVE_F2C_SUB_WAVE
from wave_f2.evaluators import validate_f2_prelaunch
from wave_f3 import WAVE_F3_SUB_WAVES
from wave_f3.evaluators import validate_f3_prelaunch
from wave_f4 import WAVE_F4_ALL_WAVES
from wave_f4.evaluators import validate_f4_prelaunch

INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
EXECUTION_SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
ARCHIVAL_IMAGE = (
    "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@"
    "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
)
CPU_QUEUE = "gutibm-cpu-spot"
GPU_QUEUE = "gutibm-gpu-campaign"
CPU_JOB_DEFINITION = "gutibm-stage0-cpu-5cef4d36:2"
GPU_JOB_DEFINITION = "gutibm-cuda-campaign:17"
FULL_SHA_RE = re.compile(r"[0-9a-f]{40}")
SAFE_PATH_SEGMENT_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
SAFE_LAUNCH_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,80}")
STATUS_ORDER = ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING", "SUCCEEDED", "FAILED")
ACTIVE_BATCH_STATUSES = frozenset({"SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"})
TERMINAL_BATCH_STATUSES = frozenset({"SUCCEEDED", "FAILED"})
MAX_BATCH_ARRAY_SIZE = 10_000
MAX_BATCH_SUB_WAVES = 100
F4_OXYGEN_ROBIN_BACKEND = "host_forced_delivery"
F4_BACKEND_GATE_POLICY = "oxygen_robin_host_forced_delivery_accepted_post_canary"
LAYER2_WRAPPER_BINARY_SHA256 = "654a266bc84ae05c29d86617b5464c9fccb90d29d2866884f26031bae7552d85"
SHA256_HEX_RE = re.compile(r"[0-9a-f]{64}")
S3_URI_RE = re.compile(r"s3://[^/\s]+/\S*[^/\s]")
PATCH_TABLE_SCHEMA = "2.0.0"
PATCH_TABLE_FORMAT_VERSION = 4
PATCH_TABLE_CONTRACT_ID = "INTERFACES_V2"
COMPLETION_RECEIPT_NAME = "COMPLETION_RECEIPT.json"
COMPLETION_RECEIPT_SCHEMA = "gutibm_completion_receipt.v1"
RECEIPT_POLICY_REQUIRED = "required"
RECEIPT_POLICY_LEGACY_ARCHIVAL = "legacy_archival_no_receipt_replay"
RELEASE_TAG_VERSION_RE = re.compile(
    r"^release-v(?P<major>[0-9]+)\.(?P<minor>[0-9]+)\.(?P<patch>[0-9]+)-[0-9a-f]{8}$"
)
SEMVER_RE = re.compile(r"^v?(?P<major>[0-9]+)\.(?P<minor>[0-9]+)\.(?P<patch>[0-9]+)$")
INLINE_SEMVER_RE = re.compile(
    r"(?:^|[^0-9A-Za-z])v(?P<major>[0-9]+)\.(?P<minor>[0-9]+)\.(?P<patch>[0-9]+)(?:[^0-9A-Za-z]|$)"
)
MIN_RECEIPT_CAPABLE_RELEASE = (2, 1, 3)
MIN_BIOSAFETY_PATCH_TABLE_RELEASE = (2, 1, 3)
MIN_CPU_JOB_TIMEOUT_SECONDS = 21600
DEFAULT_CPU_JOB_TIMEOUT_SECONDS = MIN_CPU_JOB_TIMEOUT_SECONDS

WAVE_F2B_UNIFORM_Z_SUB_WAVE: str = str(
    getattr(
        _wave_f2_pkg,
        "WAVE_F2B_UNIFORM_Z_SUB_WAVE",
        getattr(_wave_f2_configs, "WAVE_F2B_UNIFORM_Z_SUB_WAVE", "F2b_uniform_z_control"),
    )
)
WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE: str = str(
    getattr(
        _wave_f2_pkg,
        "WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE",
        getattr(
            _wave_f2_configs,
            "WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE",
            "F2a_colicin_robustness_90",
        ),
    )
)
_WAVE_F2_IMPORTED_ALL: tuple[str, ...] = tuple(
    getattr(
        _wave_f2_pkg,
        "WAVE_F2_ALL_SUB_WAVES",
        getattr(_wave_f2_configs, "WAVE_F2_ALL_SUB_WAVES", WAVE_F2_SUB_WAVES),
    )
)
WAVE_F2_LAUNCH_SUB_WAVES: frozenset[str] = frozenset(
    {
        *WAVE_F2_SUB_WAVES,
        *_WAVE_F2_IMPORTED_ALL,
        WAVE_F2B_UNIFORM_Z_SUB_WAVE,
        WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
    }
)
WAVE_F3_EXTENDED_SUB_WAVES: tuple[str, ...] = (
    "F3b_purge_controls",
    "F3d_human_lysogen",
    "F3d_murine_lysogen",
)
_WAVE_F3_IMPORTED_ALL: tuple[str, ...] = tuple(
    getattr(_wave_f3_pkg, "WAVE_F3_ALL_SUB_WAVES", WAVE_F3_SUB_WAVES)
)
_WAVE_F3D_IMPORTED: tuple[str, ...] = tuple(
    getattr(_wave_f3_pkg, "WAVE_F3D_SUB_WAVES", ("F3d_human_lysogen", "F3d_murine_lysogen"))
)
WAVE_F3_LAUNCH_SUB_WAVES: frozenset[str] = frozenset(
    {
        *WAVE_F3_SUB_WAVES,
        *_WAVE_F3_IMPORTED_ALL,
        *_WAVE_F3D_IMPORTED,
        *WAVE_F3_EXTENDED_SUB_WAVES,
    }
)

WAVE_SPECS: dict[str, dict[str, Any]] = {
    "f2": {
        "schema_version": "wave_f2_batch_manifest.v1",
        "queue": CPU_QUEUE,
        "job_definition": CPU_JOB_DEFINITION,
        "expected_vcpus": 2,
        "expected_memory_mb": 3500,
        "expected_gpu_count": 0,
        "instance_types": ["c6i.large"],
        "require_gpu": "0",
        "prefix": "wavef2",
        "gpu_enabled": False,
        "omp_threads": "1",
        "mpi_ranks": "1",
        "backend": "host",
        "min_timeout_seconds": MIN_CPU_JOB_TIMEOUT_SECONDS,
        "default_timeout_seconds": DEFAULT_CPU_JOB_TIMEOUT_SECONDS,
    },
    "f3": {
        "schema_version": "wave_f3_batch_manifest.v1",
        "queue": CPU_QUEUE,
        "job_definition": CPU_JOB_DEFINITION,
        "expected_vcpus": 2,
        "expected_memory_mb": 3500,
        "expected_gpu_count": 0,
        "instance_types": ["c6i.large"],
        "require_gpu": "0",
        "prefix": "wavef3",
        "gpu_enabled": False,
        "omp_threads": "1",
        "mpi_ranks": "1",
        "backend": "host",
        "min_timeout_seconds": MIN_CPU_JOB_TIMEOUT_SECONDS,
        "default_timeout_seconds": DEFAULT_CPU_JOB_TIMEOUT_SECONDS,
    },
    "f4": {
        "schema_version": "wave_f4_gpu_batch_manifest.v1",
        "queue": GPU_QUEUE,
        "job_definition": GPU_JOB_DEFINITION,
        "expected_vcpus": 8,
        "expected_memory_mb": 28000,
        "expected_gpu_count": 1,
        "instance_types": ["g5.2xlarge"],
        "require_gpu": "1",
        "prefix": "wavef4",
        "gpu_enabled": True,
        "omp_threads": "8",
        "mpi_ranks": "1",
        "backend": F4_OXYGEN_ROBIN_BACKEND,
        "backend_gate_policy": F4_BACKEND_GATE_POLICY,
    },
}

LAYER2_SUB_WAVES_BY_WAVE: dict[str, frozenset[str]] = {
    "f2": frozenset({WAVE_F2B_SUB_WAVE, WAVE_F2B_UNIFORM_Z_SUB_WAVE, WAVE_F2C_SUB_WAVE}),
    "f3": WAVE_F3_LAUNCH_SUB_WAVES,
}
TABULATED_LAYER2_SUB_WAVES = frozenset({WAVE_F2C_SUB_WAVE, *WAVE_F3_LAUNCH_SUB_WAVES})
LIVE_AUDIT_LAYER2_SUB_WAVES = frozenset({WAVE_F2B_SUB_WAVE, WAVE_F2B_UNIFORM_Z_SUB_WAVE})


def utc_now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return (
        boto3.client("batch"),
        boto3.client("s3"),
        boto3.client("ecr"),
    )


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_json(path: str | Path, payload: dict[str, Any]) -> None:
    write_text_file(path, strict_json(payload), allow_external=True)


def validate_launch_record_overwrite(path: str | Path) -> None:
    candidate = Path(validate_path_syntax(path))
    if not candidate.is_file():
        return
    try:
        trusted = validate_input_path(candidate)
        existing = json.loads(trusted.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"refusing to overwrite unreadable existing launch record: {path}") from exc
    if existing.get("schema_version") != "cycle8_batch_launch_record.v1":
        raise ValueError(f"refusing to overwrite non-launch-record file: {path}")
    if any(bool(item.get("submitted")) for item in existing.get("sub_waves", [])):
        raise ValueError(f"refusing to overwrite launch record with submitted Batch jobs: {path}")


def wave_spec(wave: str) -> dict[str, Any]:
    try:
        return WAVE_SPECS[wave]
    except KeyError as exc:
        raise ValueError(f"unsupported wave {wave!r}") from exc


def is_layer2_sub_wave(wave: str, sub_wave: str) -> bool:
    return sub_wave in LAYER2_SUB_WAVES_BY_WAVE.get(wave, frozenset())


def is_tabulated_layer2_sub_wave(sub_wave: str) -> bool:
    return sub_wave in TABULATED_LAYER2_SUB_WAVES


def artifact_contract_block(manifest: dict[str, Any], wave: str) -> str | None:
    sub_wave = str(manifest.get("sub_wave"))
    if wave == "f2" and sub_wave not in WAVE_F2_LAUNCH_SUB_WAVES:
        return f"{sub_wave}: unsupported Wave F2 sub-wave for Batch launch"
    if wave == "f3" and sub_wave not in WAVE_F3_LAUNCH_SUB_WAVES:
        return f"{sub_wave}: unsupported Wave F3 sub-wave for Batch launch"
    if wave == "f4" and sub_wave not in WAVE_F4_ALL_WAVES:
        return f"{sub_wave}: unsupported Wave F4 sub-wave for immutable Batch launch"
    return None


def validate_manifest_shape(manifest: dict[str, Any], wave: str, execution_sha: str) -> None:
    spec = wave_spec(wave)
    if manifest.get("schema_version") != spec["schema_version"]:
        raise ValueError(f"unsupported schema_version {manifest.get('schema_version')!r}")
    if manifest.get("upstream_git_sha") != execution_sha:
        raise ValueError(
            f"upstream_git_sha {manifest.get('upstream_git_sha')!r} != {execution_sha}"
        )
    if manifest.get("pending_wave_f0_lock", False) is not False:
        raise ValueError("signed Wave F0 bio_dt lock is pending")
    if int(manifest.get("total_arms", -1)) != len(manifest.get("arms", [])):
        raise ValueError("total_arms does not match arm entries")
    compute = manifest.get("compute", {})
    if compute.get("job_queue") != spec["queue"]:
        raise ValueError(f"compute target queue is not {spec['queue']}")
    blocker = artifact_contract_block(manifest, wave)
    if blocker:
        raise ValueError(blocker)


def validate_wave_prelaunch(
    manifest: dict[str, Any],
    wave: str,
    config_root: Path,
    *,
    skip_aws: bool = True,
    manifest_path: str | None = None,
    production: bool = False,
) -> dict[str, Any]:
    if wave == "f2":
        return validate_f2_prelaunch(
            manifest,
            config_root=config_root,
            require_config_root=True,
            ecr=None,
            skip_aws=skip_aws,
            allow_pending_wave_f0_lock=False,
        )
    if wave == "f3":
        if manifest_path is None:
            raise ValueError("Wave F3 prelaunch validation requires the manifest path")
        return validate_f3_prelaunch(
            manifest_path,
            config_root=config_root,
            require_calibrated=production,
            skip_aws=skip_aws,
            ecr_client=None,
        )
    return validate_f4_prelaunch(
        manifest,
        config_root=config_root,
        require_config_root=True,
        ecr=None,
        skip_aws=skip_aws,
        allow_pending_wave_f0_lock=False,
    )


def validate_queue(batch: Any, wave: str) -> dict[str, Any]:
    spec = wave_spec(wave)
    queue_name = str(spec["queue"])
    queues = batch.describe_job_queues(jobQueues=[queue_name]).get("jobQueues", [])
    if len(queues) != 1:
        raise RuntimeError(f"queue {queue_name} missing")
    queue = queues[0]
    if queue.get("state") != "ENABLED" or queue.get("status") != "VALID":
        raise RuntimeError(f"queue {queue_name} is {queue.get('state')}/{queue.get('status')}")
    ce_names = [item["computeEnvironment"] for item in queue.get("computeEnvironmentOrder", [])]
    environments = batch.describe_compute_environments(computeEnvironments=ce_names).get(
        "computeEnvironments", []
    )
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
        if resources.get("type") != "SPOT" or instance_types != spec["instance_types"]:
            raise ValueError(f"{queue_name} target mismatch: {detail}")
    return {"queue": queue_name, "compute_environments": details}


def validate_job_definition(
    batch: Any,
    wave: str,
    job_definition: str,
    image: str,
    *,
    submitted_timeout_seconds: int | None = None,
) -> dict[str, Any]:
    spec = wave_spec(wave)
    definitions = batch.describe_job_definitions(jobDefinitions=[job_definition]).get(
        "jobDefinitions", []
    )
    if len(definitions) != 1:
        raise RuntimeError(f"job definition {job_definition} did not resolve exactly once")
    definition = definitions[0]
    container = definition.get("containerProperties", {})
    problems = []
    if definition.get("status") != "ACTIVE":
        problems.append(f"status={definition.get('status')}")
    if container.get("image") != image:
        problems.append("image mismatch")
    if int(container.get("vcpus", 0)) != int(spec["expected_vcpus"]):
        problems.append(f"vcpus={container.get('vcpus')}")
    if int(container.get("memory", 0)) != int(spec["expected_memory_mb"]):
        problems.append(f"memory={container.get('memory')}")
    gpu_count = sum(
        int(item.get("value", 0))
        for item in container.get("resourceRequirements", [])
        if item.get("type") == "GPU"
    )
    if gpu_count != int(spec["expected_gpu_count"]):
        problems.append(f"gpu_count={gpu_count}")
    timeout_block = definition.get("timeout") or {}
    timeout_seconds = timeout_block.get("attemptDurationSeconds")
    registered_timeout = (
        int(timeout_seconds)
        if timeout_seconds is not None and not isinstance(timeout_seconds, bool)
        else None
    )
    effective_timeout = registered_timeout
    if submitted_timeout_seconds is not None:
        if isinstance(submitted_timeout_seconds, bool) or int(submitted_timeout_seconds) < 60:
            problems.append(
                f"submitted timeout attemptDurationSeconds={submitted_timeout_seconds!r} is invalid"
            )
            effective_timeout = None
        else:
            effective_timeout = int(submitted_timeout_seconds)
    min_timeout = spec.get("min_timeout_seconds")
    if min_timeout is not None and (
        effective_timeout is None or effective_timeout < int(min_timeout)
    ):
        problems.append(
            f"effective timeout attemptDurationSeconds={effective_timeout!r} "
            f"(registered={timeout_seconds!r}, override={submitted_timeout_seconds!r}) < {int(min_timeout)}"
        )
    if problems:
        raise ValueError(f"unsafe job definition {job_definition}: {', '.join(problems)}")
    return {
        "job_definition_arn": definition["jobDefinitionArn"],
        "job_definition_name": definition["jobDefinitionName"],
        "revision": definition["revision"],
        "image": container["image"],
        "vcpus": container["vcpus"],
        "memory": container["memory"],
        "gpu_count": gpu_count,
        "timeout_seconds": registered_timeout,
        "effective_timeout_seconds": effective_timeout,
    }


def render_input(config: dict[str, Any], expected_sha256: str, arm_id: str, wave: str) -> tuple[str, str]:
    canonical = strict_json(config)
    actual_sha = sha256_text(canonical)
    if actual_sha != expected_sha256:
        raise ValueError(f"{arm_id}: config sha256 mismatch {actual_sha} != {expected_sha256}")
    if wave == "f4":
        if config.get("oxygen.luminal_robin_enabled") is not True:
            raise ValueError(f"{arm_id}: amended F4 backend gate requires oxygen.luminal_robin_enabled=true")
        if config.get("metabolism.uptake_limit") != "delivery":
            raise ValueError(f"{arm_id}: amended F4 backend gate requires metabolism.uptake_limit=delivery")
    submitted = dict(config)
    submitted["gpu_enabled"] = bool(wave_spec(wave)["gpu_enabled"])
    submitted["_arm_id"] = str(arm_id)
    payload = json.dumps(submitted, indent=1, sort_keys=True, allow_nan=False) + "\n"
    return payload, sha256_text(payload)


def load_arm_config(config_root: Path, arm: dict[str, Any]) -> dict[str, Any]:
    rel_path = str(arm["relative_config_path"])
    if rel_path.startswith("/"):
        raise ValueError(f"unsafe absolute relative_config_path {rel_path!r}")
    config_path = validate_input_path_within(config_root, rel_path)
    return json.loads(config_path.read_text(encoding="utf-8"))


def config_leaf_value(config: dict[str, Any], layer: str, key: str) -> Any:
    nested = config.get(layer)
    if isinstance(nested, dict) and key in nested:
        return nested[key]
    return config.get(f"{layer}.{key}")


def config_flag(config: dict[str, Any], layer: str, key: str) -> bool:
    value = config_leaf_value(config, layer, key)
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "on"}


def validate_layer2_arm_config(config: dict[str, Any], sub_wave: str, arm_id: str) -> None:
    expected_layer = "layer3" if sub_wave in WAVE_F3_LAUNCH_SUB_WAVES else "layer2"
    other_layer = "layer2" if expected_layer == "layer3" else "layer3"
    if config_flag(config, other_layer, "enabled"):
        raise ValueError(f"{arm_id}: {other_layer}.enabled must not be set for {sub_wave}")
    if not config_flag(config, expected_layer, "enabled"):
        raise ValueError(f"{arm_id}: {expected_layer}.enabled must be true for {sub_wave}")
    uses_table = config_flag(config, expected_layer, "use_patch_table_v2")
    tabulated = is_tabulated_layer2_sub_wave(sub_wave)
    if tabulated and not uses_table:
        raise ValueError(f"{arm_id}: {sub_wave} requires {expected_layer}.use_patch_table_v2=true")
    if not tabulated and uses_table:
        raise ValueError(f"{arm_id}: live-audit {sub_wave} must not use PatchTableV2")
    if tabulated and not config_leaf_value(config, expected_layer, "patch_table_v2_path"):
        raise ValueError(f"{arm_id}: {expected_layer}.patch_table_v2_path must be declared")


def validate_wrapper_image(image: str | None, job_definition: str | None) -> str:
    if not image:
        raise ValueError("Layer-2/3 submission requires an explicit --image wrapper digest override")
    if not job_definition:
        raise ValueError("Layer-2/3 submission requires an explicit --job-definition wrapper override")
    if job_definition in {CPU_JOB_DEFINITION, GPU_JOB_DEFINITION}:
        raise ValueError("Layer-2/3 runs must not use the base entry.sh job definitions")
    if image == ARCHIVAL_IMAGE:
        raise ValueError("Layer-2/3 runs must not use the base 5cef4d36 archival image digest")
    parse_canonical_ecr_image(image)
    return image


def validate_patch_table_bytes(
    raw: bytes,
    *,
    expected_sha256: str,
    context: str,
    allow_selftest: bool = False,
) -> dict[str, Any]:
    actual_sha256 = hashlib.sha256(raw).hexdigest()
    if actual_sha256 != expected_sha256.lower():
        raise ValueError(
            f"{context}: PatchTableV2 SHA-256 mismatch {actual_sha256} != {expected_sha256.lower()}"
        )
    try:
        table = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"{context}: PatchTableV2 is not valid JSON") from exc
    if not isinstance(table, dict):
        raise TypeError(f"{context}: PatchTableV2 must be a JSON object")
    expected = {
        "schema_version": PATCH_TABLE_SCHEMA,
        "format_version": PATCH_TABLE_FORMAT_VERSION,
        "contract_id": PATCH_TABLE_CONTRACT_ID,
    }
    for key, want in expected.items():
        if table.get(key) != want:
            raise ValueError(f"{context}: PatchTableV2 {key}={table.get(key)!r}, expected {want!r}")
    summary = table.get("validation_summary") or {}
    provenance = table.get("provenance") or {}
    for key in ("validation_passed", "all_knots_n_ge_10"):
        if summary.get(key) is not True:
            raise ValueError(f"{context}: PatchTableV2 is unlocked: validation_summary.{key} is not true")
    if provenance.get("wave_f0_signed_pass") is not True:
        raise ValueError(f"{context}: PatchTableV2 is unlocked: provenance.wave_f0_signed_pass is not true")
    if not str(provenance.get("generated_utc", "")) or not str(provenance.get("gutibm_git_sha", "")):
        raise ValueError(f"{context}: PatchTableV2 provenance generated_utc/gutibm_git_sha is incomplete")
    binding = table.get("colicin_and_prophage_binding") or {}
    if binding.get("per_benchmark_cost_override_prohibited") is not True:
        raise ValueError(f"{context}: PatchTableV2 per-benchmark override prohibition is not locked")
    t_unit = float(binding.get("t_unit_patch_mol_m3", -1.0))
    if not t_unit > 0.0 or not str(binding.get("t_unit_recalibration_status", "")):
        raise ValueError(f"{context}: PatchTableV2 colicin/prophage T_unit binding is incomplete")
    tag = str(provenance.get("ecr_archival_tag", ""))
    selftest = "selftest" in tag.lower() or "not_for_production" in tag.lower()
    if selftest and not allow_selftest:
        raise ValueError(f"{context}: PatchTableV2 is a synthetic self-test table ({tag})")
    has_biosafety = (
        "biosafety_scope_boundaries" in table
        and table["biosafety_scope_boundaries"] is not None
    )
    raw_min_release = (
        table.get("minimum_compatible_release")
        or provenance.get("minimum_compatible_release")
    )
    required_release: tuple[int, int, int] | None = None
    if raw_min_release is not None and str(raw_min_release).strip():
        parsed = parse_semver_version(str(raw_min_release).strip())
        if parsed is None:
            raise ValueError(
                f"{context}: PatchTableV2 minimum_compatible_release={raw_min_release!r} is not valid semver"
            )
        required_release = parsed
    if has_biosafety:
        required_release = (
            max(required_release, MIN_BIOSAFETY_PATCH_TABLE_RELEASE)
            if required_release is not None
            else MIN_BIOSAFETY_PATCH_TABLE_RELEASE
        )
    return {
        "sha256": actual_sha256,
        "schema_version": table["schema_version"],
        "format_version": table["format_version"],
        "contract_id": table["contract_id"],
        "ecr_archival_tag": tag,
        "gutibm_git_sha": provenance.get("gutibm_git_sha"),
        "selftest_table": selftest,
        "has_biosafety_scope_boundaries": has_biosafety,
        "minimum_compatible_release": (
            format_semver_version(required_release) if required_release is not None else None
        ),
        "validation_mode": context,
    }


def parse_semver_version(value: str) -> tuple[int, int, int] | None:
    match = SEMVER_RE.fullmatch(value.strip())
    if match is None:
        match = RELEASE_TAG_VERSION_RE.fullmatch(value.strip())
    if match is None:
        return None
    return (int(match.group("major")), int(match.group("minor")), int(match.group("patch")))


def format_semver_version(version: tuple[int, int, int]) -> str:
    return f"v{version[0]}.{version[1]}.{version[2]}"


def extract_image_release_versions(
    image: str,
    archival_tags: list[str] | tuple[str, ...] | None = None,
    job_definition: str | None = None,
) -> list[tuple[int, int, int]]:
    versions: list[tuple[int, int, int]] = []
    if image == ARCHIVAL_IMAGE:
        versions.append((2, 0, 0))
    for tag in archival_tags or ():
        parsed = parse_semver_version(str(tag))
        if parsed is not None:
            versions.append(parsed)
    if job_definition:
        for match in INLINE_SEMVER_RE.finditer(str(job_definition)):
            versions.append(
                (int(match.group("major")), int(match.group("minor")), int(match.group("patch")))
            )
    return versions


def image_receipt_capability(
    image: str,
    archival_tags: list[str] | tuple[str, ...] | None = None,
    job_definition: str | None = None,
) -> tuple[bool, str]:
    if image == ARCHIVAL_IMAGE:
        return False, "archival_pre_receipt_image_5cef4d36"
    versions = extract_image_release_versions(image, archival_tags, job_definition)
    if versions:
        highest = max(versions)
        if highest < MIN_RECEIPT_CAPABLE_RELEASE:
            return False, f"pre_receipt_release_{format_semver_version(highest)}"
        return True, f"release_{format_semver_version(highest)}"
    return True, "explicit_non_archival_image"


def validate_receipt_image_eligibility(
    image: str,
    *,
    archival_tags: list[str] | tuple[str, ...] | None = None,
    job_definition: str | None = None,
    allow_legacy_no_receipt_replay: bool = False,
) -> tuple[bool, str]:
    capable, reason = image_receipt_capability(
        image, archival_tags=archival_tags, job_definition=job_definition
    )
    if not capable and not allow_legacy_no_receipt_replay:
        raise ValueError(
            f"refusing to launch fresh receipt-enforced run on pre-receipt image {image} ({reason}); "
            f"supply a receipt-capable >= {format_semver_version(MIN_RECEIPT_CAPABLE_RELEASE)} "
            "--image/--job-definition or pass --allow-legacy-no-receipt-replay for explicit archival replay"
        )
    return capable, reason


def validate_patch_table_image_compatibility(
    patch_table: dict[str, Any] | None,
    *,
    image: str,
    archival_tags: list[str] | tuple[str, ...] | None = None,
    job_definition: str | None = None,
) -> None:
    if patch_table is None:
        return
    required_release: tuple[int, int, int] | None = None
    raw_min = patch_table.get("minimum_compatible_release")
    if raw_min is not None and str(raw_min).strip():
        parsed = parse_semver_version(str(raw_min))
        if parsed is None:
            raise ValueError(
                f"PatchTableV2 minimum_compatible_release={raw_min!r} is not valid semver"
            )
        required_release = parsed
    if patch_table.get("has_biosafety_scope_boundaries") is True:
        required_release = (
            max(required_release, MIN_BIOSAFETY_PATCH_TABLE_RELEASE)
            if required_release is not None
            else MIN_BIOSAFETY_PATCH_TABLE_RELEASE
        )
    if required_release is None:
        return
    image_versions = extract_image_release_versions(image, archival_tags, job_definition)
    if image_versions and max(image_versions) < required_release:
        highest = format_semver_version(max(image_versions))
        needed = format_semver_version(required_release)
        raise ValueError(
            f"PatchTableV2 requires release >= {needed} "
            f"(has_biosafety_scope_boundaries={bool(patch_table.get('has_biosafety_scope_boundaries'))}, "
            f"minimum_compatible_release={raw_min!r}), which is incompatible with legacy image "
            f"{image} ({highest}; tags={list(archival_tags or ())})"
        )


def read_s3_object_bytes(s3: Any, uri: str, *, max_bytes: int = 64 * 1024 * 1024) -> bytes:
    bucket, key = parse_s3_uri(uri)
    response = s3.get_object(Bucket=bucket, Key=key)
    body = response["Body"].read(max_bytes + 1)
    if len(body) > max_bytes:
        raise ValueError(f"{uri}: object exceeds {max_bytes} byte PatchTableV2 bound")
    return body


def validate_patch_table_request(args: argparse.Namespace, s3: Any | None) -> dict[str, Any] | None:
    uri = getattr(args, "patch_table_v2_s3_uri", None)
    sha256 = getattr(args, "patch_table_v2_sha256", None)
    if not uri and not sha256:
        return None
    if not uri or not S3_URI_RE.fullmatch(uri):
        raise ValueError("tabulated Layer-2/3 submission requires a valid --patch-table-v2-s3-uri")
    if not sha256 or not SHA256_HEX_RE.fullmatch(sha256.lower()):
        raise ValueError("tabulated Layer-2/3 submission requires a 64-hex --patch-table-v2-sha256")
    local_copy = getattr(args, "patch_table_v2_local_copy", None)
    local_raw = validate_input_path(local_copy).read_bytes() if local_copy else None
    if s3 is not None:
        raw = read_s3_object_bytes(s3, uri)
        context = "s3_object"
        if local_raw is not None and local_raw != raw:
            raise ValueError("local PatchTableV2 copy bytes differ from the authoritative S3 object")
    elif local_raw is not None:
        raw = local_raw
        context = "local_copy"
    else:
        raise ValueError(
            "offline Layer-2/3 dry-run requires --patch-table-v2-local-copy so lock/self-test validation is not deferred"
        )
    record = validate_patch_table_bytes(
        raw,
        expected_sha256=sha256,
        context=context,
        allow_selftest=bool(getattr(args, "patch_table_v2_allow_selftest", False)),
    )
    return {"source_uri": uri, **record}


def manifest_ecr_image(manifest: dict[str, Any]) -> str | None:
    block = manifest.get("ecr_image")
    if isinstance(block, dict):
        value = block.get("image")
    else:
        value = block
    return str(value) if value else None


def manifests_use_layer2_contract(manifests: list[dict[str, Any]], wave: str) -> bool:
    flags = {is_layer2_sub_wave(wave, str(manifest.get("sub_wave"))) for manifest in manifests}
    if len(flags) != 1:
        raise ValueError("do not mix Layer-1 output.h5 and Layer-2/3 artifact-contract sub-waves in one launch")
    return next(iter(flags))


def validate_submission_image_contract(
    args: argparse.Namespace, manifests: list[dict[str, Any]]
) -> str:
    uses_layer2 = manifests_use_layer2_contract(manifests, args.wave)
    if not uses_layer2:
        if args.patch_table_v2_s3_uri or args.patch_table_v2_sha256:
            raise ValueError("PATCH_TABLE_V2_* arguments are only accepted for tabulated Layer-2/3 launches")
        images = {manifest_ecr_image(manifest) for manifest in manifests}
        if args.expected_binary_sha256:
            raise ValueError("--expected-binary-sha256 is only accepted for Layer-2/3 wrapper launches")
        if args.image:
            # Release-image production path: Layer-1-contract waves may launch on a
            # promoted digest-pinned release wrapper image (e.g. the post-PR #657
            # SPD010_SURF0 release-v2.1.0 chain) when both overrides are explicit,
            # the image is canonical digest-only, and every manifest pins it.
            # --job-definition alone is legacy archival-path compute wiring (the
            # documented F2/F4 canary launches pass it without --image).
            if not args.job_definition:
                raise ValueError("--image and --job-definition must be given together")
            image = validate_wrapper_image(args.image, args.job_definition)
            if images != {image}:
                raise ValueError(
                    f"manifest image set is not exactly the explicit release digest: {sorted(images)}"
                )
            return image
        if images != {ARCHIVAL_IMAGE}:
            raise ValueError(f"manifest image set is not exactly the archival digest: {sorted(images)}")
        return ARCHIVAL_IMAGE

    image = validate_wrapper_image(args.image, args.job_definition)
    table_modes = {
        is_tabulated_layer2_sub_wave(str(manifest.get("sub_wave"))) for manifest in manifests
    }
    if len(table_modes) != 1:
        raise ValueError("do not mix live-audit F2b and tabulated Layer-2/3 sub-waves in one launch")
    tabulated = next(iter(table_modes))
    has_patch_args = bool(args.patch_table_v2_s3_uri or args.patch_table_v2_sha256)
    if tabulated and not (args.patch_table_v2_s3_uri and args.patch_table_v2_sha256):
        raise ValueError("tabulated Layer-2/3 sub-waves require --patch-table-v2-s3-uri and --patch-table-v2-sha256")
    if not tabulated and has_patch_args:
        raise ValueError("PATCH_TABLE_V2_* arguments are forbidden for live-audit F2b")
    for manifest in manifests:
        sub_wave = str(manifest.get("sub_wave"))
        manifest_image = manifest_ecr_image(manifest)
        if manifest_image not in (None, ARCHIVAL_IMAGE, image):
            raise ValueError(
                f"{sub_wave}: manifest pins wrapper image {manifest_image} != explicit image {image}"
            )
        if tabulated:
            provenance = manifest.get("calibration_provenance") or {}
            manifest_sha = provenance.get("patch_table_v2_sha256")
            if manifest_sha and str(manifest_sha).lower() != str(args.patch_table_v2_sha256).lower():
                raise ValueError(
                    f"{sub_wave}: manifest PatchTableV2 sha256 {manifest_sha} != submission sha256 {args.patch_table_v2_sha256}"
                )
    return image


def resolve_timeout_seconds(spec: dict[str, Any], requested: int | None) -> int | None:
    min_timeout = spec.get("min_timeout_seconds")
    default_timeout = spec.get("default_timeout_seconds")
    effective = default_timeout if requested is None else requested
    if effective is None:
        return None
    if isinstance(effective, bool) or int(effective) < 60:
        raise ValueError(f"timeout_seconds must be an integer >= 60, got {effective!r}")
    effective_int = int(effective)
    if min_timeout is not None and effective_int < int(min_timeout):
        raise ValueError(
            f"CPU Batch timeout {effective_int}s is below the required {int(min_timeout)}s (6 h) floor"
        )
    return effective_int


def submit_sub_wave(
    batch: Any,
    s3: Any,
    manifest: dict[str, Any],
    *,
    wave: str,
    config_root: Path,
    launch_id: str,
    job_definition: str,
    dry_run: bool,
    retry_attempts: int | None,
    enable_checkpoints: bool,
    checkpoint_options: dict[str, str],
    manifest_path: str | None = None,
    image: str = ARCHIVAL_IMAGE,
    patch_table: dict[str, Any] | None = None,
    allow_patch_table_selftest: bool = False,
    expected_binary_sha256: str | None = None,
    timeout_seconds: int | None = None,
    allow_legacy_no_receipt_replay: bool = False,
    archival_tags: list[str] | tuple[str, ...] | None = None,
) -> dict[str, Any]:
    spec = wave_spec(wave)
    effective_timeout = resolve_timeout_seconds(spec, timeout_seconds)
    validate_receipt_image_eligibility(
        image,
        archival_tags=archival_tags,
        job_definition=job_definition,
        allow_legacy_no_receipt_replay=allow_legacy_no_receipt_replay,
    )
    validate_patch_table_image_compatibility(
        patch_table,
        image=image,
        archival_tags=archival_tags,
        job_definition=job_definition,
    )
    sub_wave = str(manifest["sub_wave"])
    layer2_contract = is_layer2_sub_wave(wave, sub_wave)
    tabulated = is_tabulated_layer2_sub_wave(sub_wave)
    if layer2_contract:
        if enable_checkpoints or checkpoint_options:
            raise ValueError(f"{sub_wave}: CHECKPOINT_S3_* is forbidden for Layer-2/3 runs")
        if str(spec["mpi_ranks"]) != "1":
            raise ValueError(f"{sub_wave}: Layer-2/3 runs require MPI_RANKS=1")
        if tabulated and patch_table is None:
            raise ValueError(f"{sub_wave}: locked PatchTableV2 submission variables are required")
        if not tabulated and patch_table is not None:
            raise ValueError(f"{sub_wave}: PATCH_TABLE_V2_* is forbidden for live-audit Layer-2")
    prelaunch = validate_wave_prelaunch(
        manifest,
        wave,
        config_root,
        skip_aws=True,
        manifest_path=manifest_path,
        production=not dry_run,
    )
    root = f"{spec['prefix']}/{str(manifest.get('upstream_git_sha'))[:8]}/{launch_id}/{sub_wave.lower()}"
    input_prefix = f"s3://{INPUT_BUCKET}/{root}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{root}/outputs"
    checkpoint_prefix = f"s3://{OUTPUT_BUCKET}/{root}/checkpoints" if enable_checkpoints else None
    if not dry_run:
        assert_s3_prefix_empty(s3, input_prefix, f"{sub_wave} input prefix")
        assert_s3_prefix_empty(s3, output_prefix, f"{sub_wave} output prefix")
        if checkpoint_prefix is not None:
            assert_s3_prefix_empty(s3, checkpoint_prefix, f"{sub_wave} checkpoint prefix")
    input_hashes: dict[str, str] = {}
    arm_ids: list[str] = []
    arm_seeds: dict[str, int | None] = {}
    for position, arm in enumerate(manifest["arms"]):
        if int(arm["index"]) != position:
            raise ValueError(f"{sub_wave}: manifest arm indexes are not contiguous array positions")
        arm_id = str(arm["arm_id"])
        config = load_arm_config(config_root, arm)
        if layer2_contract:
            validate_layer2_arm_config(config, sub_wave, arm_id)
        payload, payload_sha = render_input(config, str(arm["config_sha256"]), arm_id, wave)
        arm_ids.append(arm_id)
        raw_seed = config.get("seed")
        arm_seeds[str(position)] = (
            int(raw_seed) if isinstance(raw_seed, int) and not isinstance(raw_seed, bool) else None
        )
        input_hashes[str(position)] = payload_sha
        if not dry_run:
            put_text(s3, f"{input_prefix}/{position}/input.json", payload)
    if not dry_run:
        put_text(s3, f"{input_prefix}/manifest.json", strict_json(manifest))

    extra_environment: list[dict[str, str]] = []
    if layer2_contract:
        _repository, image_digest = parse_canonical_ecr_image(image)
        extra_environment.extend(
            [
                {"name": "GUTIBM_IMAGE_DIGEST", "value": image_digest},
                {"name": "GUTIBM_EXECUTION_SHA", "value": str(manifest.get("upstream_git_sha"))},
            ]
        )
        if tabulated and patch_table is not None:
            extra_environment.extend(
                [
                    {"name": "PATCH_TABLE_V2_S3_URI", "value": str(patch_table["source_uri"])},
                    {"name": "PATCH_TABLE_V2_SHA256", "value": str(patch_table["sha256"])},
                ]
            )
            if allow_patch_table_selftest and dry_run:
                extra_environment.append({"name": "PATCH_TABLE_V2_ALLOW_SELFTEST", "value": "1"})
    environment = batch_environment(
        spec,
        input_prefix,
        output_prefix,
        job_definition,
        checkpoint_prefix,
        checkpoint_options,
        extra_environment=extra_environment,
    )
    job_name = f"{spec['prefix']}-{sanitize_job_fragment(sub_wave)}-{sanitize_job_fragment(launch_id)}"[:128]
    record: dict[str, Any] = {
        "sub_wave": sub_wave,
        "array_size": len(arm_ids),
        "arm_ids": arm_ids,
        "arm_seeds": arm_seeds,
        "job_name": job_name,
        "job_queue": spec["queue"],
        "job_definition": job_definition,
        "input_prefix": input_prefix,
        "output_prefix": output_prefix,
        "checkpoint_prefix": checkpoint_prefix,
        "checkpointing_enabled": checkpoint_prefix is not None,
        "checkpoint_options": checkpoint_options if checkpoint_prefix is not None else {},
        "retry_attempts": retry_attempts,
        "timeout_seconds": effective_timeout,
        "completion_receipt_required": not allow_legacy_no_receipt_replay,
        "completion_receipt_policy": (
            RECEIPT_POLICY_LEGACY_ARCHIVAL
            if allow_legacy_no_receipt_replay
            else RECEIPT_POLICY_REQUIRED
        ),
        "expected_execution_backend": spec["backend"],
        "input_sha256": input_hashes,
        "manifest_sha256": sha256_text(strict_json(manifest)),
        "prelaunch": {
            "passed": bool(prelaunch.get("passed", prelaunch.get("valid", False))),
            "total_arms": prelaunch.get("total_arms"),
        },
    }
    if layer2_contract:
        record["artifact_contract"] = "gutibm_layer2_artifact_manifest.v1"
        record["wrapper_image"] = image
        record["manifest_declared_image"] = manifest_ecr_image(manifest)
        record["expected_binary_sha256"] = expected_binary_sha256 or LAYER2_WRAPPER_BINARY_SHA256
        record["execution_sha"] = str(manifest.get("upstream_git_sha"))
        record["tabulated_patch_table_v2"] = tabulated
        if patch_table is not None:
            record["patch_table_v2"] = dict(patch_table)
    if spec.get("backend_gate_policy"):
        record["backend_gate_policy"] = spec["backend_gate_policy"]
    if dry_run:
        record["submitted"] = False
        record["dry_run"] = True
        return record
    submit_kwargs: dict[str, Any] = {
        "jobName": job_name,
        "jobQueue": spec["queue"],
        "jobDefinition": job_definition,
        "arrayProperties": {"size": len(arm_ids)},
        "containerOverrides": {"environment": environment},
    }
    if retry_attempts is not None:
        submit_kwargs["retryStrategy"] = {"attempts": retry_attempts}
    if effective_timeout is not None:
        submit_kwargs["timeout"] = {"attemptDurationSeconds": effective_timeout}
    response = batch.submit_job(**submit_kwargs)
    record.update(
        {
            "submitted": True,
            "dry_run": False,
            "parent_job_id": response["jobId"],
            "submitted_at_epoch": int(time.time()),
        }
    )
    return record


def batch_environment(
    spec: dict[str, Any],
    input_prefix: str,
    output_prefix: str,
    job_definition: str,
    checkpoint_prefix: str | None,
    checkpoint_options: dict[str, str] | None = None,
    *,
    extra_environment: list[dict[str, str]] | None = None,
) -> list[dict[str, str]]:
    environment = [
        {"name": "INPUT_S3_PREFIX", "value": input_prefix},
        {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        {"name": "MPI_RANKS", "value": str(spec["mpi_ranks"])},
        {"name": "OMP_NUM_THREADS", "value": str(spec["omp_threads"])},
        {"name": "REQUIRE_GPU", "value": str(spec["require_gpu"])},
        {"name": "BATCH_JOB_QUEUE", "value": str(spec["queue"])},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
    ]
    if checkpoint_prefix is not None:
        environment.insert(2, {"name": "CHECKPOINT_S3_PREFIX", "value": checkpoint_prefix})
        for name, value in (checkpoint_options or {}).items():
            environment.append({"name": name, "value": value})
    environment.extend(extra_environment or [])
    return environment


def validated_checkpoint_options(args: argparse.Namespace) -> dict[str, str]:
    if not args.enable_checkpoints:
        return {}
    missing = []
    if args.restart_interval_steps is None:
        missing.append("--restart-interval-steps")
    if args.checkpoint_archive_interval_steps is None:
        missing.append("--checkpoint-archive-interval-steps")
    if missing:
        raise ValueError(f"checkpoint cadence must be explicit: missing {', '.join(missing)}")
    values = {
        "RESTART_INTERVAL_STEPS": args.restart_interval_steps,
        "CHECKPOINT_INTERVAL_SECONDS": args.checkpoint_interval_seconds,
        "CHECKPOINT_RETAIN_NEWEST_K": args.checkpoint_retain_newest_k,
        "CHECKPOINT_ARCHIVE_INTERVAL_STEPS": args.checkpoint_archive_interval_steps,
    }
    invalid = [name for name, value in values.items() if value is None or int(value) < 1]
    if invalid:
        raise ValueError(f"checkpoint cadence values must be positive: {invalid}")
    return {name: str(int(value)) for name, value in values.items()}


def validate_submit_request(args: argparse.Namespace) -> dict[str, str]:
    if not FULL_SHA_RE.fullmatch(args.execution_sha):
        raise ValueError("--execution-sha must be a full 40-hex Git SHA")
    if args.retry_attempts is not None and args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    if args.enable_checkpoints and args.wave != "f4":
        raise ValueError("--enable-checkpoints is only supported for the longer GPU Wave F4 contract")
    if args.no_aws_validation and not args.dry_run:
        raise ValueError("--no-aws-validation is only permitted with --dry-run")
    if args.patch_table_v2_allow_selftest and not args.dry_run:
        raise ValueError("--patch-table-v2-allow-selftest is forbidden for production submission")
    if args.expected_binary_sha256 and not SHA256_HEX_RE.fullmatch(args.expected_binary_sha256.lower()):
        raise ValueError("--expected-binary-sha256 must be 64 lowercase/uppercase hex characters")
    resolve_timeout_seconds(wave_spec(args.wave), getattr(args, "timeout_seconds", None))
    return validated_checkpoint_options(args)


def validated_launch_id(raw_launch_id: str | None) -> str:
    launch_id = raw_launch_id or datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    if not SAFE_LAUNCH_RE.fullmatch(launch_id):
        raise ValueError(f"unsafe launch id {launch_id!r}")
    return launch_id


def load_and_validate_manifests(args: argparse.Namespace) -> list[dict[str, Any]]:
    manifests = [load_json(path) for path in args.manifest]
    for manifest in manifests:
        validate_manifest_shape(manifest, args.wave, args.execution_sha)
    return manifests


def submission_aws_context(
    args: argparse.Namespace, spec: dict[str, Any], job_definition: str, image: str
) -> tuple[Any, Any, dict[str, Any], dict[str, Any], dict[str, Any]]:
    effective_timeout = resolve_timeout_seconds(spec, getattr(args, "timeout_seconds", None))
    if args.dry_run and args.no_aws_validation:
        offline_tags = ["release-v2.0.0-5cef4d36"] if image == ARCHIVAL_IMAGE else []
        archival = {"archival_tags": offline_tags, "mode": "skipped_for_offline_dry_run"}
        queue_record = {"queue": spec["queue"], "mode": "skipped_for_offline_dry_run"}
        jobdef_record = {
            "job_definition": job_definition,
            "effective_timeout_seconds": effective_timeout,
            "mode": "skipped_for_offline_dry_run",
        }
        return None, None, archival, queue_record, jobdef_record
    batch, s3, ecr = clients()
    archival = verify_archival_ecr_image(ecr, image)
    queue_record = validate_queue(batch, args.wave)
    jobdef_record = validate_job_definition(
        batch,
        args.wave,
        job_definition,
        image,
        submitted_timeout_seconds=effective_timeout,
    )
    return batch, s3, archival, queue_record, jobdef_record


def initial_launch_record(
    args: argparse.Namespace,
    launch_id: str,
    archival: dict[str, Any],
    queue_record: dict[str, Any],
    jobdef_record: dict[str, Any],
    image: str,
    *,
    receipt_capable: bool = True,
    receipt_capability_reason: str = "explicit_non_archival_image",
) -> dict[str, Any]:
    legacy_replay = bool(getattr(args, "allow_legacy_no_receipt_replay", False))
    return {
        "schema_version": "cycle8_batch_launch_record.v1",
        "created_at_utc": utc_now(),
        "wave": args.wave,
        "launch_id": launch_id,
        "execution_sha": args.execution_sha,
        "ecr_image": image,
        "ecr_archival_tags": archival.get("archival_tags", []),
        "completion_receipt_required": not legacy_replay,
        "completion_receipt_policy": (
            RECEIPT_POLICY_LEGACY_ARCHIVAL if legacy_replay else RECEIPT_POLICY_REQUIRED
        ),
        "image_receipt_capable": receipt_capable,
        "image_receipt_capability_reason": receipt_capability_reason,
        "queue_validation": queue_record,
        "job_definition_validation": jobdef_record,
        "checkpointing_enabled": bool(args.enable_checkpoints),
        "sub_waves": [],
    }


def submit_command(args: argparse.Namespace) -> dict[str, Any]:
    validate_launch_record_overwrite(args.record)
    checkpoint_options = validate_submit_request(args)
    launch_id = validated_launch_id(args.launch_id)
    spec = wave_spec(args.wave)
    job_definition = args.job_definition or str(spec["job_definition"])
    config_root = Path(args.config_root)
    manifests = load_and_validate_manifests(args)
    image = validate_submission_image_contract(args, manifests)
    allow_legacy = bool(getattr(args, "allow_legacy_no_receipt_replay", False))
    validate_receipt_image_eligibility(
        image,
        archival_tags=None,
        job_definition=job_definition,
        allow_legacy_no_receipt_replay=allow_legacy,
    )
    batch, s3, archival, queue_record, jobdef_record = submission_aws_context(
        args, spec, job_definition, image
    )
    archival_tags = archival.get("archival_tags", [])
    receipt_capable, capability_reason = validate_receipt_image_eligibility(
        image,
        archival_tags=archival_tags,
        job_definition=job_definition,
        allow_legacy_no_receipt_replay=allow_legacy,
    )
    patch_table = validate_patch_table_request(args, s3)
    validate_patch_table_image_compatibility(
        patch_table,
        image=image,
        archival_tags=archival_tags,
        job_definition=job_definition,
    )
    record = initial_launch_record(
        args,
        launch_id,
        archival,
        queue_record,
        jobdef_record,
        image,
        receipt_capable=receipt_capable,
        receipt_capability_reason=capability_reason,
    )
    for manifest_path, manifest in zip(args.manifest, manifests, strict=True):
        sub_record = submit_sub_wave(
            batch,
            s3,
            manifest,
            wave=args.wave,
            config_root=config_root,
            launch_id=launch_id,
            job_definition=job_definition,
            dry_run=args.dry_run,
            retry_attempts=args.retry_attempts,
            enable_checkpoints=args.enable_checkpoints,
            checkpoint_options=checkpoint_options,
            manifest_path=manifest_path,
            image=image,
            patch_table=patch_table,
            allow_patch_table_selftest=bool(args.patch_table_v2_allow_selftest),
            expected_binary_sha256=args.expected_binary_sha256,
            timeout_seconds=getattr(args, "timeout_seconds", None),
            allow_legacy_no_receipt_replay=allow_legacy,
            archival_tags=archival_tags,
        )
        record["sub_waves"].append(sub_record)
        write_json(args.record, record)
    write_json(args.record, record)
    return {
        "launch_id": launch_id,
        "wave": args.wave,
        "sub_waves": {item["sub_wave"]: item.get("parent_job_id") for item in record["sub_waves"]},
        "total_arms": sum(int(item["array_size"]) for item in record["sub_waves"]),
        "dry_run": args.dry_run,
    }

def validated_path_segment(value: Any, field: str) -> str:
    text = str(value)
    if not SAFE_PATH_SEGMENT_RE.fullmatch(text):
        raise ValueError(f"unsafe {field} path segment {text!r}")
    return text


def bounded_launch_sub_waves(launch: dict[str, Any]) -> list[dict[str, Any]]:
    sub_waves = launch.get("sub_waves", [])
    if not isinstance(sub_waves, list) or len(sub_waves) > MAX_BATCH_SUB_WAVES:
        raise ValueError(f"launch record sub_waves is not a bounded list of at most {MAX_BATCH_SUB_WAVES}")
    return sub_waves


def validated_array_size(value: Any, sub_wave: str) -> int:
    try:
        size = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{sub_wave}: array_size is not an integer") from exc
    if size < 0 or size > MAX_BATCH_ARRAY_SIZE:
        raise ValueError(f"{sub_wave}: array_size {size} outside supported bounds 0..{MAX_BATCH_ARRAY_SIZE}")
    return size


def scan_command(args: argparse.Namespace) -> dict[str, Any]:
    batch, _s3, _ecr = clients()
    launch = load_json(args.record)
    sub_waves: dict[str, Any] = {}
    terminal_failures: list[dict[str, Any]] = []
    for sub_record in bounded_launch_sub_waves(launch):
        sub_wave = str(sub_record["sub_wave"])
        parent = str(sub_record.get("parent_job_id", ""))
        if not parent:
            sub_waves[sub_wave] = {"parent_job_id": None, "error": "launch record has no parent_job_id"}
            continue
        children = list_array_children(batch, parent)
        jobs = describe_jobs(batch, children)
        counts = dict.fromkeys(STATUS_ORDER, 0)
        rows = []
        array_size = validated_array_size(sub_record["array_size"], sub_wave)
        for index in range(array_size):
            job_id = f"{parent}:{index}"
            job = jobs.get(job_id, {"jobId": job_id, "status": "MISSING"})
            status = str(job.get("status"))
            counts[status] = counts.get(status, 0) + 1
            row = {
                "index": index,
                "job_id": job_id,
                "status": status,
                "status_reason": job.get("statusReason"),
                "attempt_count": len(job.get("attempts", [])),
                "batch_run_ms": job_run_ms(job),
            }
            rows.append(row)
            if status == "FAILED":
                terminal_failures.append({"sub_wave": sub_wave, **row})
        sub_waves[sub_wave] = {
            "parent_job_id": parent,
            "array_size": array_size,
            "child_count": len(children),
            "status_counts": counts,
            "jobs": rows,
        }
    report = {
        "schema": "cycle8_batch_scan.v1",
        "created_at_utc": utc_now(),
        "launch_id": launch.get("launch_id"),
        "wave": launch.get("wave"),
        "sub_waves": sub_waves,
        "terminal_failure_count": len(terminal_failures),
        "terminal_failures": terminal_failures,
    }
    write_json(args.report, report)
    return {
        "launch_id": launch.get("launch_id"),
        "terminal_failure_count": len(terminal_failures),
        "status_counts": {
            wave: data.get("status_counts", {}) for wave, data in sub_waves.items()
        },
    }


def execution_metadata_failures(
    metadata: dict[str, Any], spec: dict[str, Any], job_definition: str, batch_job_id: str
) -> list[str]:
    expected = {
        "gpu_enabled": bool(spec["gpu_enabled"]),
        "omp_threads": str(spec["omp_threads"]),
        "mpi_ranks": str(spec["mpi_ranks"]),
        "hardware_queue": str(spec["queue"]),
        "job_definition": job_definition,
        "batch_job_id": batch_job_id,
    }
    failures = []
    for key, want in expected.items():
        if metadata.get(key) != want:
            failures.append(f"execution_metadata/{key}={metadata.get(key)!r} != {want!r}")
    backend = metadata.get("backend")
    if backend != spec["backend"]:
        failures.append(f"execution_metadata/backend={backend!r} != {spec['backend']!r}")
    if metadata.get("delivery_mode") != "delivery":
        failures.append(f"execution_metadata/delivery_mode={metadata.get('delivery_mode')!r} != 'delivery'")
    return failures


def repair_entries_by_index(
    paths: list[str] | None, launch: dict[str, Any]
) -> dict[tuple[str, int], list[dict[str, Any]]]:
    entries: dict[tuple[str, int], list[dict[str, Any]]] = {}
    for path in paths or []:
        record = load_json(path)
        if record.get("schema_version") != "cycle8_batch_repair_record.v1":
            raise ValueError(f"{path}: unsupported repair record schema")
        if record.get("launch_id") != launch.get("launch_id"):
            raise ValueError(f"{path}: repair record launch_id does not match collection launch")
        if record.get("wave") != launch.get("wave"):
            raise ValueError(f"{path}: repair record wave does not match collection launch")
        for repair in record.get("repairs", []):
            if not repair.get("submitted") or not repair.get("job_id"):
                continue
            key = (str(repair["sub_wave"]), int(repair["index"]))
            entries.setdefault(key, []).append(repair)
    for repairs in entries.values():
        repairs.sort(key=lambda item: int(item.get("repair_iteration", 0)))
    return entries


def bounded_arm_ids(sub_record: dict[str, Any], sub_wave: str) -> list[Any]:
    arm_ids = sub_record.get("arm_ids", [])
    if not isinstance(arm_ids, list) or len(arm_ids) > MAX_BATCH_ARRAY_SIZE:
        raise ValueError(f"{sub_wave}: arm_ids is not a bounded list")
    return arm_ids


def repairs_for_sub_wave(
    repair_entries: dict[tuple[str, int], list[dict[str, Any]]], sub_wave: str
) -> list[dict[str, Any]]:
    return [
        repair
        for (repair_wave, _index), entries in repair_entries.items()
        if repair_wave == sub_wave
        for repair in entries
    ]


def arm_output_uri(sub_record: dict[str, Any], repair: dict[str, Any] | None, index: int) -> str:
    if repair:
        return str(repair["output_uri"])
    return f"{str(sub_record['output_prefix']).rstrip('/')}/{index}/output.h5.gz"


def layer2_stem(output_uri: str) -> str:
    return output_uri.removesuffix(".gz").removesuffix(".h5")

def completion_receipt_uri(output_uri: str) -> str:
    parent, _sep, _leaf = output_uri.rpartition("/")
    if not parent or parent == "s3:/":
        raise ValueError(f"cannot derive completion receipt URI from {output_uri!r}")
    return f"{parent}/{COMPLETION_RECEIPT_NAME}"


def expected_arm_seed(
    sub_record: dict[str, Any], repair: dict[str, Any] | None, index: int
) -> int | None:
    if repair is not None:
        raw = repair.get("seed")
        if isinstance(raw, int) and not isinstance(raw, bool):
            return raw
    arm_seeds = sub_record.get("arm_seeds")
    if isinstance(arm_seeds, dict):
        raw = arm_seeds.get(str(index))
        if isinstance(raw, int) and not isinstance(raw, bool):
            return raw
    elif isinstance(arm_seeds, list) and index < len(arm_seeds):
        raw = arm_seeds[index]
        if isinstance(raw, int) and not isinstance(raw, bool):
            return raw
    return None


def _sibling_temp_path(target: Path, suffix: str) -> Path:
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=suffix, dir=str(target.parent))
    os.close(fd)
    return Path(name)


def download_layer1_output(
    s3: Any,
    uri: str,
    h5_path: Path,
    *,
    expected_output_sha256: str | None = None,
    expected_h5_sha256: str | None = None,
) -> dict[str, Any]:
    bucket, key = parse_s3_uri(uri)
    gz_path = _sibling_temp_path(h5_path, ".gz.download")
    tmp_h5_path = _sibling_temp_path(h5_path, ".tmp")
    try:
        s3.download_file(bucket, key, str(gz_path))
        gz_size = gz_path.stat().st_size
        gz_sha256 = sha256_file(gz_path)
        if gz_size <= 0:
            raise ValueError("downloaded output.h5.gz is empty (0 bytes)")
        if (
            expected_output_sha256 is not None
            and gz_sha256.lower() != expected_output_sha256.lower()
        ):
            raise ValueError(
                f"completion receipt output_sha256={expected_output_sha256.lower()} != downloaded {gz_sha256.lower()}"
            )
        with gzip.open(gz_path, "rb") as src, tmp_h5_path.open("wb") as dst:
            while chunk := src.read(1 << 20):
                dst.write(chunk)
        h5_size = tmp_h5_path.stat().st_size
        h5_sha256 = sha256_file(tmp_h5_path)
        if h5_size <= 0:
            raise ValueError("decompressed output.h5 is empty (0 bytes)")
        if (
            expected_h5_sha256 is not None
            and h5_sha256.lower() != expected_h5_sha256.lower()
        ):
            raise ValueError(
                f"completion receipt output_h5_sha256={expected_h5_sha256.lower()} != downloaded {h5_sha256.lower()}"
            )
        os.replace(tmp_h5_path, h5_path)
        return {
            "downloaded": True,
            "h5_path": str(h5_path),
            "output_s3_byte_size": int(gz_size),
            "output_s3_sha256": gz_sha256,
            "output_h5_byte_size": int(h5_size),
            "output_h5_sha256": h5_sha256,
            "sha256": h5_sha256,
        }
    finally:
        gz_path.unlink(missing_ok=True)
        tmp_h5_path.unlink(missing_ok=True)


def validate_completion_receipt(
    receipt: Any,
    *,
    expected_arm_id: str | None,
    expected_seed: int | None,
    expected_output_sha256: str | None,
    expected_byte_size: int | None,
    expected_h5_sha256: str | None = None,
    expected_h5_byte_size: int | None = None,
    expected_batch_job_id: str | None = None,
    require_batch_job_id: bool = False,
) -> list[str]:
    failures: list[str] = []
    if not isinstance(receipt, dict):
        return ["completion receipt is not a JSON object"]
    if receipt.get("schema") != COMPLETION_RECEIPT_SCHEMA:
        failures.append(
            f"completion receipt schema={receipt.get('schema')!r} != {COMPLETION_RECEIPT_SCHEMA!r}"
        )
    arm_id = receipt.get("arm_id")
    if not isinstance(arm_id, str) or not arm_id.strip():
        failures.append(f"completion receipt arm_id is missing or empty ({arm_id!r})")
    elif expected_arm_id is not None and arm_id != str(expected_arm_id):
        failures.append(f"completion receipt arm_id={arm_id!r} != {expected_arm_id!r}")

    seed = receipt.get("seed")
    if not isinstance(seed, int) or isinstance(seed, bool):
        failures.append(f"completion receipt seed is missing or non-integer ({seed!r})")
    elif expected_seed is not None and seed != int(expected_seed):
        failures.append(f"completion receipt seed={seed!r} != {expected_seed!r}")

    term_code = receipt.get("termination_reason_code")
    if not isinstance(term_code, int) or isinstance(term_code, bool) or term_code != 0:
        failures.append(f"completion receipt termination_reason_code={term_code!r} != 0")

    byte_size = receipt.get("byte_size")
    if not isinstance(byte_size, int) or isinstance(byte_size, bool) or byte_size <= 0:
        failures.append(f"completion receipt byte_size={byte_size!r} must be > 0")
    elif expected_byte_size is not None and byte_size != int(expected_byte_size):
        failures.append(
            f"completion receipt byte_size={byte_size} != downloaded {int(expected_byte_size)}"
        )

    output_sha = receipt.get("output_sha256")
    if not isinstance(output_sha, str) or not SHA256_HEX_RE.fullmatch(output_sha.lower()):
        failures.append(f"completion receipt output_sha256 is invalid ({output_sha!r})")
    elif expected_output_sha256 is not None and output_sha.lower() != expected_output_sha256.lower():
        failures.append(
            f"completion receipt output_sha256={output_sha.lower()} != downloaded {expected_output_sha256.lower()}"
        )

    if expected_h5_sha256 is not None and receipt.get("output_h5_sha256") is not None:
        receipt_h5_sha = str(receipt.get("output_h5_sha256")).lower()
        if receipt_h5_sha != expected_h5_sha256.lower():
            failures.append(
                f"completion receipt output_h5_sha256={receipt_h5_sha} != downloaded {expected_h5_sha256.lower()}"
            )

    if expected_h5_byte_size is not None and receipt.get("output_h5_byte_size") is not None:
        receipt_h5_size = receipt.get("output_h5_byte_size")
        if (
            not isinstance(receipt_h5_size, int)
            or isinstance(receipt_h5_size, bool)
            or receipt_h5_size <= 0
            or receipt_h5_size != int(expected_h5_byte_size)
        ):
            failures.append(
                f"completion receipt output_h5_byte_size={receipt_h5_size!r} != downloaded {int(expected_h5_byte_size)}"
            )

    if expected_batch_job_id is not None:
        if receipt.get("batch_job_id") is None:
            if require_batch_job_id:
                failures.append("completion receipt batch_job_id is missing")
        elif str(receipt.get("batch_job_id")) != str(expected_batch_job_id):
            failures.append(
                f"completion receipt batch_job_id={receipt.get('batch_job_id')!r} != {expected_batch_job_id!r}"
            )

    for step_field in ("final_step", "expected_steps"):
        step_val = receipt.get(step_field)
        if step_val is not None and (
            not isinstance(step_val, int) or isinstance(step_val, bool) or step_val < 0
        ):
            failures.append(f"completion receipt {step_field}={step_val!r} is invalid")

    return failures


def s3_download_object(s3: Any, uri: str, target: Path) -> dict[str, Any]:
    bucket, key = parse_s3_uri(uri)
    tmp_path = _sibling_temp_path(target, ".download")
    try:
        s3.download_file(bucket, key, str(tmp_path))
        digest = sha256_file(tmp_path)
        size = tmp_path.stat().st_size
        os.replace(tmp_path, target)
        return {
            "local_path": str(target),
            "sha256": digest,
            "size_bytes": size,
        }
    finally:
        tmp_path.unlink(missing_ok=True)


def positive_attempt(value: Any) -> str:
    text = str(value)
    if not re.fullmatch(r"[1-9]\d*", text):
        raise ValueError(f"invalid positive Batch attempt {value!r}")
    return text


def layer2_artifact_root(output_dir: Path, sub_wave: str, index: int) -> Path:
    return (
        output_dir
        / "layer2"
        / validated_path_segment(sub_wave.lower(), "sub_wave")
        / f"{index:03d}"
    )


def validate_layer2_execution_metadata(
    metadata: dict[str, Any],
    sub_record: dict[str, Any],
    index: int,
    job_id: str,
    attempt: str,
    *,
    repair: dict[str, Any] | None = None,
) -> list[str]:
    failures: list[str] = []
    if metadata.get("schema") != "gutibm_layer2_execution_metadata.v1":
        failures.append(f"execution metadata schema {metadata.get('schema')!r}")
    is_standalone_repair = repair is not None
    expected_job_def = str(
        (repair.get("job_definition") if repair else None) or sub_record.get("job_definition")
    )
    expected: dict[str, Any] = {
        "batch_job_id": job_id,
        "batch_attempt": attempt,
        "job_definition": expected_job_def,
        "hardware_queue": str(sub_record.get("job_queue")),
        "mpi_ranks": "1",
        "omp_threads": "1",
        "gpu_enabled": False,
        "backend": "host",
        "binary_sha256": str(
            (sub_record.get("collect_provenance_overrides") or {}).get("expected_binary_sha256")
            or sub_record.get("expected_binary_sha256")
            or LAYER2_WRAPPER_BINARY_SHA256
        ).lower(),
        "execution_sha": str(sub_record.get("execution_sha")),
        "exit_code": 0,
        "stop_reason": None,
    }
    if is_standalone_repair:
        if metadata.get("array_index") is not None:
            failures.append(
                f"standalone repair execution metadata array_index={metadata.get('array_index')!r} != None"
            )
        if str(repair.get("sub_wave")) != str(sub_record.get("sub_wave")):
            failures.append(
                f"repair record sub_wave={repair.get('sub_wave')!r} != {sub_record.get('sub_wave')!r}"
            )
        if int(repair.get("index", -1)) != index:
            failures.append(f"repair record index={repair.get('index')!r} != {index}")
        if str(repair.get("job_id")) != job_id:
            failures.append(f"repair record job_id={repair.get('job_id')!r} != {job_id!r}")
        expected_input_uri = repair.get("input_uri")
        actual_input_uri = metadata.get("input_uri")
        if expected_input_uri and actual_input_uri and str(actual_input_uri) != str(expected_input_uri):
            failures.append(
                f"execution metadata input_uri={actual_input_uri!r} != {expected_input_uri!r}"
            )
    else:
        expected["array_index"] = str(index)
    for key, want in expected.items():
        if metadata.get(key) != want:
            failures.append(f"execution metadata {key}={metadata.get(key)!r} != {want!r}")
    input_hashes = sub_record.get("input_sha256") or {}
    want_input = (repair.get("input_sha256") if repair else None) or input_hashes.get(str(index))
    if is_standalone_repair and not want_input:
        failures.append("standalone repair missing expected submitted input_sha256 binding")
    elif want_input and metadata.get("input_sha256") != want_input:
        failures.append(
            f"execution metadata input_sha256={metadata.get('input_sha256')!r} != {want_input!r}"
        )
    image = str(sub_record.get("wrapper_image") or "")
    if image:
        _repository, digest = parse_canonical_ecr_image(image)
        if metadata.get("image_digest") != digest:
            failures.append(f"execution metadata image_digest={metadata.get('image_digest')!r} != {digest!r}")
        expected_base = str(
            (sub_record.get("collect_provenance_overrides") or {}).get("expected_base_image") or ""
        )
        if expected_base:
            # Release-chain override: the promoted wrapper was retagged without
            # rebuilding, so it records the base reference it was built from
            # (a tag), not a digest-only ECR URI. Exact-equality against the
            # release receipt's recorded base reference is the fail-closed
            # check; the base binary itself is pinned by binary_sha256 above.
            if str(metadata.get("base_image") or "") != expected_base:
                failures.append(
                    f"execution metadata base_image={metadata.get('base_image')!r} != expected {expected_base!r}"
                )
        else:
            try:
                parse_canonical_ecr_image(str(metadata.get("base_image") or ""))
            except (TypeError, ValueError):
                failures.append(
                    f"execution metadata base_image={metadata.get('base_image')!r} is not a digest-only ECR image"
                )
    expected_patch = sub_record.get("patch_table_v2")
    actual_patch = metadata.get("patch_table_v2")
    if expected_patch is None:
        if actual_patch is not None:
            failures.append("execution metadata unexpectedly records a PatchTableV2 injection")
    else:
        if not isinstance(actual_patch, dict):
            failures.append("execution metadata missing PatchTableV2 provenance")
        else:
            for key in ("source_uri", "sha256", "schema_version", "format_version", "contract_id"):
                if actual_patch.get(key) != expected_patch.get(key):
                    failures.append(
                        f"execution metadata patch_table_v2/{key}={actual_patch.get(key)!r} != {expected_patch.get(key)!r}"
                    )
            tag = str(actual_patch.get("ecr_archival_tag", ""))
            if "selftest" in tag.lower() or "not_for_production" in tag.lower():
                failures.append("execution metadata records a self-test PatchTableV2")
    return failures


def validated_layer2_rows(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    rows = list(manifest.get("artifacts") or []) + list(manifest.get("execution_artifacts") or [])
    if len(rows) > 200:
        raise ValueError("Layer-2 manifest declares an unbounded artifact list")
    return [row for row in rows if isinstance(row, dict)]


def collect_layer2_arm_record(
    s3: Any,
    args: argparse.Namespace,
    output_dir: Path,
    sub_record: dict[str, Any],
    repair_entries: dict[tuple[str, int], list[dict[str, Any]]],
    jobs: dict[str, dict[str, Any]],
    arm_ids: list[Any],
    index: int,
) -> tuple[dict[str, Any], list[str]]:
    sub_wave = str(sub_record["sub_wave"])
    parent = str(sub_record.get("parent_job_id", ""))
    repairs = repair_entries.get((sub_wave, index), [])
    repair = repairs[-1] if repairs else None
    job_id = str(repair["job_id"]) if repair else f"{parent}:{index}"
    job = jobs.get(job_id, {"jobId": job_id, "status": "MISSING"})
    status = str(job.get("status"))
    output_uri = arm_output_uri(sub_record, repair, index)
    stem = layer2_stem(output_uri)
    final_manifest_uri = f"{stem}.layer2_manifest.json"
    receipt_uri = completion_receipt_uri(output_uri)
    exists, final_head = s3_exists(s3, final_manifest_uri)
    receipt_exists, receipt_head = s3_exists(s3, receipt_uri)
    artifact_root = layer2_artifact_root(output_dir, sub_wave, index)
    final_path = artifact_root / "output.layer2_manifest.json"
    receipt_path = artifact_root / COMPLETION_RECEIPT_NAME
    receipt_required = sub_record.get("completion_receipt_required") is not False
    expected_arm = arm_ids[index] if index < len(arm_ids) else None
    repair_arm = repair.get("arm_id") if repair else None
    if expected_arm is None and repair_arm is not None:
        expected_arm = repair_arm
    record: dict[str, Any] = {
        "sub_wave": sub_wave,
        "index": index,
        "arm_id": expected_arm,
        "batch_job_id": job_id,
        "batch_status": status,
        "batch_status_reason": job.get("statusReason"),
        "batch_run_ms": job_run_ms(job),
        "output_uri": output_uri,
        "output_object": None,
        "layer2_final_manifest_uri": final_manifest_uri,
        "layer2_final_manifest_object": final_head if exists else None,
        "layer2_artifact_root": str(artifact_root),
        "completion_receipt_required": receipt_required,
        "completion_receipt_policy": (
            RECEIPT_POLICY_REQUIRED if receipt_required else RECEIPT_POLICY_LEGACY_ARCHIVAL
        ),
        "completion_receipt_uri": receipt_uri,
        "completion_receipt_object": receipt_head if receipt_exists else None,
        "completion_receipt_valid": False,
        "completion_receipt_failures": [],
        "repair_job": repair,
        "repair_count": len(repairs),
        "downloaded": False,
    }
    failures: list[str] = []
    receipt_failures: list[str] = []
    if status != "SUCCEEDED":
        failures.append(f"{sub_wave}/{index}: Batch status {status}")
    if (
        repair is not None
        and repair_arm is not None
        and expected_arm is not None
        and str(repair_arm) != str(expected_arm)
    ):
        failures.append(
            f"{sub_wave}/{index}: repair record arm_id={repair_arm!r} != {expected_arm!r}"
        )
    if not receipt_exists and (receipt_required or repair is not None):
        msg = f"{sub_wave}/{index}: missing {COMPLETION_RECEIPT_NAME}"
        receipt_failures.append(msg)
        failures.append(msg)
    if not exists:
        failures.append(f"{sub_wave}/{index}: missing final layer2 manifest")
        record["completion_receipt_failures"] = receipt_failures
        return record, failures
    if args.status_only:
        record["completion_receipt_failures"] = receipt_failures
        return record, failures

    try:
        final_download = s3_download_object(s3, final_manifest_uri, final_path)
        manifest = json.loads(final_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        failures.append(f"{sub_wave}/{index}: final layer2 manifest download/parse failed: {exc}")
        return record, failures
    record["downloaded"] = True
    record["layer2_manifest_path"] = str(final_path)
    record["layer2_manifest_sha256"] = final_download["sha256"]

    def fail(message: str) -> None:
        failures.append(f"{sub_wave}/{index}: {message}")

    if manifest.get("schema") != "gutibm_layer2_artifact_manifest.v1":
        fail(f"final manifest schema {manifest.get('schema')!r}")
    if manifest.get("status") != "succeeded":
        fail(f"final manifest status {manifest.get('status')!r}")
    if manifest.get("exit_code") != 0:
        fail(f"final manifest exit_code {manifest.get('exit_code')!r}")
    if manifest.get("failures") not in ([], None):
        fail(f"final manifest contract failures {manifest.get('failures')!r}")
    expected_layer = "layer3" if sub_wave in WAVE_F3_LAUNCH_SUB_WAVES else "layer2"
    if manifest.get("layer") != expected_layer:
        fail(f"final manifest layer {manifest.get('layer')!r} != {expected_layer!r}")
    if manifest.get("batch_job_id") != job_id:
        fail(f"final manifest batch_job_id {manifest.get('batch_job_id')!r} != {job_id!r}")
    try:
        attempt = positive_attempt(manifest.get("attempt"))
    except ValueError as exc:
        fail(str(exc))
        return record, failures
    attempt_prefix = f"{stem}.layer2/attempt_{attempt}/"

    downloaded_rows: list[dict[str, Any]] = []
    seen_names: set[str] = set()
    metadata_path: Path | None = None
    try:
        artifact_rows = validated_layer2_rows(manifest)
    except ValueError as exc:
        fail(str(exc))
        artifact_rows = []
    for row in artifact_rows:
        name_value = row.get("name")
        uri_value = row.get("uri")
        if not name_value or not uri_value:
            fail(f"artifact row missing name/uri: {row!r}")
            continue
        try:
            name = validated_path_segment(name_value, "artifact name")
        except ValueError as exc:
            fail(str(exc))
            continue
        uri = str(uri_value)
        if not uri.startswith(attempt_prefix):
            fail(f"{name}: artifact uri is outside {attempt_prefix}")
            continue
        if PurePosixPath(uri).name != name:
            fail(f"{name}: artifact basename does not match uri {uri}")
            continue
        if name in seen_names:
            fail(f"{name}: duplicate artifact name")
            continue
        seen_names.add(name)
        required = bool(row.get("required", True))
        if row.get("present") is not True:
            if required:
                fail(f"{name}: required artifact absent ({row.get('absent_reason', 'missing')})")
            continue
        if row.get("problem"):
            fail(f"{name}: artifact problem {row.get('problem')!r}")
            continue
        if row.get("uploaded") is not True:
            fail(f"{name}: artifact upload was not committed")
            continue
        expected_sha = str(row.get("sha256", ""))
        if not SHA256_HEX_RE.fullmatch(expected_sha):
            fail(f"{name}: missing 64-hex declared SHA-256")
            continue
        local_path = artifact_root / f"attempt_{attempt}" / name
        try:
            download = s3_download_object(s3, uri, local_path)
        except Exception as exc:  # noqa: BLE001 - collection must report every failed object
            fail(f"{name}: artifact download failed: {exc}")
            continue
        if download["sha256"] != expected_sha:
            fail(f"{name}: SHA-256 {download['sha256']} != declared {expected_sha}")
        declared_size = row.get("size_bytes")
        if declared_size is not None and int(declared_size) != int(download["size_bytes"]):
            fail(f"{name}: size {download['size_bytes']} != declared {declared_size}")
        downloaded_rows.append({**row, **download})
        if name == "execution_metadata.json":
            metadata_path = local_path

    attempt_manifest_uri = f"{attempt_prefix}attempt_manifest.json"
    attempt_exists, _attempt_head = s3_exists(s3, attempt_manifest_uri)
    if not attempt_exists:
        fail("missing attempt-scoped attempt_manifest.json")
    else:
        try:
            attempt_download = s3_download_object(
                s3, attempt_manifest_uri, artifact_root / f"attempt_{attempt}" / "attempt_manifest.json"
            )
            if attempt_download["sha256"] != final_download["sha256"]:
                fail("attempt-scoped manifest SHA-256 differs from final manifest commit")
        except Exception as exc:  # noqa: BLE001
            fail(f"attempt-scoped manifest download failed: {exc}")

    if metadata_path is None:
        fail("missing execution_metadata.json execution artifact")
    else:
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            fail(f"execution_metadata.json parse failed: {exc}")
        else:
            for item in validate_layer2_execution_metadata(
                metadata, sub_record, index, job_id, attempt, repair=repair
            ):
                fail(item)
            record["execution_metadata"] = metadata

    expected_seed = expected_arm_seed(sub_record, repair, index)
    if expected_seed is None:
        effective_input_path = artifact_root / f"attempt_{attempt}" / "input.effective.json"
        if effective_input_path.is_file():
            try:
                effective_cfg = json.loads(effective_input_path.read_text(encoding="utf-8"))
                raw_seed = effective_cfg.get("seed") if isinstance(effective_cfg, dict) else None
                if isinstance(raw_seed, int) and not isinstance(raw_seed, bool):
                    expected_seed = raw_seed
            except (OSError, json.JSONDecodeError):
                pass

    if repair is not None:
        if expected_arm is None:
            fail("standalone repair missing expected arm_id binding")
        if expected_seed is None:
            fail("standalone repair missing expected seed binding")

    if receipt_exists:
        try:
            s3_download_object(s3, receipt_uri, receipt_path)
            receipt_payload = json.loads(receipt_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError, ValueError) as exc:
            msg = f"{sub_wave}/{index}: {COMPLETION_RECEIPT_NAME} download/parse failed: {exc}"
            receipt_failures.append(msg)
            failures.append(msg)
        else:
            record["completion_receipt"] = receipt_payload
            record["completion_receipt_path"] = str(receipt_path)
            for item in validate_completion_receipt(
                receipt_payload,
                expected_arm_id=str(expected_arm) if expected_arm is not None else None,
                expected_seed=expected_seed,
                expected_output_sha256=final_download["sha256"],
                expected_byte_size=int(final_download["size_bytes"]),
                expected_batch_job_id=job_id,
                require_batch_job_id=repair is not None,
            ):
                msg = f"{sub_wave}/{index}: {item}"
                receipt_failures.append(msg)
                failures.append(msg)

    record["completion_receipt_failures"] = receipt_failures
    record["completion_receipt_valid"] = (
        status == "SUCCEEDED"
        and record["downloaded"] is True
        and receipt_exists
        and not receipt_failures
    )
    record["layer2_artifacts"] = downloaded_rows
    record["layer2_artifact_count"] = len(downloaded_rows)
    record["layer2_provenance_failures"] = failures.copy()
    return record, failures


def collect_arm_record(
    s3: Any,
    args: argparse.Namespace,
    output_dir: Path,
    sub_record: dict[str, Any],
    repair_entries: dict[tuple[str, int], list[dict[str, Any]]],
    jobs: dict[str, dict[str, Any]],
    arm_ids: list[Any],
    index: int,
) -> tuple[dict[str, Any], list[str]]:
    sub_wave = str(sub_record["sub_wave"])
    parent = str(sub_record.get("parent_job_id", ""))
    repairs = repair_entries.get((sub_wave, index), [])
    repair = repairs[-1] if repairs else None
    job_id = str(repair["job_id"]) if repair else f"{parent}:{index}"
    job = jobs.get(job_id, {"jobId": job_id, "status": "MISSING"})
    status = str(job.get("status"))
    output_uri = arm_output_uri(sub_record, repair, index)
    if sub_record.get("artifact_contract") == "gutibm_layer2_artifact_manifest.v1":
        return collect_layer2_arm_record(
            s3, args, output_dir, sub_record, repair_entries, jobs, arm_ids, index
        )
    receipt_uri = completion_receipt_uri(output_uri)
    exists, output_head = s3_exists(s3, output_uri)
    receipt_exists, receipt_head = s3_exists(s3, receipt_uri)
    h5_path = (
        output_dir
        / "h5"
        / validated_path_segment(sub_wave.lower(), "sub_wave")
        / f"{index:03d}.h5"
    )
    receipt_path = (
        output_dir
        / "receipts"
        / validated_path_segment(sub_wave.lower(), "sub_wave")
        / f"{index:03d}.{COMPLETION_RECEIPT_NAME}"
    )
    receipt_required = sub_record.get("completion_receipt_required") is not False
    expected_arm = arm_ids[index] if index < len(arm_ids) else None
    download: dict[str, Any] = {"downloaded": False, "h5_path": str(h5_path)}
    failures: list[str] = []
    receipt_failures: list[str] = []
    if status != "SUCCEEDED":
        failures.append(f"{sub_wave}/{index}: Batch status {status}")
    if not exists:
        failures.append(f"{sub_wave}/{index}: missing output.h5.gz")
    if not receipt_exists and receipt_required:
        msg = f"{sub_wave}/{index}: missing {COMPLETION_RECEIPT_NAME}"
        receipt_failures.append(msg)
        failures.append(msg)

    receipt_payload: Any = None
    expected_gz_sha: str | None = None
    expected_h5_sha: str | None = None
    if receipt_exists and status == "SUCCEEDED" and not args.status_only:
        try:
            s3_download_object(s3, receipt_uri, receipt_path)
            receipt_payload = json.loads(receipt_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError, ValueError) as exc:
            msg = f"{sub_wave}/{index}: {COMPLETION_RECEIPT_NAME} download/parse failed: {exc}"
            receipt_failures.append(msg)
            failures.append(msg)
        else:
            if isinstance(receipt_payload, dict):
                raw_out_sha = receipt_payload.get("output_sha256")
                if isinstance(raw_out_sha, str) and SHA256_HEX_RE.fullmatch(raw_out_sha.lower()):
                    expected_gz_sha = raw_out_sha.lower()
                raw_h5_sha = receipt_payload.get("output_h5_sha256")
                if isinstance(raw_h5_sha, str) and SHA256_HEX_RE.fullmatch(raw_h5_sha.lower()):
                    expected_h5_sha = raw_h5_sha.lower()

    should_download = (
        exists
        and status == "SUCCEEDED"
        and not args.status_only
        and (not receipt_required or receipt_payload is not None)
    )
    if should_download:
        try:
            download = download_layer1_output(
                s3,
                output_uri,
                h5_path,
                expected_output_sha256=expected_gz_sha,
                expected_h5_sha256=expected_h5_sha,
            )
        except Exception as exc:  # noqa: BLE001 - collection must report corrupt/empty outputs fail-closed
            exc_text = str(exc)
            if exc_text.startswith("completion receipt "):
                msg = f"{sub_wave}/{index}: {exc_text}"
                receipt_failures.append(msg)
                failures.append(msg)
            else:
                failures.append(
                    f"{sub_wave}/{index}: output.h5.gz download/decompress failed: {exc}"
                )

    if receipt_payload is not None:
        expected_seed = expected_arm_seed(sub_record, repair, index)
        for item in validate_completion_receipt(
            receipt_payload,
            expected_arm_id=str(expected_arm) if expected_arm is not None else None,
            expected_seed=expected_seed,
            expected_output_sha256=download.get("output_s3_sha256"),
            expected_byte_size=download.get("output_s3_byte_size"),
            expected_h5_sha256=download.get("output_h5_sha256"),
            expected_h5_byte_size=download.get("output_h5_byte_size"),
            expected_batch_job_id=job_id,
            require_batch_job_id=repair is not None,
        ):
            msg = f"{sub_wave}/{index}: {item}"
            if msg not in receipt_failures:
                receipt_failures.append(msg)
            if msg not in failures:
                failures.append(msg)

    receipt_valid = (
        status == "SUCCEEDED"
        and download.get("downloaded") is True
        and receipt_exists
        and receipt_payload is not None
        and not receipt_failures
    )
    record: dict[str, Any] = {
        "sub_wave": sub_wave,
        "index": index,
        "arm_id": expected_arm,
        "batch_job_id": job_id,
        "batch_status": status,
        "batch_status_reason": job.get("statusReason"),
        "batch_run_ms": job_run_ms(job),
        "output_uri": output_uri,
        "output_object": output_head,
        "completion_receipt_required": receipt_required,
        "completion_receipt_policy": (
            RECEIPT_POLICY_REQUIRED if receipt_required else RECEIPT_POLICY_LEGACY_ARCHIVAL
        ),
        "completion_receipt_uri": receipt_uri,
        "completion_receipt_object": receipt_head if receipt_exists else None,
        "completion_receipt_valid": receipt_valid,
        "completion_receipt_failures": receipt_failures,
        "repair_job": repair,
        "repair_count": len(repairs),
        **download,
    }
    if receipt_payload is not None:
        record["completion_receipt"] = receipt_payload
        record["completion_receipt_path"] = str(receipt_path)
    return record, failures


def checkpoint_inventory_for_subwave(s3: Any, sub_record: dict[str, Any]) -> dict[str, Any]:
    if not sub_record.get("checkpoint_prefix"):
        return {"object_count": 0, "bytes": 0, "gib": 0.0}
    return s3_prefix_inventory(s3, str(sub_record["checkpoint_prefix"]))


def collect_sub_wave(
    batch: Any,
    s3: Any,
    args: argparse.Namespace,
    output_dir: Path,
    sub_record: dict[str, Any],
    repair_entries: dict[tuple[str, int], list[dict[str, Any]]],
) -> tuple[dict[str, Any], list[dict[str, Any]], list[str]]:
    sub_wave = str(sub_record["sub_wave"])
    parent = str(sub_record.get("parent_job_id", ""))
    children = list_array_children(batch, parent) if parent else []
    subwave_repairs = repairs_for_sub_wave(repair_entries, sub_wave)
    repair_job_ids = [str(repair["job_id"]) for repair in subwave_repairs]
    jobs = describe_jobs(batch, children + repair_job_ids)
    counts = dict.fromkeys(STATUS_ORDER, 0)
    array_size = validated_array_size(sub_record["array_size"], sub_wave)
    arm_ids = bounded_arm_ids(sub_record, sub_wave)
    rows = []
    failures = []
    for index in range(array_size):
        record, arm_failures = collect_arm_record(
            s3, args, output_dir, sub_record, repair_entries, jobs, arm_ids, index
        )
        counts[record["batch_status"]] = counts.get(record["batch_status"], 0) + 1
        rows.append(record)
        failures.extend(arm_failures)
    summary = {
        "parent_job_id": parent,
        "array_size": array_size,
        "child_count": len(children),
        "status_counts": counts,
        "outputs_present": sum(
            1 for row in rows if row.get("output_object") or row.get("layer2_final_manifest_object")
        ),
        "receipts_present": sum(1 for row in rows if row.get("completion_receipt_object")),
        "receipts_valid": sum(1 for row in rows if row.get("completion_receipt_valid") is True),
        "runtime": runtime_inventory(rows),
        "checkpoints": checkpoint_inventory_for_subwave(s3, sub_record),
    }
    return summary, rows, failures


def collect_records(args: argparse.Namespace) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    batch, s3, _ecr = clients()
    launch = load_json(args.record)
    wave = str(launch.get("wave") or args.wave)
    spec = wave_spec(wave)
    output_dir = prepare_output_directory(args.output_dir)
    repair_entries = repair_entries_by_index(list(args.repair_record or []), launch)
    all_records: list[dict[str, Any]] = []
    failures: list[str] = []
    summaries: dict[str, Any] = {}
    overrides: dict[str, str] = {}
    if getattr(args, "expected_binary_sha256", None):
        overrides["expected_binary_sha256"] = str(args.expected_binary_sha256).lower()
    if getattr(args, "expected_base_image", None):
        overrides["expected_base_image"] = str(args.expected_base_image)
    if overrides:
        # Layer-1 output.h5 execution metadata carries no binary_sha256 or
        # base_image fields, so an override requested for a non-Layer-2
        # sub-wave would be silently unverifiable; refuse it fail-closed.
        for sub in launch.get("sub_waves", []):
            if not is_layer2_sub_wave(str(launch.get("wave") or wave), str(sub.get("sub_wave"))):
                raise ValueError(
                    "collect-time provenance overrides require the Layer-2 artifact contract; "
                    f"sub-wave {sub.get('sub_wave')!r} is Layer-1 and its output.h5 metadata "
                    "cannot be checked against the requested pins"
                )
        # Collect-time provenance intent repair: the overrides are applied to
        # in-memory copies only and disclosed in the collection JSON; the
        # launch record on disk is never rewritten.
        for sub in launch.get("sub_waves", []):
            sub["collect_provenance_overrides"] = dict(overrides)
    launch_receipt_required = launch.get("completion_receipt_required") is not False
    for sub_record in bounded_launch_sub_waves(launch):
        if "completion_receipt_required" not in sub_record and not launch_receipt_required:
            sub_record = {
                **sub_record,
                "completion_receipt_required": False,
                "completion_receipt_policy": launch.get(
                    "completion_receipt_policy", RECEIPT_POLICY_LEGACY_ARCHIVAL
                ),
            }
        summary, rows, subwave_failures = collect_sub_wave(
            batch, s3, args, output_dir, sub_record, repair_entries
        )
        summaries[str(sub_record["sub_wave"])] = summary
        all_records.extend(rows)
        failures.extend(subwave_failures)
    return (
        {
            "launch": launch,
            "spec": spec,
            "sub_wave_summaries": summaries,
            "failures": failures,
        },
        all_records,
    )

def validate_collected_hdf5(
    records: list[dict[str, Any]], spec: dict[str, Any], launch: dict[str, Any], failures: list[str]
) -> int:
    valid_count = 0
    for record in records:
        if not record.get("downloaded"):
            continue
        receipt_ok = (
            record.get("completion_receipt_valid") is True
            or record.get("completion_receipt_required") is False
        )
        if record.get("layer2_final_manifest_uri"):
            if (
                record.get("batch_status") == "SUCCEEDED"
                and receipt_ok
                and not record.get("completion_receipt_failures")
                and not record.get("layer2_provenance_failures")
            ):
                valid_count += 1
            continue
        h5_path = Path(str(record["h5_path"]))
        record["output_h5_sha256"] = sha256_file(h5_path)
        metadata = read_execution_metadata(h5_path)
        record["execution_metadata"] = metadata
        sub_record = next(
            (
                item
                for item in launch.get("sub_waves", [])
                if item.get("sub_wave") == record.get("sub_wave")
            ),
            {},
        )
        expected_spec = dict(spec)
        if sub_record.get("expected_execution_backend"):
            expected_spec["backend"] = str(sub_record["expected_execution_backend"])
        job_definition = str(sub_record.get("job_definition", ""))
        meta_failures = execution_metadata_failures(
            metadata, expected_spec, job_definition, str(record["batch_job_id"])
        )
        if meta_failures:
            record["execution_metadata_failures"] = meta_failures
            failures.extend(f"{record['arm_id']}: {failure}" for failure in meta_failures)
        integrity = inspect_arm_hdf5(h5_path)
        record["scientific_integrity"] = integrity
        if integrity.get("failures"):
            failures.extend(f"{record['arm_id']}: {failure}" for failure in integrity["failures"])
        if (
            record.get("batch_status") == "SUCCEEDED"
            and receipt_ok
            and not record.get("completion_receipt_failures")
            and not meta_failures
            and not integrity.get("failures")
        ):
            valid_count += 1
    return valid_count


def _recovery_reasons_for_record(record: dict[str, Any], *, status_only: bool) -> list[str]:
    batch_status = str(record.get("batch_status") or "")
    if batch_status not in TERMINAL_BATCH_STATUSES:
        return []
    reasons: list[str] = []
    if batch_status == "FAILED":
        reasons.append("batch_status=FAILED")
    if not (record.get("output_object") or record.get("layer2_final_manifest_object")):
        reasons.append("missing_output")
    receipt_required = record.get("completion_receipt_required") is not False
    if receipt_required and not record.get("completion_receipt_object"):
        reasons.append("missing_completion_receipt")
    if record.get("completion_receipt_failures"):
        reasons.append("invalid_completion_receipt")
    if not status_only:
        if record.get("downloaded") is not True:
            reasons.append("not_downloaded")
        if (
            receipt_required
            and record.get("completion_receipt_valid") is not True
            and "invalid_completion_receipt" not in reasons
            and "missing_completion_receipt" not in reasons
        ):
            reasons.append("unverified_completion_receipt")
        if record.get("execution_metadata_failures"):
            reasons.append("execution_metadata_failure")
        if record.get("layer2_provenance_failures"):
            reasons.append("layer2_provenance_failure")
        if (record.get("scientific_integrity") or {}).get("failures"):
            reasons.append("scientific_integrity_failure")
    return reasons


def collect_command(args: argparse.Namespace) -> dict[str, Any]:
    if getattr(args, "status_only", False) and getattr(args, "require_complete", False):
        raise ValueError(
            "--status-only cannot be combined with --require-complete: "
            "status-only mode records unverified S3 object presence inventory only "
            "and does not validate COMPLETION_RECEIPT.json or output integrity"
        )
    context, records = collect_records(args)
    failures = list(context["failures"])
    valid_count = 0
    if not args.status_only:
        valid_count = validate_collected_hdf5(
            records, context["spec"], context["launch"], failures
        )
    recovery_candidates: list[dict[str, Any]] = []
    in_progress_arms: list[dict[str, Any]] = []
    for record in records:
        batch_status = str(record.get("batch_status") or "")
        is_in_progress = batch_status in ACTIVE_BATCH_STATUSES
        record["in_progress"] = is_in_progress
        if is_in_progress:
            record["needs_recovery"] = False
            record["recovery_reasons"] = []
            in_progress_arms.append(
                {
                    "sub_wave": record.get("sub_wave"),
                    "index": record.get("index"),
                    "arm_id": record.get("arm_id"),
                    "batch_job_id": record.get("batch_job_id"),
                    "batch_status": batch_status,
                }
            )
            continue
        reasons = _recovery_reasons_for_record(record, status_only=bool(args.status_only))
        record["needs_recovery"] = bool(reasons)
        record["recovery_reasons"] = reasons
        if reasons:
            recovery_candidates.append(
                {
                    "sub_wave": record.get("sub_wave"),
                    "index": record.get("index"),
                    "arm_id": record.get("arm_id"),
                    "batch_job_id": record.get("batch_job_id"),
                    "batch_status": batch_status,
                    "completion_receipt_valid": bool(record.get("completion_receipt_valid")),
                    "reasons": reasons,
                }
            )
    collection_mode = "status_only_inventory" if args.status_only else "full_verified"
    verified_complete = False if args.status_only else (not failures)
    collection: dict[str, Any] = {
        "schema": "cycle8_batch_collection.v1",
        "created_at_utc": utc_now(),
        "launch_id": context["launch"].get("launch_id"),
        "wave": context["launch"].get("wave"),
        "collection_mode": collection_mode,
        "verified_complete": verified_complete,
        "complete": verified_complete,
        "failure_count": len(failures),
        "failures": failures,
        "readout_valid_arm_count": valid_count,
        "in_progress_arm_count": len(in_progress_arms),
        "in_progress_arms": in_progress_arms,
        "recovery_candidate_count": len(recovery_candidates),
        "recovery_candidates": recovery_candidates,
        "sub_wave_summaries": context["sub_wave_summaries"],
        "records": records,
    }
    if args.status_only:
        collection["status_only_inventory"] = {
            "unverified_presence_only": True,
            "total_arms": len(records),
            "succeeded_arms": sum(1 for r in records if r.get("batch_status") == "SUCCEEDED"),
            "in_progress_arms": len(in_progress_arms),
            "outputs_present": sum(
                1 for r in records if r.get("output_object") or r.get("layer2_final_manifest_object")
            ),
            "receipts_present": sum(1 for r in records if r.get("completion_receipt_object")),
            "receipts_verified": 0,
            "all_batch_succeeded": bool(records)
            and all(r.get("batch_status") == "SUCCEEDED" for r in records),
            "all_outputs_present": bool(records)
            and all(
                bool(r.get("output_object") or r.get("layer2_final_manifest_object"))
                for r in records
            ),
            "all_receipts_present": bool(records)
            and all(
                bool(r.get("completion_receipt_object"))
                or r.get("completion_receipt_required") is False
                for r in records
            ),
        }
    override_blocks = [
        dict(sub["collect_provenance_overrides"])
        for sub in context["launch"].get("sub_waves", [])
        if sub.get("collect_provenance_overrides")
    ]
    if args.status_only:
        # Status-only collection runs no metadata validation; publishing the
        # pins there would claim a check that never ran.
        override_blocks = []
    if override_blocks:
        # Disclosure: the exact collect-time provenance pins that replaced the
        # launch record's expectations, so reviewers can tell what was checked.
        collection["collect_provenance_overrides"] = override_blocks[0]
    output_path = Path(args.output_dir) / "CYCLE8_COLLECTION.json"
    write_json(output_path, collection)
    summary_result: dict[str, Any] = {
        "launch_id": context["launch"].get("launch_id"),
        "collection_mode": collection_mode,
        "verified_complete": verified_complete,
        "complete": verified_complete,
        "failure_count": collection["failure_count"],
        "readout_valid_arm_count": valid_count,
        "in_progress_arm_count": len(in_progress_arms),
        "recovery_candidate_count": len(recovery_candidates),
    }
    if args.status_only:
        summary_result["status_only_inventory"] = collection["status_only_inventory"]
    return summary_result


def readout_canary_command(args: argparse.Namespace) -> dict[str, Any]:
    collection_path = Path(args.collection)
    collection = load_json(collection_path)
    records = collection.get("records", [])
    expected = int(args.expected_arms)
    failures = []
    succeeded = [r for r in records if r.get("batch_status") == "SUCCEEDED"]
    valid = [
        r
        for r in succeeded
        if r.get("downloaded") is True
        and (
            r.get("completion_receipt_valid") is True
            or r.get("completion_receipt_required") is False
        )
        and not r.get("completion_receipt_failures")
        and not r.get("execution_metadata_failures")
        and not r.get("layer2_provenance_failures")
        and not (r.get("scientific_integrity") or {}).get("failures")
    ]
    if len(succeeded) != expected:
        failures.append(f"succeeded={len(succeeded)} != expected={expected}")
    if len(valid) != expected:
        failures.append(f"readout_valid={len(valid)} != expected={expected}")
    layer1_valid = [r for r in valid if not r.get("layer2_final_manifest_uri")]
    termination_codes = sorted(
        {
            int((r.get("scientific_integrity") or {}).get("termination_reason_code", -1))
            for r in layer1_valid
        }
    )
    final_totals = [
        int((r.get("scientific_integrity") or {}).get("final_n_total", 0)) for r in layer1_valid
    ]
    zero_population = sum(1 for value in final_totals if value == 0)
    if termination_codes and termination_codes != [0]:
        failures.append(f"termination_reason_code values are not all zero: {termination_codes}")
    runtime_hours = sum(float(r.get("batch_run_ms") or 0) for r in records) / 3_600_000.0
    readout = {
        "schema": "cycle8_canary_readout.v1",
        "created_at_utc": utc_now(),
        "collection": str(collection_path),
        "expected_arms": expected,
        "succeeded_arms": len(succeeded),
        "readout_valid_arms": len(valid),
        "zero_final_population_arms": zero_population,
        "termination_reason_codes": termination_codes,
        "measured_instance_hours": runtime_hours,
        "passed": not failures,
        "failures": failures,
        "final_population": {
            "min": min(final_totals, default=0),
            "max": max(final_totals, default=0),
            "zero_count": zero_population,
        },
    }
    write_json(args.report, readout)
    return readout


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    submit = subparsers.add_parser("submit", help="validate and optionally submit immutable Batch arrays")
    submit.add_argument("--wave", choices=sorted(WAVE_SPECS), required=True)
    submit.add_argument("--manifest", action="append", required=True)
    submit.add_argument("--config-root", required=True)
    submit.add_argument("--job-definition")
    submit.add_argument("--image", help="explicit wrapper image digest required for Layer-2/3 waves")
    submit.add_argument("--patch-table-v2-s3-uri")
    submit.add_argument("--patch-table-v2-sha256")
    submit.add_argument(
        "--patch-table-v2-local-copy",
        help="trusted local byte-for-byte copy used for offline dry-run lock validation",
    )
    submit.add_argument("--patch-table-v2-allow-selftest", action="store_true")
    submit.add_argument(
        "--expected-binary-sha256",
        help="64-hex gut_ibm binary SHA-256 expected inside the wrapper image; defaults to the pinned v2.0 wrapper binary",
    )
    submit.add_argument("--execution-sha", default=EXECUTION_SHA)
    submit.add_argument("--launch-id")
    submit.add_argument("--record", required=True)
    submit.add_argument("--retry-attempts", type=int)
    submit.add_argument(
        "--timeout-seconds",
        type=int,
        default=None,
        help=f"Batch attempt timeout override in seconds (CPU waves default to and require >= {MIN_CPU_JOB_TIMEOUT_SECONDS}s)",
    )
    submit.add_argument("--enable-checkpoints", action="store_true", help="F4-only Spot checkpoint/resume contract")
    submit.add_argument("--restart-interval-steps", type=int)
    submit.add_argument("--checkpoint-interval-seconds", type=int, default=300)
    submit.add_argument("--checkpoint-retain-newest-k", type=int, default=2)
    submit.add_argument("--checkpoint-archive-interval-steps", type=int)
    submit.add_argument(
        "--allow-legacy-no-receipt-replay",
        action="store_true",
        help="explicitly allow archival/legacy pre-receipt image replay without COMPLETION_RECEIPT.json enforcement",
    )
    submit.add_argument("--dry-run", action="store_true")
    submit.add_argument("--no-aws-validation", action="store_true", help="offline validation only; never use for submission")
    scan = subparsers.add_parser("scan", help="scan Batch child statuses without mutation")
    scan.add_argument("--record", required=True)
    scan.add_argument("--report", required=True)
    collect = subparsers.add_parser("collect", help="download and validate output.h5 artifacts")
    collect.add_argument("--record", required=True)
    collect.add_argument("--repair-record", action="append", default=[])
    collect.add_argument("--wave", choices=sorted(WAVE_SPECS))
    collect.add_argument("--output-dir", required=True)
    collect.add_argument("--status-only", action="store_true")
    collect.add_argument("--require-complete", action="store_true")
    collect.add_argument(
        "--expected-binary-sha256",
        default=None,
        help="collect-time provenance override for the executed binary pin (disclosed in the collection JSON)",
    )
    collect.add_argument(
        "--expected-base-image",
        default=None,
        help="collect-time override requiring exact base_image equality instead of digest-only form",
    )
    readout = subparsers.add_parser("readout-canary", help="evaluate collected canary completion")
    readout.add_argument("--collection", required=True)
    readout.add_argument("--expected-arms", type=int, required=True)
    readout.add_argument("--report", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "submit":
        result = submit_command(args)
    elif args.command == "scan":
        result = scan_command(args)
    elif args.command == "collect":
        result = collect_command(args)
    elif args.command == "readout-canary":
        result = readout_canary_command(args)
    else:
        raise ValueError(f"unsupported command {args.command}")
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if (
        args.command == "collect"
        and getattr(args, "require_complete", False)
        and not result.get("verified_complete", False)
    ):
        return 2
    if args.command == "readout-canary" and not result.get("passed", False):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
