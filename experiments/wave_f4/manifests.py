"""GPU Batch manifest generation and fail-closed archival ECR validation for Wave F4."""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import write_text_file

from wave_f4 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    DEFAULT_BIO_DT_S,
    DRY_RUN_COMPARATOR_TAG,
    EXCLUDED_LITERATURE,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_GPU_ARMS_PER_WAVE,
    MAX_GPU_HOURS_PER_WAVE,
    TIER1_LABEL,
    TIER2_LABEL,
    WAVE_F4B_SUB_WAVES,
)
from wave_f4.configs import (
    DNASE_DAMAGE_TREATMENTS,
    F4A_DEFAULT_SEEDS,
    F4B_DEFAULT_SEEDS,
    VIVO_HORIZON_S,
    WaveF4ArmSpec,
    build_f4a_configs,
    build_f4b_sub_wave_configs,
    resolve_bio_dt,
    validate_comparator_selection_record,
    validate_wave_f4_config,
)

MANIFEST_SCHEMA_VERSION = "wave_f4_gpu_batch_manifest.v1"
GPU_SPOT_QUEUE = "gutibm-gpu-campaign"
GPU_INSTANCE_TYPE = "g5.2xlarge"
GPU_VCPUS = 8
GPUS_PER_JOB = 1
GPU_PACKED_CONCURRENCY = 2
GPU_SPOT_USD_PER_HOUR = 0.42

# Measured PR #547 (human vivo median 1163.681 s) & PR #540 (murine vivo mean 120.88 s)
HUMAN_VIVO_10D_GPU_HOURS_PER_ARM = 1163.681 / 3600.0
MURINE_VIVO_10D_GPU_HOURS_PER_ARM = 120.88 / 3600.0

# Split quarantine pattern so quarantined literals never appear verbatim in source
_Q_T_HEAD, _Q_T_TAIL = "3", "139272"
_Q_P_HEAD, _Q_P_TAIL = "1", "9"
_QUARANTINED_LITERAL_RE = re.compile(
    rf"{_Q_T_HEAD}\.{_Q_T_TAIL}e-?0?8|{_Q_P_HEAD}\.{_Q_P_TAIL}e-?0?7",
    re.IGNORECASE,
)


def sanitize_for_json(value: Any) -> Any:
    """Recursively replace non-finite floats with None for strict RFC-8259 JSON."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: sanitize_for_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [sanitize_for_json(v) for v in value]
    return value


def dumps_strict_json(payload: Any, *, indent: int = 2) -> str:
    """Serialize payload as strict RFC-8259 JSON (forbidding NaN/Infinity)."""
    return json.dumps(sanitize_for_json(payload), indent=indent, sort_keys=True, allow_nan=False) + "\n"


def assert_no_quarantined_constants(payload_text: str, *, context: str) -> None:
    """Fail closed if any quarantined Track C literal appears in serialized payloads."""
    match = _QUARANTINED_LITERAL_RE.search(payload_text)
    if match is not None:
        raise ValueError(
            f"{context}: detected quarantined constant literal {match.group(0)!r}"
        )


def estimate_gpu_hours(arms: list[WaveF4ArmSpec], bio_dt_s: float) -> float:
    """Estimate g5.2xlarge GPU-hours from PR #547 human & PR #540 murine vivo benchmarks."""
    dt_scale = 60.0 / float(bio_dt_s)
    total = 0.0
    for arm in arms:
        horizon_scale = float(arm.config.get("total_time", VIVO_HORIZON_S)) / VIVO_HORIZON_S
        unit_h = (
            MURINE_VIVO_10D_GPU_HOURS_PER_ARM
            if arm.community == "murine_monoxenic"
            else HUMAN_VIVO_10D_GPU_HOURS_PER_ARM
        )
        total += unit_h * horizon_scale * dt_scale
    return round(total, 3)


def verify_manifest_ecr_image(
    image: str | None,
    *,
    ecr: Any | None = None,
    skip_aws: bool = False,
) -> dict[str, Any]:
    """Validate ECR image references fail-closed via ``gut_ibm_tools.ecr_guard``."""
    if skip_aws and image is None:
        return {
            "verified": False,
            "mode": "skipped_aws_no_image",
            "image": None,
            "archival_tags": [],
        }
    if not image:
        raise ValueError("Non-dry-run Wave F4 manifest requires a canonical ECR image@sha256 URI")

    if ecr is not None:
        info = verify_archival_ecr_image(ecr, image)
        return {
            "verified": True,
            "mode": "live_ecr_verified",
            "image": info["image"],
            "repository": info["repository"],
            "digest": info["digest"],
            "archival_tags": list(info["archival_tags"]),
        }

    if not skip_aws:
        raise ValueError(
            "Live ECR client is required to verify archival tags when skip_aws=False"
        )

    repository, digest = parse_canonical_ecr_image(image)
    return {
        "verified": False,
        "mode": "offline_canonical_format_only",
        "image": image,
        "repository": repository,
        "digest": digest,
        "archival_tags": [],
    }


def _assemble_arm_entries(
    arms: list[WaveF4ArmSpec],
    *,
    wave_label: str,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    entries: list[dict[str, Any]] = []
    group_counts: dict[str, int] = {}
    for index, arm in enumerate(arms):
        if arm.treatment in EXCLUDED_POSITIVE_CONTROLS or arm.arm_id in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(f"Excluded positive control cannot enter Wave F4 manifest: {arm.arm_id!r}")
        expect_dnase = arm.treatment in DNASE_DAMAGE_TREATMENTS
        validate_wave_f4_config(
            arm.config,
            context=f"Wave F4 {wave_label} {arm.arm_id}",
            expect_dnase_damage=expect_dnase,
        )
        serialized = dumps_strict_json(arm.config)
        assert_no_quarantined_constants(serialized, context=arm.arm_id)
        sha256 = hashlib.sha256(serialized.encode("utf-8")).hexdigest()
        rel_path = f"{arm.sub_wave.lower()}/{arm.arm_id}.json"
        group_counts[arm.group_id] = group_counts.get(arm.group_id, 0) + 1
        entries.append(
            {
                "index": index,
                "arm_id": arm.arm_id,
                "stage": arm.stage,
                "sub_wave": arm.sub_wave,
                "group_id": arm.group_id,
                "treatment": arm.treatment,
                "community": arm.community,
                "producer_state": arm.producer_state,
                "b12_label": arm.b12_label,
                "seed": arm.seed,
                "tier": arm.tier,
                "relative_config_path": rel_path,
                "config_sha256": sha256,
                "metadata": dict(arm.metadata),
            }
        )
    return entries, group_counts


def build_f4a_manifest(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4A_DEFAULT_SEEDS,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
    enforce_gpu_hour_cap: bool = True,
) -> tuple[dict[str, Any], list[WaveF4ArmSpec]]:
    """Build and fail-closed validate the Stage F4a Tier-1 GPU manifest."""
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms = build_f4a_configs(
        bio_dt_s=dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        seeds=seeds,
    )
    if len(arms) > MAX_GPU_ARMS_PER_WAVE:
        raise ValueError(f"Wave F4a exceeds GPU arm cap {MAX_GPU_ARMS_PER_WAVE}: got {len(arms)}")

    est_gpu_h = estimate_gpu_hours(arms, dt_s)
    if enforce_gpu_hour_cap and est_gpu_h > MAX_GPU_HOURS_PER_WAVE:
        raise ValueError(
            f"Wave F4a estimated {est_gpu_h:.3f} GPU-h exceeds cap {MAX_GPU_HOURS_PER_WAVE:.1f} GPU-h"
        )

    ecr_record = verify_manifest_ecr_image(image, ecr=ecr, skip_aws=skip_aws)
    arm_entries, group_counts = _assemble_arm_entries(arms, wave_label="F4a")

    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "campaign": "cycle8_wave_f4_prophage_comparator_gpu",
        "stage": "F4a",
        "sub_wave": "F4a",
        "statistical_tier": TIER1_LABEL,
        "barred_from_manuscript_null_or_interaction_claims": True,
        "cancelled_core_v2_backfill_prohibited": True,
        "max_gpu_arms_per_wave": MAX_GPU_ARMS_PER_WAVE,
        "max_gpu_hours_per_wave": MAX_GPU_HOURS_PER_WAVE,
        "total_arms": len(arm_entries),
        "replicates_per_cell": len(seeds),
        "group_arm_counts": group_counts,
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "compute": {
            "job_queue": GPU_SPOT_QUEUE,
            "instance_type": GPU_INSTANCE_TYPE,
            "vcpus": GPU_VCPUS,
            "gpus_per_job": GPUS_PER_JOB,
            "packed_concurrency": GPU_PACKED_CONCURRENCY,
            "estimated_gpu_hours": est_gpu_h,
            "estimated_wall_hours_at_2x_gpu": round(est_gpu_h / GPU_PACKED_CONCURRENCY, 3),
            "spot_usd_per_gpu_hour": GPU_SPOT_USD_PER_HOUR,
            "estimated_spot_cost_usd": round(est_gpu_h * GPU_SPOT_USD_PER_HOUR, 2),
        },
        "ecr_image": ecr_record,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_controls_and_literature": dict(EXCLUDED_LITERATURE),
        "upstream_git_sha": upstream_git_sha,
        "arms": arm_entries,
    }
    return manifest, arms


def build_f4b_manifest(
    sub_wave: str,
    *,
    comparator_selection: dict[str, Any],
    allow_dry_run_comparator: bool = False,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4B_DEFAULT_SEEDS,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
    enforce_gpu_hour_cap: bool = True,
) -> tuple[dict[str, Any], list[WaveF4ArmSpec]]:
    """Build and fail-closed validate one bounded Stage F4b Tier-2 confirmatory GPU manifest."""
    if sub_wave not in WAVE_F4B_SUB_WAVES:
        raise ValueError(f"Unknown Wave F4b sub_wave {sub_wave!r}; expected one of {WAVE_F4B_SUB_WAVES}")

    comp = validate_comparator_selection_record(
        comparator_selection,
        allow_dry_run=allow_dry_run_comparator,
    )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms = build_f4b_sub_wave_configs(
        sub_wave,
        comparator_selection=comparator_selection,
        allow_dry_run_comparator=allow_dry_run_comparator,
        bio_dt_s=dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        seeds=seeds,
    )
    if len(arms) > MAX_GPU_ARMS_PER_WAVE:
        raise ValueError(f"Wave {sub_wave} exceeds GPU arm cap {MAX_GPU_ARMS_PER_WAVE}: got {len(arms)}")

    est_gpu_h = estimate_gpu_hours(arms, dt_s)
    if enforce_gpu_hour_cap and est_gpu_h > MAX_GPU_HOURS_PER_WAVE:
        raise ValueError(
            f"Wave {sub_wave} estimated {est_gpu_h:.3f} GPU-h exceeds cap {MAX_GPU_HOURS_PER_WAVE:.1f} GPU-h"
        )

    ecr_record = verify_manifest_ecr_image(image, ecr=ecr, skip_aws=skip_aws)
    arm_entries, group_counts = _assemble_arm_entries(arms, wave_label=sub_wave)

    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "campaign": "cycle8_wave_f4_prophage_comparator_gpu",
        "stage": "F4b",
        "sub_wave": sub_wave,
        "statistical_tier": TIER2_LABEL,
        "barred_from_manuscript_null_or_interaction_claims": False,
        "cancelled_core_v2_backfill_prohibited": True,
        "production_tag": DRY_RUN_COMPARATOR_TAG if comp["is_dry_run"] else "PRODUCTION_SIGNED_F4A",
        "comparator_selection": {
            "status": comparator_selection.get("status"),
            "production_tag": comp["production_tag"],
            "comparator_gate_passed": True,
            "selection_sha256": comparator_selection.get("selection_sha256"),
            "selected_comparator": {
                "candidate_id": comp["candidate_id"],
                "plasmid": comp["plasmid"],
                "cole1_pI": comp["cole1_pI"],
                "cole1_retardation": comp["cole1_retardation"],
                "cole1_burst_size": comp["cole1_burst_size"],
                "competitor_survival_fraction": comp["competitor_survival_fraction"],
                "day5_lysogen_retention_median": comp["day5_lysogen_retention_median"],
            },
        },
        "max_gpu_arms_per_wave": MAX_GPU_ARMS_PER_WAVE,
        "max_gpu_hours_per_wave": MAX_GPU_HOURS_PER_WAVE,
        "total_arms": len(arm_entries),
        "replicates_per_cell": len(seeds),
        "group_arm_counts": group_counts,
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "compute": {
            "job_queue": GPU_SPOT_QUEUE,
            "instance_type": GPU_INSTANCE_TYPE,
            "vcpus": GPU_VCPUS,
            "gpus_per_job": GPUS_PER_JOB,
            "packed_concurrency": GPU_PACKED_CONCURRENCY,
            "estimated_gpu_hours": est_gpu_h,
            "estimated_wall_hours_at_2x_gpu": round(est_gpu_h / GPU_PACKED_CONCURRENCY, 3),
            "spot_usd_per_gpu_hour": GPU_SPOT_USD_PER_HOUR,
            "estimated_spot_cost_usd": round(est_gpu_h * GPU_SPOT_USD_PER_HOUR, 2),
        },
        "ecr_image": ecr_record,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_controls_and_literature": dict(EXCLUDED_LITERATURE),
        "upstream_git_sha": upstream_git_sha,
        "arms": arm_entries,
    }
    return manifest, arms


def write_f4a_manifest(
    output_dir: str | Path,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4A_DEFAULT_SEEDS,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
    enforce_gpu_hour_cap: bool = True,
) -> dict[str, Any]:
    """Write Stage F4a per-arm configs and GPU Batch manifest to ``output_dir``."""
    base = Path(output_dir)
    manifest, arms = build_f4a_manifest(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        seeds=seeds,
        image=image,
        ecr=ecr,
        skip_aws=skip_aws,
        upstream_git_sha=upstream_git_sha,
        enforce_gpu_hour_cap=enforce_gpu_hour_cap,
    )
    for arm, entry in zip(arms, manifest["arms"], strict=True):
        write_text_file(base / entry["relative_config_path"], dumps_strict_json(arm.config), allow_external=True)

    manifest_name = "manifest_f4a.json"
    manifest_text = dumps_strict_json(manifest)
    assert_no_quarantined_constants(manifest_text, context=manifest_name)
    write_text_file(base / manifest_name, manifest_text, allow_external=True)
    return {
        "stage": "F4a",
        "manifest_file": manifest_name,
        "manifest_sha256": hashlib.sha256(manifest_text.encode("utf-8")).hexdigest(),
        "total_arms": manifest["total_arms"],
        "statistical_tier": manifest["statistical_tier"],
        "bio_dt_s": manifest["bio_dt_s"],
        "pending_wave_f0_lock": manifest["pending_wave_f0_lock"],
        "estimated_gpu_hours": manifest["compute"]["estimated_gpu_hours"],
        "biosafety_scope_boundaries": dict(manifest["biosafety_scope_boundaries"]),
    }


def write_f4b_manifests(
    output_dir: str | Path,
    *,
    comparator_selection: dict[str, Any],
    sub_waves: tuple[str, ...] = WAVE_F4B_SUB_WAVES,
    allow_dry_run_comparator: bool = False,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4B_DEFAULT_SEEDS,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
    enforce_gpu_hour_cap: bool = True,
) -> dict[str, Any]:
    """Write bounded Stage F4b per-arm configs and GPU Batch manifests to ``output_dir``."""
    base = Path(output_dir)
    index_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0
    production_tag = "PRODUCTION_SIGNED_F4A"

    for sub_wave in sub_waves:
        manifest, arms = build_f4b_manifest(
            sub_wave,
            comparator_selection=comparator_selection,
            allow_dry_run_comparator=allow_dry_run_comparator,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
            seeds=seeds,
            image=image,
            ecr=ecr,
            skip_aws=skip_aws,
            upstream_git_sha=upstream_git_sha,
            enforce_gpu_hour_cap=enforce_gpu_hour_cap,
        )
        production_tag = str(manifest["production_tag"])
        for arm, entry in zip(arms, manifest["arms"], strict=True):
            write_text_file(
                base / entry["relative_config_path"],
                dumps_strict_json(arm.config),
                allow_external=True,
            )
        manifest_name = f"manifest_{sub_wave.lower()}.json"
        manifest_text = dumps_strict_json(manifest)
        assert_no_quarantined_constants(manifest_text, context=manifest_name)
        write_text_file(base / manifest_name, manifest_text, allow_external=True)
        total_arms += manifest["total_arms"]
        index_entries[sub_wave] = {
            "manifest_file": manifest_name,
            "manifest_sha256": hashlib.sha256(manifest_text.encode("utf-8")).hexdigest(),
            "total_arms": manifest["total_arms"],
            "estimated_gpu_hours": manifest["compute"]["estimated_gpu_hours"],
            "production_tag": production_tag,
        }

    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    summary = {
        "schema_version": "wave_f4b_manifest_index.v1",
        "stage": "F4b",
        "statistical_tier": TIER2_LABEL,
        "production_tag": production_tag,
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "max_gpu_arms_per_wave": MAX_GPU_ARMS_PER_WAVE,
        "max_gpu_hours_per_wave": MAX_GPU_HOURS_PER_WAVE,
        "total_arms": total_arms,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "sub_waves": index_entries,
    }
    write_text_file(base / "wave_f4b_index.json", dumps_strict_json(summary), allow_external=True)
    return summary
