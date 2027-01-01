"""Bounded CPU-Spot Batch manifest generation and archival ECR guard for Wave F2."""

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

from campaign_numerics import validate_campaign_numerics
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import write_text_file

from wave_f2 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    CANONICAL_OXYGEN_PRESET_HASH,
    DEFAULT_BIO_DT_S,
    MAX_ARMS_PER_SUB_WAVE,
    OFF_SANDBOX_CZI_PSF_SCOPE,
    WAVE_F2_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)
from wave_f2.configs import (
    F2B_UNIFORM_Z_SLAB_FRACTION,
    WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    TUnitPatchInjection,
    WaveF2ArmSpec,
    assert_strict_cpp_config_keys,
    build_f2a_adaptive_escalation_batches,
    build_wave_f2_sub_wave,
    load_ptv2_campaign_module,
    resolve_bio_dt,
    validate_f2c_pure_tabulated_config,
)

MANIFEST_SCHEMA_VERSION = "wave_f2_batch_manifest.v1"
INDEX_SCHEMA_VERSION = "wave_f2_manifest_index.v1"
ESCALATION_INDEX_SCHEMA_VERSION = "wave_f2_adaptive_escalation_index.v1"

CPU_SPOT_QUEUE = "gutibm-cpu-spot"
CPU_SPOT_INSTANCE_TYPE = "c6i.large"
CPU_SPOT_VCPUS = 2
CPU_SPOT_MEMORY_MB = 3500
CPU_SPOT_JOB_DEFINITION = "gutibm-release-cpu-40da7e09:1"
BATCH_RETRY_ATTEMPTS = 3
SPOT_FALLBACK_USD_PER_INSTANCE_HOUR = 0.034
ESTIMATED_HOURS_PER_24H_ARM = 0.055  # conservative Layer-1/2 CPU-Spot upper bound

ESCALATION_SUB_WAVE_RE = re.compile(r"^F2a_escalation_batch_[0-9]{2,}$")

# Construct quarantine regex dynamically so quarantined literals never appear verbatim.
_QT_A, _QT_B = "3", "139272"
_QP_A, _QP_B = "1", "9"
_QUARANTINED_LITERAL_RE = re.compile(
    f"{_QT_A}\\.{_QT_B}e-?0?8|{_QP_A}\\.{_QP_B}e-?0?7",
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
    return (
        json.dumps(
            sanitize_for_json(payload),
            indent=indent,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    )


def assert_no_quarantined_constants(payload_text: str, *, context: str) -> None:
    """Fail closed if any quarantined constant literal appears in serialized text."""
    match = _QUARANTINED_LITERAL_RE.search(payload_text)
    if match is not None:
        raise ValueError(
            f"{context}: detected quarantined constant literal {match.group(0)!r}"
        )


def assert_no_deprecated_mucus_accessibility(cfg: dict[str, Any], *, context: str) -> None:
    """Fail closed if deprecated ``mucus_accessibility`` appears anywhere in a config."""
    for key in ("mucus_accessibility", "layer2.mucus_accessibility", "layer3.mucus_accessibility"):
        if key in cfg:
            raise ValueError(f"{context}: deprecated key {key!r} is prohibited under INTERFACES_V2")
    for section_name in ("layer2", "layer3"):
        section = cfg.get(section_name)
        if isinstance(section, dict) and "mucus_accessibility" in section:
            raise ValueError(
                f"{context}: deprecated {section_name}.mucus_accessibility is prohibited; "
                "use decoupled C^1 (inner_penetration, outer_retention)"
            )


def _estimate_cpu_hours(arms: list[WaveF2ArmSpec], bio_dt_s: float) -> float:
    dt_factor = 60.0 / float(bio_dt_s)
    total_24h_equiv = sum(float(arm.config["total_time"]) / 86400.0 for arm in arms)
    return round(total_24h_equiv * ESTIMATED_HOURS_PER_24H_ARM * dt_factor, 3)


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
        raise ValueError("Non-dry-run Wave F2 manifest requires a canonical ECR image@sha256 URI")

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


def _assemble_manifest_from_arms(
    sub_wave: str,
    arms: list[WaveF2ArmSpec],
    *,
    dt_s: float,
    pending_lock: bool,
    t_unit_injection: TUnitPatchInjection | None,
    image: str | None,
    ecr: Any | None,
    skip_aws: bool,
    upstream_git_sha: str | None,
) -> dict[str, Any]:
    if not arms:
        raise ValueError(f"Sub-wave {sub_wave} produced zero arms")
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} exceeds fractional ceiling {MAX_ARMS_PER_SUB_WAVE}: got {len(arms)}"
        )

    ecr_record = verify_manifest_ecr_image(image, ecr=ecr, skip_aws=skip_aws)
    arm_entries: list[dict[str, Any]] = []
    block_counts: dict[str, int] = {}

    for index, arm in enumerate(arms):
        assert_strict_cpp_config_keys(arm.config, context=f"Wave F2 {sub_wave} {arm.arm_id}")
        if sub_wave == WAVE_F2C_SUB_WAVE:
            validate_f2c_pure_tabulated_config(
                arm.config, context=f"Wave F2 {sub_wave} {arm.arm_id}"
            )
        else:
            validate_campaign_numerics(arm.config, f"Wave F2 {sub_wave} {arm.arm_id}")
        assert_no_deprecated_mucus_accessibility(arm.config, context=arm.arm_id)
        serialized = dumps_strict_json(arm.config)
        assert_no_quarantined_constants(serialized, context=arm.arm_id)
        sha256 = hashlib.sha256(serialized.encode("utf-8")).hexdigest()
        rel_path = f"{sub_wave.lower()}/{arm.arm_id}.json"
        block_counts[arm.block] = block_counts.get(arm.block, 0) + 1
        arm_entries.append(
            {
                "index": index,
                "arm_id": arm.arm_id,
                "block": arm.block,
                "treatment": arm.treatment,
                "seed": arm.seed,
                "tier": arm.tier,
                "relative_config_path": rel_path,
                "config_sha256": sha256,
                "metadata": dict(arm.metadata),
            }
        )

    t_unit_prov: dict[str, Any] | None = None
    if t_unit_injection is not None:
        t_unit_prov = {
            "t_unit_patch_mol_m3": t_unit_injection.value_mol_m3,
            "source_status": t_unit_injection.source_status,
            "schema_v2_status": t_unit_injection.schema_v2_status,
            "source_path": t_unit_injection.source_path,
            "source_sha256": t_unit_injection.source_sha256,
        }

    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "campaign": "cycle8_wave_f2_patchtable_spat_b4",
        "sub_wave": sub_wave,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": len(arm_entries),
        "block_arm_counts": block_counts,
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
        "t_unit_patch_provenance": t_unit_prov,
        "compute": {
            "job_queue": CPU_SPOT_QUEUE,
            "job_definition": CPU_SPOT_JOB_DEFINITION,
            "instance_type": CPU_SPOT_INSTANCE_TYPE,
            "vcpus": CPU_SPOT_VCPUS,
            "memory_mb": CPU_SPOT_MEMORY_MB,
            "batch_retry_attempts": BATCH_RETRY_ATTEMPTS,
            "checkpoint_s3_prefix_policy": "omit_no_checkpoint_resume",
            "estimated_cpu_hours": _estimate_cpu_hours(arms, dt_s),
            "spot_cost_fallback_usd_per_instance_hour": SPOT_FALLBACK_USD_PER_INSTANCE_HOUR,
            "estimated_spot_cost_usd": round(
                _estimate_cpu_hours(arms, dt_s) * SPOT_FALLBACK_USD_PER_INSTANCE_HOUR,
                6,
            ),
        },
        "ecr_image": ecr_record,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "upstream_git_sha": upstream_git_sha,
        "arms": arm_entries,
    }
    if sub_wave in {WAVE_F2B_SUB_WAVE, WAVE_F2B_UNIFORM_Z_SUB_WAVE}:
        manifest["off_sandbox_czi_psf_scope"] = dict(OFF_SANDBOX_CZI_PSF_SCOPE)
        manifest["cpp_lean_snapshot_writer_wiring_required"] = False
        manifest["cpp_lean_snapshot_writer_prerequisite"] = (
            "Completed: MucusSegment::init() validates layer2.lean_snapshot_* keys and "
            "MucusSegment::run() invokes gutibm::write_lean_microscopy_snapshot() "
            "(src/layer2/segment_microscopy_io.cpp) directly."
        )
    if sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE:
        manifest["uniform_z_inoculation_control"] = {
            "enabled": True,
            "inoculation_mode": "uniform_z_150um",
            "live_immigration_z_slab_fraction": F2B_UNIFORM_Z_SLAB_FRACTION,
            "mucus_slab_depth_um": 150.0,
            "n_paired_seeds": len({arm.seed for arm in arms}),
            "conditions": sorted({arm.treatment for arm in arms}),
        }

    manifest_text = dumps_strict_json(manifest)
    assert_no_quarantined_constants(manifest_text, context=f"manifest:{sub_wave}")
    return manifest


def build_sub_wave_manifest(
    sub_wave: str,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> tuple[dict[str, Any], list[WaveF2ArmSpec]]:
    """Build and fail-closed validate one bounded Wave F2 Batch submission manifest."""
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms = build_wave_f2_sub_wave(
        sub_wave,
        bio_dt_s=dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        t_unit_injection=t_unit_injection,
    )
    manifest = _assemble_manifest_from_arms(
        sub_wave,
        arms,
        dt_s=dt_s,
        pending_lock=pending_lock,
        t_unit_injection=t_unit_injection,
        image=image,
        ecr=ecr,
        skip_aws=skip_aws,
        upstream_git_sha=upstream_git_sha,
    )
    return manifest, arms


def write_wave_f2_manifests(
    output_dir: str | Path,
    *,
    sub_waves: tuple[str, ...] = WAVE_F2_SUB_WAVES,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Write per-arm configs and bounded sub-wave Batch manifests to ``output_dir``."""
    base = Path(output_dir)
    index_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0

    for sub_wave in sub_waves:
        manifest, arms = build_sub_wave_manifest(
            sub_wave,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
            t_unit_injection=t_unit_injection,
            image=image,
            ecr=ecr,
            skip_aws=skip_aws,
            upstream_git_sha=upstream_git_sha,
        )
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
        manifest_sha = hashlib.sha256(manifest_text.encode("utf-8")).hexdigest()
        total_arms += manifest["total_arms"]
        index_entries[sub_wave] = {
            "manifest_file": manifest_name,
            "manifest_sha256": manifest_sha,
            "total_arms": manifest["total_arms"],
            "block_arm_counts": manifest["block_arm_counts"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
        }

    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    summary: dict[str, Any] = {
        "schema_version": INDEX_SCHEMA_VERSION,
        "campaign": "cycle8_wave_f2_patchtable_spat_b4",
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": total_arms,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "sub_waves": index_entries,
    }
    write_text_file(
        base / "wave_f2_index.json",
        dumps_strict_json(summary),
        allow_external=True,
    )
    return summary


def write_adaptive_escalation_manifests(
    output_dir: str | Path,
    *,
    knot_cv_map: dict[tuple[str, str, float], float] | None = None,
    results_dir: str | Path | None = None,
    existing_n_by_knot: dict[tuple[str, str, float], int] | None = None,
    existing_seeds_by_knot: dict[tuple[str, str, float], set[int]] | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Generate deterministic ``<= 150``-arm adaptive escalation Batch manifests.

    ``t_unit_injection`` is required whenever colicin-kernel escalation jobs
    are emitted (their normalization contract fails closed without it) and is
    harmless otherwise.
    """
    if knot_cv_map is None and results_dir is None:
        raise ValueError("Provide either knot_cv_map or results_dir for adaptive escalation")

    if results_dir is not None:
        mod = load_ptv2_campaign_module()
        demo_groups, val_groups, col_groups, _, _ = mod._load_calibration_records(
            Path(results_dir)
        )
        demo_cv, demo_seeds = mod._knot_cv_and_seeds(demo_groups)
        val_cv, val_seeds = mod._knot_cv_and_seeds(val_groups)
        resolved_cv_map = {**demo_cv, **val_cv}
        resolved_seeds_map: dict[tuple[str, str, float], set[int]] | None = {
            **demo_seeds,
            **val_seeds,
        }
        col_cv, col_seeds = mod._colicin_knot_cv_and_seeds(col_groups)
    else:
        col_cv, col_seeds = None, None
        resolved_cv_map = dict(knot_cv_map or {})
        resolved_seeds_map = existing_seeds_by_knot

    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    batches = build_f2a_adaptive_escalation_batches(
        resolved_cv_map,
        existing_n_by_knot=existing_n_by_knot,
        existing_seeds_by_knot=resolved_seeds_map,
        colicin_cv_map=col_cv,
        colicin_seeds_by_knot=col_seeds,
        t_unit_injection=t_unit_injection,
        bio_dt_s=dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )

    base = Path(output_dir)
    sub_wave_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0
    for sub_wave, arms in batches.items():
        manifest = _assemble_manifest_from_arms(
            sub_wave,
            arms,
            dt_s=dt_s,
            pending_lock=pending_lock,
            t_unit_injection=None,
            image=image,
            ecr=ecr,
            skip_aws=skip_aws,
            upstream_git_sha=upstream_git_sha,
        )
        for arm, entry in zip(arms, manifest["arms"], strict=True):
            write_text_file(
                base / entry["relative_config_path"],
                dumps_strict_json(arm.config),
                allow_external=True,
            )
        manifest_name = f"manifest_{sub_wave.lower()}.json"
        manifest_text = dumps_strict_json(manifest)
        write_text_file(base / manifest_name, manifest_text, allow_external=True)
        total_arms += manifest["total_arms"]
        sub_wave_entries[sub_wave] = {
            "manifest_file": manifest_name,
            "manifest_sha256": hashlib.sha256(manifest_text.encode("utf-8")).hexdigest(),
            "total_arms": manifest["total_arms"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
        }

    triggered_knots = [
        {"stratum": k[0], "oxygen_regime": k[1], "supply_mult": k[2], "cv": round(v, 6)}
        for k, v in sorted(resolved_cv_map.items())
        if v > 0.21
    ]
    summary: dict[str, Any] = {
        "schema_version": ESCALATION_INDEX_SCHEMA_VERSION,
        "bio_dt_s": dt_s,
        "pending_wave_f0_lock": pending_lock,
        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "n_triggered_knots": len(triggered_knots),
        "triggered_knots": triggered_knots,
        "total_escalation_arms": total_arms,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "sub_waves": sub_wave_entries,
    }
    write_text_file(
        base / "wave_f2_adaptive_escalation_index.json",
        dumps_strict_json(summary),
        allow_external=True,
    )
    return summary


def write_f2b_uniform_z_control_manifest(
    output_dir: str | Path,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Write the 40-arm F2b_uniform_z_control manifest and arm configs (ADV-049)."""
    return write_wave_f2_manifests(
        output_dir,
        sub_waves=(WAVE_F2B_UNIFORM_Z_SUB_WAVE,),
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        image=image,
        ecr=ecr,
        skip_aws=skip_aws,
        upstream_git_sha=upstream_git_sha,
    )


def write_f2a_colicin_robustness_90_manifest(
    output_dir: str | Path,
    *,
    t_unit_injection: TUnitPatchInjection,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Write the 90-arm F2a_colicin_robustness_90 manifest and arm configs (ADV-051)."""
    return write_wave_f2_manifests(
        output_dir,
        sub_waves=(WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,),
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        t_unit_injection=t_unit_injection,
        image=image,
        ecr=ecr,
        skip_aws=skip_aws,
        upstream_git_sha=upstream_git_sha,
    )
