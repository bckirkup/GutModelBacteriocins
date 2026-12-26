"""Bounded sub-wave Batch manifest builder, provenance loaders & ECR guard for Wave F3."""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path
from types import MappingProxyType
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import validate_campaign_numerics
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

from wave_f3 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    DEFAULT_BIO_DT_S,
    DEFAULT_LHS_DRAWS,
    EXCLUDED_LITERATURE,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_BIO_DT_S,
    WAVE_F3_SUB_WAVES,
)
from wave_f3.configs import (
    BENCHMARK_PARTITION_SPECS,
    DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    TRAIN_CALIBRATION_BENCHMARKS,
    CalibrationProvenance,
    WaveF3ArmSpec,
    assert_no_per_benchmark_overrides,
    build_wave_f3_sub_wave,
    validate_bio_dt,
)

MANIFEST_SCHEMA_VERSION = "wave_f3_batch_manifest.v1"
INDEX_SCHEMA_VERSION = "wave_f3_manifest_index.v1"
CPU_SPOT_QUEUE = "gutibm-cpu-spot"
CPU_SPOT_INSTANCE_TYPE = "c6i.large"
CPU_SPOT_VCPUS = 2
CPU_SPOT_MEMORY_MB = 3500
ESTIMATED_HOURS_PER_180D_ARM = 0.14  # conservative Layer-3 Track C CPU-Spot upper bound

VALID_T_UNIT_CALIBRATED_STATUSES: frozenset[str] = frozenset({"CALIBRATED_POST_WAVE_F1"})
VALID_PROPHAGE_CALIBRATED_STATUSES: frozenset[str] = frozenset(
    {"CALIBRATED_POST_WAVE_F0", "CALIBRATED_POST_PR_S0_3"}
)

_Q_T_HEAD, _Q_T_TAIL = "3", "139272"
_Q_P_HEAD, _Q_P_TAIL = "1", "9"
_QUARANTINED_T_UNIT_PATTERN = rf"{_Q_T_HEAD}\.{_Q_T_TAIL}e-?0?8"
_QUARANTINED_PROPHAGE_PATTERN = rf"{_Q_P_HEAD}\.{_Q_P_TAIL}e-?0?7"
_QUARANTINED_LITERAL_RE = re.compile(
    f"{_QUARANTINED_T_UNIT_PATTERN}|{_QUARANTINED_PROPHAGE_PATTERN}",
    re.IGNORECASE,
)


def sanitize_for_json(value: Any) -> Any:
    """Recursively replace non-finite floats with None for strict RFC-8259 JSON."""
    if hasattr(value, "tolist") and not isinstance(value, (str, bytes)):
        return sanitize_for_json(value.tolist())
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
    """Fail closed if any quarantined pre-Wave-F1/F0 constant literal appears."""
    match = _QUARANTINED_LITERAL_RE.search(payload_text)
    if match is not None:
        raise ValueError(
            f"{context}: detected quarantined constant literal {match.group(0)!r}"
        )


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _extract_patch_knot_rel_se(payload: dict[str, Any]) -> dict[str, float]:
    """Extract RMS relative standard error (sd / (sqrt(n) * mean)) from PatchTableV2 KnotStats."""
    metrics = ("k_micro_per_mm2", "mu_gross_per_s", "shed_rate_per_s")
    accum: dict[str, list[float]] = {m: [] for m in metrics}
    for stratum in payload.get("strata", []):
        for knot in stratum.get("knots", []):
            for metric in metrics:
                stat = knot.get(metric)
                if not isinstance(stat, dict):
                    continue
                mean_val = float(stat.get("mean", 0.0))
                sd_val = float(stat.get("sd", 0.0))
                n_val = int(stat.get("n", 0))
                if n_val < 10 or not math.isfinite(mean_val) or mean_val <= 0.0 or sd_val < 0.0:
                    raise ValueError(
                        f"PatchTableV2 knotStat invalid for {metric}: {stat!r}"
                    )
                rel_se = (sd_val / math.sqrt(float(n_val))) / mean_val
                accum[metric].append(rel_se)

    result: dict[str, float] = {}
    for metric, vals in accum.items():
        if not vals:
            raise ValueError(f"PatchTableV2 strata contain no valid KnotStat entries for {metric}")
        result[metric] = float(math.sqrt(sum(v * v for v in vals) / float(len(vals))))
    return result


def load_patch_table_v2_provenance(path: str | Path) -> dict[str, Any]:
    """Load and fail-closed validate a Schema v2 format_version=4 PatchTableV2 JSON artifact."""
    resolved = validate_input_path(path)
    raw = resolved.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"PatchTableV2({resolved.name})")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise TypeError("PatchTableV2 artifact must be a JSON object")
    if data.get("schema_version") != "2.0.0":
        raise ValueError(
            f"PatchTableV2 requires schema_version='2.0.0', got {data.get('schema_version')!r}"
        )
    if data.get("format_version") != 4:
        raise ValueError(
            f"PatchTableV2 requires format_version=4, got {data.get('format_version')!r}"
        )
    if data.get("contract_id") != "INTERFACES_V2":
        raise ValueError(
            f"PatchTableV2 requires contract_id='INTERFACES_V2', got {data.get('contract_id')!r}"
        )
    binding = data.get("colicin_and_prophage_binding") or {}
    if binding.get("per_benchmark_cost_override_prohibited") is not True:
        raise ValueError(
            "PatchTableV2 colicin_and_prophage_binding.per_benchmark_cost_override_prohibited must be true"
        )
    val_summary = data.get("validation_summary") or {}
    if val_summary.get("validation_passed") is not True:
        raise ValueError("PatchTableV2 validation_summary.validation_passed must be true")
    if val_summary.get("all_knots_n_ge_10") is not True:
        raise ValueError("PatchTableV2 validation_summary.all_knots_n_ge_10 must be true")
    knot_rel_se = _extract_patch_knot_rel_se(data)
    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "format_version": 4,
        "validation_passed": True,
        "knot_rel_se": knot_rel_se,
    }


def _raw_hetero_ratio_block(data: dict[str, Any]) -> tuple[float | None, float | None, float | None]:
    hetero_block = data.get("spatial_hetero_overlap")
    if not isinstance(hetero_block, dict) or hetero_block.get("median") is None:
        return None, None, None
    values = (
        float(hetero_block["median"]),
        float(hetero_block.get("ci95_low", math.nan)),
        float(hetero_block.get("ci95_high", math.nan)),
    )
    for label, value in zip(("median", "ci95_low", "ci95_high"), values, strict=True):
        if not math.isfinite(value) or value < 0.0:
            raise ValueError(f"spatial_hetero_overlap.{label} must be finite and >= 0")
    return values


def load_t_unit_artifact(path: str | Path) -> dict[str, Any]:
    """Load and fail-closed validate a post-Wave-F1 T_unit_patch calibration artifact."""
    resolved = validate_input_path(path)
    raw = resolved.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"TUnitArtifact({resolved.name})")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise TypeError("T_unit_patch artifact must be a JSON object")
    status = str(data.get("t_unit_recalibration_status", ""))
    if status not in VALID_T_UNIT_CALIBRATED_STATUSES:
        raise ValueError(
            f"T_unit_patch artifact requires t_unit_recalibration_status in "
            f"{sorted(VALID_T_UNIT_CALIBRATED_STATUSES)}, got {status!r}"
        )
    if data.get("gate_passed") is not True:
        raise ValueError("T_unit_patch artifact gate_passed must be true")

    t_block = data.get("t_unit_patch_mol_m3")
    if not isinstance(t_block, dict):
        raise TypeError("T_unit_patch artifact missing t_unit_patch_mol_m3 object")
    median = float(t_block.get("median", math.nan))
    ci_low = float(t_block.get("ci95_low", math.nan))
    ci_high = float(t_block.get("ci95_high", math.nan))
    if not (math.isfinite(median) and math.isfinite(ci_low) and math.isfinite(ci_high)):
        raise ValueError("T_unit_patch median and 95% CI bounds must be finite")
    if ci_low <= 0.0 or not (ci_low <= median <= ci_high):
        raise ValueError("T_unit_patch 95% CI bounds must satisfy 0 < ci95_low <= median <= ci95_high")
    if (ci_high / ci_low) > 1.5 + 1.0e-9:
        raise ValueError(f"T_unit_patch bootstrap 95% CI ratio {ci_high / ci_low:.4f} exceeds 1.5")

    raw_hetero_med, raw_hetero_lo, raw_hetero_hi = _raw_hetero_ratio_block(data)

    # HETERO60 reports a ratio against the well-mixed F1c calibration, not a
    # unit-interval mucosal overlap fraction.  In particular the adopted
    # post-F1c artifact has median > 1 because unmixed boundary-layer
    # co-localization increases exposure relative to the well-mixed reference.
    # Preserve that raw ratio as provenance, but drive the C++ unit-interval
    # PatchTableV2 control with the declared 0.33 prior/F2-derived mucosal
    # overlap and its declared F3c sweep interval.
    hetero_med, hetero_lo, hetero_hi = 0.33, 0.25, 0.42

    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "t_unit_recalibration_status": status,
        "t_unit_patch_mol_m3": median,
        "ci95_low_mol_m3": ci_low,
        "ci95_high_mol_m3": ci_high,
        "spatial_hetero_overlap": hetero_med,
        "spatial_hetero_ci95_low": hetero_lo,
        "spatial_hetero_ci95_high": hetero_hi,
        "raw_spatial_hetero_overlap_ratio": raw_hetero_med,
        "raw_spatial_hetero_ci95_low_ratio": raw_hetero_lo,
        "raw_spatial_hetero_ci95_high_ratio": raw_hetero_hi,
    }


def load_prophage_artifact(path: str | Path) -> dict[str, Any]:
    """Load and fail-closed validate an optional post-Wave-F0 prophage hazard artifact."""
    resolved = validate_input_path(path)
    raw = resolved.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"ProphageArtifact({resolved.name})")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise TypeError("Prophage artifact must be a JSON object")
    status = str(data.get("prophage_recalibration_status", ""))
    if status not in VALID_PROPHAGE_CALIBRATED_STATUSES:
        raise ValueError(
            f"Prophage artifact requires status in {sorted(VALID_PROPHAGE_CALIBRATED_STATUSES)}, "
            f"got {status!r}"
        )
    hazard = float(data.get("prophage_inducible_hazard_per_s", math.nan))
    if not math.isfinite(hazard) or hazard < 0.0:
        raise ValueError(f"prophage_inducible_hazard_per_s must be finite and >= 0, got {hazard!r}")
    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "prophage_recalibration_status": status,
        "prophage_inducible_hazard_per_s": hazard,
    }


def build_calibration_provenance(
    *,
    patch_table_v2_path: str | Path | None = None,
    t_unit_artifact_path: str | Path | None = None,
    prophage_artifact_path: str | Path | None = None,
    dry_run_fixture: bool = False,
) -> CalibrationProvenance:
    """Resolve explicit CLI/JSON calibration provenance (never hardcoded production defaults)."""
    if dry_run_fixture:
        if patch_table_v2_path is not None or t_unit_artifact_path is not None:
            raise ValueError(
                "Cannot combine --dry-run-fixture with production calibration artifact paths"
            )
        return CalibrationProvenance(
            patch_table_v2_path="fixtures/NOT_FOR_PRODUCTION_patch_table_v2.json",
            patch_table_v2_sha256="0" * 64,
            patch_table_v2_format_version=4,
            patch_table_v2_validation_passed=False,
            t_unit_patch_mol_m3=2.5e-8,
            t_unit_ci95_low_mol_m3=2.1e-8,
            t_unit_ci95_high_mol_m3=2.9e-8,
            t_unit_recalibration_status="PENDING_POST_TRACK_D_RECALIBRATION",
            t_unit_artifact_path="fixtures/NOT_FOR_PRODUCTION_t_unit_artifact.json",
            t_unit_artifact_sha256="0" * 64,
            prophage_inducible_hazard_per_s=0.0,
            prophage_recalibration_status="PENDING_POST_FIXPROPHAGE_RECALIBRATION",
            dry_run_fixture=True,
            production_status="NOT_FOR_PRODUCTION",
        )

    if patch_table_v2_path is None:
        raise ValueError(
            "Explicit --patch-table-v2 (Schema v2 format_version=4) is required "
            "(or pass --dry-run-fixture for unit tests only)"
        )
    if t_unit_artifact_path is None:
        raise ValueError(
            "Explicit --t-unit-artifact (post-Wave F1 CALIBRATED_POST_WAVE_F1 JSON) is required "
            "(or pass --dry-run-fixture for unit tests only)"
        )

    pt = load_patch_table_v2_provenance(patch_table_v2_path)
    tu = load_t_unit_artifact(t_unit_artifact_path)
    prophage_hazard = 0.0
    prophage_status = "PENDING_POST_FIXPROPHAGE_RECALIBRATION"
    prophage_path: str | None = None
    prophage_sha: str | None = None
    if prophage_artifact_path is not None:
        pp = load_prophage_artifact(prophage_artifact_path)
        prophage_hazard = pp["prophage_inducible_hazard_per_s"]
        prophage_status = pp["prophage_recalibration_status"]
        prophage_path = pp["path"]
        prophage_sha = pp["sha256"]

    return CalibrationProvenance(
        patch_table_v2_path=pt["path"],
        patch_table_v2_sha256=pt["sha256"],
        patch_table_v2_format_version=pt["format_version"],
        patch_table_v2_validation_passed=pt["validation_passed"],
        t_unit_patch_mol_m3=tu["t_unit_patch_mol_m3"],
        t_unit_ci95_low_mol_m3=tu["ci95_low_mol_m3"],
        t_unit_ci95_high_mol_m3=tu["ci95_high_mol_m3"],
        t_unit_recalibration_status=tu["t_unit_recalibration_status"],
        t_unit_artifact_path=tu["path"],
        t_unit_artifact_sha256=tu["sha256"],
        prophage_inducible_hazard_per_s=prophage_hazard,
        prophage_recalibration_status=prophage_status,
        prophage_artifact_path=prophage_path,
        prophage_artifact_sha256=prophage_sha,
        spatial_hetero_overlap=tu["spatial_hetero_overlap"],
        spatial_hetero_ci95_low=tu["spatial_hetero_ci95_low"],
        spatial_hetero_ci95_high=tu["spatial_hetero_ci95_high"],
        raw_spatial_hetero_overlap_ratio=tu["raw_spatial_hetero_overlap_ratio"],
        raw_spatial_hetero_ci95_low_ratio=tu["raw_spatial_hetero_ci95_low_ratio"],
        raw_spatial_hetero_ci95_high_ratio=tu["raw_spatial_hetero_ci95_high_ratio"],
        patch_knot_rel_se=MappingProxyType(pt["knot_rel_se"]),
        dry_run_fixture=False,
        production_status="CALIBRATED_POST_WAVE_F1_AND_F2",
    )


def _estimate_cpu_hours(arms: list[WaveF3ArmSpec], bio_dt_s: float) -> float:
    dt_factor = 60.0 / float(bio_dt_s)
    total_180d_equiv = sum(
        (float(arm.config["total_time"]) / (180.0 * 86400.0))
        * float(max(1, int(arm.config.get("layer3", {}).get("cohousing_n_hosts", 1))))
        for arm in arms
    )
    return round(total_180d_equiv * ESTIMATED_HOURS_PER_180D_ARM * dt_factor, 3)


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
        raise ValueError("Non-dry-run Wave F3 manifest requires a canonical ECR image@sha256 URI")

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


def _provenance_summary_dict(provenance: CalibrationProvenance) -> dict[str, Any]:
    return {
        "dry_run_fixture": provenance.dry_run_fixture,
        "production_status": provenance.production_status,
        "patch_table_v2_path": provenance.patch_table_v2_path,
        "patch_table_v2_sha256": provenance.patch_table_v2_sha256,
        "patch_table_v2_format_version": provenance.patch_table_v2_format_version,
        "patch_table_v2_validation_passed": provenance.patch_table_v2_validation_passed,
        "t_unit_artifact_path": provenance.t_unit_artifact_path,
        "t_unit_artifact_sha256": provenance.t_unit_artifact_sha256,
        "t_unit_recalibration_status": provenance.t_unit_recalibration_status,
        "t_unit_patch_mol_m3": provenance.t_unit_patch_mol_m3,
        "t_unit_ci95_low_mol_m3": provenance.t_unit_ci95_low_mol_m3,
        "t_unit_ci95_high_mol_m3": provenance.t_unit_ci95_high_mol_m3,
        "prophage_inducible_hazard_per_s": provenance.prophage_inducible_hazard_per_s,
        "prophage_recalibration_status": provenance.prophage_recalibration_status,
        "prophage_artifact_path": provenance.prophage_artifact_path,
        "prophage_artifact_sha256": provenance.prophage_artifact_sha256,
        "spatial_hetero_overlap": provenance.spatial_hetero_overlap,
        "spatial_hetero_ci95_low": provenance.spatial_hetero_ci95_low,
        "spatial_hetero_ci95_high": provenance.spatial_hetero_ci95_high,
        "spatial_hetero_overlap_source": provenance.spatial_hetero_overlap_source,
        "raw_spatial_hetero_overlap_ratio": provenance.raw_spatial_hetero_overlap_ratio,
        "raw_spatial_hetero_ci95_low_ratio": provenance.raw_spatial_hetero_ci95_low_ratio,
        "raw_spatial_hetero_ci95_high_ratio": provenance.raw_spatial_hetero_ci95_high_ratio,
        "patch_knot_rel_se": dict(provenance.patch_knot_rel_se),
    }


def build_sub_wave_manifest(
    sub_wave: str,
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    n_lhs_draws: int = DEFAULT_LHS_DRAWS,
    n_cohousing_draws: int = DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    lhs_seed: int = 20280301,
    upstream_git_sha: str | None = None,
) -> tuple[dict[str, Any], list[WaveF3ArmSpec]]:
    """Build and fail-closed validate one bounded Wave F3 sub-wave manifest."""
    dt_s = validate_bio_dt(bio_dt_s)
    arms = build_wave_f3_sub_wave(
        sub_wave,
        provenance,
        bio_dt_s=dt_s,
        n_lhs_draws=n_lhs_draws,
        n_cohousing_draws=n_cohousing_draws,
        lhs_seed=lhs_seed,
    )
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} exceeds max ceiling {MAX_ARMS_PER_SUB_WAVE}: got {len(arms)}"
        )

    if sub_wave in {"F3a_primary_heldout", "F3b_null_and_purge"}:
        assert_no_per_benchmark_overrides(arms)

    ecr_record = verify_manifest_ecr_image(image, ecr=ecr, skip_aws=skip_aws)

    arm_entries: list[dict[str, Any]] = []
    benchmark_counts: dict[str, int] = {}
    partition_counts: dict[str, int] = {}
    for index, arm in enumerate(arms):
        if "time" in arm.config:
            raise ValueError(
                f"Arm {arm.arm_id} must use flat 'bio_dt'/'total_time' keys (C++ strict parser rejects 'time')"
            )
        if "live_patches" in arm.config.get("layer3", {}):
            raise ValueError(
                f"Arm {arm.arm_id} must omit unsupported C++ key 'layer3.live_patches'"
            )
        validate_campaign_numerics(arm.config, f"Wave F3 {sub_wave} {arm.arm_id}")
        arm_dt = float(arm.config["bio_dt"])
        if arm_dt > MAX_BIO_DT_S or arm_dt <= 0.0:
            raise ValueError(f"Arm {arm.arm_id} violates bio_dt <= {MAX_BIO_DT_S}: {arm_dt}")
        if arm.benchmark_id in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(
                f"Excluded positive control {arm.benchmark_id!r} cannot enter Wave F3 manifest"
            )
        serialized = dumps_strict_json(arm.config)
        assert_no_quarantined_constants(serialized, context=arm.arm_id)
        sha256 = _sha256_text(serialized)
        rel_path = f"{sub_wave.lower()}/{arm.arm_id}.json"
        benchmark_counts[arm.benchmark_id] = benchmark_counts.get(arm.benchmark_id, 0) + 1
        partition_counts[arm.partition] = partition_counts.get(arm.partition, 0) + 1
        arm_entries.append(
            {
                "index": index,
                "arm_id": arm.arm_id,
                "benchmark_id": arm.benchmark_id,
                "model_variant": arm.model_variant,
                "partition": arm.partition,
                "host_preset": arm.host_preset,
                "seed": arm.seed,
                "target_ids": list(arm.target_ids),
                "relative_config_path": rel_path,
                "config_sha256": sha256,
                "metadata": dict(arm.metadata),
            }
        )

    ready_for_launch = bool(
        not provenance.dry_run_fixture
        and provenance.patch_table_v2_format_version == 4
        and provenance.patch_table_v2_validation_passed
        and provenance.t_unit_recalibration_status in VALID_T_UNIT_CALIBRATED_STATUSES
        and provenance.prophage_recalibration_status in VALID_PROPHAGE_CALIBRATED_STATUSES
        and ecr_record["verified"]
    )
    launch_blockers: list[str] = []
    if provenance.dry_run_fixture:
        launch_blockers.append("dry_run_fixture=True (NOT_FOR_PRODUCTION)")
    if not provenance.patch_table_v2_validation_passed:
        launch_blockers.append("PatchTableV2 validation_passed is not true")
    if provenance.t_unit_recalibration_status not in VALID_T_UNIT_CALIBRATED_STATUSES:
        launch_blockers.append(
            f"t_unit_recalibration_status={provenance.t_unit_recalibration_status!r} != CALIBRATED_POST_WAVE_F1"
        )
    if provenance.prophage_recalibration_status not in VALID_PROPHAGE_CALIBRATED_STATUSES:
        launch_blockers.append(
            f"prophage_recalibration_status={provenance.prophage_recalibration_status!r} is pending post-Wave F0 calibration"
        )
    if not ecr_record["verified"]:
        launch_blockers.append(f"ECR archival image not live-verified (mode={ecr_record['mode']})")

    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "campaign": "cycle8_wave_f3_integrated_layer3",
        "sub_wave": sub_wave,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": len(arm_entries),
        "benchmark_arm_counts": benchmark_counts,
        "partition_arm_counts": partition_counts,
        "train_benchmarks_excluded_from_heldout": list(TRAIN_CALIBRATION_BENCHMARKS),
        "per_benchmark_cost_override_prohibited": True,
        "bio_dt_s": dt_s,
        "ready_for_launch": ready_for_launch,
        "launch_blockers": launch_blockers,
        "calibration_provenance": _provenance_summary_dict(provenance),
        "compute": {
            "job_queue": CPU_SPOT_QUEUE,
            "instance_type": CPU_SPOT_INSTANCE_TYPE,
            "vcpus": CPU_SPOT_VCPUS,
            "memory_mb": CPU_SPOT_MEMORY_MB,
            "estimated_cpu_hours": _estimate_cpu_hours(arms, dt_s),
        },
        "ecr_image": ecr_record,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_controls_and_literature": dict(EXCLUDED_LITERATURE),
        "benchmark_partition_manifest": {
            bid: dict(spec) for bid, spec in BENCHMARK_PARTITION_SPECS.items()
        },
        "upstream_git_sha": upstream_git_sha,
        "arms": arm_entries,
    }
    return manifest, arms


def write_wave_f3_manifests(
    output_dir: str | Path,
    provenance: CalibrationProvenance,
    *,
    sub_waves: tuple[str, ...] = WAVE_F3_SUB_WAVES,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    n_lhs_draws: int = DEFAULT_LHS_DRAWS,
    n_cohousing_draws: int = DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    lhs_seed: int = 20280301,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Write per-arm Layer-3 JSON configs and bounded Wave F3 sub-wave manifests."""
    base = Path(output_dir)
    index_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0
    all_ready = True

    for sub_wave in sub_waves:
        manifest, arms = build_sub_wave_manifest(
            sub_wave,
            provenance,
            bio_dt_s=bio_dt_s,
            image=image,
            ecr=ecr,
            skip_aws=skip_aws,
            n_lhs_draws=n_lhs_draws,
            n_cohousing_draws=n_cohousing_draws,
            lhs_seed=lhs_seed,
            upstream_git_sha=upstream_git_sha,
        )
        for arm, entry in zip(arms, manifest["arms"], strict=True):
            cfg_text = dumps_strict_json(arm.config)
            write_text_file(base / entry["relative_config_path"], cfg_text, allow_external=True)

        manifest_name = f"manifest_{sub_wave.lower()}.json"
        manifest_text = dumps_strict_json(manifest)
        assert_no_quarantined_constants(manifest_text, context=manifest_name)
        write_text_file(base / manifest_name, manifest_text, allow_external=True)
        manifest_sha = _sha256_text(manifest_text)
        total_arms += manifest["total_arms"]
        all_ready = all_ready and bool(manifest["ready_for_launch"])
        index_entries[sub_wave] = {
            "manifest_file": manifest_name,
            "manifest_sha256": manifest_sha,
            "total_arms": manifest["total_arms"],
            "benchmark_arm_counts": manifest["benchmark_arm_counts"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
            "ready_for_launch": manifest["ready_for_launch"],
            "launch_blockers": manifest["launch_blockers"],
        }

    summary = {
        "schema_version": INDEX_SCHEMA_VERSION,
        "bio_dt_s": validate_bio_dt(bio_dt_s),
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": total_arms,
        "ready_for_launch": all_ready,
        "production_status": provenance.production_status,
        "per_benchmark_cost_override_prohibited": True,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_controls_and_literature": dict(EXCLUDED_LITERATURE),
        "calibration_provenance": _provenance_summary_dict(provenance),
        "sub_waves": index_entries,
    }
    write_text_file(
        base / "wave_f3_index.json",
        dumps_strict_json(summary),
        allow_external=True,
    )
    return summary
