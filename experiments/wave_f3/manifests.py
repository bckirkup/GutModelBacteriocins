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
    F3D_PAIRED_SEEDS_PER_CELL,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_BIO_DT_S,
    WAVE_F3_CORE_SUB_WAVES,
    WAVE_F3_SUB_WAVES,
    WAVE_F3D_SUB_WAVES,
)
from wave_f3.configs import (
    BENCHMARK_PARTITION_SPECS,
    DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
    F4A_MURINE_H_1PM_UNSHIELDED_PER_S,
    F4A_MURINE_H_1UM_SHIELDED_PER_S,
    LOCKED_F4A_EVALUATION_PATH,
    LOCKED_F4A_EVALUATION_SHA256,
    LOCKED_F4B_HANDOFF_PATH,
    LOCKED_F4B_HANDOFF_SHA256,
    TRAIN_CALIBRATION_BENCHMARKS,
    CalibrationProvenance,
    WaveF3ArmSpec,
    assert_no_per_benchmark_overrides,
    build_wave_f3_sub_wave,
    resolve_f3d_cell_hazards,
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
VALID_PROPHAGE_CALIBRATED_STATUSES: frozenset[str] = frozenset({"CALIBRATED_POST_WAVE_F4"})
PROPHAGE_HAZARD_HANDOFF_SCHEMA = "wave_f4b_prophage_hazard_handoff.v1"
BRANCH_C_MIN_RELEASE_VERSION: tuple[int, int, int] = (2, 2, 0)
_RELEASE_SEMVER_TAG_RE = re.compile(
    r"^release-v(?P<major>[0-9]+)\.(?P<minor>[0-9]+)\.(?P<patch>[0-9]+)-[0-9a-f]{8}$"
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


def _normalize_biosafety_boundaries(raw_boundaries: Any, *, context: str) -> dict[str, int | bool]:
    """Validate upstream biosafety boundaries and augment with Layer-3 secondary-amp flag."""
    if not isinstance(raw_boundaries, dict):
        raise TypeError(f"{context} missing biosafety_scope_boundaries")
    if raw_boundaries.get("transduction_modeled") is not False:
        raise ValueError(f"{context}: biosafety_scope_boundaries.transduction_modeled must be false")
    if int(raw_boundaries.get("conjugation_modeled", -1)) != 0:
        raise ValueError(f"{context}: biosafety_scope_boundaries.conjugation_modeled must be 0")
    if raw_boundaries.get("orthogonal_kill_switch_required") is not True:
        raise ValueError(
            f"{context}: biosafety_scope_boundaries.orthogonal_kill_switch_required must be true"
        )
    if (
        "secondary_amplification_modeled_layer3" in raw_boundaries
        and raw_boundaries.get("secondary_amplification_modeled_layer3") is not False
    ):
        raise ValueError(
            f"{context}: biosafety_scope_boundaries.secondary_amplification_modeled_layer3 must be false"
        )
    merged = dict(BIOSAFETY_SCOPE_BOUNDARIES)
    merged.update(
        {
            "secondary_amplification_modeled_layer3": False,
            "conjugation_modeled": 0,
            "transduction_modeled": False,
            "orthogonal_kill_switch_required": True,
        }
    )
    return merged


def _extract_patch_knot_rel_se(payload: dict[str, Any]) -> dict[str, float]:
    """Extract RMS relative standard error (sd / (sqrt(n) * mean)) from PatchTableV2 KnotStats.

    Under ``WashoutTrapMode::EMERGENT`` (promoted ``data/patch_table_v2_locked.json``),
    exogenous ``shed_rate_per_s`` is identically ``0.0 +/- 0.0`` across knots; treat that
    exact zero-mean / zero-SD emergent case as ``rel_se = 0.0`` while keeping fail-closed
    positivity checks on ``k_micro_per_mm2``, ``mu_gross_per_s``, and nonzero-SD anomalies.
    """
    metrics = ("k_micro_per_mm2", "mu_gross_per_s", "shed_rate_per_s")
    accum: dict[str, list[float]] = {m: [] for m in metrics}
    for stratum in payload.get("strata", []):
        for knot in stratum.get("knots", []):
            for metric in metrics:
                stat = knot.get(metric)
                if not isinstance(stat, dict):
                    continue
                raw_mean = stat.get("mean")
                raw_sd = stat.get("sd")
                raw_n = stat.get("n")
                if (
                    raw_mean is None
                    or raw_sd is None
                    or raw_n is None
                    or isinstance(raw_mean, bool)
                    or isinstance(raw_sd, bool)
                    or isinstance(raw_n, bool)
                ):
                    raise ValueError(
                        f"PatchTableV2 knotStat missing required fields for {metric}: {stat!r}"
                    )
                mean_val = float(raw_mean)
                sd_val = float(raw_sd)
                n_val = int(raw_n)
                if (
                    n_val < 10
                    or not math.isfinite(mean_val)
                    or not math.isfinite(sd_val)
                    or mean_val < 0.0
                    or sd_val < 0.0
                ):
                    raise ValueError(
                        f"PatchTableV2 knotStat invalid for {metric}: {stat!r}"
                    )
                if mean_val > 0.0:
                    rel_se = (sd_val / math.sqrt(float(n_val))) / mean_val
                elif metric == "shed_rate_per_s" and sd_val <= 0.0:
                    rel_se = 0.0
                else:
                    raise ValueError(
                        f"PatchTableV2 knotStat invalid for {metric}: {stat!r}"
                    )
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
    provenance = data.get("provenance") or {}
    if provenance.get("wave_f0_signed_pass") is not True:
        raise ValueError("PatchTableV2 provenance.wave_f0_signed_pass must be true")
    archival_tag = str(provenance.get("ecr_archival_tag", ""))
    selftest = "selftest" in archival_tag.lower() or "not_for_production" in archival_tag.lower()
    knot_rel_se = _extract_patch_knot_rel_se(data)
    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "format_version": 4,
        "validation_passed": True,
        "selftest_table": selftest,
        "ecr_archival_tag": archival_tag,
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
    # unit-interval mucosal overlap fraction.  Preserve that raw ratio as
    # provenance while driving the C++ unit-interval PatchTableV2 control with
    # the declared 0.33 prior/F2-derived mucosal overlap and F3c sweep bounds.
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
    """Load and fail-closed validate the locked Wave F4b prophage hazard handoff."""
    resolved = validate_input_path(path)
    raw = resolved.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"ProphageArtifact({resolved.name})")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise TypeError("Prophage artifact must be a JSON object")
    if data.get("schema_version") != PROPHAGE_HAZARD_HANDOFF_SCHEMA:
        raise ValueError(
            f"Prophage artifact schema_version must be {PROPHAGE_HAZARD_HANDOFF_SCHEMA!r}, "
            f"got {data.get('schema_version')!r}"
        )
    status = str(data.get("status", ""))
    if status not in VALID_PROPHAGE_CALIBRATED_STATUSES:
        raise ValueError(
            f"Prophage artifact requires status in {sorted(VALID_PROPHAGE_CALIBRATED_STATUSES)}, "
            f"got {status!r}"
        )
    if data.get("target_consumer") != "layer3_track_c_sensitivity":
        raise ValueError("Prophage artifact target_consumer must be layer3_track_c_sensitivity")
    if data.get("statistical_tier") != "CONFIRMATORY_TIER2":
        raise ValueError("Prophage artifact statistical_tier must be CONFIRMATORY_TIER2")
    if data.get("gate_failures") not in ([], None):
        raise ValueError(f"Prophage artifact has gate failures: {data.get('gate_failures')!r}")
    gate = data.get("poisson_reconciliation_gate") or {}
    if gate.get("passed") is not True or int(gate.get("n_failures", 1)) != 0:
        raise ValueError("Prophage artifact Poisson reconciliation gate must pass with zero failures")

    hazard_block = data.get("prophage_inducible_hazard_per_s")
    if not isinstance(hazard_block, dict):
        raise TypeError("Prophage artifact missing nested prophage_inducible_hazard_per_s object")
    required = (
        "h_nuclease_1pM_per_s",
        "h_nuclease_1uM_per_s",
        "h_spont_per_s",
        "h_ros_per_s",
        "h_total_1pM_per_s",
        "h_total_1uM_per_s",
        "b12_shielding_attenuation",
    )
    values: dict[str, float] = {}
    missing = [key for key in required if key not in hazard_block]
    if missing:
        raise ValueError(f"Prophage hazard handoff missing required fields {missing}")
    for key in required:
        value = float(hazard_block[key])
        if not math.isfinite(value) or value < 0.0:
            raise ValueError(f"prophage hazard component {key} must be finite and >= 0, got {value!r}")
        values[key] = value
    for key in ("n_1pM", "n_1uM"):
        if int(hazard_block.get(key, 0)) < 10:
            raise ValueError(f"prophage hazard handoff {key} must be >= 10")
    ci = hazard_block.get("h_nuclease_1pM_bootstrap_ci95")
    if not isinstance(ci, dict):
        raise TypeError("Prophage hazard handoff missing h_nuclease_1pM_bootstrap_ci95")
    ci_low = float(ci.get("ci_low", math.nan))
    ci_high = float(ci.get("ci_high", math.nan))
    estimate = float(ci.get("estimate", math.nan))
    if not (math.isfinite(ci_low) and math.isfinite(ci_high) and math.isfinite(estimate)):
        raise ValueError("h_nuclease_1pM bootstrap CI must be finite")
    if not (0.0 < ci_low <= estimate <= ci_high):
        raise ValueError("h_nuclease_1pM bootstrap CI must satisfy 0 < low <= estimate <= high")
    if int(ci.get("n", 0)) != int(hazard_block["n_1pM"]):
        raise ValueError("h_nuclease_1pM bootstrap CI n does not match n_1pM")

    total_1pm = values["h_spont_per_s"] + values["h_ros_per_s"] + values["h_nuclease_1pM_per_s"]
    if not math.isclose(values["h_total_1pM_per_s"], total_1pm, rel_tol=1.0e-12, abs_tol=1.0e-20):
        raise ValueError("h_total_1pM_per_s does not equal h_spont + h_ros + h_nuclease_1pM")
    total_1um = values["h_spont_per_s"] + values["h_ros_per_s"] + values["h_nuclease_1uM_per_s"]
    if not math.isclose(values["h_total_1uM_per_s"], total_1um, rel_tol=1.0e-12, abs_tol=1.0e-20):
        raise ValueError("h_total_1uM_per_s does not equal h_spont + h_ros + h_nuclease_1uM")

    biosafety = _normalize_biosafety_boundaries(
        data.get("biosafety_scope_boundaries"),
        context=f"ProphageArtifact({resolved.name})",
    )

    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "prophage_recalibration_status": status,
        "prophage_inducible_hazard_per_s": values["h_total_1pM_per_s"],
        "hazard_components": dict(hazard_block),
        "biosafety_scope_boundaries": biosafety,
    }


def load_f4a_murine_artifact(path: str | Path) -> dict[str, Any]:
    """Load and fail-closed validate the locked Wave F4a murine prophage hazard readout."""
    resolved = validate_input_path(path)
    raw = resolved.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"F4aArtifact({resolved.name})")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise TypeError("Wave F4a artifact must be a JSON object")
    if data.get("passed") is not True:
        raise ValueError("Wave F4a artifact passed must be true")
    if data.get("all_arms_conservation_ok") is not True:
        raise ValueError("Wave F4a artifact all_arms_conservation_ok must be true")
    if data.get("all_arms_horizon_reached") is not True:
        raise ValueError("Wave F4a artifact all_arms_horizon_reached must be true")
    _normalize_biosafety_boundaries(
        data.get("biosafety_scope_boundaries"),
        context=f"F4aArtifact({resolved.name})",
    )

    lnh = (data.get("stratified_endpoints") or {}).get("lysogen_normalized_hazard")
    if not isinstance(lnh, dict):
        raise TypeError("Wave F4a artifact missing stratified_endpoints.lysogen_normalized_hazard")
    murine_key = "phase_screen:murine:cole2:1pM"
    try:
        h_spont = float(lnh["h_spont"][murine_key]["pooled_per_s"])
        h_ros = float(lnh["h_ros"][murine_key]["pooled_per_s"])
        h_nuc = float(lnh["h_nuclease"][murine_key]["pooled_per_s"])
    except (KeyError, TypeError) as exc:
        raise ValueError(
            f"Wave F4a artifact missing murine pooled hazard components for {murine_key!r}"
        ) from exc

    for label, val in (("h_spont", h_spont), ("h_ros", h_ros), ("h_nuclease", h_nuc)):
        if not math.isfinite(val) or val < 0.0:
            raise ValueError(f"Wave F4a murine {label} must be finite and >= 0, got {val!r}")
    h_1um_shielded = h_spont + h_ros
    h_1pm_unshielded = h_spont + h_ros + h_nuc
    if h_1um_shielded <= 0.0 or h_1pm_unshielded <= h_1um_shielded:
        raise ValueError(
            f"Wave F4a murine hazards invalid: 1uM={h_1um_shielded!r}, 1pM={h_1pm_unshielded!r}"
        )
    return {
        "path": str(resolved),
        "sha256": _sha256_text(raw),
        "f4a_recalibration_status": "CALIBRATED_POST_WAVE_F4A_MURINE",
        "f4a_murine_h_1uM_per_s": h_1um_shielded,
        "f4a_murine_h_1pM_per_s": h_1pm_unshielded,
        "f4a_murine_h_spont_per_s": h_spont,
        "f4a_murine_h_ros_per_s": h_ros,
        "f4a_murine_h_nuclease_1pM_per_s": h_nuc,
    }


def _validate_artifact_sha256(
    actual_sha: str | None,
    expected_sha: str | None,
    *,
    label: str,
) -> None:
    """Fail closed when a caller-supplied SHA-256 pin mismatches the resolved digest."""
    if expected_sha is None:
        return
    expected_norm = expected_sha.strip().lower()
    actual_norm = "" if actual_sha is None else actual_sha.strip().lower()
    if actual_norm != expected_norm:
        raise ValueError(
            f"{label} artifact SHA-256 {actual_sha} != locked expected {expected_norm}"
        )


def _resolve_f4b_sha256_pin(
    prophage_artifact_sha256: str | None,
    f4b_artifact_sha256: str | None,
) -> str | None:
    if (
        prophage_artifact_sha256 is not None
        and f4b_artifact_sha256 is not None
        and prophage_artifact_sha256.strip().lower() != f4b_artifact_sha256.strip().lower()
    ):
        raise ValueError(
            "Conflicting prophage_artifact_sha256 and f4b_artifact_sha256 pins supplied"
        )
    if prophage_artifact_sha256 is not None:
        return prophage_artifact_sha256
    return f4b_artifact_sha256


def build_calibration_provenance(
    *,
    patch_table_v2_path: str | Path | None = None,
    t_unit_artifact_path: str | Path | None = None,
    prophage_artifact_path: str | Path | None = None,
    f4a_artifact_path: str | Path | None = None,
    t_unit_artifact_sha256: str | None = None,
    prophage_artifact_sha256: str | None = None,
    f4b_artifact_sha256: str | None = None,
    f4a_artifact_sha256: str | None = None,
    dry_run_fixture: bool = False,
) -> CalibrationProvenance:
    """Resolve explicit CLI/JSON calibration provenance (never hardcoded production defaults)."""
    expected_f4b_sha = _resolve_f4b_sha256_pin(prophage_artifact_sha256, f4b_artifact_sha256)

    if dry_run_fixture:
        if patch_table_v2_path is not None or t_unit_artifact_path is not None:
            raise ValueError(
                "Cannot combine --dry-run-fixture with production calibration artifact paths"
            )
        _validate_artifact_sha256("0" * 64, t_unit_artifact_sha256, label="T_unit")
        _validate_artifact_sha256(None, expected_f4b_sha, label="Prophage/F4b")
        _validate_artifact_sha256(LOCKED_F4A_EVALUATION_SHA256, f4a_artifact_sha256, label="F4a")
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
            prophage_biosafety_scope_boundaries=MappingProxyType(dict(BIOSAFETY_SCOPE_BOUNDARIES)),
            f4a_murine_h_1uM_per_s=F4A_MURINE_H_1UM_SHIELDED_PER_S,
            f4a_murine_h_1pM_per_s=F4A_MURINE_H_1PM_UNSHIELDED_PER_S,
            f4a_artifact_path=LOCKED_F4A_EVALUATION_PATH,
            f4a_artifact_sha256=LOCKED_F4A_EVALUATION_SHA256,
            f4a_recalibration_status="LOCKED_WAVE_F4A_MURINE_READOUT",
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
    _validate_artifact_sha256(tu["sha256"], t_unit_artifact_sha256, label="T_unit")
    if prophage_artifact_path is None:
        raise ValueError(
            "Explicit --prophage-artifact (locked wave_f4b_prophage_hazard_handoff.v1 JSON) is required"
        )
    pp = load_prophage_artifact(prophage_artifact_path)
    prophage_hazard = pp["prophage_inducible_hazard_per_s"]
    prophage_status = pp["prophage_recalibration_status"]
    prophage_path = pp["path"]
    prophage_sha = pp["sha256"]
    prophage_components = pp["hazard_components"]
    prophage_biosafety = pp["biosafety_scope_boundaries"]
    _validate_artifact_sha256(prophage_sha, expected_f4b_sha, label="Prophage/F4b")

    f4a_h_1um = F4A_MURINE_H_1UM_SHIELDED_PER_S
    f4a_h_1pm = F4A_MURINE_H_1PM_UNSHIELDED_PER_S
    f4a_path = LOCKED_F4A_EVALUATION_PATH
    f4a_sha = LOCKED_F4A_EVALUATION_SHA256
    f4a_status = "LOCKED_WAVE_F4A_MURINE_READOUT"
    if f4a_artifact_path is not None:
        f4a_data = load_f4a_murine_artifact(f4a_artifact_path)
        f4a_h_1um = float(f4a_data["f4a_murine_h_1uM_per_s"])
        f4a_h_1pm = float(f4a_data["f4a_murine_h_1pM_per_s"])
        f4a_path = str(f4a_data["path"])
        f4a_sha = str(f4a_data["sha256"])
        f4a_status = str(f4a_data["f4a_recalibration_status"])
    _validate_artifact_sha256(f4a_sha, f4a_artifact_sha256, label="F4a")

    return CalibrationProvenance(
        patch_table_v2_path=pt["path"],
        patch_table_v2_sha256=pt["sha256"],
        patch_table_v2_format_version=pt["format_version"],
        patch_table_v2_validation_passed=pt["validation_passed"],
        patch_table_v2_selftest=bool(pt["selftest_table"]),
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
        prophage_hazard_components=MappingProxyType(prophage_components),
        prophage_biosafety_scope_boundaries=MappingProxyType(prophage_biosafety),
        f4a_murine_h_1uM_per_s=f4a_h_1um,
        f4a_murine_h_1pM_per_s=f4a_h_1pm,
        f4a_artifact_path=f4a_path,
        f4a_artifact_sha256=f4a_sha,
        f4a_recalibration_status=f4a_status,
        spatial_hetero_overlap=tu["spatial_hetero_overlap"],
        spatial_hetero_ci95_low=tu["spatial_hetero_ci95_low"],
        spatial_hetero_ci95_high=tu["spatial_hetero_ci95_high"],
        raw_spatial_hetero_overlap_ratio=tu["raw_spatial_hetero_overlap_ratio"],
        raw_spatial_hetero_ci95_low_ratio=tu["raw_spatial_hetero_ci95_low_ratio"],
        raw_spatial_hetero_ci95_high_ratio=tu["raw_spatial_hetero_ci95_high_ratio"],
        patch_knot_rel_se=MappingProxyType(pt["knot_rel_se"]),
        dry_run_fixture=False,
        production_status=(
            "NOT_FOR_PRODUCTION_SYNTHETIC_PATCH_TABLE"
            if bool(pt["selftest_table"])
            else "CALIBRATED_POST_WAVE_F1_AND_F4"
        ),
    )


def _estimate_cpu_hours(arms: list[WaveF3ArmSpec], bio_dt_s: float) -> float:
    dt_factor = 60.0 / float(bio_dt_s)
    total_180d_equiv = sum(
        (float(arm.config["total_time"]) / (180.0 * 86400.0))
        * float(max(1, int(arm.config.get("layer3", {}).get("cohousing_n_hosts", 1))))
        for arm in arms
    )
    return round(total_180d_equiv * ESTIMATED_HOURS_PER_180D_ARM * dt_factor, 3)


def _extract_branch_c_release_tags(tags: list[str]) -> list[str]:
    """Return archival ``release-vX.Y.Z-<sha>`` tags supporting Branch C (>= v2.2.0)."""
    compatible: list[str] = []
    for tag in tags:
        m = _RELEASE_SEMVER_TAG_RE.fullmatch(tag)
        if m is None:
            continue
        ver = (int(m.group("major")), int(m.group("minor")), int(m.group("patch")))
        if ver >= BRANCH_C_MIN_RELEASE_VERSION:
            compatible.append(tag)
    return compatible


def verify_manifest_ecr_image(
    image: str | None,
    *,
    ecr: Any | None = None,
    skip_aws: bool = False,
    require_branch_c: bool = False,
) -> dict[str, Any]:
    """Validate ECR image references fail-closed via ``gut_ibm_tools.ecr_guard``."""
    if skip_aws and image is None:
        return {
            "verified": False,
            "mode": "skipped_aws_no_image",
            "image": None,
            "archival_tags": [],
            "branch_c_compatible": False,
            "branch_c_release_tags": [],
        }
    if not image:
        raise ValueError("Non-dry-run Wave F3 manifest requires a canonical ECR image@sha256 URI")

    if ecr is not None:
        info = verify_archival_ecr_image(ecr, image)
        archival_tags = list(info["archival_tags"])
        branch_c_tags = _extract_branch_c_release_tags(archival_tags)
        branch_c_ok = bool(branch_c_tags)
        if require_branch_c and not branch_c_ok:
            min_ver = ".".join(str(x) for x in BRANCH_C_MIN_RELEASE_VERSION)
            raise ValueError(
                f"ECR image {info['image']} is archival (tags={archival_tags!r}) but lacks a "
                f"Branch C release tag (>= release-v{min_ver}-<sha>) required to parse "
                "layer3.patch_table_v2_* keys"
            )
        return {
            "verified": True,
            "mode": "live_ecr_verified",
            "image": info["image"],
            "repository": info["repository"],
            "digest": info["digest"],
            "archival_tags": archival_tags,
            "branch_c_compatible": branch_c_ok,
            "branch_c_release_tags": branch_c_tags,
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
        "branch_c_compatible": False,
        "branch_c_release_tags": [],
    }


def _provenance_summary_dict(provenance: CalibrationProvenance) -> dict[str, Any]:
    return {
        "dry_run_fixture": provenance.dry_run_fixture,
        "production_status": provenance.production_status,
        "patch_table_v2_path": provenance.patch_table_v2_path,
        "patch_table_v2_sha256": provenance.patch_table_v2_sha256,
        "patch_table_v2_format_version": provenance.patch_table_v2_format_version,
        "patch_table_v2_validation_passed": provenance.patch_table_v2_validation_passed,
        "patch_table_v2_selftest": provenance.patch_table_v2_selftest,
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
        "prophage_hazard_components": dict(provenance.prophage_hazard_components),
        "prophage_biosafety_scope_boundaries": dict(provenance.prophage_biosafety_scope_boundaries),
        "f4a_artifact_path": provenance.f4a_artifact_path,
        "f4a_artifact_sha256": provenance.f4a_artifact_sha256,
        "f4a_recalibration_status": provenance.f4a_recalibration_status,
        "f4a_murine_h_1uM_per_s": float(provenance.f4a_murine_h_1uM_per_s),
        "f4a_murine_h_1pM_per_s": float(provenance.f4a_murine_h_1pM_per_s),
        "prophage_hazard_consumption": {
            "layer3_scalar_per_s": "h_total_1pM_per_s",
            "f3c_non_lysogenic_dead_knob_stripped": True,
            "f3d_lysogen_campaign_active": True,
            "h_nuclease_1pM_per_s_retained_as_provenance": True,
            "b12_shielded_h_nuclease_1uM_per_s_not_directly_consumed_in_f3a_f3c": True,
            "b12_shielded_h_nuclease_1uM_per_s_directly_tested_in_f3d": True,
            "reason": (
                "Layer-3 exposes one concentration-independent first-order induction hazard; "
                "F3a-F3c retain h_total_1pM_per_s provenance on non-lysogenic strains with the "
                "vacuous F3c dead knob stripped, while F3d activates is_lysogen=true across "
                "host-matched F4b/F4a shielded, unshielded, PRO-04, and CI95 cells"
            ),
            "engine_status_serialization": provenance.prophage_recalibration_status,
            "engine_status_note": "native Layer-3 CALIBRATED_POST_WAVE_F4 acceptance required by the v2.1.0 contract",
        },
        "spatial_hetero_overlap": provenance.spatial_hetero_overlap,
        "spatial_hetero_ci95_low": provenance.spatial_hetero_ci95_low,
        "spatial_hetero_ci95_high": provenance.spatial_hetero_ci95_high,
        "spatial_hetero_overlap_source": provenance.spatial_hetero_overlap_source,
        "raw_spatial_hetero_overlap_ratio": provenance.raw_spatial_hetero_overlap_ratio,
        "raw_spatial_hetero_ci95_low_ratio": provenance.raw_spatial_hetero_ci95_low_ratio,
        "raw_spatial_hetero_ci95_high_ratio": provenance.raw_spatial_hetero_ci95_high_ratio,
        "patch_knot_rel_se": dict(provenance.patch_knot_rel_se),
    }


def _f3d_manifest_summary(sub_wave: str, provenance: CalibrationProvenance) -> dict[str, Any]:
    resolved = resolve_f3d_cell_hazards(provenance)
    cells = {
        cid: dict(spec)
        for cid, spec in resolved.items()
        if spec["sub_wave"] == sub_wave
    }
    return {
        "sub_wave": sub_wave,
        "n_cells": len(cells),
        "n_paired_seeds_per_cell": F3D_PAIRED_SEEDS_PER_CELL,
        "lysogen_target_strain_type": 1,
        "is_lysogen_active": True,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "locked_handoffs": {
            "f4b_artifact_path": provenance.prophage_artifact_path or LOCKED_F4B_HANDOFF_PATH,
            "f4b_artifact_sha256": provenance.prophage_artifact_sha256 or LOCKED_F4B_HANDOFF_SHA256,
            "f4a_artifact_path": provenance.f4a_artifact_path,
            "f4a_artifact_sha256": provenance.f4a_artifact_sha256,
        },
        "cells": cells,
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
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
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
        patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
    )
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} exceeds max ceiling {MAX_ARMS_PER_SUB_WAVE}: got {len(arms)}"
        )

    if sub_wave in {
        "F3a_primary_heldout",
        "F3b_null_and_purge",
        "F3b_purge_controls",
        "F3d_human_lysogen",
        "F3d_murine_lysogen",
    }:
        assert_no_per_benchmark_overrides(arms)

    if sub_wave == "F3c_global_sensitivity":
        for arm in arms:
            any_lysogen = any(
                bool(s.get("is_lysogen", False)) for s in arm.config.get("initial_strains", [])
            )
            lhs_params = arm.metadata.get("lhs_parameters") or arm.metadata.get("lhs_draw") or {}
            if not any_lysogen and "prophage_inducible_hazard_per_s" in lhs_params:
                raise ValueError(
                    f"Non-lysogenic F3c arm {arm.arm_id} must not sweep dead knob "
                    "'prophage_inducible_hazard_per_s'"
                )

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
        and not provenance.patch_table_v2_selftest
        and provenance.t_unit_recalibration_status in VALID_T_UNIT_CALIBRATED_STATUSES
        and provenance.prophage_recalibration_status in VALID_PROPHAGE_CALIBRATED_STATUSES
        and ecr_record["verified"]
        and ecr_record["branch_c_compatible"]
    )
    launch_blockers: list[str] = []
    if provenance.dry_run_fixture:
        launch_blockers.append("dry_run_fixture=True (NOT_FOR_PRODUCTION)")
    if not provenance.patch_table_v2_validation_passed:
        launch_blockers.append("PatchTableV2 validation_passed is not true")
    if provenance.patch_table_v2_selftest:
        launch_blockers.append("PatchTableV2 is a synthetic NOT_FOR_PRODUCTION self-test stand-in")
    if provenance.t_unit_recalibration_status not in VALID_T_UNIT_CALIBRATED_STATUSES:
        launch_blockers.append(
            f"t_unit_recalibration_status={provenance.t_unit_recalibration_status!r} != CALIBRATED_POST_WAVE_F1"
        )
    if provenance.prophage_recalibration_status not in VALID_PROPHAGE_CALIBRATED_STATUSES:
        launch_blockers.append(
            f"prophage_recalibration_status={provenance.prophage_recalibration_status!r} is not CALIBRATED_POST_WAVE_F4"
        )
    if not ecr_record["verified"]:
        launch_blockers.append(f"ECR archival image not live-verified (mode={ecr_record['mode']})")
    elif not ecr_record["branch_c_compatible"]:
        min_ver = ".".join(str(x) for x in BRANCH_C_MIN_RELEASE_VERSION)
        launch_blockers.append(
            f"ECR archival image lacks Branch C release tag (>= release-v{min_ver}-<sha>); "
            f"found archival_tags={ecr_record['archival_tags']!r}"
        )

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
        "patch_table_v2_stratum_supply_mode": patch_table_v2_stratum_supply_mode,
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
    if sub_wave in WAVE_F3D_SUB_WAVES:
        manifest["f3d_campaign_summary"] = _f3d_manifest_summary(sub_wave, provenance)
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
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> dict[str, Any]:
    """Write per-arm Layer-3 JSON configs and bounded Wave F3 sub-wave manifests."""
    base = Path(output_dir)
    index_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0
    core_f3a_f3c_arms = 0
    f3d_lysogen_arms = 0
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
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
        for arm, entry in zip(arms, manifest["arms"], strict=True):
            cfg_text = dumps_strict_json(arm.config)
            write_text_file(base / entry["relative_config_path"], cfg_text, allow_external=True)

        manifest_name = f"manifest_{sub_wave.lower()}.json"
        manifest_text = dumps_strict_json(manifest)
        assert_no_quarantined_constants(manifest_text, context=manifest_name)
        write_text_file(base / manifest_name, manifest_text, allow_external=True)
        manifest_sha = _sha256_text(manifest_text)
        sw_total = int(manifest["total_arms"])
        total_arms += sw_total
        if sub_wave in WAVE_F3_CORE_SUB_WAVES:
            core_f3a_f3c_arms += sw_total
        elif sub_wave in WAVE_F3D_SUB_WAVES:
            f3d_lysogen_arms += sw_total
        all_ready = all_ready and bool(manifest["ready_for_launch"])
        entry_summary: dict[str, Any] = {
            "manifest_file": manifest_name,
            "manifest_sha256": manifest_sha,
            "total_arms": sw_total,
            "benchmark_arm_counts": manifest["benchmark_arm_counts"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
            "ready_for_launch": manifest["ready_for_launch"],
            "launch_blockers": manifest["launch_blockers"],
        }
        if "f3d_campaign_summary" in manifest:
            entry_summary["f3d_campaign_summary"] = manifest["f3d_campaign_summary"]
        index_entries[sub_wave] = entry_summary

    summary = {
        "schema_version": INDEX_SCHEMA_VERSION,
        "bio_dt_s": validate_bio_dt(bio_dt_s),
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": total_arms,
        "arm_count_breakdown": {
            "core_f3a_f3c_arms": core_f3a_f3c_arms,
            "f3d_lysogen_arms": f3d_lysogen_arms,
            "total_arms": total_arms,
            "pre_pr_d_core_f3a_f3c_arms": 368,
            "arm_count_reconciliation_note": (
                "Pre-PR-D F3a-F3c totaled 368 arms (91 F3a + 131 F3b + 146 F3c); "
                "a stale 374 figure in earlier notes reflected pre-graduation single-host COL-07 counts "
                "(+3 F3a, +3 F3b). PR-D adds 20 paired mechanical-only purge negative controls "
                "(F3b_purge_controls) -> 388 F3a-F3c arms, plus 220 host-matched F3d lysogen arms "
                "(140 F3d_human_lysogen + 80 F3d_murine_lysogen) -> 608 total Wave F3 arms, "
                "every sub-wave strictly <= 150 arms."
            ),
        },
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
