"""Bounded Cycle 8 Wave F2 sub-wave config builders (F2a, F2b, F2c).

All sub-waves enforce:
  - Fractional ceiling ``<= 150`` CPU arms per Batch submission.
  - Stage-0 matched-DtN oxygen regimes (canonical hash ``7bfe901346d98657``;
    all 4 legacy Neumann oxygen presets rejected fail-closed).
  - Decoupled C^1 mucus barrier weights (zero deprecated ``mucus_accessibility``).
  - ``sparse_microcolony_occupancy`` coupling (uniform K dilution forbidden).
  - Strict post-Wave-F1 JSON injection of ``t_unit_patch_mol_m3``
    (``CALIBRATED_POST_WAVE_F1``) — never hardcoded.
  - Parameterized ``bio_dt_s`` (``pending_wave_f0_lock=True`` until signed
    Wave F0 lock is supplied).
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import (
    DEFAULT_CAMPAIGN_NUMERICS,
    validate_campaign_numerics,
)
from gut_ibm_tools.path_utils import validate_input_path

from wave_f2 import (
    ALLOWED_BIO_DT_S,
    CANONICAL_OXYGEN_PRESET_HASH,
    DEFAULT_BIO_DT_S,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_CLIP_TO_FLUX_RATIO,
    OFF_SANDBOX_CZI_PSF_SCOPE,
    POST_WAVE_F1_CALIBRATED_STATUS,
    SCHEMA_V2_CALIBRATED_STATUS,
    STAGE0_DTN_OXYGEN_REGIMES,
    WAVE_F2_SUB_WAVES,
    WAVE_F2A_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)

PTV2_SCRIPT_PATH = REPO_ROOT / "scripts" / "generate_patch_table_v2_campaign.py"

F2B_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20262501, 20262511))  # n=10
F2C_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20263001, 20263021))  # Tier-2 n=20

B4_V2_HORIZON_S: float = 172800.0  # 48 h
SPAT_MICROSCOPY_HORIZON_S: float = 86400.0  # 24 h
SPAT_SNAPSHOT_INTERVAL_S: float = 3600.0

# Extended Wave F2 sub-waves (PR-C: ADV-049 uniform-z control & ADV-051 colicin robustness).
# Kept separate from WAVE_F2_SUB_WAVES so the 7-sub-wave base campaign contract stays intact.
WAVE_F2B_UNIFORM_Z_SUB_WAVE: str = "F2b_uniform_z_control"
WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE: str = "F2a_colicin_robustness_90"
WAVE_F2_EXTENDED_SUB_WAVES: tuple[str, ...] = (
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
)
WAVE_F2_ALL_SUB_WAVES: tuple[str, ...] = (*WAVE_F2_SUB_WAVES, *WAVE_F2_EXTENDED_SUB_WAVES)

F2B_UNIFORM_Z_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20262601, 20262621))  # Tier-2 n=20
F2B_UNIFORM_Z_SLAB_FRACTION: float = 1.0  # depth-uniform across full 150 um mucus slab

# Paired uniform-z inoculation controls (2 conditions x 20 paired seeds = 40 arms <= 150)
F2B_UNIFORM_Z_CONDITIONS: tuple[dict[str, Any], ...] = (
    {
        "condition_id": "healthy_distal_uniform_z",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "inner_penetration": 0.05,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
        "live_immigration_z_slab_fraction": F2B_UNIFORM_Z_SLAB_FRACTION,
    },
    {
        "condition_id": "inflamed_distal_uniform_z",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_inflamed_dtn",
        "inner_penetration": 0.25,
        "outer_retention": 0.35,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
        "live_immigration_z_slab_fraction": F2B_UNIFORM_Z_SLAB_FRACTION,
    },
)

# Expanded 90-arm colicin-kernel robustness grid (ADV-051):
#   - 3 strata x s in {0.25, 4.0} x tissue_robin_healthy_dtn x 10 seeds = 60 arms
#   - 3 strata x s = 1.0 x tissue_robin_antibiotic_dtn x 10 seeds = 30 arms
F2A_COLICIN_ROBUSTNESS_GRID: tuple[tuple[str, str, tuple[float, ...]], ...] = (
    ("tissue_robin_healthy_dtn", "healthy_dtn", (0.25, 4.0)),
    ("tissue_robin_antibiotic_dtn", "antibiotic_dtn", (1.0,)),
)

F2A_REGIME_BY_SUB_WAVE: dict[str, str] = {
    "F2a_knots_anoxic": "anoxic",
    "F2a_knots_healthy_dtn": "tissue_robin_healthy_dtn",
    "F2a_knots_antibiotic_dtn": "tissue_robin_antibiotic_dtn",
    "F2a_knots_inflamed_dtn": "tissue_robin_inflamed_dtn",
}

# Locked INTERFACES_V2 C^1 smooth mucus weights (src/layer3/interfaces_v2.h)
LOCKED_C1_MUCUS_WEIGHTS: dict[str, float] = {
    "w_disrupt": 0.80,
    "w_entrainment": 0.85,
    "w_wash": 0.75,
    "w_pool_exit": 0.85,
    "pool_exit_floor": 0.15,
    "c_reattach_amp": 8.0,
    "c_establish_amp": 2.0,
}

# Lean-snapshot microscopy conditions (6 conditions x 10 seeds = 60 arms <= 150)
F2B_SPAT_CONDITIONS: tuple[dict[str, Any], ...] = (
    {
        "condition_id": "spat08_09_healthy_proximal",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "inner_penetration": 0.40,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
    },
    {
        "condition_id": "spat08_09_healthy_distal",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "inner_penetration": 0.05,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
    },
    {
        "condition_id": "spat08_09_antibiotic_distal",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_antibiotic_dtn",
        "inner_penetration": 0.05,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
    },
    {
        "condition_id": "spat08_09_inflamed_distal",
        "target_ids": ["SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_inflamed_dtn",
        "inner_penetration": 0.25,
        "outer_retention": 0.35,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 6,
        "lattice_ny": 6,
        "lattice_p_local": 0.80,
        "patch_depth_m": 150.0e-6,
    },
    {
        "condition_id": "spat03_lattice_local_seeded",
        "target_ids": ["SPAT-03", "SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "inner_penetration": 0.40,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 10,
        "lattice_ny": 10,
        "lattice_p_local": 0.80,
        # Binary-occupancy Moran's I is mathematically degenerate at full
        # occupancy: the production F2b run pinned every patch occupied from
        # t=0 (initial_patch_fraction 1.0) and scored 0.0 vs 0.0 in both
        # seeding conditions.  Sparse initial colonization makes SPAT-03 an
        # honest test of emergent lateral clustering; 0.05 maximizes headroom
        # against lattice saturation before the 24 h scoring step.
        "initial_patch_fraction": 0.05,
        "patch_depth_m": 150.0e-6,
    },
    {
        "condition_id": "spat03_lattice_well_mixed_null",
        "target_ids": ["SPAT-03", "SPAT-08", "SPAT-09"],
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "inner_penetration": 0.40,
        "outer_retention": 0.50,
        "use_dualzone_150um_stratum": True,
        "lattice_enabled": True,
        "lattice_nx": 10,
        "lattice_ny": 10,
        "lattice_p_local": 0.0,
        "initial_patch_fraction": 0.05,
        "patch_depth_m": 150.0e-6,
    },
)

_PTV2_MOD_CACHE: Any | None = None


def load_ptv2_campaign_module() -> Any:
    """Import ``scripts/generate_patch_table_v2_campaign.py`` read-only."""
    global _PTV2_MOD_CACHE
    if _PTV2_MOD_CACHE is not None:
        return _PTV2_MOD_CACHE
    spec = importlib.util.spec_from_file_location(
        "gutibm_generate_patch_table_v2_campaign",
        PTV2_SCRIPT_PATH,
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Unable to load PatchTableV2 campaign module: {PTV2_SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    actual_hash = str(mod.oxygen_preset_hash())
    if actual_hash != CANONICAL_OXYGEN_PRESET_HASH:
        raise ValueError(
            f"Canonical 4-regime DtN oxygen preset hash mismatch: "
            f"expected {CANONICAL_OXYGEN_PRESET_HASH!r}, got {actual_hash!r}"
        )
    _PTV2_MOD_CACHE = mod
    return mod


@dataclass(frozen=True)
class TUnitPatchInjection:
    """Validated post-Wave-F1 ``t_unit_patch_mol_m3`` artifact payload."""

    value_mol_m3: float
    source_status: str
    schema_v2_status: str
    source_path: str
    source_sha256: str
    ci95_low: float | None = None
    ci95_high: float | None = None
    ci95_ratio: float | None = None
    btub_log_rmse: float | None = None


@dataclass(frozen=True)
class WaveF2ArmSpec:
    """Single simulation arm within a bounded Wave F2 sub-wave."""

    sub_wave: str
    arm_id: str
    block: str
    treatment: str
    seed: int
    tier: str
    config: dict[str, Any]
    metadata: dict[str, Any] = field(default_factory=dict)


def resolve_bio_dt(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> tuple[float, bool]:
    """Resolve ``bio_dt`` and ``pending_wave_f0_lock`` flag fail-closed."""
    if wave_f0_signed_bio_dt is not None:
        dt = float(wave_f0_signed_bio_dt)
        if dt not in ALLOWED_BIO_DT_S:
            raise ValueError(
                f"wave_f0_signed_bio_dt={dt!r} not in allowed set {ALLOWED_BIO_DT_S}"
            )
        return dt, False
    dt = float(bio_dt_s)
    if dt not in ALLOWED_BIO_DT_S:
        raise ValueError(f"bio_dt_s={dt!r} not in allowed set {ALLOWED_BIO_DT_S}")
    return dt, True


def _extract_finite_positive_float(raw: Any, label: str) -> float:
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        raise TypeError(f"{label} must be a finite positive number, got {raw!r}")
    val = float(raw)
    if not math.isfinite(val) or val <= 0.0:
        raise ValueError(f"{label} must be finite and > 0, got {val!r}")
    return val


def load_post_wave_f1_t_unit_patch(
    artifact_path: str | Path,
) -> TUnitPatchInjection:
    """Load and fail-closed validate post-Wave-F1 ``t_unit_patch_mol_m3`` JSON.

    Accepts either the full ``wave_f1_t_unit_patch_refit.v1`` artifact (where
    ``t_unit_patch_mol_m3`` is a dict containing ``median``/``point_estimate``)
    or a compact post-Wave-F1 JSON with a scalar ``t_unit_patch_mol_m3``.
    Strictly requires ``t_unit_recalibration_status == "CALIBRATED_POST_WAVE_F1"``
    and (when present) ``gate_passed is True``.
    """
    trusted = validate_input_path(artifact_path)
    raw_bytes = trusted.read_bytes()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()
    payload = json.loads(raw_bytes.decode("utf-8"))
    if not isinstance(payload, dict):
        raise TypeError("Post-Wave-F1 t_unit_patch artifact must be a JSON object")

    status = str(payload.get("t_unit_recalibration_status", ""))
    if status == SCHEMA_V2_CALIBRATED_STATUS:
        # Locked-table injection form: the artifact already carries the
        # Schema v2 status; the Wave-F1 lineage must be disclosed in the
        # separate provenance key or the recalibration chain is unverifiable.
        source_status = str(payload.get("t_unit_wave_f1_source_status", ""))
        if source_status != POST_WAVE_F1_CALIBRATED_STATUS:
            raise ValueError(
                f"t_unit_patch artifact carrying {SCHEMA_V2_CALIBRATED_STATUS!r} "
                f"must disclose t_unit_wave_f1_source_status="
                f"{POST_WAVE_F1_CALIBRATED_STATUS!r}, got {source_status!r}"
            )
    elif status != POST_WAVE_F1_CALIBRATED_STATUS:
        raise ValueError(
            f"t_unit_patch artifact must carry t_unit_recalibration_status="
            f"{POST_WAVE_F1_CALIBRATED_STATUS!r}, got {status!r}"
        )
    if "gate_passed" in payload and payload["gate_passed"] is not True:
        raise ValueError(
            "Post-Wave-F1 t_unit_patch artifact has gate_passed != true; refusing injection"
        )
    if "t_unit_patch_mol_m3" not in payload:
        raise ValueError("Post-Wave-F1 artifact missing required key 't_unit_patch_mol_m3'")

    raw_val = payload["t_unit_patch_mol_m3"]
    ci95_low: float | None = None
    ci95_high: float | None = None
    ci95_ratio: float | None = None
    if isinstance(raw_val, dict):
        chosen = raw_val.get("median")
        if chosen is None:
            chosen = raw_val.get("point_estimate")
        value = _extract_finite_positive_float(chosen, "t_unit_patch_mol_m3.median")
        if raw_val.get("ci95_low") is not None:
            ci95_low = _extract_finite_positive_float(raw_val["ci95_low"], "ci95_low")
        if raw_val.get("ci95_high") is not None:
            ci95_high = _extract_finite_positive_float(raw_val["ci95_high"], "ci95_high")
        if raw_val.get("ci95_ratio") is not None:
            ci95_ratio = _extract_finite_positive_float(raw_val["ci95_ratio"], "ci95_ratio")
    else:
        value = _extract_finite_positive_float(raw_val, "t_unit_patch_mol_m3")

    btub_rmse = payload.get("btub_log_rmse")
    btub_val: float | None = None
    if btub_rmse is not None:
        if isinstance(btub_rmse, bool) or not isinstance(btub_rmse, (int, float)):
            raise ValueError(f"btub_log_rmse must be numeric, got {btub_rmse!r}")
        btub_val = float(btub_rmse)
        if not math.isfinite(btub_val) or btub_val < 0.0:
            raise ValueError(f"btub_log_rmse must be finite and >= 0, got {btub_val!r}")

    return TUnitPatchInjection(
        value_mol_m3=value,
        # Both accepted input forms certify the Wave-F1 calibration lineage
        # (directly, or via the disclosed t_unit_wave_f1_source_status key for
        # the schema-status form), so source_status is uniform regardless of
        # which file shape was loaded; the schema form's own enum value is
        # already carried in schema_v2_status.
        source_status=POST_WAVE_F1_CALIBRATED_STATUS,
        schema_v2_status=SCHEMA_V2_CALIBRATED_STATUS,
        source_path=str(trusted),
        source_sha256=sha256,
        ci95_low=ci95_low,
        ci95_high=ci95_high,
        ci95_ratio=ci95_ratio,
        btub_log_rmse=btub_val,
    )


METABOLISM_UPTAKE_LIMIT_KEY = "metabolism.uptake_limit"
METABOLISM_DELIVERY_RADIUS_KEY = "metabolism.delivery_far_field_radius"
RECEPTOR_BTUB_COMPETITOR_KEY = "receptor.btuB_competitor_conc"

# Accepted top-level and layer2.* keys in src/io/config_json.cpp & src/io/input_parser.cpp.
# Any root key starting with '_' is skipped cleanly by ConfigJson::parse_document().
STRICT_CPP_ALLOWED_ROOT_KEYS: frozenset[str] = frozenset(
    {
        "seed",
        "bio_dt",
        "total_time",
        "domain_x",
        "domain_y",
        "domain_z",
        "grid_dx",
        "mucus_thickness",
        "crypts_enabled",
        "dysbiosis_threshold",
        "qssa.drift_envelope_policy",
        "qssa.fmm_near_cutoff",
        "closure.enforce_reaction_clip",
        "closure.reaction_clip_tolerance_fraction",
        "hdf5.enabled",
        "hdf5_file",
        "hdf5.schedule.summary",
        "hdf5.schedule.agents",
        "hdf5.schedule.grid",
        "hdf5.schedule.grid_species",
        "hdf5.schedule.lineage",
        "hdf5.schedule.genome",
        "hdf5.schedule.provenance",
        "metabolism.yield_carbon",
        "metabolism.acid_inhibition_enabled",
        "metabolism.acid_inhibition_Ki",
        METABOLISM_UPTAKE_LIMIT_KEY,
        METABOLISM_DELIVERY_RADIUS_KEY,
        "metabolism.b12_growth_essential",
        "mucosal_retention",
        "mucosal_retention.enabled",
        "mucosal_retention.inward_velocity_m_per_s",
        "mucosal_retention.depth_m",
        "mucosal_adhesion",
        "mucosal_adhesion.enabled",
        "mucosal_adhesion.site_density_per_m3",
        "mucosal_adhesion.k_on_per_s",
        "mucosal_adhesion.k_off_per_s",
        "mucosal_adhesion.binding_zone_mode",
        "mucosal_adhesion.binding_zone_depth_m",
        "motility.enabled",
        "motility.swim_speed",
        "motility.energy_taxis_enabled",
        "motility.energy_taxis_floor",
        "motility.surface_sensing_enabled",
        "motility.surface_sensing_depth",
        "motility.surface_sensing_floor",
        "space_limited_growth",
        "space_limited_growth.enabled",
        "space_limited_growth.mode",
        "space_limited_growth.probe_radius_m",
        "space_limited_growth.arrest_volume_fraction",
        "space_limited_growth.arrest_areal_fraction",
        "space_limited_growth.slab_height_m",
        "carbon.boundary_conc",
        "carbon.initial_conc",
        "carbon_z_gradient",
        "mucus_dualzone.enabled",
        "mucus_dualzone.inner_thickness_m",
        "mucus_dualzone.inner_penetration",
        "mucus_dualzone.lumen_top_carbon_robin",
        "mucus_dualzone.lumen_top_carbon_conc_mol_m3",
        "oxygen.preset",
        "oxygen.enabled",
        "oxygen.epithelial_conc",
        "oxygen.luminal_boundary_conc",
        "oxygen.metabolic_switch_enabled",
        "oxygen.q_consumption",
        "oxygen.q_maintenance",
        "oxygen.vbf_sink",
        "oxygen.z_gradient",
        "closure.all_species_clip_to_flux_max",
        "b12.initial_conc",
        RECEPTOR_BTUB_COMPETITOR_KEY,
        "receptor.btub_competitor_conc",
        "initial_strains",
        "layer2",
    }
)

STRICT_CPP_ALLOWED_LAYER2_KEYS: frozenset[str] = frozenset(
    {
        "enabled",
        "n_patches",
        "patch_lateral_m",
        "patch_depth_m",
        "mucus_thickness_m",
        "inner_penetration",
        "outer_retention",
        "use_dualzone_150um_stratum",
        "lattice_enabled",
        "lattice_nx",
        "lattice_ny",
        "patch_spacing_um",
        "lattice_p_local",
        "lattice_periodic_bc",
        "use_patch_table_v2",
        "patch_table_v2_path",
        "allow_reference_patch_table_v2",
        "allow_legacy_v1_schema",
        "genotype_aware_tabulated",
        "colicin_enabled",
        "t_unit_patch_mol_m3",
        "t_unit_recalibration_status",
        "colicin_receptor",
        "colicin_ligand_conc_mol_m3",
        "sos_basal_lysis_rate_per_s",
        "audit",
        "live_physics_mode",
        "live_oxygen_preset",
        "initial_patch_fraction",
        "initial_founder_cells",
        "initial_pool_cells",
        "live_immigration_rate_per_s",
        "live_immigration_z_slab_fraction",
        "contraction_rate_per_min",
        "agent_loss_fraction",
        "transit_half_life_s",
        "reattach_prob_per_transit",
        "establish_prob_single",
        "bloom_factor",
        "bloom_sustain_s",
        "invalid_patch_fraction_stop",
        "summary_interval_steps",
        "timeseries_file",
        "provenance_file",
        "checkpoint_file",
        "checkpoint_final",
        "lean_snapshot_file",
        "lean_snapshot_interval_steps",
        "lean_snapshot_z_barrier_um",
        "lean_snapshot_n_z_bins",
        "lean_snapshot_patch_spacing_um",
        "lean_snapshot_compression_level",
    }
)

STRICT_CPP_ALLOWED_LAYER2_AUDIT_KEYS: frozenset[str] = frozenset(
    {
        "patch_index",
        "patch_indices",
        "interval_s",
        "tolerance",
        "halt_on_exceed",
        "lineage_file",
    }
)


def assert_strict_cpp_config_keys(cfg: dict[str, Any], *, context: str) -> None:
    """Fail closed if any non-underscore root key or layer2 subkey is unknown to C++."""
    unknown_root = sorted(
        k for k in cfg if not k.startswith("_") and k not in STRICT_CPP_ALLOWED_ROOT_KEYS
    )
    if unknown_root:
        raise ValueError(
            f"{context}: unsupported C++ ConfigJson root key(s) {unknown_root}; "
            "move harness-only metadata under '_'-prefixed root keys"
        )
    layer2 = cfg.get("layer2")
    if layer2 is not None:
        if not isinstance(layer2, dict):
            raise TypeError(f"{context}: 'layer2' must be a JSON object")
        unknown_l2 = sorted(k for k in layer2 if k not in STRICT_CPP_ALLOWED_LAYER2_KEYS)
        if unknown_l2:
            raise ValueError(
                f"{context}: unsupported C++ layer2.* key(s) {unknown_l2}; "
                "move harness-only specs under '_wave_f2_layer2_spec'"
            )
        audit = layer2.get("audit")
        if audit is not None:
            if not isinstance(audit, dict):
                raise TypeError(f"{context}: 'layer2.audit' must be a JSON object")
            unknown_audit = sorted(
                k for k in audit if k not in STRICT_CPP_ALLOWED_LAYER2_AUDIT_KEYS
            )
            if unknown_audit:
                raise ValueError(
                    f"{context}: unsupported C++ layer2.audit.* key(s) {unknown_audit}"
                )


F2C_DEAD_LAYER1_CONFIG_KEYS: frozenset[str] = frozenset(
    {
        "qssa.drift_envelope_policy",
        "qssa.fmm_near_cutoff",
        "b12.initial_conc",
        RECEPTOR_BTUB_COMPETITOR_KEY,
        "receptor.btub_competitor_conc",
        "oxygen.preset",
        "metabolism.yield_carbon",
        "metabolism.acid_inhibition_enabled",
        "metabolism.acid_inhibition_Ki",
        METABOLISM_UPTAKE_LIMIT_KEY,
        METABOLISM_DELIVERY_RADIUS_KEY,
        "metabolism.b12_growth_essential",
        "kill_rate_colicin",
        "mucosal_retention",
        "mucosal_retention.enabled",
        "mucosal_retention.inward_velocity_m_per_s",
        "mucosal_retention.depth_m",
        "mucosal_adhesion",
        "mucosal_adhesion.enabled",
        "mucosal_adhesion.site_density_per_m3",
        "mucosal_adhesion.k_on_per_s",
        "mucosal_adhesion.k_off_per_s",
        "mucosal_adhesion.binding_zone_mode",
        "mucosal_adhesion.binding_zone_depth_m",
        "space_limited_growth",
        "space_limited_growth.enabled",
        "space_limited_growth.mode",
        "space_limited_growth.probe_radius_m",
        "space_limited_growth.arrest_volume_fraction",
        "space_limited_growth.arrest_areal_fraction",
        "space_limited_growth.slab_height_m",
    }
)


def _validate_f2c_no_live_audit(layer2: dict[str, Any], *, context: str) -> None:
    audit = layer2.get("audit")
    if not isinstance(audit, dict):
        return
    has_live = audit.get("patch_index", -1) != -1 or bool(audit.get("patch_indices"))
    if has_live:
        raise ValueError(f"{context}: pure-tabulated F2c must not configure live audit patches")


def _validate_f2c_executable_payload(layer2: dict[str, Any], *, context: str) -> None:
    for key in ("patch_table_v2_path", "t_unit_recalibration_status"):
        if not isinstance(layer2.get(key), str) or not layer2[key]:
            raise ValueError(f"{context}: layer2.{key} must be a non-empty string")
    t_unit = layer2.get("t_unit_patch_mol_m3")
    if type(t_unit) not in (int, float) or not math.isfinite(float(t_unit)) or float(t_unit) <= 0.0:
        raise ValueError(f"{context}: layer2.t_unit_patch_mol_m3 must be finite and positive")


def _validate_f2c_layer2_contract(layer2: Any, *, context: str) -> None:
    if not isinstance(layer2, dict):
        raise TypeError(f"{context}: missing layer2 object")
    required_true = (
        "enabled",
        "use_patch_table_v2",
        "genotype_aware_tabulated",
    )
    for key in required_true:
        if layer2.get(key) is not True:
            raise ValueError(f"{context}: layer2.{key} must be true")
    if layer2.get("allow_reference_patch_table_v2") is not False:
        raise ValueError(f"{context}: production F2c requires allow_reference_patch_table_v2=false")
    if layer2.get("colicin_receptor") != "BtuB":
        raise ValueError(f"{context}: layer2.colicin_receptor must be BtuB")
    if layer2.get("live_oxygen_preset") not in STAGE0_DTN_OXYGEN_REGIMES:
        raise ValueError(
            f"{context}: layer2.live_oxygen_preset must be a Stage-0 DtN regime"
        )
    _validate_f2c_no_live_audit(layer2, context=context)
    _validate_f2c_executable_payload(layer2, context=context)


def _layer1_mechanism_enabled(cfg: dict[str, Any], prefix: str, *, context: str) -> bool:
    flat_key = f"{prefix}.enabled"
    flat_present = flat_key in cfg
    flat_value = cfg.get(flat_key, False)
    if flat_present and not isinstance(flat_value, bool):
        raise TypeError(f"{context}: {flat_key} must be a boolean")
    nested_present = False
    nested_value = False
    nested = cfg.get(prefix)
    if nested is not None:
        if not isinstance(nested, dict):
            raise TypeError(f"{context}: {prefix} must be a JSON object")
        nested_present = "enabled" in nested
        nested_value = nested.get("enabled", False)
        if nested_present and not isinstance(nested_value, bool):
            raise TypeError(f"{context}: {prefix}.enabled must be a boolean")
    if flat_present and nested_present and flat_value != nested_value:
        raise ValueError(f"{context}: conflicting flat and nested {prefix}.enabled values")
    if nested_present:
        return bool(nested_value)
    return bool(flat_value)


def validate_layer1_mechanism_pairing(cfg: dict[str, Any], *, context: str) -> None:
    """Reject mixed or mutually exclusive enablement of paired Layer-1 mechanisms."""
    retention_enabled = _layer1_mechanism_enabled(cfg, "mucosal_retention", context=context)
    adhesion_enabled = _layer1_mechanism_enabled(cfg, "mucosal_adhesion", context=context)
    crowding_enabled = _layer1_mechanism_enabled(cfg, "space_limited_growth", context=context)
    if retention_enabled and adhesion_enabled:
        raise ValueError(
            f"{context}: mucosal_retention and mucosal_adhesion are mutually exclusive"
        )
    if (retention_enabled or adhesion_enabled) != crowding_enabled:
        raise ValueError(
            f"{context}: mucosal_retention/mucosal_adhesion and space_limited_growth "
            "must be enabled together"
        )


def validate_successor_physics_config(cfg: dict[str, Any], *, context: str) -> None:
    """Enforce the successor PatchTableV2 physics contract (mucosal_adhesion + projected_2d)."""
    if _layer1_mechanism_enabled(cfg, "mucosal_retention", context=context) or any(
        k == "mucosal_retention" or k.startswith("mucosal_retention.") for k in cfg
    ):
        raise ValueError(
            f"{context}: successor physics forbids deprecated mucosal_retention keys"
        )
    if not _layer1_mechanism_enabled(cfg, "mucosal_adhesion", context=context):
        raise ValueError(f"{context}: successor physics requires mucosal_adhesion.enabled=true")
    if not _layer1_mechanism_enabled(cfg, "space_limited_growth", context=context):
        raise ValueError(
            f"{context}: successor physics requires space_limited_growth.enabled=true"
        )
    slg_nested = cfg.get("space_limited_growth")
    mode = cfg.get("space_limited_growth.mode")
    if mode is None and isinstance(slg_nested, dict):
        mode = slg_nested.get("mode")
    if mode != "projected_2d":
        raise ValueError(
            f"{context}: successor physics requires space_limited_growth.mode='projected_2d', "
            f"got {mode!r}"
        )
    vol_frac = cfg.get("space_limited_growth.arrest_volume_fraction")
    if vol_frac is None and isinstance(slg_nested, dict):
        vol_frac = slg_nested.get("arrest_volume_fraction")
    if vol_frac not in (None, 0, 0.0):
        raise ValueError(
            f"{context}: successor physics forbids non-zero arrest_volume_fraction ({vol_frac!r})"
        )
    areal_frac = cfg.get("space_limited_growth.arrest_areal_fraction")
    if areal_frac is None and isinstance(slg_nested, dict):
        areal_frac = slg_nested.get("arrest_areal_fraction")
    if (
        type(areal_frac) not in (int, float)
        or not math.isfinite(float(areal_frac))
        or not (0.0 < float(areal_frac) <= 0.9069)
    ):
        raise ValueError(
            f"{context}: space_limited_growth.arrest_areal_fraction must be in (0, 0.9069], "
            f"got {areal_frac!r}"
        )


def validate_spd010_motility_config(cfg: dict[str, Any], *, context: str) -> None:
    """Enforce the SPD010_SURF0 motility half of the successor regime."""
    enabled = cfg.get("motility.enabled")
    if enabled is not True:
        raise ValueError(f"{context}: SPD010_SURF0 requires motility.enabled=true")
    swim_speed = cfg.get("motility.swim_speed")
    if (
        type(swim_speed) not in (int, float)
        or not math.isfinite(float(swim_speed))
        or not math.isclose(float(swim_speed), 0.776e-6, rel_tol=1.0e-12, abs_tol=0.0)
    ):
        raise ValueError(
            f"{context}: SPD010_SURF0 requires motility.swim_speed=0.776e-6, got {swim_speed!r}"
        )
    if cfg.get("motility.surface_sensing_enabled") is not False:
        raise ValueError(
            f"{context}: SPD010_SURF0 requires motility.surface_sensing_enabled=false"
        )


def validate_f2c_pure_tabulated_config(cfg: dict[str, Any], *, context: str) -> None:
    """Validate the executable reduced-layer contract for pure-tabulated F2c.

    Pure-tabulated PatchTableV2 has no live audit patch, so Layer-1 mechanism
    knobs are dead and rejected by the immutable C++ capability guard.  The
    reduced-layer controls under ``layer2`` are therefore the executable
    scientific contract.
    """
    if cfg.get("closure.enforce_reaction_clip") is not True:
        raise ValueError(f"{context}: requires closure.enforce_reaction_clip=true")
    present_dead = sorted(k for k in F2C_DEAD_LAYER1_CONFIG_KEYS if k in cfg)
    prefixed_dead = sorted(
        k for k in cfg
        if k.startswith(("qssa.", "metabolism."))
        and k not in present_dead
    )
    dead = sorted(set(present_dead + prefixed_dead))
    if dead:
        raise ValueError(
            f"{context}: pure-tabulated F2c must not carry dead Layer-1 mechanism keys {dead}"
        )
    _validate_f2c_layer2_contract(cfg.get("layer2"), context=context)


def _normalize_ptv2_job_config(
    raw_job: dict[str, Any],
    *,
    bio_dt_s: float,
    t_unit_injection: TUnitPatchInjection | None = None,
) -> dict[str, Any]:
    """Translate a PatchTableV2 job into a strict-C++-parser-valid flat JSON config."""
    mod = load_ptv2_campaign_module()
    raw_cfg = copy.deepcopy(raw_job["config"])
    o2_name = str(raw_job["oxygen_regime"])
    if o2_name not in mod.OXYGEN_REGIMES:
        raise ValueError(f"Unsupported oxygen_regime {o2_name!r} in PatchTableV2 job")
    stratum_name = str(raw_job["stratum"])
    if stratum_name not in mod.GEOMETRY_STRATA:
        raise ValueError(f"Unsupported stratum {stratum_name!r} in PatchTableV2 job")
    geom = mod.GEOMETRY_STRATA[stratum_name]
    sm = float(raw_job["supply_mult"])

    dom = raw_cfg["domain"]
    hi = dom["hi"]
    lo = dom["lo"]
    dx = float(hi[0]) - float(lo[0])
    dy = float(hi[1]) - float(lo[1])
    dz = float(hi[2]) - float(lo[2])
    total_time = float(raw_cfg["time"]["total_time"])
    grid_dx = float(dom.get("grid_dx", mod.LOCKED_PINS["grid_dx_m"]))
    carbon_conc = 5.0e-3 * sm
    if not math.isfinite(float(bio_dt_s)) or float(bio_dt_s) <= 0.0:
        raise ValueError(f"Wave F2 {raw_job['arm_id']}: bio_dt_s must be positive and finite")
    summary_steps_f = 3600.0 / float(bio_dt_s)
    final_steps_f = total_time / float(bio_dt_s)
    if (
        abs(summary_steps_f - round(summary_steps_f)) > 1.0e-9
        or abs(final_steps_f - round(final_steps_f)) > 1.0e-9
    ):
        raise ValueError(
            f"Wave F2 {raw_job['arm_id']}: total_time and the hourly output interval "
            "must be integral multiples of bio_dt"
        )
    summary_steps = max(1, round(summary_steps_f))
    final_grid_step = max(1, round(final_steps_f))

    cfg: dict[str, Any] = {
        "seed": int(raw_job["seed"]),
        "bio_dt": float(bio_dt_s),
        "total_time": total_time,
        "domain_x": dx,
        "domain_y": dy,
        "domain_z": dz,
        "grid_dx": grid_dx,
        "mucus_thickness": dz,
        "crypts_enabled": bool(geom["crypts_enabled"]),
        "dysbiosis_threshold": 0.0,
        "metabolism.yield_carbon": float(mod.LOCKED_PINS["yield_carbon_mol_per_kg"]),
        "metabolism.acid_inhibition_enabled": bool(mod.LOCKED_PINS["acid_inhibition_enabled"]),
        "metabolism.acid_inhibition_Ki": float(mod.LOCKED_PINS["acid_inhibition_Ki_mM"]),
        METABOLISM_UPTAKE_LIMIT_KEY: "delivery",
        METABOLISM_DELIVERY_RADIUS_KEY: 1.0e-5,
        "carbon.boundary_conc": carbon_conc,
        "carbon.initial_conc": carbon_conc,
        "closure.enforce_reaction_clip": True,
        "closure.reaction_clip_tolerance_fraction": MAX_CLIP_TO_FLUX_RATIO,
        "hdf5.schedule.summary": summary_steps,
        "hdf5.schedule.agents": 0,
        "hdf5.schedule.grid": final_grid_step,
        "hdf5.schedule.grid_species": ["oxygen"],
        "hdf5.schedule.lineage": 0,
        "hdf5.schedule.genome": 0,
        "hdf5.schedule.provenance": 0,
        "oxygen.preset": o2_name,
        "_oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
    }
    for key, val in DEFAULT_CAMPAIGN_NUMERICS.items():
        cfg[key] = val

    inner_thickness_m = float(geom["inner_thickness_um"]) * 1.0e-6
    if inner_thickness_m > 0.0 and inner_thickness_m < dz:
        cfg["mucus_dualzone.enabled"] = True
        cfg["mucus_dualzone.inner_thickness_m"] = inner_thickness_m
        cfg["mucus_dualzone.inner_penetration"] = float(geom["inner_penetration_ref"])
        if bool(geom["lumen_top_carbon_enabled"]):
            # The parser enables carbon z-gradient by default and the binary
            # rejects z_gradient combined with the luminal Robin boundary
            # fail-closed; the verified verification-campaign Exposed-stratum
            # contract pairs the Robin keys with carbon_z_gradient=False.
            cfg["carbon_z_gradient"] = False
            cfg["mucus_dualzone.lumen_top_carbon_robin"] = True
            cfg["mucus_dualzone.lumen_top_carbon_conc_mol_m3"] = carbon_conc

    wave_f2_meta: dict[str, Any] = {
        "block": str(raw_job["block"]),
        "stratum": stratum_name,
        "oxygen_regime": o2_name,
        "supply_mult": sm,
        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
        "fail_on_negative_o2_excursion": False,
    }

    # SPD010_SURF0 successor physics applies to every amended PatchTableV2 job,
    # colicin-kernel arms included (user-approved resolution of the physics fork:
    # the kernel joins the same Schema v2 world as the demographic knots).
    adhesion = raw_cfg.get("mucosal_adhesion")
    growth = raw_cfg.get("space_limited_growth")
    motility = raw_cfg.get("motility")
    if (
        not isinstance(adhesion, dict)
        or not isinstance(growth, dict)
        or not isinstance(motility, dict)
    ):
        raise ValueError(
            f"Wave F2 {raw_job['arm_id']}: amended PatchTableV2 jobs "
            "require mucosal_adhesion, motility, and space_limited_growth blocks"
        )
    cfg.update(
        {
            "mucosal_adhesion.enabled": bool(adhesion.get("enabled")),
            "mucosal_adhesion.site_density_per_m3": float(adhesion["site_density_per_m3"]),
            "mucosal_adhesion.k_on_per_s": float(adhesion["k_on_per_s"]),
            "mucosal_adhesion.k_off_per_s": float(adhesion["k_off_per_s"]),
            "mucosal_adhesion.binding_zone_mode": str(adhesion["binding_zone_mode"]),
            "mucosal_adhesion.binding_zone_depth_m": float(adhesion["binding_zone_depth_m"]),
            "motility.enabled": bool(motility.get("enabled")),
            "motility.swim_speed": float(motility["swim_speed"]),
            "motility.energy_taxis_enabled": bool(motility["energy_taxis_enabled"]),
            "motility.energy_taxis_floor": float(motility["energy_taxis_floor"]),
            "motility.surface_sensing_enabled": bool(motility["surface_sensing_enabled"]),
            "motility.surface_sensing_depth": float(motility["surface_sensing_depth"]),
            "motility.surface_sensing_floor": float(motility["surface_sensing_floor"]),
            "space_limited_growth.enabled": bool(growth.get("enabled")),
            "space_limited_growth.mode": str(growth["mode"]),
            "space_limited_growth.probe_radius_m": float(growth["probe_radius_m"]),
            "space_limited_growth.arrest_areal_fraction": float(growth["arrest_areal_fraction"]),
            "space_limited_growth.slab_height_m": float(growth["slab_height_m"]),
        }
    )
    validate_successor_physics_config(cfg, context=f"Wave F2 {raw_job['arm_id']}")
    validate_spd010_motility_config(cfg, context=f"Wave F2 {raw_job['arm_id']}")
    wave_f2_meta["c_site"] = cfg["mucosal_adhesion.site_density_per_m3"]
    wave_f2_meta["theta_arrest"] = cfg["space_limited_growth.arrest_areal_fraction"]
    wave_f2_meta["motility_swim_speed_m_per_s"] = cfg["motility.swim_speed"]
    wave_f2_meta["motility_surface_sensing_enabled"] = cfg["motility.surface_sensing_enabled"]

    if raw_job["block"] == mod.BLOCK_COLICIN:
        if t_unit_injection is None:
            raise ValueError(
                "Colicin-kernel PatchTableV2 sub-wave requires post-Wave-F1 "
                "t_unit_patch_mol_m3 JSON injection"
            )
        cfg["b12.initial_conc"] = 1.0e-9
        cfg[RECEPTOR_BTUB_COMPETITOR_KEY] = 1.0e-9
        cfg["metabolism.b12_growth_essential"] = False
        cfg["initial_strains"] = [
            {"type": 1, "name": "ColE2_producer", "count": 40, "plasmids": ["ColE2"]},
            {"type": 2, "name": "sensitive", "count": 40, "plasmids": []},
        ]
        wave_f2_meta["t_unit_patch_mol_m3"] = float(t_unit_injection.value_mol_m3)
        wave_f2_meta["t_unit_recalibration_status"] = t_unit_injection.source_status
        wave_f2_meta["t_unit_source_sha256"] = t_unit_injection.source_sha256
        wave_f2_meta["colicin_mucus_retardation"] = float(geom["colicin_mucus_retardation"])
    else:
        cfg["initial_strains"] = [
            {"type": 1, "name": "neutral_founder", "count": 40, "plasmids": []},
        ]

    cfg["_wave_f2_metadata"] = wave_f2_meta
    assert_strict_cpp_config_keys(cfg, context=f"Wave F2 {raw_job['arm_id']}")
    validate_campaign_numerics(cfg, f"Wave F2 {raw_job['arm_id']}")
    return cfg


def build_f2a_sub_wave_configs(
    sub_wave: str,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
) -> list[WaveF2ArmSpec]:
    """Build one bounded ``<= 150``-arm F2a PatchTableV2 calibration sub-wave."""
    if sub_wave not in WAVE_F2A_SUB_WAVES:
        raise ValueError(f"Unknown F2a sub_wave {sub_wave!r}; expected one of {WAVE_F2A_SUB_WAVES}")
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    mod = load_ptv2_campaign_module()
    raw_jobs = mod.build_calibration_manifest()

    if sub_wave in F2A_REGIME_BY_SUB_WAVE:
        target_regime = F2A_REGIME_BY_SUB_WAVE[sub_wave]
        selected = [
            j
            for j in raw_jobs
            if j["block"] == mod.BLOCK_DEMOGRAPHIC and j["oxygen_regime"] == target_regime
        ]
    else:
        selected = [
            j for j in raw_jobs if j["block"] in {mod.BLOCK_VALIDATION, mod.BLOCK_COLICIN}
        ]

    arms: list[WaveF2ArmSpec] = []
    for raw in selected:
        cfg = _normalize_ptv2_job_config(
            raw,
            bio_dt_s=dt_s,
            t_unit_injection=t_unit_injection,
        )
        arms.append(
            WaveF2ArmSpec(
                sub_wave=sub_wave,
                arm_id=str(raw["arm_id"]),
                block=str(raw["block"]),
                treatment=f"{raw['stratum']}:{raw['oxygen_regime']}:s{raw['supply_mult']}",
                seed=int(raw["seed"]),
                tier="tier2_calibration",
                config=cfg,
                metadata={
                    "stratum": str(raw["stratum"]),
                    "oxygen_regime": str(raw["oxygen_regime"]),
                    "supply_mult": float(raw["supply_mult"]),
                    "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                    "bio_dt_s": dt_s,
                    "pending_wave_f0_lock": pending_lock,
                },
            )
        )
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} exceeded ceiling {MAX_ARMS_PER_SUB_WAVE}: {len(arms)}"
        )
    return arms


def build_f2a_adaptive_escalation_batches(
    knot_cv_map: dict[tuple[str, str, float], float],
    *,
    existing_n_by_knot: dict[tuple[str, str, float], int] | None = None,
    existing_seeds_by_knot: dict[tuple[str, str, float], set[int]] | None = None,
    colicin_cv_map: dict[tuple[str, str, float], float] | None = None,
    colicin_seeds_by_knot: dict[tuple[str, str, float], set[int]] | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    max_arms_per_batch: int = MAX_ARMS_PER_SUB_WAVE,
) -> dict[str, list[WaveF2ArmSpec]]:
    """Build deterministic ``<= 150``-arm adaptive escalation batches for ``CV > 0.21``."""
    if max_arms_per_batch <= 0 or max_arms_per_batch > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"max_arms_per_batch must lie in [1, {MAX_ARMS_PER_SUB_WAVE}], got {max_arms_per_batch}"
        )
    mod = load_ptv2_campaign_module()
    if existing_n_by_knot:
        for knot_key, existing_n in existing_n_by_knot.items():
            if existing_n > mod.MIN_SEEDS_PER_KNOT:
                known_seeds = (
                    existing_seeds_by_knot.get(knot_key) if existing_seeds_by_knot else None
                )
                if not known_seeds or len(known_seeds) < existing_n:
                    raise ValueError(
                        f"Follow-up adaptive escalation for knot {knot_key} with "
                        f"n={existing_n} > {mod.MIN_SEEDS_PER_KNOT} requires explicit "
                        "completed_seeds / existing_seeds_by_knot (or --results-dir) to "
                        "avoid repeating previously run escalation seeds"
                    )

    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    raw_jobs = mod.build_adaptive_escalation_jobs(
        knot_cv_map,
        existing_n_by_knot=existing_n_by_knot,
        existing_seeds_by_knot=existing_seeds_by_knot,
    )
    if colicin_cv_map:
        raw_jobs = raw_jobs + mod.build_colicin_escalation_jobs(
            colicin_cv_map, existing_seeds_by_knot=colicin_seeds_by_knot
        )
    if not raw_jobs:
        return {}

    batches: dict[str, list[WaveF2ArmSpec]] = {}
    for batch_idx, offset in enumerate(range(0, len(raw_jobs), max_arms_per_batch), start=1):
        sub_wave = f"F2a_escalation_batch_{batch_idx:02d}"
        chunk = raw_jobs[offset : offset + max_arms_per_batch]
        batch_arms: list[WaveF2ArmSpec] = []
        for raw in chunk:
            cfg = _normalize_ptv2_job_config(
                raw, bio_dt_s=dt_s, t_unit_injection=t_unit_injection
            )
            key = (str(raw["stratum"]), str(raw["oxygen_regime"]), float(raw["supply_mult"]))
            batch_arms.append(
                WaveF2ArmSpec(
                    sub_wave=sub_wave,
                    arm_id=str(raw["arm_id"]),
                    block=f"{raw['block']}_escalation",
                    treatment=f"{raw['stratum']}:{raw['oxygen_regime']}:s{raw['supply_mult']}",
                    seed=int(raw["seed"]),
                    tier="tier2_adaptive_escalation",
                    config=cfg,
                    metadata={
                        "stratum": str(raw["stratum"]),
                        "oxygen_regime": str(raw["oxygen_regime"]),
                        "supply_mult": float(raw["supply_mult"]),
                        "triggering_cv": float(knot_cv_map.get(key, math.nan)),
                        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                        "bio_dt_s": dt_s,
                        "pending_wave_f0_lock": pending_lock,
                    },
                )
            )
        batches[sub_wave] = batch_arms
    return batches


def build_f2b_spat_microscopy_configs(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F2B_DEFAULT_SEEDS,
    live_immigration_z_slab_fraction: float | None = None,
) -> list[WaveF2ArmSpec]:
    """Build C++ Layer-2 lean-snapshot microscopy batch configs (``SPAT-08/09/03``)."""
    if len(seeds) < 10:
        raise ValueError(f"F2b_spat_microscopy requires n >= 10 seeds/condition, got {len(seeds)}")
    if live_immigration_z_slab_fraction is not None:
        sf = float(live_immigration_z_slab_fraction)
        if not math.isfinite(sf) or sf <= 0.0 or sf > 1.0:
            raise ValueError(
                f"live_immigration_z_slab_fraction must lie in (0, 1], got {live_immigration_z_slab_fraction!r}"
            )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    mod = load_ptv2_campaign_module()
    arms: list[WaveF2ArmSpec] = []

    for cond in F2B_SPAT_CONDITIONS:
        o2_name = str(cond["oxygen_regime"])
        if o2_name not in mod.OXYGEN_REGIMES:
            raise ValueError(f"Unknown Stage-0 DtN oxygen regime: {o2_name!r}")
        nx = int(cond["lattice_nx"])
        ny = int(cond["lattice_ny"])
        n_patches = nx * ny
        live_audit_indices = sorted(
            {
                (ny // 4) * nx + (nx // 4),
                (ny // 4) * nx + (3 * nx // 4),
                (3 * ny // 4) * nx + (nx // 4),
                (3 * ny // 4) * nx + (3 * nx // 4),
            }
        )
        for seed in seeds:
            arm_id = f"f2b_{cond['condition_id']}_seed{seed}"
            cfg: dict[str, Any] = {
                "seed": int(seed),
                "bio_dt": dt_s,
                "total_time": SPAT_MICROSCOPY_HORIZON_S,
                # Locked SPD010_SURF0 successor physics, inherited by the live
                # audit patches (live_physics_mode="inherit").  Mirrors the
                # verified post-PR #657 production contract in
                # scripts/generate_patch_table_v2_campaign.py.
                "motility.enabled": True,
                "motility.swim_speed": float(mod.SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S),
                "motility.energy_taxis_enabled": bool(mod.SUCCESSOR_MOTILITY_ENERGY_TAXIS_ENABLED),
                "motility.energy_taxis_floor": float(mod.SUCCESSOR_MOTILITY_ENERGY_TAXIS_FLOOR),
                "motility.surface_sensing_enabled": bool(mod.SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED),
                "motility.surface_sensing_depth": 10.0e-6,
                "motility.surface_sensing_floor": 0.3,
                "mucosal_adhesion.enabled": True,
                "mucosal_adhesion.site_density_per_m3": float(mod.SUCCESSOR_C_SITE_PER_M3),
                "mucosal_adhesion.k_on_per_s": float(mod.SUCCESSOR_K_ON_PER_S),
                "mucosal_adhesion.k_off_per_s": float(mod.SUCCESSOR_K_OFF_PER_S),
                "mucosal_adhesion.binding_zone_mode": str(mod.SUCCESSOR_BINDING_ZONE_MODE),
                "mucosal_adhesion.binding_zone_depth_m": 0.0,
                "space_limited_growth.enabled": True,
                "space_limited_growth.mode": "projected_2d",
                "space_limited_growth.probe_radius_m": float(mod.SUCCESSOR_PROBE_RADIUS_M),
                "space_limited_growth.arrest_areal_fraction": float(mod.SUCCESSOR_THETA_ARREST),
                "space_limited_growth.slab_height_m": float(mod.SUCCESSOR_SLAB_HEIGHT_M),
                "domain_x": 300.0e-6,
                "domain_y": 300.0e-6,
                "domain_z": float(cond["patch_depth_m"]),
                "qssa.drift_envelope_policy": "auto",
                "closure.enforce_reaction_clip": True,
                "qssa.fmm_near_cutoff": 20.0e-6,
                "metabolism.yield_carbon": float(mod.LOCKED_PINS["yield_carbon_mol_per_kg"]),
                "metabolism.acid_inhibition_enabled": False,
                "metabolism.acid_inhibition_Ki": float(mod.LOCKED_PINS["acid_inhibition_Ki_mM"]),
                "oxygen.preset": o2_name,
                "_oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                "initial_strains": [
                    {"type": 1, "name": "focal_ecoli", "count": 20, "plasmids": []},
                ],
                "layer2": {
                    "enabled": True,
                    "n_patches": n_patches,
                    "patch_lateral_m": 60.0e-6,
                    "patch_depth_m": float(cond["patch_depth_m"]),
                    "mucus_thickness_m": float(cond["patch_depth_m"]),
                    "use_dualzone_150um_stratum": bool(cond["use_dualzone_150um_stratum"]),
                    "inner_penetration": float(cond["inner_penetration"]),
                    "outer_retention": float(cond["outer_retention"]),
                    "lattice_enabled": bool(cond["lattice_enabled"]),
                    "lattice_nx": nx,
                    "lattice_ny": ny,
                    "patch_spacing_um": 60.0,
                    "lattice_p_local": float(cond["lattice_p_local"]),
                    "lattice_periodic_bc": True,
                    # Established-community seeding mirroring the locked
                    # Layer-2 segment contract: live audit patches are seeded
                    # once at t=0 from their host lattice patch's colonists,
                    # so sparse initial occupancy leaves them empty forever
                    # (the ADV-015 landmine the first production launch
                    # reproduced).  Full initial occupancy is the locked
                    # contract for colonized mucosal segments — except the
                    # SPAT-03 clustering pair, where full occupancy forces
                    # binary Moran's I to a degenerate 0.0 vs 0.0 by
                    # construction (see the condition dicts).
                    "initial_patch_fraction": float(cond.get("initial_patch_fraction", 1.0)),
                    "initial_founder_cells": 20,
                    "initial_pool_cells": 120,
                    # Continuous luminal inoculation of live audit patches
                    # (F2B_LIVE_PATCH_COLLAPSE_DIAGNOSIS.md, repair section):
                    # lattice re-entry is structurally inert against the
                    # contraction attrition valve, so the mucosal community is
                    # sustained by continuous luminal seeding — the physical
                    # picture of the real gut.  0.02 cells/s/patch calibrated
                    # on healthy_proximal (hardest oxygenated case) sustains a
                    # balanced quasi-steady community in all four audit
                    # patches; disclosed Grade-C structural prior.
                    "live_immigration_rate_per_s": 0.02,
                    **(
                        {"live_immigration_z_slab_fraction": float(live_immigration_z_slab_fraction)}
                        if live_immigration_z_slab_fraction is not None
                        else {}
                    ),
                    "live_physics_mode": "inherit",
                    "live_oxygen_preset": o2_name,
                    "audit": {
                        "patch_indices": live_audit_indices.copy(),
                        "halt_on_exceed": False,
                    },
                    "summary_interval_steps": max(1, round(SPAT_SNAPSHOT_INTERVAL_S / dt_s)),
                    "timeseries_file": f"out/{arm_id}_ts.csv",
                    "provenance_file": f"out/{arm_id}_prov.json",
                    "lean_snapshot_file": f"out/{arm_id}_lean_snapshot.h5",
                    "lean_snapshot_interval_steps": max(1, round(SPAT_SNAPSHOT_INTERVAL_S / dt_s)),
                    "lean_snapshot_patch_spacing_um": 60.0,
                },
                "_wave_f2_layer2_spec": {
                    "c1_mucus_weights": dict(LOCKED_C1_MUCUS_WEIGHTS),
                    "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                    "f_ecoli": 0.003,
                    "lean_snapshot_schema": {
                        "schema_version": "1.0.0",
                        "agent_record_bytes": 30,
                        "lattice_patch_record_bytes": 18,
                        "snapshot_interval_s": SPAT_SNAPSHOT_INTERVAL_S,
                        "output_file": f"out/{arm_id}_lean_snapshot.h5",
                    },
                    "cpp_lean_snapshot_writer_wiring_required": False,
                    "cpp_writer_prerequisite": (
                        "Completed: MucusSegment::init() validates layer2.lean_snapshot_* "
                        "keys and MucusSegment::run() invokes "
                        "gutibm::write_lean_microscopy_snapshot() directly."
                    ),
                },
                "_off_sandbox_czi_psf_scope": dict(OFF_SANDBOX_CZI_PSF_SCOPE),
            }
            assert_strict_cpp_config_keys(cfg, context=f"Wave F2 {WAVE_F2B_SUB_WAVE} {arm_id}")
            validate_campaign_numerics(cfg, f"Wave F2 {WAVE_F2B_SUB_WAVE} {arm_id}")
            arms.append(
                WaveF2ArmSpec(
                    sub_wave=WAVE_F2B_SUB_WAVE,
                    arm_id=arm_id,
                    block="spat_lean_microscopy",
                    treatment=str(cond["condition_id"]),
                    seed=int(seed),
                    tier="tier1_microscopy",
                    config=cfg,
                    metadata={
                        "condition_id": str(cond["condition_id"]),
                        "target_ids": list(cond["target_ids"]),
                        "oxygen_regime": o2_name,
                        "inner_penetration": float(cond["inner_penetration"]),
                        "outer_retention": float(cond["outer_retention"]),
                        "lattice_nx": nx,
                        "lattice_ny": ny,
                        "lattice_p_local": float(cond["lattice_p_local"]),
                        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                        "bio_dt_s": dt_s,
                        "pending_wave_f0_lock": pending_lock,
                    },
                )
            )

    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"{WAVE_F2B_SUB_WAVE} exceeded ceiling {MAX_ARMS_PER_SUB_WAVE}: {len(arms)}"
        )
    return arms


def build_f2c_b4_v2_paired_configs(
    *,
    t_unit_injection: TUnitPatchInjection,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F2C_DEFAULT_SEEDS,
    patch_table_v2_path: str = "data/patch_table_v2_locked.json",
) -> list[WaveF2ArmSpec]:
    """Build Tier-2 ``n = 20`` paired ``B4 v2`` arms (40 jobs = 20 producer + 20 kill_null)."""
    if len(seeds) != 20 or len(set(seeds)) != 20:
        raise ValueError(
            f"F2c_b4_v2_paired requires exactly 20 unique paired seeds (40 jobs), got {len(seeds)}"
        )
    if t_unit_injection is None:
        raise ValueError(
            "F2c_b4_v2_paired requires post-Wave-F1 t_unit_patch_mol_m3 JSON injection"
        )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms: list[WaveF2ArmSpec] = []

    for seed in seeds:
        for treatment in ("cole2_producer", "kill_null"):
            arm_id = f"f2c_b4v2_{treatment}_seed{seed}"
            sens_strain: dict[str, Any] = {
                "type": 2,
                "name": "sensitive",
                "count": 10,
                "plasmids": [],
            }

            strains = [
                {
                    "type": 1,
                    "name": "ColE2_producer",
                    "count": 10,
                    "plasmids": ["ColE2"],
                },
                sens_strain,
            ]
            cfg: dict[str, Any] = {
                "seed": int(seed),
                "bio_dt": dt_s,
                "total_time": B4_V2_HORIZON_S,
                "domain_x": 300.0e-6,
                "domain_y": 300.0e-6,
                "domain_z": 150.0e-6,
                "closure.enforce_reaction_clip": True,
                "_oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                "initial_strains": strains,
                "layer2": {
                    "enabled": True,
                    "n_patches": 100,
                    "patch_lateral_m": 300.0e-6,
                    "patch_depth_m": 150.0e-6,
                    "mucus_thickness_m": 150.0e-6,
                    "use_dualzone_150um_stratum": True,
                    "inner_penetration": 0.40,
                    "outer_retention": 0.50,
                    "use_patch_table_v2": True,
                    "patch_table_v2_path": patch_table_v2_path,
                    "allow_reference_patch_table_v2": False,
                    "allow_legacy_v1_schema": False,
                    "genotype_aware_tabulated": True,
                    "colicin_enabled": True,
                    "colicin_receptor": "BtuB",
                    "colicin_ligand_conc_mol_m3": 1.0e-9,
                    "t_unit_patch_mol_m3": float(t_unit_injection.value_mol_m3),
                    "t_unit_recalibration_status": t_unit_injection.schema_v2_status,
                    "live_oxygen_preset": "tissue_robin_healthy_dtn",
                    "initial_patch_fraction": 1.0,
                    "initial_founder_cells": 20,
                    "initial_pool_cells": 120,
                    "contraction_rate_per_min": 0.5,
                    "agent_loss_fraction": 0.2,
                    "transit_half_life_s": 7200.0,
                    "reattach_prob_per_transit": 0.5,
                    "establish_prob_single": 0.05,
                    "bloom_factor": 100.0,
                    "bloom_sustain_s": 3600.0,
                    "invalid_patch_fraction_stop": 1.0,
                    "summary_interval_steps": max(1, round(3600.0 / dt_s)),
                    "timeseries_file": f"out/{arm_id}_ts.csv",
                    "provenance_file": f"out/{arm_id}_prov.json",
                    # B4 v2 scoring needs the final genotype census (producer
                    # fraction), which exists only in the checkpoint h5
                    # (write_genotype_tabulated_state).  Without this artifact
                    # the arms are scientifically null: the first production
                    # run completed cleanly yet carried no scoring inputs.
                    "checkpoint_file": f"out/{arm_id}_checkpoint.h5",
                    "checkpoint_final": True,
                },
                "_wave_f2_layer2_spec": {
                    "c1_mucus_weights": dict(LOCKED_C1_MUCUS_WEIGHTS),
                    "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                    "forbid_uniform_k_dilution_for_colicins": True,
                    "f_ecoli": 0.003,
                    "t_unit_wave_f1_status": t_unit_injection.source_status,
                    "t_unit_source_sha256": t_unit_injection.source_sha256,
                },
            }
            if treatment == "kill_null":
                cfg["layer2"]["colicin_enabled"] = False
            assert_strict_cpp_config_keys(cfg, context=f"Wave F2 {WAVE_F2C_SUB_WAVE} {arm_id}")
            validate_f2c_pure_tabulated_config(cfg, context=f"Wave F2 {WAVE_F2C_SUB_WAVE} {arm_id}")
            arms.append(
                WaveF2ArmSpec(
                    sub_wave=WAVE_F2C_SUB_WAVE,
                    arm_id=arm_id,
                    block="b4_v2_paired",
                    treatment=treatment,
                    seed=int(seed),
                    tier="tier2_paired",
                    config=cfg,
                    metadata={
                        "pair_seed": int(seed),
                        "treatment": treatment,
                        "oxygen_regime": "tissue_robin_healthy_dtn",
                        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                        "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                        **(
                            {"clean_kill_null_method": "layer2_colicin_disabled_btub_expression_preserved_pure_tabulated"}
                            if treatment == "kill_null"
                            else {}
                        ),
                        "t_unit_patch_mol_m3": float(t_unit_injection.value_mol_m3),
                        "t_unit_wave_f1_status": t_unit_injection.source_status,
                        "t_unit_source_sha256": t_unit_injection.source_sha256,
                        "bio_dt_s": dt_s,
                        "pending_wave_f0_lock": pending_lock,
                    },
                )
            )

    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"{WAVE_F2C_SUB_WAVE} exceeded ceiling {MAX_ARMS_PER_SUB_WAVE}: {len(arms)}"
        )
    return arms


def build_f2b_uniform_z_control_configs(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F2B_UNIFORM_Z_DEFAULT_SEEDS,
    live_immigration_z_slab_fraction: float = F2B_UNIFORM_Z_SLAB_FRACTION,
) -> list[WaveF2ArmSpec]:
    """Build 40-arm F2b depth-uniform inoculation control (ADV-049).

    Pairs ``n = 20`` seeds across ``healthy_distal_uniform_z`` and
    ``inflamed_distal_uniform_z`` with ``layer2.live_immigration_z_slab_fraction = 1.0``
    so continuous luminal inoculation is distributed uniformly across the entire
    ``150 um`` mucus slab, decomposing top-slab boundary confounding and the
    colitis sterility inversion.
    """
    if len(seeds) < 20 or len(set(seeds)) != len(seeds):
        raise ValueError(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} requires >= 20 unique paired seeds (40 arms), "
            f"got {len(seeds)} ({len(set(seeds))} unique)"
        )
    slab_frac = float(live_immigration_z_slab_fraction)
    if not math.isfinite(slab_frac) or slab_frac <= 0.0 or slab_frac > 1.0:
        raise ValueError(
            f"live_immigration_z_slab_fraction must lie in (0, 1], got {live_immigration_z_slab_fraction!r}"
        )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    mod = load_ptv2_campaign_module()
    arms: list[WaveF2ArmSpec] = []

    for cond in F2B_UNIFORM_Z_CONDITIONS:
        o2_name = str(cond["oxygen_regime"])
        if o2_name not in mod.OXYGEN_REGIMES:
            raise ValueError(f"Unknown Stage-0 DtN oxygen regime: {o2_name!r}")
        nx = int(cond["lattice_nx"])
        ny = int(cond["lattice_ny"])
        n_patches = nx * ny
        live_audit_indices = sorted(
            {
                (ny // 4) * nx + (nx // 4),
                (ny // 4) * nx + (3 * nx // 4),
                (3 * ny // 4) * nx + (nx // 4),
                (3 * ny // 4) * nx + (3 * nx // 4),
            }
        )
        for seed in seeds:
            arm_id = f"f2b_uz_{cond['condition_id']}_seed{seed}"
            cfg: dict[str, Any] = {
                "seed": int(seed),
                "bio_dt": dt_s,
                "total_time": SPAT_MICROSCOPY_HORIZON_S,
                "motility.enabled": True,
                "motility.swim_speed": float(mod.SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S),
                "motility.energy_taxis_enabled": bool(mod.SUCCESSOR_MOTILITY_ENERGY_TAXIS_ENABLED),
                "motility.energy_taxis_floor": float(mod.SUCCESSOR_MOTILITY_ENERGY_TAXIS_FLOOR),
                "motility.surface_sensing_enabled": bool(
                    mod.SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED
                ),
                "motility.surface_sensing_depth": 10.0e-6,
                "motility.surface_sensing_floor": 0.3,
                "mucosal_adhesion.enabled": True,
                "mucosal_adhesion.site_density_per_m3": float(mod.SUCCESSOR_C_SITE_PER_M3),
                "mucosal_adhesion.k_on_per_s": float(mod.SUCCESSOR_K_ON_PER_S),
                "mucosal_adhesion.k_off_per_s": float(mod.SUCCESSOR_K_OFF_PER_S),
                "mucosal_adhesion.binding_zone_mode": str(mod.SUCCESSOR_BINDING_ZONE_MODE),
                "mucosal_adhesion.binding_zone_depth_m": 0.0,
                "space_limited_growth.enabled": True,
                "space_limited_growth.mode": "projected_2d",
                "space_limited_growth.probe_radius_m": float(mod.SUCCESSOR_PROBE_RADIUS_M),
                "space_limited_growth.arrest_areal_fraction": float(mod.SUCCESSOR_THETA_ARREST),
                "space_limited_growth.slab_height_m": float(mod.SUCCESSOR_SLAB_HEIGHT_M),
                "domain_x": 300.0e-6,
                "domain_y": 300.0e-6,
                "domain_z": float(cond["patch_depth_m"]),
                "qssa.drift_envelope_policy": "auto",
                "closure.enforce_reaction_clip": True,
                "qssa.fmm_near_cutoff": 20.0e-6,
                "metabolism.yield_carbon": float(mod.LOCKED_PINS["yield_carbon_mol_per_kg"]),
                "metabolism.acid_inhibition_enabled": False,
                "metabolism.acid_inhibition_Ki": float(mod.LOCKED_PINS["acid_inhibition_Ki_mM"]),
                "oxygen.preset": o2_name,
                "_oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                "initial_strains": [
                    {"type": 1, "name": "focal_ecoli", "count": 20, "plasmids": []},
                ],
                "layer2": {
                    "enabled": True,
                    "n_patches": n_patches,
                    "patch_lateral_m": 60.0e-6,
                    "patch_depth_m": float(cond["patch_depth_m"]),
                    "mucus_thickness_m": float(cond["patch_depth_m"]),
                    "use_dualzone_150um_stratum": bool(cond["use_dualzone_150um_stratum"]),
                    "inner_penetration": float(cond["inner_penetration"]),
                    "outer_retention": float(cond["outer_retention"]),
                    "lattice_enabled": bool(cond["lattice_enabled"]),
                    "lattice_nx": nx,
                    "lattice_ny": ny,
                    "patch_spacing_um": 60.0,
                    "lattice_p_local": float(cond["lattice_p_local"]),
                    "lattice_periodic_bc": True,
                    "initial_patch_fraction": 1.0,
                    "initial_founder_cells": 20,
                    "initial_pool_cells": 120,
                    "live_immigration_rate_per_s": 0.02,
                    "live_immigration_z_slab_fraction": slab_frac,
                    "live_physics_mode": "inherit",
                    "live_oxygen_preset": o2_name,
                    "audit": {
                        "patch_indices": live_audit_indices.copy(),
                        "halt_on_exceed": False,
                    },
                    "summary_interval_steps": max(1, round(SPAT_SNAPSHOT_INTERVAL_S / dt_s)),
                    "timeseries_file": f"out/{arm_id}_ts.csv",
                    "provenance_file": f"out/{arm_id}_prov.json",
                    "lean_snapshot_file": f"out/{arm_id}_lean_snapshot.h5",
                    "lean_snapshot_interval_steps": max(1, round(SPAT_SNAPSHOT_INTERVAL_S / dt_s)),
                    "lean_snapshot_patch_spacing_um": 60.0,
                },
                "_wave_f2_layer2_spec": {
                    "c1_mucus_weights": dict(LOCKED_C1_MUCUS_WEIGHTS),
                    "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                    "f_ecoli": 0.003,
                    "inoculation_mode": "uniform_z_150um",
                    "live_immigration_z_slab_fraction": slab_frac,
                    "lean_snapshot_schema": {
                        "schema_version": "1.0.0",
                        "agent_record_bytes": 30,
                        "lattice_patch_record_bytes": 18,
                        "snapshot_interval_s": SPAT_SNAPSHOT_INTERVAL_S,
                        "output_file": f"out/{arm_id}_lean_snapshot.h5",
                    },
                    "cpp_lean_snapshot_writer_wiring_required": False,
                    "cpp_writer_prerequisite": (
                        "Completed: MucusSegment::init() validates layer2.lean_snapshot_* and "
                        "layer2.live_immigration_z_slab_fraction keys and MucusSegment::run() "
                        "invokes gutibm::write_lean_microscopy_snapshot() directly."
                    ),
                },
                "_off_sandbox_czi_psf_scope": dict(OFF_SANDBOX_CZI_PSF_SCOPE),
            }
            assert_strict_cpp_config_keys(
                cfg, context=f"Wave F2 {WAVE_F2B_UNIFORM_Z_SUB_WAVE} {arm_id}"
            )
            validate_campaign_numerics(cfg, f"Wave F2 {WAVE_F2B_UNIFORM_Z_SUB_WAVE} {arm_id}")
            arms.append(
                WaveF2ArmSpec(
                    sub_wave=WAVE_F2B_UNIFORM_Z_SUB_WAVE,
                    arm_id=arm_id,
                    block="spat_uniform_z_control",
                    treatment=str(cond["condition_id"]),
                    seed=int(seed),
                    tier="tier2_microscopy_control",
                    config=cfg,
                    metadata={
                        "condition_id": str(cond["condition_id"]),
                        "target_ids": list(cond["target_ids"]),
                        "oxygen_regime": o2_name,
                        "inner_penetration": float(cond["inner_penetration"]),
                        "outer_retention": float(cond["outer_retention"]),
                        "lattice_nx": nx,
                        "lattice_ny": ny,
                        "lattice_p_local": float(cond["lattice_p_local"]),
                        "inoculation_mode": "uniform_z_150um",
                        "live_immigration_z_slab_fraction": slab_frac,
                        "mucus_slab_depth_um": float(cond["patch_depth_m"]) * 1.0e6,
                        "pair_seed": int(seed),
                        "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                        "bio_dt_s": dt_s,
                        "pending_wave_f0_lock": pending_lock,
                    },
                )
            )

    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} exceeded ceiling {MAX_ARMS_PER_SUB_WAVE}: {len(arms)}"
        )
    return arms


def build_f2a_colicin_robustness_90_configs(
    *,
    t_unit_injection: TUnitPatchInjection,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] | None = None,
) -> list[WaveF2ArmSpec]:
    """Build 90-arm expanded colicin-kernel robustness sub-wave (ADV-051).

    Covers supply boundaries and murine Strep-SPF antibiotic oxygenation:
      - 3 strata x s in {0.25, 4.0} x tissue_robin_healthy_dtn x 10 seeds = 60 arms
      - 3 strata x s = 1.0 x tissue_robin_antibiotic_dtn x 10 seeds = 30 arms
    Total = 90 CPU-Spot arms (<= 150 ceiling).
    """
    if t_unit_injection is None:
        raise ValueError(
            f"{WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE} requires post-Wave-F1 "
            "t_unit_patch_mol_m3 JSON injection"
        )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    mod = load_ptv2_campaign_module()
    active_seeds = tuple(mod.DEFAULT_SEEDS) if seeds is None else tuple(int(s) for s in seeds)
    if len(active_seeds) < 10 or len(set(active_seeds)) != len(active_seeds):
        raise ValueError(
            f"{WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE} requires >= 10 unique seeds/knot, "
            f"got {len(active_seeds)} ({len(set(active_seeds))} unique)"
        )

    arms: list[WaveF2ArmSpec] = []
    for o2_name, o2_short, supply_mults in F2A_COLICIN_ROBUSTNESS_GRID:
        if o2_name not in mod.OXYGEN_REGIMES:
            raise ValueError(f"Unknown Stage-0 DtN oxygen regime: {o2_name!r}")
        for stratum_name, geom in mod.GEOMETRY_STRATA.items():
            for sm in supply_mults:
                sm_tag = str(sm).replace(".", "p")
                for seed in active_seeds:
                    raw = mod._build_colicin_job(stratum_name, geom, sm, int(seed))
                    raw["oxygen_regime"] = o2_name
                    raw["arm_id"] = f"colicin_{stratum_name}_{o2_short}_s{sm_tag}_seed{int(seed)}"
                    cfg = _normalize_ptv2_job_config(
                        raw,
                        bio_dt_s=dt_s,
                        t_unit_injection=t_unit_injection,
                    )
                    arms.append(
                        WaveF2ArmSpec(
                            sub_wave=WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
                            arm_id=str(raw["arm_id"]),
                            block="colicin_kernel_robustness",
                            treatment=f"{stratum_name}:{o2_name}:s{sm}",
                            seed=int(seed),
                            tier="tier2_colicin_robustness",
                            config=cfg,
                            metadata={
                                "stratum": str(stratum_name),
                                "oxygen_regime": o2_name,
                                "supply_mult": float(sm),
                                "t_unit_patch_mol_m3": float(t_unit_injection.value_mol_m3),
                                "t_unit_wave_f1_status": t_unit_injection.source_status,
                                "t_unit_source_sha256": t_unit_injection.source_sha256,
                                "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
                                "bio_dt_s": dt_s,
                                "pending_wave_f0_lock": pending_lock,
                            },
                        )
                    )

    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"{WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE} exceeded ceiling "
            f"{MAX_ARMS_PER_SUB_WAVE}: {len(arms)}"
        )
    return arms


def build_wave_f2_sub_wave(
    sub_wave: str,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
) -> list[WaveF2ArmSpec]:
    """Dispatch builder for any base or extended Wave F2 sub-wave."""
    if sub_wave in WAVE_F2A_SUB_WAVES:
        return build_f2a_sub_wave_configs(
            sub_wave,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
            t_unit_injection=t_unit_injection,
        )
    if sub_wave == WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE:
        if t_unit_injection is None:
            raise ValueError(
                f"{WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE} requires post-Wave-F1 "
                "t_unit_patch_mol_m3 JSON injection"
            )
        return build_f2a_colicin_robustness_90_configs(
            t_unit_injection=t_unit_injection,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        )
    if sub_wave == WAVE_F2B_SUB_WAVE:
        return build_f2b_spat_microscopy_configs(
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        )
    if sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE:
        return build_f2b_uniform_z_control_configs(
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        )
    if sub_wave == WAVE_F2C_SUB_WAVE:
        if t_unit_injection is None:
            raise ValueError(
                "F2c_b4_v2_paired requires post-Wave-F1 t_unit_patch_mol_m3 JSON injection"
            )
        return build_f2c_b4_v2_paired_configs(
            t_unit_injection=t_unit_injection,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        )
    raise ValueError(
        f"Unknown Wave F2 sub_wave {sub_wave!r}; expected one of {WAVE_F2_ALL_SUB_WAVES}"
    )
