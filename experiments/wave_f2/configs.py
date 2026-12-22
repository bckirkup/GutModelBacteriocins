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
    if status != POST_WAVE_F1_CALIBRATED_STATUS:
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
        source_status=status,
        schema_v2_status=SCHEMA_V2_CALIBRATED_STATUS,
        source_path=str(trusted),
        source_sha256=sha256,
        ci95_low=ci95_low,
        ci95_high=ci95_high,
        ci95_ratio=ci95_ratio,
        btub_log_rmse=btub_val,
    )


def _normalize_ptv2_job_config(
    raw_job: dict[str, Any],
    *,
    bio_dt_s: float,
    t_unit_injection: TUnitPatchInjection | None = None,
) -> dict[str, Any]:
    """Attach flat Cycle-3 numerics, Stage-0 DtN O2, and parameterized bio_dt."""
    mod = load_ptv2_campaign_module()
    cfg = copy.deepcopy(raw_job["config"])
    o2_name = str(raw_job["oxygen_regime"])
    if o2_name not in mod.OXYGEN_REGIMES:
        raise ValueError(f"Unsupported oxygen_regime {o2_name!r} in PatchTableV2 job")
    o2 = mod.OXYGEN_REGIMES[o2_name]

    dom = cfg["domain"]
    hi = dom["hi"]
    lo = dom["lo"]
    dx = float(hi[0]) - float(lo[0])
    dy = float(hi[1]) - float(lo[1])
    dz = float(hi[2]) - float(lo[2])

    cfg["seed"] = int(raw_job["seed"])
    cfg["bio_dt"] = float(bio_dt_s)
    cfg["time"]["bio_dt"] = float(bio_dt_s)
    cfg["total_time"] = float(cfg["time"]["total_time"])
    cfg["domain_x"] = dx
    cfg["domain_y"] = dy
    cfg["domain_z"] = dz

    for key, val in DEFAULT_CAMPAIGN_NUMERICS.items():
        cfg[key] = val
    cfg["oxygen.preset"] = o2_name

    if "oxygen" not in cfg:
        cfg["oxygen"] = {
            "preset": o2_name,
            "enabled": o2["enabled"],
            "epithelial_conc": o2["tissue_conc_mol_m3"],
            "epithelial_transfer_coeff": o2["transfer_coeff_m_per_s"],
            "vbf_sink": o2["vbf_sink_per_s"],
            "luminal_robin_enabled": o2["luminal_robin_enabled"],
            "luminal_boundary_conc": o2["luminal_boundary_conc_mol_m3"],
            "luminal_transfer_coeff": o2["luminal_transfer_coeff_m_per_s"],
            "luminal_dtn_auto": o2["luminal_robin_enabled"],
            "robin_face_extrapolated": o2["robin_face_extrapolated"],
            "implicit_agent_sink": True,
            "z_coupled_vbf_splitting": True,
        }

    if "metabolism" not in cfg:
        cfg["metabolism"] = {
            "yield_carbon": float(mod.LOCKED_PINS["yield_carbon_mol_per_kg"]),
            "acid_inhibition_enabled": bool(mod.LOCKED_PINS["acid_inhibition_enabled"]),
            "acid_inhibition_Ki": float(mod.LOCKED_PINS["acid_inhibition_Ki_mM"]),
            "uptake_limit": "delivery",
            "delivery_far_field_radius": 1.0e-5,
        }

    if "closure" not in cfg:
        cfg["closure"] = {
            "enforce_reaction_clip": True,
            "reaction_clip_tolerance_fraction": MAX_CLIP_TO_FLUX_RATIO,
            "fail_on_negative_o2_excursion": True,
        }

    cfg["oxygen_preset_hash"] = CANONICAL_OXYGEN_PRESET_HASH

    if raw_job["block"] == mod.BLOCK_COLICIN:
        if t_unit_injection is None:
            raise ValueError(
                "Colicin-kernel PatchTableV2 sub-wave requires post-Wave-F1 "
                "t_unit_patch_mol_m3 JSON injection"
            )
        cfg["t_unit_patch_mol_m3"] = float(t_unit_injection.value_mol_m3)
        cfg["t_unit_recalibration_status"] = t_unit_injection.source_status
        cfg["t_unit_source_sha256"] = t_unit_injection.source_sha256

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
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    max_arms_per_batch: int = MAX_ARMS_PER_SUB_WAVE,
) -> dict[str, list[WaveF2ArmSpec]]:
    """Build deterministic ``<= 150``-arm adaptive escalation batches for ``CV > 0.21``."""
    if max_arms_per_batch <= 0 or max_arms_per_batch > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"max_arms_per_batch must lie in [1, {MAX_ARMS_PER_SUB_WAVE}], got {max_arms_per_batch}"
        )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    mod = load_ptv2_campaign_module()
    raw_jobs = mod.build_adaptive_escalation_jobs(
        knot_cv_map,
        existing_n_by_knot=existing_n_by_knot,
        existing_seeds_by_knot=existing_seeds_by_knot,
    )
    if not raw_jobs:
        return {}

    batches: dict[str, list[WaveF2ArmSpec]] = {}
    for batch_idx, offset in enumerate(range(0, len(raw_jobs), max_arms_per_batch), start=1):
        sub_wave = f"F2a_escalation_batch_{batch_idx:02d}"
        chunk = raw_jobs[offset : offset + max_arms_per_batch]
        batch_arms: list[WaveF2ArmSpec] = []
        for raw in chunk:
            cfg = _normalize_ptv2_job_config(raw, bio_dt_s=dt_s)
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
) -> list[WaveF2ArmSpec]:
    """Build C++ Layer-2 lean-snapshot microscopy batch configs (``SPAT-08/09/03``)."""
    if len(seeds) < 10:
        raise ValueError(f"F2b_spat_microscopy requires n >= 10 seeds/condition, got {len(seeds)}")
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
        for seed in seeds:
            arm_id = f"f2b_{cond['condition_id']}_seed{seed}"
            cfg: dict[str, Any] = {
                "seed": int(seed),
                "bio_dt": dt_s,
                "total_time": SPAT_MICROSCOPY_HORIZON_S,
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
                "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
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
                    "c1_mucus_weights": dict(LOCKED_C1_MUCUS_WEIGHTS),
                    "lattice_enabled": bool(cond["lattice_enabled"]),
                    "lattice_nx": nx,
                    "lattice_ny": ny,
                    "patch_spacing_um": 60.0,
                    "lattice_p_local": float(cond["lattice_p_local"]),
                    "lattice_periodic_bc": True,
                    "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                    "f_ecoli": 0.003,
                    "live_physics_mode": "inherit",
                    "live_oxygen_preset": o2_name,
                    "summary_interval_steps": max(1, round(SPAT_SNAPSHOT_INTERVAL_S / dt_s)),
                    "lean_snapshot_schema": {
                        "schema_version": "1.0.0",
                        "agent_record_bytes": 30,
                        "lattice_patch_record_bytes": 18,
                        "snapshot_interval_s": SPAT_SNAPSHOT_INTERVAL_S,
                        "output_file": f"out/{arm_id}_lean_snapshot.h5",
                    },
                    "timeseries_file": f"out/{arm_id}_ts.csv",
                    "provenance_file": f"out/{arm_id}_prov.json",
                },
                "off_sandbox_czi_psf_scope": dict(OFF_SANDBOX_CZI_PSF_SCOPE),
            }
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
    mod = load_ptv2_campaign_module()
    arms: list[WaveF2ArmSpec] = []

    for seed in seeds:
        for treatment in ("cole2_producer", "kill_null"):
            arm_id = f"f2c_b4v2_{treatment}_seed{seed}"
            sens_strain: dict[str, Any] = {
                "type": 2,
                "name": "sensitive_btub_null" if treatment == "kill_null" else "sensitive",
                "count": 10,
                "plasmids": [],
            }
            if treatment == "kill_null":
                sens_strain["receptors"] = {"BtuB": 0.0}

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
                "qssa.drift_envelope_policy": "auto",
                "closure.enforce_reaction_clip": True,
                "qssa.fmm_near_cutoff": 20.0e-6,
                "metabolism.yield_carbon": float(mod.LOCKED_PINS["yield_carbon_mol_per_kg"]),
                "metabolism.acid_inhibition_enabled": False,
                "metabolism.acid_inhibition_Ki": float(mod.LOCKED_PINS["acid_inhibition_Ki_mM"]),
                "b12.initial_conc": 1.0e-9,
                "receptor.btub_competitor_conc": 1.0e-9,
                "metabolism.b12_growth_essential": False,
                "oxygen.preset": "tissue_robin_healthy_dtn",
                "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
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
                    "c1_mucus_weights": dict(LOCKED_C1_MUCUS_WEIGHTS),
                    "microcolony_coupling_mode": "sparse_microcolony_occupancy",
                    "forbid_uniform_k_dilution_for_colicins": True,
                    "f_ecoli": 0.003,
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
                    "t_unit_wave_f1_status": t_unit_injection.source_status,
                    "t_unit_source_sha256": t_unit_injection.source_sha256,
                    "live_physics_mode": "inherit",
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
                    "checkpoint_final": False,
                },
            }
            validate_campaign_numerics(cfg, f"Wave F2 {WAVE_F2C_SUB_WAVE} {arm_id}")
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


def build_wave_f2_sub_wave(
    sub_wave: str,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    t_unit_injection: TUnitPatchInjection | None = None,
) -> list[WaveF2ArmSpec]:
    """Dispatch builder for any base Wave F2 sub-wave."""
    if sub_wave in WAVE_F2A_SUB_WAVES:
        return build_f2a_sub_wave_configs(
            sub_wave,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
            t_unit_injection=t_unit_injection,
        )
    if sub_wave == WAVE_F2B_SUB_WAVE:
        return build_f2b_spat_microscopy_configs(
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
    raise ValueError(f"Unknown Wave F2 sub_wave {sub_wave!r}; expected one of {WAVE_F2_SUB_WAVES}")
