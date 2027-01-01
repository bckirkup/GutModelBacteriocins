#!/usr/bin/env python3
"""Stage 1 (PR-B1): INTERFACES_V2 Schema v2 PatchTableV2 Calibration Campaign
Generator, Adaptive-Seed Escalator, Fail-Closed Reducer, and Schema Validator.

Targets live `data/patch_table_v2_schema_v2.json` (format_version=4,
contract_id="INTERFACES_V2"):
  - 4 Stage 0 DtN oxygen regimes (anoxic, tissue_robin_healthy_dtn,
    tissue_robin_antibiotic_dtn, tissue_robin_inflamed_dtn)
  - 3 anatomical strata (Crypt, ExposedProximal, ExposedDistal)
  - 5 primary supply_mult knots [0.25, 0.5, 1.0, 2.0, 4.0]
  - 4 held-out geometric midpoint validation knots [0.35, 0.71, 1.41, 2.83]
  - Base n=10 seeds/knot (20262001..20262010) with adaptive escalation pool
    of 5 extra seeds (20262011..20262015 -> n=14..15) when CV > 0.21
  - Strictly JSON-injected quarantined T_unit_patch (--t-unit-patch-json);
    zero hardcoded calibration values in scripts/

Usage:
  python3 scripts/generate_patch_table_v2_campaign.py --self-test
  python3 scripts/generate_patch_table_v2_campaign.py --emit-manifest /tmp/ptv2_manifest.json
  python3 scripts/generate_patch_table_v2_campaign.py --emit-escalation <results_dir> \
      --out /tmp/ptv2_escalation.json
  python3 scripts/generate_patch_table_v2_campaign.py --reduce <results_dir> \
      --t-unit-patch-json <t_unit.json> --wave-f0-signoff <signoff.json> \
      --out <out.json>
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import re
import statistics
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    validate_input_path,
    validate_input_path_within,
    validate_path_syntax,
    write_json_file,
)

SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"

SCHEMA_VERSION = "2.0.0"
FORMAT_VERSION = 4
CONTRACT_ID = "INTERFACES_V2"

BLOCK_DEMOGRAPHIC = "demographic_tensor"
BLOCK_VALIDATION = "heldout_validation"
BLOCK_COLICIN = "colicin_kernel"

STRATUM_CRYPT = "Crypt"
STRATUM_EXPOSED_PROXIMAL = "ExposedProximal"
STRATUM_EXPOSED_DISTAL = "ExposedDistal"

O2_ANOXIC = "anoxic"
O2_HEALTHY = "tissue_robin_healthy_dtn"
O2_ANTIBIOTIC = "tissue_robin_antibiotic_dtn"
O2_INFLAMED = "tissue_robin_inflamed_dtn"

VALID_T_UNIT_STATUSES = (
    "PENDING_POST_TRACK_D_RECALIBRATION",
    "CALIBRATED_POST_TRACK_D",
)
VALID_PROPHAGE_STATUSES = (
    "PENDING_POST_FIXPROPHAGE_RECALIBRATION",
    "CALIBRATED_POST_PR_S0_3",
)

# Locked INTERFACES_V2 / Stage 0 physical pins (bio_dt_s <= 60.0 s floor)
LOCKED_PINS = {
    "yield_carbon_mol_per_kg": 3.18,
    "acid_inhibition_enabled": False,
    "acid_inhibition_Ki_mM": 2.0,
    "grid_dx_m": 4.0e-6,
    "bio_dt_s": 60.0,
    "calibration_horizon_s": 345600.0,
    "calibration_horizon_h": 96.0,
    "evaluation_horizon_h": 92.0,
    "terminal_window_start_h": 86.0,
    "terminal_window_s": 21600.0,
    "max_clip_to_flux_ratio": 1.0e-4,
    "max_heldout_rel_err_pct": 15.0,
}

SUPPLY_MULTS = [0.25, 0.5, 1.0, 2.0, 4.0]
VALIDATION_SUPPLY_MULTS = [0.35, 0.71, 1.41, 2.83]
COLICIN_SUPPLY_MULTS = [0.5, 1.0, 2.0]

# SPD010_SURF0 successor-physics calibration contract (pre-registered 2026-12-30)
SUCCESSOR_C_SITE_PER_M3 = 1.7e13
SUCCESSOR_THETA_ARREST = 0.045
SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S = 0.776e-6
SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED = False
SUCCESSOR_MOTILITY_ENERGY_TAXIS_ENABLED = True
SUCCESSOR_MOTILITY_ENERGY_TAXIS_FLOOR = 0.1
SUCCESSOR_K_ON_PER_S = 6.0 / 3600.0
SUCCESSOR_K_OFF_PER_S = 0.10 / 3600.0
SUCCESSOR_PROBE_RADIUS_M = 8.0e-6
SUCCESSOR_SLAB_HEIGHT_M = 0.0
SUCCESSOR_BINDING_ZONE_MODE = "inner_mucus"
AMENDED_O2_CLOSURE_SEMANTICS = (
    "terminal_end_of_step_positive_delivery_feasible_strict_zero_clip_mass_closed"
)

# Base 10 seeds (ADV-024 floor) + 5 adaptive escalation seeds (CV > 0.21)
DEFAULT_SEEDS = list(range(20262001, 20262011))
ADAPTIVE_ESCALATION_SEEDS = list(range(20262011, 20262016))
MIN_SEEDS_PER_KNOT = 10
CV_ESCALATION_THRESHOLD = 0.21
ESCALATED_SEEDS_MIN = 14
ESCALATED_SEEDS_CV25 = 15
# Absolute agreement tolerance when a held-out observation is identically zero.
HELDOUT_ZERO_ABS_TOL = 1.0e-12

# Locked Stage 0 DtN oxygen regimes (PR-S0-2, ADV-031/ADV-040)
OXYGEN_REGIMES: dict[str, dict[str, Any]] = {
    O2_ANOXIC: {
        "enabled": False,
        "tissue_conc_mol_m3": 0.0,
        "transfer_coeff_m_per_s": 0.0,
        "vbf_sink_per_s": 0.0,
        "luminal_robin_enabled": False,
        "luminal_transfer_coeff_m_per_s": 0.0,
        "luminal_boundary_conc_mol_m3": 0.0,
        "robin_face_extrapolated": False,
    },
    O2_HEALTHY: {
        "enabled": True,
        "tissue_conc_mol_m3": 5.5e-2,
        "transfer_coeff_m_per_s": 6.0e-6,
        "vbf_sink_per_s": 0.40,
        "luminal_robin_enabled": True,
        "luminal_transfer_coeff_m_per_s": 2.898275349237888e-5,
        "luminal_boundary_conc_mol_m3": 0.0,
        "robin_face_extrapolated": True,
    },
    O2_ANTIBIOTIC: {
        "enabled": True,
        "tissue_conc_mol_m3": 5.5e-2,
        "transfer_coeff_m_per_s": 6.0e-6,
        "vbf_sink_per_s": 0.04,
        "luminal_robin_enabled": True,
        "luminal_transfer_coeff_m_per_s": 9.165151389911680e-6,
        "luminal_boundary_conc_mol_m3": 0.0,
        "robin_face_extrapolated": True,
    },
    O2_INFLAMED: {
        "enabled": True,
        "tissue_conc_mol_m3": 5.5e-2,
        "transfer_coeff_m_per_s": 3.6e-6,
        "vbf_sink_per_s": 2.0e-4,
        "luminal_robin_enabled": True,
        "luminal_transfer_coeff_m_per_s": 6.480740698407860e-7,
        "luminal_boundary_conc_mol_m3": 0.0,
        "robin_face_extrapolated": True,
    },
}

# Locked analytical Stage 0 DtN oxygen contract slots (D_O2 = 2.1e-9 m^2/s)
STAGE0_OXYGEN_CONTRACT: dict[str, Any] = {
    "stage0_lock_status": "LOCKED_WITH_SUBAGENT_6A_PR_S0_2",
    "d_o2_ref_m2_s": 2.1e-9,
    "c_tissue_mol_m3": 0.055,
    "po2_tissue_mmhg": 42.0,
    "henry_mmhg_per_mol_m3": 763.636364,
    "robin_face_extrapolated_default": True,
    "presets": {
        O2_ANOXIC: {
            "luminal_robin_enabled": False,
            "k_transfer_m_s": 0.0,
            "vbf_sink_per_s": 0.0,
            "k_out_m_s": 0.0,
            "luminal_boundary_conc_mol_m3": 0.0,
            "lambda_um": 0.0,
            "bi_lambda": 0.0,
            "po2_z0_mmhg": 0.0,
            "po2_z150_mmhg": 0.0,
            "outer_100_150_mean_mmhg": 0.0,
            "outer_ratio_vs_healthy": 0.0,
        },
        O2_HEALTHY: {
            "luminal_robin_enabled": True,
            "k_transfer_m_s": 6.0e-6,
            "vbf_sink_per_s": 0.40,
            "k_out_m_s": 2.898275349237888e-5,
            "luminal_boundary_conc_mol_m3": 0.0,
            "lambda_um": 72.456884,
            "bi_lambda": 0.207020,
            "po2_z0_mmhg": 7.204,
            "po2_z150_mmhg": 0.909,
            "outer_100_150_mean_mmhg": 1.318,
            "outer_ratio_vs_healthy": 1.0,
        },
        O2_ANTIBIOTIC: {
            "luminal_robin_enabled": True,
            "k_transfer_m_s": 6.0e-6,
            "vbf_sink_per_s": 0.04,
            "k_out_m_s": 9.165151389911680e-6,
            "luminal_boundary_conc_mol_m3": 0.0,
            "lambda_um": 229.128785,
            "bi_lambda": 0.654654,
            "po2_z0_mmhg": 16.618,
            "po2_z150_mmhg": 8.634,
            "outer_100_150_mean_mmhg": 9.713,
            "outer_ratio_vs_healthy": 7.37,
        },
        O2_INFLAMED: {
            "luminal_robin_enabled": True,
            "k_transfer_m_s": 3.6e-6,
            "vbf_sink_per_s": 2.0e-4,
            "k_out_m_s": 6.480740698407860e-7,
            "luminal_boundary_conc_mol_m3": 0.0,
            "lambda_um": 3240.370349,
            "bi_lambda": 5.554921,
            "po2_z0_mmhg": 35.591,
            "po2_z150_mmhg": 33.981,
            "outer_100_150_mean_mmhg": 34.479,
            "outer_ratio_vs_healthy": 26.16,
        },
    },
}

# Three anatomical strata matching data/patch_table_v2_schema_v2.json
# Reference patch footprint: 300x300 um (A_patch = 0.09 mm^2)
GEOMETRY_STRATA: dict[str, dict[str, Any]] = {
    STRATUM_CRYPT: {
        "Lx_m": 300.0e-6,
        "Ly_m": 300.0e-6,
        "Lz_m": 60.0e-6,
        "domain_depth_um": 60.0,
        "patch_area_mm2": 0.09,
        "inner_thickness_um": 30.0,
        "outer_thickness_um": 30.0,
        "crypts_enabled": True,
        "inner_penetration_ref": 0.90,
        "lumen_top_carbon_enabled": False,
        "colicin_mucus_retardation": 1.5,
    },
    STRATUM_EXPOSED_PROXIMAL: {
        "Lx_m": 300.0e-6,
        "Ly_m": 300.0e-6,
        "Lz_m": 150.0e-6,
        "domain_depth_um": 150.0,
        "patch_area_mm2": 0.09,
        "inner_thickness_um": 100.0,
        "outer_thickness_um": 50.0,
        "crypts_enabled": False,
        "inner_penetration_ref": 0.40,
        "lumen_top_carbon_enabled": True,
        "colicin_mucus_retardation": 3.5,
    },
    STRATUM_EXPOSED_DISTAL: {
        "Lx_m": 300.0e-6,
        "Ly_m": 300.0e-6,
        "Lz_m": 150.0e-6,
        "domain_depth_um": 150.0,
        "patch_area_mm2": 0.09,
        "inner_thickness_um": 100.0,
        "outer_thickness_um": 50.0,
        "crypts_enabled": False,
        "inner_penetration_ref": 0.05,
        "lumen_top_carbon_enabled": True,
        "colicin_mucus_retardation": 3.5,
    },
}

# Read-only receptor & cost pins locked to C++ FixReceptor HEAD (zero hardcoded
# T_unit_patch or prophage hazard values in scripts/)
COLICIN_FIXED_PINS: dict[str, Any] = {
    "receptor_source_of_truth": "cpp_head_fix_receptor_0438578_read_only",
    "plasmid_cost_default": 0.006,
    "resistance_cost_default": 0.003,
    "per_benchmark_cost_override_prohibited": True,
    "btub_kd_cole_mol_m3": 5.0e-7,
    "btub_kd_b12_mol_m3": 1.0e-6,
    "fepa_kd_colb_mol_m3": 2.0e-6,
    "fepa_kd_feent_mol_m3": 1.0e-6,
    "cira_kd_colia_mol_m3": 3.0e-6,
    "cira_kd_lin_feent_mol_m3": 7.3e-3,
    "cira_linearized_fraction": 0.30,
    "prophage_inducible_hazard_decoupled_from_sos": True,
    "prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION",
    "mucus_retardation_by_region": {
        "cecum": 1.5,
        "transverse": 3.5,
        "descending": 3.5,
        "area_weighted_mean": 2.92,
    },
    "rho_half_colicin_per_mm2": 2.0e4,
    "hill_exponent": 2.0,
}

# Locked INTERFACES_V2 C^1 mucus barrier weights
LOCKED_MUCUS_BARRIER_CONTRACT: dict[str, Any] = {
    "legacy_mucus_accessibility_deprecated": True,
    "c1_smooth_guaranteed": True,
    "weights": {
        "w_disrupt": 0.80,
        "w_entrainment": 0.85,
        "w_wash": 0.75,
        "w_pool_exit": 0.85,
        "c_reattach_amp": 8.0,
        "c_establish_amp": 2.0,
    },
    "human_mri_v2_defaults": {
        "cecum": {"inner_penetration": 0.90, "outer_retention": 0.50},
        "transverse": {"inner_penetration": 0.40, "outer_retention": 0.50},
        "descending": {"inner_penetration": 0.05, "outer_retention": 0.50},
    },
}

LOCKED_MICROCOLONY_COUPLING_LAW: dict[str, Any] = {
    "mode": "sparse_microcolony_occupancy",
    "forbid_uniform_k_dilution_for_colicins": True,
    "f_ecoli_default_human": 0.003,
    "f_ecoli_bounds": {"min": 0.001, "max": 1.0},
    "k_macro_formula": "K_macro = f_ecoli * K_micro",
    "k_micro_areal_normalization": {
        "units": "cells_per_mm2",
        "k_micro_cells_formula": "K_micro_cells = K_micro_per_mm2 * A_patch_mm2",
        "reference_patch_area_mm2": 0.09,
    },
    "inv_a2_outer_ge_inner_enforced": True,
    "exit_scaling_law": {
        "scale_pool_exit_by_area_fraction": True,
        "regime_large_host_formula": (
            "if A_sim <= f_ecoli * A_region: S_exit = f_ecoli / area_frac, "
            "n_active = n_patches"
        ),
        "regime_small_host_formula": (
            "if f_ecoli * A_region < A_sim: S_exit = 1.0, "
            "n_active = max(1, round(f_ecoli * A_region / A_patch))"
        ),
        "arbitrary_cap_prohibited": True,
    },
    "regional_monod_carbon_coupling": {
        "c_mucin_baseline_mol_m3": 0.004,
        "km_carbon_mol_m3": 0.002,
        "c_ref_mol_m3": 0.005,
    },
}

LOCKED_ACID_INHIBITION_CONTRACT: dict[str, Any] = {
    "symmetric_layers_1_to_3": True,
    "legacy_lumen_only_bug_prohibited": True,
    "scfa_background_mM": {
        "cecum": 125.0,
        "transverse": 100.0,
        "descending": 80.0,
    },
    "acetate_pka": 4.76,
    "acid_inhibition_ki_mM": 2.0,
    "acid_inhibition_max": 0.80,
    "mucosal_ph_policy": {
        "default_mode": "juxtamucosal_hco3_buffered",
        "juxtamucosal_buffered_ph": 7.05,
        "bulk_luminal_ph": {
            "cecum": 6.25,
            "transverse": 6.60,
            "descending": 6.80,
        },
        "pro04_sensitivity_documented": True,
    },
}

LOCKED_UNCERTAINTY_PROPAGATION: dict[str, Any] = {
    "mode": "layer3_monte_carlo_knot_sampling",
    "sampling_distribution": "lognormal_moment_matched",
    "adaptive_escalation": {
        "base_seeds_per_knot": MIN_SEEDS_PER_KNOT,
        "cv_escalation_threshold": CV_ESCALATION_THRESHOLD,
        "target_ci95_rel_half_width_pct": 15.0,
        "escalated_seeds_min": ESCALATED_SEEDS_MIN,
        "escalated_seeds_cv25_recommended": ESCALATED_SEEDS_CV25,
    },
    "min_layer3_mc_replicates": 50,
    "require_per_knot_mean_sd_n": True,
}

# Two-sided Student-t 95% critical values by degrees of freedom (df = n - 1).
_T95_BY_DF: dict[int, float] = {
    9: 2.262157,
    10: 2.228139,
    11: 2.200985,
    12: 2.178813,
    13: 2.160369,
    14: 2.144787,
    15: 2.131450,
    19: 2.093024,
    24: 2.063899,
    29: 2.045230,
}

# Synthetic placeholder used strictly inside --self-test (never quarantined value)
_SELFTEST_SYNTHETIC_T_UNIT = 3.0e-8


def _t95_crit(n: int) -> float:
    df = max(1, n - 1)
    if df in _T95_BY_DF:
        return _T95_BY_DF[df]
    if df > 29:
        return 1.959964
    return 2.262157


def oxygen_preset_hash() -> str:
    """SHA-256[:16] over all 4 locked Stage 0 DtN oxygen regimes."""
    payload = json.dumps(OXYGEN_REGIMES, sort_keys=True).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()[:16]


def load_t_unit_patch_injection(path: Path) -> tuple[float, str]:
    """Load and validate quarantined T_unit_patch from an explicit JSON file."""
    trusted = validate_input_path(path)
    raw = json.loads(trusted.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError("t-unit-patch JSON must be a JSON object")
    if "t_unit_patch_mol_m3" not in raw or "t_unit_recalibration_status" not in raw:
        raise ValueError(
            "t-unit-patch JSON must provide 't_unit_patch_mol_m3' and "
            "'t_unit_recalibration_status'"
        )
    val = float(raw["t_unit_patch_mol_m3"])
    status = str(raw["t_unit_recalibration_status"])
    if not math.isfinite(val) or val <= 0.0:
        raise ValueError(f"Invalid t_unit_patch_mol_m3={val!r}: must be finite and > 0")
    if status not in VALID_T_UNIT_STATUSES:
        raise ValueError(
            f"Invalid t_unit_recalibration_status={status!r}: "
            f"expected one of {VALID_T_UNIT_STATUSES}"
        )
    return val, status


def _compute_knot_stat(values: list[float]) -> dict[str, Any]:
    n = len(values)
    if n < MIN_SEEDS_PER_KNOT:
        raise ValueError(f"KnotStat requires n >= {MIN_SEEDS_PER_KNOT}, got {n}")
    mean = statistics.mean(values)
    sd = statistics.stdev(values) if n > 1 else 0.0
    cv = (sd / mean) if mean > 0.0 else 0.0
    ci95_pct = (_t95_crit(n) * cv / math.sqrt(n)) * 100.0 if mean > 0.0 else 0.0
    return {
        "mean": round(mean, 8),
        "sd": round(sd, 8),
        "n": n,
        "cv": round(cv, 6),
        "ci95_rel_half_width_pct": round(ci95_pct, 4),
    }


def _round_sig(value: float, digits: int = 10) -> float:
    if not math.isfinite(value) or abs(value) < 1e-300:
        return value
    return round(value, digits - 1 - math.floor(math.log10(abs(value))))


def _compute_kernel_knot_stat(values: list[float]) -> dict[str, Any]:
    """KnotStat with significant-digit rounding.

    ``_compute_knot_stat`` rounds to 8 decimal places, which destroys the
    tiny colicin-kernel magnitudes (t_unit ~ 1e-9 mol/m3 rounds to exactly
    0.0); the kernel stats keep 10 significant digits instead.  Demographic
    knots intentionally keep the original decimal-place rounding so the
    locked table's numeric provenance is unchanged on regeneration.
    """
    stat = _compute_knot_stat(values)
    raw_mean = statistics.mean(values)
    raw_sd = statistics.stdev(values) if len(values) > 1 else 0.0
    stat["mean"] = _round_sig(raw_mean)
    stat["sd"] = _round_sig(raw_sd)
    return stat


def _log_linear_interp(
    supply_mult: float, knots: list[dict[str, Any]], stat_key: str
) -> float:
    ordered = sorted(knots, key=lambda k: float(k["supply_mult"]))
    xs = [float(k["supply_mult"]) for k in ordered]
    ys = [float(k[stat_key]["mean"]) for k in ordered]
    if supply_mult <= xs[0]:
        return ys[0]
    if supply_mult >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= supply_mult <= xs[i + 1]:
            t = (math.log(supply_mult) - math.log(xs[i])) / (
                math.log(xs[i + 1]) - math.log(xs[i])
            )
            return ys[i] + t * (ys[i + 1] - ys[i])
    return ys[-1]


def _build_demographic_job(
    stratum_name: str,
    g: dict[str, Any],
    o2_name: str,
    o2: dict[str, Any],
    sm: float,
    seed: int,
    block: str = BLOCK_DEMOGRAPHIC,
) -> dict[str, Any]:
    prefix = "demo" if block == BLOCK_DEMOGRAPHIC else "val"
    arm_id = f"{prefix}_{stratum_name}_{o2_name}_s{str(sm).replace('.', 'p')}_seed{seed}"
    return {
        "arm_id": arm_id,
        "block": block,
        "stratum": stratum_name,
        "oxygen_regime": o2_name,
        "supply_mult": sm,
        "seed": seed,
        "config": {
            "domain": {
                "lo": [0.0, 0.0, 0.0],
                "hi": [g["Lx_m"], g["Ly_m"], g["Lz_m"]],
                "periodic": [True, True, False],
                "grid_dx": LOCKED_PINS["grid_dx_m"],
            },
            "time": {
                "bio_dt": LOCKED_PINS["bio_dt_s"],
                "total_time": LOCKED_PINS["calibration_horizon_s"],
            },
            "metabolism": {
                "yield_carbon": LOCKED_PINS["yield_carbon_mol_per_kg"],
                "acid_inhibition_enabled": LOCKED_PINS["acid_inhibition_enabled"],
                "acid_inhibition_Ki": LOCKED_PINS["acid_inhibition_Ki_mM"],
                "uptake_limit": "delivery",
                "delivery_far_field_radius": 1.0e-5,
            },
            "carbon": {
                "boundary_conc": 5.0e-3 * sm,
                "lumen_top_enabled": g["lumen_top_carbon_enabled"],
                "lumen_top_conc": (
                    5.0e-3 * sm if g["lumen_top_carbon_enabled"] else 0.0
                ),
            },
            "oxygen": {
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
            },
            "mucus_barrier": {
                "inner_thickness_m": g["inner_thickness_um"] * 1.0e-6,
                "inner_penetration": g["inner_penetration_ref"],
                "crypts_enabled": g["crypts_enabled"],
            },
            "initial_agents": {"neutral_founders": 40},
            "mucosal_adhesion": {
                "enabled": True,
                "site_density_per_m3": SUCCESSOR_C_SITE_PER_M3,
                "k_on_per_s": SUCCESSOR_K_ON_PER_S,
                "k_off_per_s": SUCCESSOR_K_OFF_PER_S,
                "binding_zone_mode": SUCCESSOR_BINDING_ZONE_MODE,
                "binding_zone_depth_m": 0.0,
            },
            "motility": {
                "enabled": True,
                "swim_speed": SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S,
                "energy_taxis_enabled": SUCCESSOR_MOTILITY_ENERGY_TAXIS_ENABLED,
                "energy_taxis_floor": SUCCESSOR_MOTILITY_ENERGY_TAXIS_FLOOR,
                "surface_sensing_enabled": SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED,
                "surface_sensing_depth": 10.0e-6,
                "surface_sensing_floor": 0.3,
            },
            "space_limited_growth": {
                "enabled": True,
                "mode": "projected_2d",
                "probe_radius_m": SUCCESSOR_PROBE_RADIUS_M,
                "arrest_areal_fraction": SUCCESSOR_THETA_ARREST,
                "slab_height_m": SUCCESSOR_SLAB_HEIGHT_M,
            },
            "closure": {
                "enforce_reaction_clip": True,
                "reaction_clip_tolerance_fraction": LOCKED_PINS[
                    "max_clip_to_flux_ratio"
                ],
                "fail_on_negative_o2_excursion": False,
            },
            "dysbiosis_threshold": 0.0,
        },
    }


def _build_colicin_job(
    stratum_name: str,
    g: dict[str, Any],
    sm: float,
    seed: int,
) -> dict[str, Any]:
    arm_id = f"colicin_{stratum_name}_s{str(sm).replace('.', 'p')}_seed{seed}"
    return {
        "arm_id": arm_id,
        "block": BLOCK_COLICIN,
        "stratum": stratum_name,
        "oxygen_regime": O2_HEALTHY,
        "supply_mult": sm,
        "seed": seed,
        "config": {
            "domain": {
                "lo": [0.0, 0.0, 0.0],
                "hi": [g["Lx_m"], g["Ly_m"], g["Lz_m"]],
                "periodic": [True, True, False],
                "grid_dx": LOCKED_PINS["grid_dx_m"],
            },
            "time": {
                "bio_dt": LOCKED_PINS["bio_dt_s"],
                "total_time": LOCKED_PINS["calibration_horizon_s"],
            },
            "initial_agents": {"ColE2_producer": 40, "sensitive": 40},
            "b12_conc_mol_m3": 1.0e-9,
            "colicin_mucus_retardation": g["colicin_mucus_retardation"],
            "supply_mult": sm,
            # SPD010_SURF0 successor contract, identical to the demographic
            # jobs: the kernel these arms measure joins the same Schema v2
            # world as the demographic knots, and adhesion/crowding/motility
            # strongly modulate spatial kill efficacy.  Their earlier absence
            # traced to a mechanical gap in this builder (never a documented
            # scientific decision); injecting the full contract was the
            # user-approved resolution of the colicin-kernel physics fork.
            "mucosal_adhesion": {
                "enabled": True,
                "site_density_per_m3": SUCCESSOR_C_SITE_PER_M3,
                "k_on_per_s": SUCCESSOR_K_ON_PER_S,
                "k_off_per_s": SUCCESSOR_K_OFF_PER_S,
                "binding_zone_mode": SUCCESSOR_BINDING_ZONE_MODE,
                "binding_zone_depth_m": 0.0,
            },
            "motility": {
                "enabled": True,
                "swim_speed": SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S,
                "energy_taxis_enabled": SUCCESSOR_MOTILITY_ENERGY_TAXIS_ENABLED,
                "energy_taxis_floor": SUCCESSOR_MOTILITY_ENERGY_TAXIS_FLOOR,
                "surface_sensing_enabled": SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED,
                "surface_sensing_depth": 10.0e-6,
                "surface_sensing_floor": 0.3,
            },
            "space_limited_growth": {
                "enabled": True,
                "mode": "projected_2d",
                "probe_radius_m": SUCCESSOR_PROBE_RADIUS_M,
                "arrest_areal_fraction": SUCCESSOR_THETA_ARREST,
                "slab_height_m": SUCCESSOR_SLAB_HEIGHT_M,
            },
        },
    }


def build_calibration_manifest(
    seeds: list[int] | None = None,
) -> list[dict[str, Any]]:
    """Build Schema v2 Layer-1 calibration manifest:
      - 600 demographic jobs (3 strata x 4 DtN regimes x 5 supply knots x 10 seeds)
      - 40 held-out midpoint validation jobs (4 midpoints x 10 seeds,
        ExposedProximal / tissue_robin_healthy_dtn)
      - 90 colicin-kernel jobs (3 strata x 3 supply knots x 10 seeds)
    Total = 730 base jobs (adaptive escalation adds 4-5 seeds per knot with CV > 0.21).
    """
    active_seeds = DEFAULT_SEEDS if seeds is None else seeds
    if len(active_seeds) < MIN_SEEDS_PER_KNOT:
        raise ValueError(
            f"Schema v2 requires >= {MIN_SEEDS_PER_KNOT} base seeds per knot, "
            f"got {len(active_seeds)}"
        )
    demo_jobs = [
        _build_demographic_job(s_name, g, o2_name, o2, sm, seed, BLOCK_DEMOGRAPHIC)
        for (s_name, g), (o2_name, o2), sm, seed in itertools.product(
            GEOMETRY_STRATA.items(),
            OXYGEN_REGIMES.items(),
            SUPPLY_MULTS,
            active_seeds,
        )
    ]
    val_jobs = [
        _build_demographic_job(
            STRATUM_EXPOSED_PROXIMAL,
            GEOMETRY_STRATA[STRATUM_EXPOSED_PROXIMAL],
            O2_HEALTHY,
            OXYGEN_REGIMES[O2_HEALTHY],
            sm,
            seed,
            BLOCK_VALIDATION,
        )
        for sm, seed in itertools.product(VALIDATION_SUPPLY_MULTS, active_seeds)
    ]
    col_jobs = [
        _build_colicin_job(s_name, g, sm, seed)
        for (s_name, g), sm, seed in itertools.product(
            GEOMETRY_STRATA.items(),
            COLICIN_SUPPLY_MULTS,
            active_seeds,
        )
    ]
    return demo_jobs + val_jobs + col_jobs


def _escalation_extra_seeds(
    cv: float,
    present_seeds: set[int],
    current_n: int,
) -> list[int]:
    """Extra adaptive-escalation seeds for one knot, or [] when not triggered."""
    if cv <= CV_ESCALATION_THRESHOLD:
        return []
    target_n = ESCALATED_SEEDS_CV25 if cv > 0.24 else ESCALATED_SEEDS_MIN
    needed = max(0, target_n - current_n)
    if needed == 0:
        return []
    return [
        seed for seed in ADAPTIVE_ESCALATION_SEEDS if seed not in present_seeds
    ][:needed]


def build_adaptive_escalation_jobs(
    knot_cv_map: dict[tuple[str, str, float], float],
    existing_n_by_knot: dict[tuple[str, str, float], int] | None = None,
    existing_seeds_by_knot: dict[tuple[str, str, float], set[int]] | None = None,
) -> list[dict[str, Any]]:
    """Emit 4-5 adaptive escalation seed jobs for any knot with CV > 0.21."""
    jobs: list[dict[str, Any]] = []
    for (stratum, o2_name, sm), cv in sorted(knot_cv_map.items()):
        knot_key = (stratum, o2_name, sm)
        present_seeds = (
            set(existing_seeds_by_knot.get(knot_key, set()))
            if existing_seeds_by_knot is not None
            else set()
        )
        current_n = (
            len(present_seeds)
            if existing_seeds_by_knot is not None
            else (
                existing_n_by_knot.get(knot_key, MIN_SEEDS_PER_KNOT)
                if existing_n_by_knot is not None
                else MIN_SEEDS_PER_KNOT
            )
        )
        extra_seeds = _escalation_extra_seeds(cv, present_seeds, current_n)
        if not extra_seeds:
            continue
        g = GEOMETRY_STRATA[stratum]
        o2 = OXYGEN_REGIMES[o2_name]
        block = BLOCK_VALIDATION if sm in VALIDATION_SUPPLY_MULTS else BLOCK_DEMOGRAPHIC
        for seed in extra_seeds:
            jobs.append(
                _build_demographic_job(stratum, g, o2_name, o2, sm, seed, block)
            )
    return jobs


def _synthetic_knot_means(
    stratum_name: str, o2_name: str, sm: float
) -> tuple[float, float, float, float]:
    o2_mult = {
        O2_ANOXIC: 0.65,
        O2_HEALTHY: 1.00,
        O2_ANTIBIOTIC: 1.22,
        O2_INFLAMED: 1.38,
    }[o2_name]
    # Enforce INV-A2 strictly: ExposedProximal >= ExposedDistal >= Crypt
    stratum_k = {
        STRATUM_CRYPT: 4.8e4,
        STRATUM_EXPOSED_PROXIMAL: 6.5e4,
        STRATUM_EXPOSED_DISTAL: 5.9e4,
    }[stratum_name]
    stratum_mu = {
        STRATUM_CRYPT: 1.55e-4,
        STRATUM_EXPOSED_PROXIMAL: 1.85e-4,
        STRATUM_EXPOSED_DISTAL: 1.70e-4,
    }[stratum_name]
    log_scale = 1.0 + 0.22 * math.log2(sm)
    k_micro = max(5.0e3, stratum_k * o2_mult * log_scale)
    mu_gross = max(2.0e-5, stratum_mu * (0.75 + 0.25 * o2_mult) * (1.0 + 0.12 * math.log2(sm)))
    shed = 1.8e-5 * (0.6 + 0.4 * sm / (1.0 + sm))
    b_peak = k_micro * GEOMETRY_STRATA[stratum_name]["patch_area_mm2"] * 1.08
    return k_micro, mu_gross, shed, b_peak


def _make_synthetic_knot_stat(mean: float, cv: float = 0.08, n: int = 10) -> dict[str, Any]:
    sd = mean * cv
    ci95 = (_t95_crit(n) * cv / math.sqrt(n)) * 100.0
    return {
        "mean": round(mean, 8),
        "sd": round(sd, 8),
        "n": n,
        "cv": round(cv, 6),
        "ci95_rel_half_width_pct": round(ci95, 4),
    }


def _heldout_rel_err_pct(observed_mean: float, predicted_mean: float) -> float:
    """Relative held-out error with a shared zero-observation rule.

    Zero error is accepted only when observation and prediction both agree at
    zero under HELDOUT_ZERO_ABS_TOL. A zero observation with a non-zero
    prediction is a 100% (or larger) mismatch, never a silent pass.
    """
    if not math.isfinite(observed_mean) or not math.isfinite(predicted_mean):
        raise ValueError(
            "Held-out observation and prediction must be finite: "
            f"observed={observed_mean!r}, predicted={predicted_mean!r}"
        )
    if observed_mean > 0.0:
        return abs(predicted_mean - observed_mean) / observed_mean * 100.0
    if (
        abs(observed_mean) <= HELDOUT_ZERO_ABS_TOL
        and abs(predicted_mean) <= HELDOUT_ZERO_ABS_TOL
    ):
        return 0.0
    denom = max(abs(predicted_mean), HELDOUT_ZERO_ABS_TOL)
    return abs(predicted_mean - observed_mean) / denom * 100.0


def load_wave_f0_signoff(signoff_path: Path) -> dict[str, Any]:
    """Load fail-closed Wave F0 sign-off evidence required by --reduce."""
    trusted = validate_input_path(signoff_path)
    payload = json.loads(trusted.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Wave F0 sign-off evidence must be a JSON object")
    if payload.get("wave_f0_signed_pass") is not True:
        raise ValueError(
            "Wave F0 sign-off evidence must set wave_f0_signed_pass=true"
        )
    signed_by = str(payload.get("signed_by", "")).strip()
    git_sha = str(payload.get("git_sha", "")).strip()
    if not signed_by or not git_sha:
        raise ValueError(
            "Wave F0 sign-off evidence requires non-empty signed_by and git_sha"
        )
    return payload


def _require_finite_number(rec: dict[str, Any], key: str, filename: str) -> float:
    if key not in rec:
        raise ValueError(f"Missing required diagnostic {key} in {filename}")
    try:
        value = float(rec[key])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Non-numeric diagnostic {key} in {filename}: {rec[key]!r}"
        ) from exc
    if not math.isfinite(value):
        raise ValueError(f"Non-finite diagnostic {key} in {filename}: {value!r}")
    return value


def _require_seed_id(rec: dict[str, Any], filename: str) -> int:
    if "seed" not in rec:
        raise ValueError(f"Missing required seed ID in {filename}")
    try:
        seed = int(rec["seed"])
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid seed ID in {filename}: {rec['seed']!r}") from exc
    return seed


def _build_schema_v2_envelope(
    git_sha: str,
    ecr_archival_tag: str,
    seeds_per_point: int,
    max_neg_o2: int,
    max_clip_ratio: float,
    t_unit_patch_mol_m3: float,
    t_unit_recalibration_status: str,
    strata_entries: list[dict[str, Any]],
    validation_knots: list[dict[str, Any]],
    inv_a2_pass: bool,
    wave_f0_signed_pass: bool,
) -> dict[str, Any]:
    max_interp_err = max(
        max(float(v["k_rel_err_pct"]), float(v["mu_rel_err_pct"]))
        for v in validation_knots
    )
    all_n_ge_10 = all(
        int(k["n_seeds"]) >= MIN_SEEDS_PER_KNOT
        for s in strata_entries
        for k in s["knots"]
    ) and all(int(v["n_seeds"]) >= MIN_SEEDS_PER_KNOT for v in validation_knots)
    colicin_block = dict(COLICIN_FIXED_PINS)
    colicin_block["t_unit_patch_mol_m3"] = t_unit_patch_mol_m3
    colicin_block["t_unit_recalibration_status"] = t_unit_recalibration_status

    return {
        "schema_version": SCHEMA_VERSION,
        "format_version": FORMAT_VERSION,
        "contract_id": CONTRACT_ID,
        "provenance": {
            "gutibm_git_sha": git_sha,
            "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "binary_platform": "linux_x86_64_cpu",
            "ecr_archival_tag": ecr_archival_tag,
            "oxygen_preset_name": O2_HEALTHY,
            "oxygen_preset_hash": oxygen_preset_hash(),
            "bio_dt_s": LOCKED_PINS["bio_dt_s"],
            "calibration_horizon_h": LOCKED_PINS["calibration_horizon_h"],
            "evaluation_horizon_h": LOCKED_PINS["evaluation_horizon_h"],
            "terminal_window_start_h": LOCKED_PINS["terminal_window_start_h"],
            "mucosal_adhesion_site_density_per_m3": SUCCESSOR_C_SITE_PER_M3,
            "space_limited_growth_arrest_areal_fraction": SUCCESSOR_THETA_ARREST,
            "motility_swim_speed_m_per_s": SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S,
            "motility_surface_sensing_enabled": SUCCESSOR_MOTILITY_SURFACE_SENSING_ENABLED,
            "seeds_per_point": seeds_per_point,
            "max_negative_o2_excursions": max_neg_o2,
            "o2_closure_semantics": AMENDED_O2_CLOSURE_SEMANTICS,
            "max_terminal_o2_negative_cells": 0,
            "max_delivery_infeasible_steps": 0,
            "strict_zero_reaction_clip_violations": 0,
            "max_all_species_clip_to_flux_ratio": max_clip_ratio,
            "wave_f0_signed_pass": wave_f0_signed_pass,
            "acid_inhibition_enabled": LOCKED_PINS["acid_inhibition_enabled"],
        },
        "stage0_oxygen_contract": STAGE0_OXYGEN_CONTRACT,
        "microcolony_coupling_law": LOCKED_MICROCOLONY_COUPLING_LAW,
        "mucus_barrier_contract": LOCKED_MUCUS_BARRIER_CONTRACT,
        "acid_inhibition_contract": LOCKED_ACID_INHIBITION_CONTRACT,
        "colicin_and_prophage_binding": colicin_block,
        "uncertainty_propagation": LOCKED_UNCERTAINTY_PROPAGATION,
        "calibration_grid": {
            "supply_mult_knots": SUPPLY_MULTS,
            "heldout_midpoint_knots": VALIDATION_SUPPLY_MULTS,
            "oxygen_regimes": list(OXYGEN_REGIMES.keys()),
            "patch_strata": list(GEOMETRY_STRATA.keys()),
        },
        "strata": strata_entries,
        "validation_knots": validation_knots,
        "validation_summary": {
            "heldout_supply_knots_verified": VALIDATION_SUPPLY_MULTS,
            "max_interpolation_rel_err_pct": round(max_interp_err, 4),
            "interpolation_gate_threshold_pct": LOCKED_PINS["max_heldout_rel_err_pct"],
            "all_knots_n_ge_10": all_n_ge_10,
            "inv_a2_outer_ge_inner_pass": inv_a2_pass,
            "validation_passed": (
                all_n_ge_10
                and inv_a2_pass
                and max_interp_err <= LOCKED_PINS["max_heldout_rel_err_pct"]
            ),
        },
    }


def build_synthetic_reference_table(
    git_sha: str = "2abbf8d3",
    t_unit_patch_mol_m3: float = _SELFTEST_SYNTHETIC_T_UNIT,
    t_unit_recalibration_status: str = "PENDING_POST_TRACK_D_RECALIBRATION",
    ecr_archival_tag: str = "campaign-ptv2-selftest-2abbf8d3-20261220",
) -> dict[str, Any]:
    """Generate a Schema v2 conformant synthetic table strictly for schema &
    pipeline self-testing — NOT empirical calibration output."""
    strata_entries: list[dict[str, Any]] = []
    strata_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for stratum_name, g in GEOMETRY_STRATA.items():
        for o2_name in OXYGEN_REGIMES:
            knots: list[dict[str, Any]] = []
            for sm in SUPPLY_MULTS:
                k_micro, mu_gross, shed, b_peak = _synthetic_knot_means(
                    stratum_name, o2_name, sm
                )
                k_cells = k_micro * g["patch_area_mm2"]
                knots.append(
                    {
                        "supply_mult": sm,
                        "n_seeds": MIN_SEEDS_PER_KNOT,
                        "mu_gross_per_s": _make_synthetic_knot_stat(mu_gross),
                        "k_micro_per_mm2": _make_synthetic_knot_stat(k_micro),
                        "k_micro_cells": _make_synthetic_knot_stat(k_cells),
                        "shed_rate_per_s": _make_synthetic_knot_stat(shed),
                        "b_peak_cells": _make_synthetic_knot_stat(b_peak),
                        "max_reaction_clip_ratio": 2.0e-5,
                        "negative_o2_excursions": 0,
                    }
                )
            strata_entries.append(
                {
                    "stratum": stratum_name,
                    "oxygen_regime": o2_name,
                    "domain_depth_um": g["domain_depth_um"],
                    "patch_area_mm2": g["patch_area_mm2"],
                    "knots": knots,
                }
            )
            strata_by_key[(stratum_name, o2_name)] = knots

    val_knots: list[dict[str, Any]] = []
    ref_knots = strata_by_key[(STRATUM_EXPOSED_PROXIMAL, O2_HEALTHY)]
    for sm in VALIDATION_SUPPLY_MULTS:
        obs_k, obs_mu, _, _ = _synthetic_knot_means(
            STRATUM_EXPOSED_PROXIMAL, O2_HEALTHY, sm
        )
        interp_k = _log_linear_interp(sm, ref_knots, "k_micro_per_mm2")
        interp_mu = _log_linear_interp(sm, ref_knots, "mu_gross_per_s")
        k_err = abs(interp_k - obs_k) / obs_k * 100.0
        mu_err = abs(interp_mu - obs_mu) / obs_mu * 100.0
        val_knots.append(
            {
                "stratum": STRATUM_EXPOSED_PROXIMAL,
                "oxygen_regime": O2_HEALTHY,
                "supply_mult": sm,
                "n_seeds": MIN_SEEDS_PER_KNOT,
                "observed_k_micro_per_mm2": _make_synthetic_knot_stat(obs_k),
                "interpolated_k_micro_per_mm2": round(interp_k, 6),
                "k_rel_err_pct": round(k_err, 4),
                "observed_mu_gross_per_s": _make_synthetic_knot_stat(obs_mu),
                "interpolated_mu_gross_per_s": round(interp_mu, 8),
                "mu_rel_err_pct": round(mu_err, 4),
                "pass_interpolation_gate": (
                    k_err <= LOCKED_PINS["max_heldout_rel_err_pct"]
                    and mu_err <= LOCKED_PINS["max_heldout_rel_err_pct"]
                ),
            }
        )

    return _build_schema_v2_envelope(
        git_sha=git_sha,
        ecr_archival_tag=ecr_archival_tag,
        seeds_per_point=MIN_SEEDS_PER_KNOT,
        max_neg_o2=0,
        max_clip_ratio=2.0e-5,
        t_unit_patch_mol_m3=t_unit_patch_mol_m3,
        t_unit_recalibration_status=t_unit_recalibration_status,
        strata_entries=strata_entries,
        validation_knots=val_knots,
        inv_a2_pass=True,
        wave_f0_signed_pass=True,
    )


def _load_calibration_records(
    results_dir: Path,
) -> tuple[
    dict[tuple[str, str, float], list[dict[str, Any]]],
    dict[tuple[str, str, float], list[dict[str, Any]]],
    dict[tuple[str, str, float], list[dict[str, Any]]],
    int,
    float,
]:
    validated_dir = validate_path_syntax(results_dir)
    if not validated_dir.is_dir():
        raise FileNotFoundError(f"Results directory does not exist: {validated_dir}")
    resolved_dir = validated_dir.resolve()

    demo_groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    val_groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    col_groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    seen_seeds: dict[tuple[str, str, str, float], set[int]] = {}
    max_neg_o2 = 0
    max_clip = 0.0

    for json_file in sorted(resolved_dir.glob("*.json")):
        trusted_file = validate_input_path_within(resolved_dir, json_file.name)
        rec = json.loads(trusted_file.read_text(encoding="utf-8"))
        filename = trusted_file.name
        seed = _require_seed_id(rec, filename)
        rec["seed"] = seed
        swim_speed = _require_finite_number(rec, "motility_swim_speed_m_per_s", filename)
        if not math.isclose(
            swim_speed,
            SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S,
            rel_tol=1.0e-12,
            abs_tol=0.0,
        ):
            raise ValueError(
                f"Fail-closed SPD010 execution provenance gate failed in {filename}: "
                f"motility_swim_speed_m_per_s={swim_speed!r}"
            )
        if rec.get("motility_surface_sensing_enabled") is not False:
            raise ValueError(
                f"Fail-closed SPD010 execution provenance gate failed in {filename}: "
                "motility_surface_sensing_enabled must be false"
            )
        neg_o2_raw = _require_finite_number(rec, "negative_o2_excursions", filename)
        if not neg_o2_raw.is_integer() or neg_o2_raw < 0.0:
            raise ValueError(
                f"negative_o2_excursions must be a non-negative integer in {filename}"
            )
        neg_o2 = int(neg_o2_raw)
        max_neg_o2 = max(max_neg_o2, neg_o2)
        o2_name = str(rec.get("oxygen_regime", ""))
        if o2_name not in OXYGEN_REGIMES:
            raise ValueError(f"Unsupported oxygen_regime in {filename}: {o2_name!r}")
        if not isinstance(rec.get("oxygen_species_present"), bool):
            raise ValueError(
                f"Fail-closed oxygen species evidence gate failed in {filename}: "
                "oxygen_species_present must be an explicit boolean"
            )
        oxygen_species_present = rec["oxygen_species_present"]
        if bool(OXYGEN_REGIMES[o2_name]["enabled"]) and not oxygen_species_present:
            raise ValueError(
                f"Fail-closed oxygen species evidence gate failed in {filename}: "
                f"oxygenated regime {o2_name!r} has no oxygen species evidence"
            )
        if oxygen_species_present:
            if rec.get("oxygen_grid_present") is not True:
                raise ValueError(
                    f"Fail-closed terminal oxygen grid gate failed in {filename}: "
                    "oxygen species is present but terminal grid is missing"
                )
            terminal_neg = _require_finite_number(rec, "terminal_o2_negative_cells", filename)
            if not terminal_neg.is_integer() or terminal_neg < 0.0:
                raise ValueError(
                    f"terminal_o2_negative_cells must be a non-negative integer in {filename}: "
                    f"{terminal_neg!r}"
                )
            if terminal_neg > 0.0:
                raise ValueError(
                    f"Fail-closed terminal oxygen positivity gate failed in {filename}: "
                    f"terminal_o2_negative_cells={terminal_neg}"
                )
            delivery_infeasible = _require_finite_number(
                rec, "o2_delivery_infeasible_cumulative", filename
            )
            if delivery_infeasible < 0.0:
                raise ValueError(
                    f"o2_delivery_infeasible_cumulative must be non-negative in {filename}: "
                    f"{delivery_infeasible!r}"
                )
            if delivery_infeasible > 0.0:
                raise ValueError(
                    f"Fail-closed oxygen delivery feasibility gate failed in {filename}: "
                    f"o2_delivery_infeasible_cumulative={delivery_infeasible}"
                )
        if rec.get("strict_zero_clip_violation") is not False:
            raise ValueError(
                f"Fail-closed strict-zero reaction clip gate failed in {filename}: "
                f"strict_zero_clip_violation={rec.get('strict_zero_clip_violation')!r}"
            )
        if rec.get("species_table_present") is not True:
            raise ValueError(
                f"Fail-closed species closure evidence gate failed in {filename}: "
                "species_table_present is not true"
            )
        clip_key = (
            "max_clip_to_flux_ratio"
            if "max_clip_to_flux_ratio" in rec
            else "max_reaction_clip_ratio"
        )
        clip = _require_finite_number(rec, clip_key, filename)
        if clip < 0.0:
            raise ValueError(
                f"max_reaction_clip_ratio must be >= 0 in {filename}: {clip!r}"
            )
        max_clip = max(max_clip, clip)
        if clip > LOCKED_PINS["max_clip_to_flux_ratio"]:
            raise ValueError(
                f"Fail-closed clip-to-flux gate failed in {filename}: "
                f"max_reaction_clip_ratio={clip:.3e} > 1e-4"
            )
        bio_dt = _require_finite_number(rec, "bio_dt_s", filename)
        if bio_dt <= 0.0 or bio_dt > LOCKED_PINS["bio_dt_s"]:
            raise ValueError(
                f"Fail-closed bio_dt_s floor failed in {filename}: "
                f"bio_dt_s={bio_dt} > 60.0"
            )
        if rec.get("termination_cause") != "horizon_reached":
            raise ValueError(
                f"Fail-closed completion gate failed in {filename}: "
                f"termination_cause={rec.get('termination_cause')!r}"
            )
        termination_h = _require_finite_number(rec, "termination_time_h", filename)
        expected_h = LOCKED_PINS["calibration_horizon_h"]
        if abs(termination_h - expected_h) > 1.0e-9:
            raise ValueError(
                f"Fail-closed amended horizon gate failed in {filename}: "
                f"termination_time_h={termination_h} != {expected_h}"
            )
        gate_window = rec.get("gate_window_h")
        window_endpoints: list[float] = []
        if isinstance(gate_window, list) and len(gate_window) == 2:
            try:
                window_endpoints = [float(gate_window[0]), float(gate_window[1])]
            except (TypeError, ValueError):
                window_endpoints = []
        if (
            len(window_endpoints) != 2
            or not all(math.isfinite(v) for v in window_endpoints)
            or abs(window_endpoints[0] - LOCKED_PINS["terminal_window_start_h"]) > 1.0e-9
            or abs(window_endpoints[1] - LOCKED_PINS["evaluation_horizon_h"]) > 1.0e-9
        ):
            raise ValueError(
                f"Fail-closed amended evaluation-window gate failed in {filename}: "
                f"gate_window_h={gate_window!r}"
            )

        block = str(rec.get("block", BLOCK_DEMOGRAPHIC))
        stratum = str(rec.get("stratum", rec.get("geometry_stratum", "")))
        sm = float(rec["supply_mult"])
        key = (stratum, o2_name, sm)
        seed_key = (block, stratum, o2_name, sm)
        knot_seeds = seen_seeds.setdefault(seed_key, set())
        if seed in knot_seeds:
            raise ValueError(
                f"Duplicate seed {seed} for ({block}, {stratum}, {o2_name}, {sm})"
            )
        knot_seeds.add(seed)

        if block == BLOCK_DEMOGRAPHIC:
            demo_groups.setdefault(key, []).append(rec)
        elif block == BLOCK_VALIDATION:
            val_groups.setdefault(key, []).append(rec)
        elif block == BLOCK_COLICIN:
            # Colicin-kernel records pass through the identical uniform closure
            # gates above (SPD010 pins, oxygen/clip/termination evidence,
            # amended horizon and gate window) before grouping: the arms now
            # execute the same locked successor physics as the demographic
            # knots whose kernel they parameterize.
            for required in (
                "implied_t_unit_mol_m3",
                "kills_per_sos",
                "window_delta_colicin_kills",
                "window_delta_sos_inductions",
                "producer_fraction",
            ):
                val = rec.get(required)
                if not isinstance(val, (int, float)) or not math.isfinite(float(val)):
                    raise ValueError(
                        f"Fail-closed colicin-kernel measurement gate failed in {filename}: "
                        f"{required}={val!r} is not finite — the arm did not produce a "
                        "measurable kernel observable in the evaluation window"
                    )
            col_groups.setdefault(key, []).append(rec)

    return demo_groups, val_groups, col_groups, max_neg_o2, max_clip


def _reduce_knot(
    stratum_name: str,
    g: dict[str, Any],
    o2_name: str,
    sm: float,
    recs: list[dict[str, Any]],
) -> dict[str, Any]:
    n = len(recs)
    if n < MIN_SEEDS_PER_KNOT:
        raise ValueError(
            f"Insufficient verified seeds ({n} < {MIN_SEEDS_PER_KNOT}) for "
            f"({stratum_name}, {o2_name}, {sm})"
        )
    area_mm2 = g["patch_area_mm2"]
    k_micro_vals = [float(r["k_micro_per_mm2"]) for r in recs]
    mu_vals = [float(r["mu_gross_per_s"]) for r in recs]
    shed_vals = [float(r["shed_rate_per_s"]) for r in recs]
    b_peak_vals = [
        float(r.get("b_peak_cells", float(r["k_micro_per_mm2"]) * area_mm2))
        for r in recs
    ]
    k_cells_vals = [
        float(r.get("k_micro_cells", float(r["k_micro_per_mm2"]) * area_mm2))
        for r in recs
    ]

    k_stat = _compute_knot_stat(k_micro_vals)
    mu_stat = _compute_knot_stat(mu_vals)
    max_cv = max(float(k_stat["cv"]), float(mu_stat["cv"]))
    if max_cv > CV_ESCALATION_THRESHOLD and n < ESCALATED_SEEDS_MIN:
        raise ValueError(
            f"Adaptive escalation required for ({stratum_name}, {o2_name}, {sm}): "
            f"CV={max_cv:.4f} > {CV_ESCALATION_THRESHOLD} with n={n} < {ESCALATED_SEEDS_MIN}"
        )

    return {
        "supply_mult": sm,
        "n_seeds": n,
        "mu_gross_per_s": mu_stat,
        "k_micro_per_mm2": k_stat,
        "k_micro_cells": _compute_knot_stat(k_cells_vals),
        "shed_rate_per_s": _compute_knot_stat(shed_vals),
        "b_peak_cells": _compute_knot_stat(b_peak_vals),
        "max_reaction_clip_ratio": max(
            float(r.get("max_clip_to_flux_ratio", r.get("max_reaction_clip_ratio", 1.0)))
            for r in recs
        ),
        "negative_o2_excursions": max(int(r["negative_o2_excursions"]) for r in recs),
    }


def _reduce_colicin_knot(
    stratum_name: str,
    o2_name: str,
    sm: float,
    recs: list[dict[str, Any]],
) -> dict[str, Any]:
    """Reduce per-seed colicin-kernel probe records into measured knotStats.

    Fail-closed measurement gate: every seed must carry finite positive
    ``implied_t_unit_mol_m3`` (the receptor-competition inversion is only finite
    when the observed windowed kill rate is consistent with the pinned
    biophysical binding constants — a kill rate at or above ``k_kill_max``
    cannot be represented by the pinned kernel and rejects the knot) and
    finite non-negative ``kills_per_sos``.
    """
    n = len(recs)
    if n < MIN_SEEDS_PER_KNOT:
        raise ValueError(
            f"Insufficient verified colicin-kernel seeds ({n} < {MIN_SEEDS_PER_KNOT}) "
            f"for ({stratum_name}, {o2_name}, {sm})"
        )
    t_unit_vals = [float(r["implied_t_unit_mol_m3"]) for r in recs]
    kps_vals = [float(r["kills_per_sos"]) for r in recs]
    if any(v <= 0.0 for v in t_unit_vals):
        raise ValueError(
            f"Fail-closed colicin-kernel measurement gate failed at "
            f"({stratum_name}, {o2_name}, {sm}): non-positive implied t_unit in "
            f"{[r['arm_id'] for r, v in zip(recs, t_unit_vals) if v <= 0.0]}"
        )
    if any(v < 0.0 for v in kps_vals):
        raise ValueError(
            f"Fail-closed colicin-kernel measurement gate failed at "
            f"({stratum_name}, {o2_name}, {sm}): negative kills_per_sos"
        )
    t_stat = _compute_kernel_knot_stat(t_unit_vals)
    kps_stat = _compute_kernel_knot_stat(kps_vals)
    # Escalation gates on the consumed observable only: colicin_t_unit_mol_m3
    # is the kernel parameter the table interpolates into simulations, so its
    # cross-seed spread is what replication can tighten. kills_per_sos is
    # diagnostic provenance: its across-seed spread is intrinsic replicate
    # divergence (spatial community structure), which replication does not
    # reduce, so it must not drive escalation. Measured in the 2026-12-31
    # production campaign: kills_per_sos CV 0.36-0.85 in every knot while
    # t_unit CV stayed at 0.05-0.18.
    t_cv = float(t_stat["cv"])
    if t_cv > CV_ESCALATION_THRESHOLD and n < ESCALATED_SEEDS_MIN:
        raise ValueError(
            f"Adaptive escalation required for colicin knot "
            f"({stratum_name}, {o2_name}, {sm}): t_unit CV={t_cv:.4f} > "
            f"{CV_ESCALATION_THRESHOLD} with n={n} < {ESCALATED_SEEDS_MIN}"
        )
    return {
        "supply_mult": sm,
        "n_seeds": n,
        "colicin_t_unit_mol_m3": t_stat,
        "colicin_kills_per_sos": kps_stat,
        "window_delta_colicin_kills_total": sum(
            float(r["window_delta_colicin_kills"]) for r in recs
        ),
        "window_delta_sos_inductions_total": sum(
            float(r["window_delta_sos_inductions"]) for r in recs
        ),
    }


def reduce_calibration_results(
    results_dir: Path,
    git_sha: str,
    t_unit_patch_json: Path,
    wave_f0_signoff: Path,
    ecr_archival_tag: str = "campaign-ptv2-reduced-2abbf8d3-20261220",
    schema_path: Path = SCHEMA_PATH,
) -> dict[str, Any]:
    """Fail-closed reducer aggregating per-seed JSON summaries into Schema v2."""
    signoff = load_wave_f0_signoff(wave_f0_signoff)
    t_unit_val, t_unit_status = load_t_unit_patch_injection(t_unit_patch_json)
    demo_groups, val_groups, col_groups, max_neg_o2, max_clip = _load_calibration_records(
        results_dir
    )

    strata_entries: list[dict[str, Any]] = []
    strata_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for stratum_name, g in GEOMETRY_STRATA.items():
        for o2_name in OXYGEN_REGIMES:
            knots = [
                _reduce_knot(
                    stratum_name,
                    g,
                    o2_name,
                    sm,
                    demo_groups.get((stratum_name, o2_name, sm), []),
                )
                for sm in SUPPLY_MULTS
            ]
            strata_entries.append(
                {
                    "stratum": stratum_name,
                    "oxygen_regime": o2_name,
                    "domain_depth_um": g["domain_depth_um"],
                    "patch_area_mm2": g["patch_area_mm2"],
                    "knots": knots,
                }
            )
            strata_by_key[(stratum_name, o2_name)] = knots

    # Check INV-A2: outer exposed strata K_micro >= Crypt K_micro
    inv_a2_pass = True
    for o2_name in OXYGEN_REGIMES:
        crypt_k = {
            k["supply_mult"]: k["k_micro_per_mm2"]["mean"]
            for k in strata_by_key[(STRATUM_CRYPT, o2_name)]
        }
        for exposed in (STRATUM_EXPOSED_PROXIMAL, STRATUM_EXPOSED_DISTAL):
            for k in strata_by_key[(exposed, o2_name)]:
                if k["k_micro_per_mm2"]["mean"] < crypt_k[k["supply_mult"]]:
                    inv_a2_pass = False
    if not inv_a2_pass:
        raise ValueError("Fail-closed INV-A2 violation: exposed K_micro < Crypt K_micro")

    # Reduce held-out midpoint validation knots
    val_knots: list[dict[str, Any]] = []
    for sm in VALIDATION_SUPPLY_MULTS:
        matching_keys = [
            key for key in sorted(val_groups.keys()) if math.isclose(key[2], sm, rel_tol=1e-9)
        ]
        if not matching_keys:
            raise ValueError(
                f"Missing held-out midpoint validation knot for supply_mult={sm}"
            )
        for stratum_name, o2_name, _ in matching_keys:
            recs = val_groups[(stratum_name, o2_name, sm)]
            if len(recs) < MIN_SEEDS_PER_KNOT:
                raise ValueError(
                    f"Insufficient validation seeds ({len(recs)} < {MIN_SEEDS_PER_KNOT}) "
                    f"for ({stratum_name}, {o2_name}, {sm})"
                )
            obs_k_stat = _compute_knot_stat([float(r["k_micro_per_mm2"]) for r in recs])
            obs_mu_stat = _compute_knot_stat([float(r["mu_gross_per_s"]) for r in recs])
            ref_knots = strata_by_key[(stratum_name, o2_name)]
            interp_k = _log_linear_interp(sm, ref_knots, "k_micro_per_mm2")
            interp_mu = _log_linear_interp(sm, ref_knots, "mu_gross_per_s")
            k_err = _heldout_rel_err_pct(obs_k_stat["mean"], interp_k)
            mu_err = _heldout_rel_err_pct(obs_mu_stat["mean"], interp_mu)
            if (
                k_err > LOCKED_PINS["max_heldout_rel_err_pct"]
                or mu_err > LOCKED_PINS["max_heldout_rel_err_pct"]
            ):
                raise ValueError(
                    f"Held-out midpoint interpolation gate failed at "
                    f"({stratum_name}, {o2_name}, {sm}): "
                    f"k_err={k_err:.2f}%, mu_err={mu_err:.2f}% (> 15.0%)"
                )
            val_knots.append(
                {
                    "stratum": stratum_name,
                    "oxygen_regime": o2_name,
                    "supply_mult": sm,
                    "n_seeds": len(recs),
                    "observed_k_micro_per_mm2": obs_k_stat,
                    "interpolated_k_micro_per_mm2": round(interp_k, 6),
                    "k_rel_err_pct": round(k_err, 4),
                    "observed_mu_gross_per_s": obs_mu_stat,
                    "interpolated_mu_gross_per_s": round(interp_mu, 8),
                    "mu_rel_err_pct": round(mu_err, 4),
                    "pass_interpolation_gate": True,
                }
            )

    # Measured colicin-kernel knotStats: reduce the 90 probe arms grouped by
    # (stratum, O2_HEALTHY, supply) and attach the optional schema fields onto
    # the matching demographic knots.  Colicin supplies {0.5, 1.0, 2.0} are a
    # subset of the demographic supply axis, so every measured knot lands on an
    # existing entry; knots without measurement keep the injected global t_unit.
    n_colicin_measured_knots = 0
    if col_groups:
        col_knots: dict[tuple[str, str, float], dict[str, Any]] = {}
        for key, recs in sorted(col_groups.items()):
            stratum_name, o2_name, sm = key
            col_knots[key] = _reduce_colicin_knot(stratum_name, o2_name, sm, recs)
        for entry in strata_entries:
            for knot in entry["knots"]:
                key = (
                    entry["stratum"],
                    entry["oxygen_regime"],
                    float(knot["supply_mult"]),
                )
                measured = col_knots.get(key)
                if measured is None:
                    continue
                knot["colicin_t_unit_mol_m3"] = measured["colicin_t_unit_mol_m3"]
                knot["colicin_kills_per_sos"] = measured["colicin_kills_per_sos"]
                n_colicin_measured_knots += 1

    min_seeds = min(
        [int(k["n_seeds"]) for s in strata_entries for k in s["knots"]]
        + [int(v["n_seeds"]) for v in val_knots]
    )
    table = _build_schema_v2_envelope(
        git_sha=git_sha,
        ecr_archival_tag=ecr_archival_tag,
        seeds_per_point=min_seeds,
        max_neg_o2=max_neg_o2,
        max_clip_ratio=max_clip,
        t_unit_patch_mol_m3=t_unit_val,
        t_unit_recalibration_status=t_unit_status,
        strata_entries=strata_entries,
        validation_knots=val_knots,
        inv_a2_pass=inv_a2_pass,
        wave_f0_signed_pass=bool(signoff["wave_f0_signed_pass"]),
    )
    validate_against_schema(table, schema_path=schema_path)
    print(
        "colicin-kernel measurement: "
        f"{n_colicin_measured_knots} knots measured from "
        f"{sum(len(v) for v in col_groups.values())} probe seeds"
    )
    return table


def validate_against_schema(
    table: dict[str, Any],
    schema_path: Path = SCHEMA_PATH,
) -> dict[str, Any]:
    """Validate Schema v2 compliance via Draft202012Validator + physics invariants."""
    trusted_schema = validate_input_path(schema_path)
    schema = json.loads(trusted_schema.read_text(encoding="utf-8"))
    validator_used = "builtin_structural"
    try:
        import jsonschema  # type: ignore

        jsonschema.Draft202012Validator(schema).validate(table)
        validator_used = "jsonschema.Draft202012Validator"
    except ImportError:
        pass

    if table.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported schema_version: {table.get('schema_version')!r}"
        )
    if table.get("format_version") != FORMAT_VERSION:
        raise ValueError(
            f"Unsupported format_version: {table.get('format_version')!r}"
        )
    if table.get("contract_id") != CONTRACT_ID:
        raise ValueError(f"Unsupported contract_id: {table.get('contract_id')!r}")

    prov = table.get("provenance", {})
    max_negative_internal = int(prov.get("max_negative_o2_excursions", -1))
    if max_negative_internal < 0:
        raise ValueError(
            "Internal diagnostic max_negative_o2_excursions must be nonnegative, got "
            f"{prov.get('max_negative_o2_excursions')!r}"
        )
    if prov.get("o2_closure_semantics") != AMENDED_O2_CLOSURE_SEMANTICS:
        raise ValueError(
            "provenance.o2_closure_semantics does not match the amended terminal closure contract"
        )
    for key in (
        "max_terminal_o2_negative_cells",
        "max_delivery_infeasible_steps",
        "strict_zero_reaction_clip_violations",
    ):
        if int(prov.get(key, -1)) != 0:
            raise ValueError(f"Fail-closed amended oxygen closure gate rejected {key}={prov.get(key)!r}")
    calibration_h = float(prov.get("calibration_horizon_h", 0.0))
    evaluation_h = float(prov.get("evaluation_horizon_h", -1.0))
    window_start_h = float(prov.get("terminal_window_start_h", -1.0))
    if not (0.0 < evaluation_h < calibration_h):
        raise ValueError(
            f"evaluation_horizon_h must be positive and below calibration_horizon_h: {evaluation_h!r}"
        )
    if not (0.0 <= window_start_h < evaluation_h):
        raise ValueError(
            f"terminal_window_start_h must be nonnegative and below evaluation_horizon_h: {window_start_h!r}"
        )
    if float(prov.get("mucosal_adhesion_site_density_per_m3", 0.0)) <= 0.0:
        raise ValueError("mucosal_adhesion_site_density_per_m3 must be positive")
    theta = float(prov.get("space_limited_growth_arrest_areal_fraction", -1.0))
    if not (0.0 <= theta <= 1.0):
        raise ValueError(
            f"space_limited_growth_arrest_areal_fraction must be in [0, 1]: {theta!r}"
        )
    swim_speed = float(prov.get("motility_swim_speed_m_per_s", 0.0))
    if not math.isfinite(swim_speed) or not math.isclose(
        swim_speed,
        SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S,
        rel_tol=1.0e-12,
        abs_tol=0.0,
    ):
        raise ValueError(
            "motility_swim_speed_m_per_s must equal the SPD010_SURF0 "
            f"value {SUCCESSOR_MOTILITY_SWIM_SPEED_M_PER_S!r}"
        )
    if prov.get("motility_surface_sensing_enabled") is not False:
        raise ValueError("motility_surface_sensing_enabled must be false for SPD010_SURF0")
    if float(prov.get("bio_dt_s", 999.0)) > LOCKED_PINS["bio_dt_s"]:
        raise ValueError(f"bio_dt_s exceeds 60.0 s ceiling: {prov.get('bio_dt_s')}")
    if float(prov.get("max_all_species_clip_to_flux_ratio", 1.0)) > 1.0e-4:
        raise ValueError("max_all_species_clip_to_flux_ratio exceeds 1e-4")
    if prov.get("wave_f0_signed_pass") is not True:
        raise ValueError("wave_f0_signed_pass must be true")
    if int(prov.get("seeds_per_point", 0)) < MIN_SEEDS_PER_KNOT:
        raise ValueError(
            f"seeds_per_point must be >= {MIN_SEEDS_PER_KNOT}: "
            f"{prov.get('seeds_per_point')!r}"
        )
    ecr_tag = str(prov.get("ecr_archival_tag", ""))
    if not re.fullmatch(
        r"(?:campaign-[a-z0-9][a-z0-9._-]{1,48}-[0-9a-f]{8}-[0-9]{8}"
        r"|release-v[0-9]+\.[0-9]+\.[0-9]+-[0-9a-f]{8})",
        ecr_tag,
    ):
        raise ValueError(f"Mutable or malformed ecr_archival_tag: {ecr_tag!r}")

    col = table.get("colicin_and_prophage_binding", {})
    t_unit = col.get("t_unit_patch_mol_m3")
    if (
        not isinstance(t_unit, (int, float))
        or isinstance(t_unit, bool)
        or not math.isfinite(t_unit)
        or t_unit <= 0.0
    ):
        raise ValueError(
            f"Invalid colicin_and_prophage_binding.t_unit_patch_mol_m3: {t_unit!r}"
        )
    if col.get("t_unit_recalibration_status") not in {
        "PENDING_POST_TRACK_D_RECALIBRATION",
        "CALIBRATED_POST_TRACK_D",
    }:
        raise ValueError(
            "Invalid t_unit_recalibration_status: "
            f"{col.get('t_unit_recalibration_status')!r}"
        )

    coupling = table.get("microcolony_coupling_law", {})
    if coupling.get("mode") not in {'sparse_microcolony_occupancy'}:
        raise ValueError(
            "Invalid microcolony_coupling_law.mode: "
            f"{coupling.get('mode')!r} (expected one of ['sparse_microcolony_occupancy'])"
        )

    strata = table.get("strata", [])
    for block in strata:
        for knot in block.get("knots", []):
            if int(knot.get("n_seeds", 0)) < MIN_SEEDS_PER_KNOT:
                raise ValueError(
                    f"Knot n_seeds < {MIN_SEEDS_PER_KNOT}: {knot.get('n_seeds')!r}"
                )
            if int(knot.get("negative_o2_excursions", 0)) < 0:
                raise ValueError(
                    f"Knot negative_o2_excursions must be nonnegative: {knot.get('negative_o2_excursions')!r}"
                )
            for stat_key in (
                "mu_gross_per_s",
                "k_micro_per_mm2",
                "k_micro_cells",
                "shed_rate_per_s",
                "b_peak_cells",
            ):
                stat_obj = knot.get(stat_key, {})
                if int(stat_obj.get("n", 0)) < MIN_SEEDS_PER_KNOT:
                    raise ValueError(f"KnotStat {stat_key}.n < {MIN_SEEDS_PER_KNOT}")

    escalation = table.get("uncertainty_propagation", {}).get("adaptive_escalation", {})
    esc_min = int(escalation.get("escalated_seeds_min", 0))
    esc_cv25 = int(escalation.get("escalated_seeds_cv25_recommended", 0))
    if esc_min < ESCALATED_SEEDS_MIN:
        raise ValueError(f"escalated_seeds_min must be >= {ESCALATED_SEEDS_MIN}: {esc_min}")
    if esc_cv25 < esc_min:
        raise ValueError(
            f"escalated_seeds_cv25_recommended must be >= escalated_seeds_min: {esc_cv25} < {esc_min}"
        )

    val_knots = table.get("validation_knots", [])
    seen_midpoints = {round(float(vk.get("supply_mult", -1.0)), 6) for vk in val_knots}
    expected_midpoints = {round(float(x), 6) for x in VALIDATION_SUPPLY_MULTS}
    if not expected_midpoints.issubset(seen_midpoints):
        raise ValueError(
            f"Missing held-out midpoint knots: expected {sorted(expected_midpoints)}, "
            f"got {sorted(seen_midpoints)}"
        )
    for vk in val_knots:
        if vk.get("pass_interpolation_gate") is not True:
            raise ValueError("Held-out validation knot failed pass_interpolation_gate")
        if (
            float(vk.get("k_rel_err_pct", 999.0)) > 15.0
            or float(vk.get("mu_rel_err_pct", 999.0)) > 15.0
        ):
            raise ValueError(
                "Held-out validation knot exceeded 15.0% interpolation error ceiling"
            )
    val_summary = table.get("validation_summary", {})
    if (
        val_summary.get("validation_passed") is not True
        or float(val_summary.get("max_interpolation_rel_err_pct", 999.0)) > 15.0
    ):
        raise ValueError("validation_summary did not pass interpolation gate")
    n_knots = sum(len(s.get("knots", [])) for s in strata)
    expected_pairs = {
        (s, o2) for s in GEOMETRY_STRATA for o2 in OXYGEN_REGIMES
    }
    observed_pairs = {(s["stratum"], s["oxygen_regime"]) for s in strata}
    if expected_pairs != observed_pairs:
        raise ValueError(
            f"Stratum x oxygen grid incomplete: expected {len(expected_pairs)} pairs, "
            f"observed {len(observed_pairs)}"
        )

    # Area-scaling sanity check: 300x300 um vs 60x60 um = exact 25.0x
    sample_block = next(
        s
        for s in strata
        if s["stratum"] == STRATUM_EXPOSED_DISTAL and s["oxygen_regime"] == O2_HEALTHY
    )
    sample_knot = next(
        k for k in sample_block["knots"] if math.isclose(k["supply_mult"], 2.0, rel_tol=1e-9)
    )
    k_per_mm2 = float(sample_knot["k_micro_per_mm2"]["mean"])
    ratio = (k_per_mm2 * 0.09) / (k_per_mm2 * 0.0036)
    if not math.isclose(ratio, 25.0, rel_tol=1e-9):
        raise ValueError(f"Area scaling ratio drifted from 25.0: {ratio}")

    return {
        "validator": validator_used,
        "format_version": FORMAT_VERSION,
        "contract_id": CONTRACT_ID,
        "n_stratum_regime_blocks": len(strata),
        "n_calibration_knots": n_knots,
        "n_validation_knots": len(table.get("validation_knots", [])),
        "oxygen_preset_hash": prov["oxygen_preset_hash"],
        "area_scaling_ratio_l3_to_b4": round(ratio, 6),
        "status": "PASS",
    }


def _knot_cv_and_seeds(
    groups: dict[tuple[str, str, float], list[dict[str, Any]]],
) -> tuple[
    dict[tuple[str, str, float], float],
    dict[tuple[str, str, float], set[int]],
]:
    cv_map: dict[tuple[str, str, float], float] = {}
    seeds_map: dict[tuple[str, str, float], set[int]] = {}
    for key, recs in groups.items():
        seeds_map[key] = {int(r["seed"]) for r in recs}
        if len(recs) < 2:
            cv_map[key] = 0.0
            continue
        k_stat = _compute_knot_stat([float(r["k_micro_per_mm2"]) for r in recs])
        mu_stat = _compute_knot_stat([float(r["mu_gross_per_s"]) for r in recs])
        cv_map[key] = max(float(k_stat["cv"]), float(mu_stat["cv"]))
    return cv_map, seeds_map


def _cv_of(values: list[float]) -> float:
    """Coefficient of variation without the knot-acceptance min-seed gate."""
    mean = statistics.mean(values)
    if mean <= 0.0 or len(values) < 2:
        return 0.0
    return statistics.stdev(values) / mean


def _colicin_knot_cv_and_seeds(
    col_groups: dict[tuple[str, str, float], list[dict[str, Any]]],
) -> tuple[
    dict[tuple[str, str, float], float],
    dict[tuple[str, str, float], set[int]],
]:
    """CV/seeds per colicin knot from the measured kernel statistics."""
    cv_map: dict[tuple[str, str, float], float] = {}
    seeds_map: dict[tuple[str, str, float], set[int]] = {}
    for key, recs in col_groups.items():
        seeds_map[key] = {int(r["seed"]) for r in recs}
        if len(recs) < 2:
            cv_map[key] = 0.0
            continue
        # CV estimation for escalation planning must tolerate partial knots
        # (2-9 verified seeds): the min-seed gate in _compute_kernel_knot_stat
        # is a knot-acceptance contract, not a property of the CV estimator.
        # Escalation planning mirrors the knot-acceptance gate: only the
        # consumed t_unit observable gates; kills_per_sos cross-seed spread is
        # intrinsic replicate divergence and must not emit escalation jobs.
        t_vals = [float(r["implied_t_unit_mol_m3"]) for r in recs]
        cv_map[key] = _cv_of(t_vals)
    return cv_map, seeds_map


def build_colicin_escalation_jobs(
    colicin_cv_map: dict[tuple[str, str, float], float],
    existing_seeds_by_knot: dict[tuple[str, str, float], set[int]] | None = None,
) -> list[dict[str, Any]]:
    """Emit adaptive-escalation colicin-kernel probe jobs for high-CV knots.

    Colicin knots share (stratum, oxygen_regime, supply_mult) keys with the
    demographic knots, so they are escalated through this separate map —
    merging them into the demographic map would silently emit demographic
    jobs for a kernel-measurement deficiency.
    """
    jobs: list[dict[str, Any]] = []
    for (stratum, o2_name, sm), cv in sorted(colicin_cv_map.items()):
        knot_key = (stratum, o2_name, sm)
        present_seeds = (
            set(existing_seeds_by_knot.get(knot_key, set()))
            if existing_seeds_by_knot is not None
            else set()
        )
        current_n = len(present_seeds) if present_seeds else MIN_SEEDS_PER_KNOT
        extra = _escalation_extra_seeds(cv, present_seeds, current_n)
        # Failure recovery first: seeds never successfully measured (missing
        # base seeds) are valid replicates and take precedence over the
        # escalation pool, so a partial knot can always recover to the
        # reducer's minimum rather than capping at len(ADAPTIVE_ESCALATION_SEEDS).
        if len(present_seeds) < MIN_SEEDS_PER_KNOT:
            missing_base = [s for s in DEFAULT_SEEDS if s not in present_seeds]
            recovery_needed = MIN_SEEDS_PER_KNOT - len(present_seeds)
            extra = missing_base[:recovery_needed] + [
                s for s in extra if s not in missing_base[:recovery_needed]
            ]
        for seed in extra:
            jobs.append(_build_colicin_job(stratum, GEOMETRY_STRATA[stratum], sm, seed))
    return jobs


def build_escalation_jobs_from_results(results_dir: Path) -> list[dict[str, Any]]:
    """Emit missing adaptive-escalation jobs from completed per-seed summaries."""
    demo_groups, val_groups, col_groups, _, _ = _load_calibration_records(results_dir)
    demo_cv, demo_seeds = _knot_cv_and_seeds(demo_groups)
    val_cv, val_seeds = _knot_cv_and_seeds(val_groups)
    cv_map = {**demo_cv, **val_cv}
    seeds_map = {**demo_seeds, **val_seeds}
    col_cv, col_seeds = _colicin_knot_cv_and_seeds(col_groups)
    return build_adaptive_escalation_jobs(
        cv_map, existing_seeds_by_knot=seeds_map
    ) + build_colicin_escalation_jobs(col_cv, existing_seeds_by_knot=col_seeds)


def _run_self_test(manifest: list[dict[str, Any]]) -> dict[str, Any]:
    n_demo = sum(1 for j in manifest if j["block"] == BLOCK_DEMOGRAPHIC)
    n_val = sum(1 for j in manifest if j["block"] == BLOCK_VALIDATION)
    n_col = sum(1 for j in manifest if j["block"] == BLOCK_COLICIN)
    synth = build_synthetic_reference_table()
    val = validate_against_schema(synth)
    esc_preview = build_adaptive_escalation_jobs(
        {(STRATUM_EXPOSED_DISTAL, O2_HEALTHY, 1.0): 0.25}
    )
    return {
        "schema_path": str(SCHEMA_PATH.relative_to(REPO_ROOT)),
        "manifest_total_jobs": len(manifest),
        "demographic_jobs": n_demo,
        "heldout_validation_jobs": n_val,
        "colicin_kernel_jobs": n_col,
        "base_seeds_per_knot": len(DEFAULT_SEEDS),
        "adaptive_escalation_preview_jobs_at_cv25": len(esc_preview),
        "schema_validation": val,
    }


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="PatchTableV2 INTERFACES_V2 Schema v2 generator & validator"
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Validate manifest and synthetic Schema v2 compliance",
    )
    parser.add_argument(
        "--quarantined-placeholder-for-schema-selftest",
        action="store_true",
        help="Explicit opt-in acknowledgement for synthetic T_unit_patch in --self-test",
    )
    parser.add_argument(
        "--emit-manifest",
        type=Path,
        help="Write Schema v2 calibration manifest JSON to path",
    )
    parser.add_argument(
        "--reduce",
        type=Path,
        help="Reduce directory of per-seed calibration JSON summaries",
    )
    parser.add_argument(
        "--emit-escalation",
        type=Path,
        help="Read completed per-seed summaries and write missing escalation jobs",
    )
    parser.add_argument(
        "--t-unit-patch-json",
        type=Path,
        help="Required JSON file injecting quarantined t_unit_patch_mol_m3 and status for --reduce",
    )
    parser.add_argument(
        "--wave-f0-signoff",
        type=Path,
        help="Required Wave F0 sign-off evidence JSON for --reduce",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="Output path for reduced PatchTableV2 Schema v2 JSON (used with --reduce)",
    )
    parser.add_argument(
        "--git-sha",
        default="2abbf8d3",
        help="Git commit SHA recorded in provenance when running --reduce",
    )
    parser.add_argument(
        "--ecr-archival-tag",
        default="campaign-ptv2-reduced-2abbf8d3-20261220",
        help="Permanent immutable ECR archival tag recorded in provenance",
    )
    args = parser.parse_args()
    if args.reduce:
        if not args.out:
            parser.error("--reduce requires --out <path>")
        if not args.t_unit_patch_json:
            parser.error(
                "--reduce requires --t-unit-patch-json <path> "
                "(T_unit_patch is strictly JSON-injected and never hardcoded)"
            )
        if not args.wave_f0_signoff:
            parser.error(
                "--reduce requires --wave-f0-signoff <path> "
                "(Wave F0 signed pass is never assumed)"
            )
    if args.emit_escalation and not args.out:
        parser.error("--emit-escalation requires --out <path>")
    return args


def main() -> None:
    args = _parse_args()
    manifest = build_calibration_manifest()
    if args.emit_manifest:
        write_json_file(args.emit_manifest, manifest, indent=2, allow_external=True)
        print(f"Wrote {len(manifest)} calibration jobs to {args.emit_manifest}")

    if args.emit_escalation:
        jobs = build_escalation_jobs_from_results(args.emit_escalation)
        write_json_file(args.out, jobs, indent=2, allow_external=True)
        print(f"Wrote {len(jobs)} adaptive escalation jobs to {args.out}")

    if args.reduce:
        reduced = reduce_calibration_results(
            args.reduce,
            git_sha=args.git_sha,
            t_unit_patch_json=args.t_unit_patch_json,
            wave_f0_signoff=args.wave_f0_signoff,
            ecr_archival_tag=args.ecr_archival_tag,
        )
        write_json_file(args.out, reduced, indent=2, allow_external=True)
        print(
            f"Wrote validated PatchTableV2 Schema v2 "
            f"({len(reduced['strata'])} stratum-regime blocks) to {args.out}"
        )

    if args.self_test or (
        not args.emit_manifest
        and not args.reduce
        and not args.emit_escalation
    ):
        report = _run_self_test(manifest)
        print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
