#!/usr/bin/env python3
"""Zero-AWS exact-image feasibility screen for zero-rebuild F2a PatchTableV2 physics.

Diagnostic-only: this harness never submits AWS Batch jobs, never edits production
F2a configs or launch gates, never rebuilds C++, and never writes raw HDF5 into git.
It reuses the merged PR #632 local Docker execution harness and adds the mandatory
PR #632 baseline to every candidate.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import json
import sys
import time
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[4]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file
from wave_f2.configs import build_f2a_sub_wave_configs
from wave_f2.verify_local_startup_smoke import TOPOLOGY_XML

import experiments.wave_f2.diagnostics.f2a_physics_ablation.run_f2a_physics_ablation as ablation

OUT_DIR = Path(__file__).resolve().parent
SCREEN_SEED = 20262001
MULTI_SEEDS = (20262001, 20262002, 20262003, 20262004, 20262005)
SCREEN_SUPPLY_MULTS = (0.25, 1.0, 4.0)
ALL_SUPPLY_MULTS = (0.25, 0.5, 1.0, 2.0, 4.0)
STRATA = ("Crypt", "ExposedProximal", "ExposedDistal")
EXPOSED_STRATA = ("ExposedProximal", "ExposedDistal")
REGIMES: tuple[tuple[str, str], ...] = (
    ("anoxic", "F2a_knots_anoxic"),
    ("tissue_robin_healthy_dtn", "F2a_knots_healthy_dtn"),
)
HORIZON_24H_S = 86400.0
HORIZON_48H_S = 172800.0
HORIZON_72H_S = 259200.0
FINAL_WINDOW_24H_START_S = 64800.0
FINAL_WINDOW_12H_FRACTION = 43200.0
AGENT_CARBON_COUPLING_KEY = "vbf.agent_carbon_coupling"
ACID_INHIBITION_KEY = "metabolism.acid_inhibition_enabled"
MUCIN_ENABLED_KEY = "mucin.enabled"
MUCIN_DRAG_KEY = "motility.mucin_drag_enabled"


def surface_sensing(depth_um: float, floor: float) -> dict[str, Any]:
    return {
        "motility.surface_sensing_enabled": True,
        "motility.surface_sensing_depth": depth_um * 1.0e-6,
        "motility.surface_sensing_floor": floor,
    }


CANDIDATES: dict[str, dict[str, Any]] = {
    "M0_mandatory_only": {
        "label": "Mandatory PR #632 baseline only",
        "overrides": {},
        "validity": "valid_candidate",
    },
    "SS10_F25": {
        "label": "Surface sensing depth=10 um floor=0.25",
        "overrides": surface_sensing(10.0, 0.25),
        "validity": "valid_candidate",
    },
    "SS10_F30": {
        "label": "Surface sensing depth=10 um floor=0.30",
        "overrides": surface_sensing(10.0, 0.30),
        "validity": "valid_candidate",
    },
    "SS10_F35": {
        "label": "Surface sensing depth=10 um floor=0.35",
        "overrides": surface_sensing(10.0, 0.35),
        "validity": "valid_candidate",
    },
    "SS15_F25": {
        "label": "Surface sensing depth=15 um floor=0.25",
        "overrides": surface_sensing(15.0, 0.25),
        "validity": "valid_candidate",
    },
    "SS15_F35": {
        "label": "Surface sensing depth=15 um floor=0.35",
        "overrides": surface_sensing(15.0, 0.35),
        "validity": "valid_candidate",
    },
    "RT2H": {
        "label": "Radial turnover 7200 s (documented 1-2 h upper edge)",
        "overrides": {"radial_turnover": 7200.0},
        "validity": "valid_candidate_boundary",
    },
    "SS10_F10": {
        "label": "Strong surface sensing depth=10 um floor=0.10",
        "overrides": surface_sensing(10.0, 0.10),
        "validity": "valid_candidate_strength_bound",
    },
    "SS10_F20": {
        "label": "Intermediate surface sensing depth=10 um floor=0.20",
        "overrides": surface_sensing(10.0, 0.20),
        "validity": "valid_candidate_strength_bound",
    },
    "SS15_F20": {
        "label": "Intermediate surface sensing depth=15 um floor=0.20",
        "overrides": surface_sensing(15.0, 0.20),
        "validity": "valid_candidate_strength_bound",
    },
    "SS15_F10": {
        "label": "Strong surface sensing depth=15 um floor=0.10",
        "overrides": surface_sensing(15.0, 0.10),
        "validity": "valid_candidate_strength_bound",
    },
    "SS30_F10": {
        "label": "Deep surface sensing depth=30 um floor=0.10 bound",
        "overrides": surface_sensing(30.0, 0.10),
        "validity": "valid_candidate_strength_bound",
    },
    "SS30_F30": {
        "label": "Deep surface sensing depth=30 um floor=0.30 probe",
        "overrides": surface_sensing(30.0, 0.30),
        "validity": "valid_candidate_strength_bound",
    },
    "ACC20": {
        "label": "Agent-density VBF carbon coupling 1e-20 mol/s/agent",
        "overrides": {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F30_ACC20": {
        "label": "Surface sensing depth=10 um floor=0.30 + density coupling 1e-20",
        "overrides": surface_sensing(10.0, 0.30) | {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F25_ACC20": {
        "label": "Surface sensing depth=15 um floor=0.25 + density coupling 1e-20",
        "overrides": surface_sensing(15.0, 0.25) | {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F30_ACC21": {
        "label": "Surface sensing depth=10 um floor=0.30 + density coupling 1e-21",
        "overrides": surface_sensing(10.0, 0.30) | {AGENT_CARBON_COUPLING_KEY: 1.0e-21},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F30_ACC19": {
        "label": "Surface sensing depth=10 um floor=0.30 + density coupling 1e-19",
        "overrides": surface_sensing(10.0, 0.30) | {AGENT_CARBON_COUPLING_KEY: 1.0e-19},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F10_ACC21": {
        "label": "Strong surface sensing depth=10 um floor=0.10 + density coupling 1e-21",
        "overrides": surface_sensing(10.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-21},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F10_ACC20": {
        "label": "Strong surface sensing depth=10 um floor=0.10 + density coupling 1e-20",
        "overrides": surface_sensing(10.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F10_ACC19": {
        "label": "Strong surface sensing depth=10 um floor=0.10 + density coupling 1e-19",
        "overrides": surface_sensing(10.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-19},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F10_ACC21": {
        "label": "Strong surface sensing depth=15 um floor=0.10 + density coupling 1e-21",
        "overrides": surface_sensing(15.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-21},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F10_ACC20": {
        "label": "Strong surface sensing depth=15 um floor=0.10 + density coupling 1e-20",
        "overrides": surface_sensing(15.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F10_ACC19": {
        "label": "Strong surface sensing depth=15 um floor=0.10 + density coupling 1e-19",
        "overrides": surface_sensing(15.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-19},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_ACC20": {
        "label": "Deep surface sensing depth=30 um floor=0.10 + density coupling 1e-20",
        "overrides": surface_sensing(30.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_ACC19": {
        "label": "Deep surface sensing depth=30 um floor=0.10 + density coupling 1e-19",
        "overrides": surface_sensing(30.0, 0.10) | {AGENT_CARBON_COUPLING_KEY: 1.0e-19},
        "validity": "valid_candidate_density_brake",
    },
    "SS10F30_RT2H": {
        "label": "Surface sensing depth=10 um floor=0.30 + radial turnover 7200 s",
        "overrides": surface_sensing(10.0, 0.30) | {"radial_turnover": 7200.0},
        "validity": "valid_candidate_boundary",
    },
    "SS15F10_RT2H": {
        "label": "Strong surface sensing + radial turnover 7200 s",
        "overrides": surface_sensing(15.0, 0.10) | {"radial_turnover": 7200.0},
        "validity": "valid_candidate_boundary",
    },
    "SS15F10_RT2H_ACC20": {
        "label": "Strong surface sensing + radial turnover 7200 s + density coupling 1e-20",
        "overrides": surface_sensing(15.0, 0.10)
        | {"radial_turnover": 7200.0, AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_RT2H": {
        "label": "Deep surface sensing + radial turnover 7200 s",
        "overrides": surface_sensing(30.0, 0.10) | {"radial_turnover": 7200.0},
        "validity": "valid_candidate_boundary",
    },
    "SS30F10_RT2H_ACC20": {
        "label": "Deep surface sensing + radial turnover 7200 s + density coupling 1e-20",
        "overrides": surface_sensing(30.0, 0.10)
        | {"radial_turnover": 7200.0, AGENT_CARBON_COUPLING_KEY: 1.0e-20},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_RT2H_ACC19": {
        "label": "Deep surface sensing + radial turnover 7200 s + density coupling 1e-19",
        "overrides": surface_sensing(30.0, 0.10)
        | {"radial_turnover": 7200.0, AGENT_CARBON_COUPLING_KEY: 1.0e-19},
        "validity": "valid_candidate_density_brake",
    },
    "AI_ONLY": {
        "label": "Pinned undissociated-acetate growth inhibition",
        "overrides": {ACID_INHIBITION_KEY: True},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F10_AI": {
        "label": "Strong surface sensing depth=15 um floor=0.10 + pinned acid inhibition",
        "overrides": surface_sensing(15.0, 0.10)
        | {ACID_INHIBITION_KEY: True},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_AI": {
        "label": "Deep surface sensing depth=30 um floor=0.10 + pinned acid inhibition",
        "overrides": surface_sensing(30.0, 0.10)
        | {ACID_INHIBITION_KEY: True},
        "validity": "valid_candidate_density_brake",
    },
    "SS15F10_RT2H_AI": {
        "label": "Strong surface sensing + radial turnover 7200 s + pinned acid inhibition",
        "overrides": surface_sensing(15.0, 0.10)
        | {"radial_turnover": 7200.0, ACID_INHIBITION_KEY: True},
        "validity": "valid_candidate_density_brake",
    },
    "SS30F10_AI_ACC19": {
        "label": "Deep surface sensing + pinned acid inhibition + density coupling 1e-19",
        "overrides": surface_sensing(30.0, 0.10)
        | {
            ACID_INHIBITION_KEY: True,
            AGENT_CARBON_COUPLING_KEY: 1.0e-19,
        },
        "validity": "valid_candidate_density_brake",
    },
    "ADH_DEFAULT": {
        "label": "Default EPS cell-cell adhesion probe",
        "overrides": {
            "adhesion_enabled": True,
            "adhesion_strength": 1.0e-12,
            "adhesion_range": 0.5e-6,
        },
        "validity": "mechanistic_probe_not_expected_to_retain",
    },
    "SS30F10_VSINK2X": {
        "label": "Deep surface sensing + 2x VBF carbon sink sensitivity",
        "overrides": surface_sensing(30.0, 0.10)
        | {"vbf_carbon_sink_vmax": 1.1e-4},
        "validity": "sensitivity_probe_not_locked_physics",
    },
    "SS30F10_VSINK4X": {
        "label": "Deep surface sensing + 4x VBF carbon sink sensitivity",
        "overrides": surface_sensing(30.0, 0.10)
        | {"vbf_carbon_sink_vmax": 2.2e-4},
        "validity": "sensitivity_probe_not_locked_physics",
    },
    "MD_DEFAULT": {
        "label": "Dynamic mucin drag with default carbon-conserving liberation",
        "overrides": {
            MUCIN_ENABLED_KEY: True,
            MUCIN_DRAG_KEY: True,
        },
        "validity": "valid_candidate",
    },
    "SS10F30_MD": {
        "label": "Default-range surface sensing + dynamic mucin drag",
        "overrides": surface_sensing(10.0, 0.30)
        | {MUCIN_ENABLED_KEY: True, MUCIN_DRAG_KEY: True},
        "validity": "valid_candidate",
    },
    "SS10F30_MD_ACC20": {
        "label": "Surface sensing + dynamic mucin drag + density coupling 1e-20",
        "overrides": surface_sensing(10.0, 0.30)
        | {
            MUCIN_ENABLED_KEY: True,
            MUCIN_DRAG_KEY: True,
            AGENT_CARBON_COUPLING_KEY: 1.0e-20,
        },
        "validity": "valid_candidate_density_brake",
    },
    "MD_UNIFORM_DRAGONLY": {
        "label": "Uniform mucin drag-only probe (k_liberation=0)",
        "overrides": {
            MUCIN_ENABLED_KEY: True,
            "mucin.initial_conc": 1.0e-2,
            "mucin.secretion_rate": 0.0,
            "mucin.k_liberation": 0.0,
            MUCIN_DRAG_KEY: True,
            "motility.mucin_drag_reference": 1.0e-2,
        },
        "validity": "invalid_for_calibration_static_carbon_source_suppressed",
    },
}
SCREEN_CANDIDATE_IDS = (
    "M0_mandatory_only",
    "SS10_F25",
    "SS10_F30",
    "SS10_F35",
    "SS15_F25",
    "SS15_F35",
    "RT2H",
    "SS10F30_RT2H",
)
PROBE_CANDIDATE_IDS = ("ADH_DEFAULT", "MD_UNIFORM_DRAGONLY")


def supply_label(sm: float) -> str:
    return ablation._supply_label(sm)


def load_arms_by_seed(regimes: tuple[tuple[str, str], ...]) -> dict[tuple[str, str, float, int], Any]:
    by_key: dict[tuple[str, str, float, int], Any] = {}
    for regime_name, sub_wave in regimes:
        for arm in build_f2a_sub_wave_configs(sub_wave):
            stratum = str(arm.metadata["stratum"])
            sm = float(arm.metadata["supply_mult"])
            if stratum in STRATA and sm in ALL_SUPPLY_MULTS:
                by_key[(stratum, regime_name, sm, int(arm.seed))] = arm
    return by_key


def apply_mandatory_baseline(cfg: dict[str, Any], *, stratum: str, regime_name: str) -> None:
    if stratum in EXPOSED_STRATA:
        cfg["carbon_z_gradient"] = False
    if regime_name == "anoxic":
        ablation._apply_oxygen_override(
            cfg,
            {
                "enabled": True,
                "epithelial_conc": 0.0,
                "luminal_boundary_conc": 0.0,
                "z_gradient": False,
                "metabolic_switch_enabled": True,
                "q_consumption": 0.0,
                "q_maintenance": 0.0,
                "vbf_sink": 0.0,
            },
        )


def apply_candidate(
    cfg: dict[str, Any],
    *,
    candidate_id: str,
    stratum: str,
    regime_name: str,
    founders: int,
    horizon_s: float,
    immigration_rate: float | None,
) -> None:
    apply_mandatory_baseline(cfg, stratum=stratum, regime_name=regime_name)
    for key, value in CANDIDATES[candidate_id]["overrides"].items():
        cfg[key] = value
    cfg["total_time"] = horizon_s
    if founders != 40:
        strains = copy.deepcopy(cfg["initial_strains"])
        strains[0]["count"] = founders
        cfg["initial_strains"] = strains
    if immigration_rate is not None:
        z_hi = float(cfg["domain_z"])
        cfg.update(
            {
                "immigration.enabled": True,
                "immigration.count": 1,
                "immigration.strain_index": 0,
                "immigration.placement": "z_slab",
                "immigration.z_min": 0.9 * z_hi,
                "immigration.z_max": z_hi,
                "immigration.schedule": "continuous",
                "immigration.rate": immigration_rate,
            }
        )


def make_cell(
    by_key: dict[tuple[str, str, float, int], Any],
    *,
    candidate_id: str,
    stratum: str,
    regime_name: str,
    supply_mult: float,
    seed: int,
    founders: int = 40,
    horizon_s: float = HORIZON_24H_S,
    immigration_rate: float | None = None,
    tag: str = "screen",
) -> dict[str, Any]:
    arm = by_key[(stratum, regime_name, supply_mult, seed)]
    cfg = copy.deepcopy(arm.config)
    apply_candidate(
        cfg,
        candidate_id=candidate_id,
        stratum=stratum,
        regime_name=regime_name,
        founders=founders,
        horizon_s=horizon_s,
        immigration_rate=immigration_rate,
    )
    horizon_tag = f"{round(horizon_s / 3600.0)}h"
    parts = [
        tag,
        candidate_id,
        stratum,
        regime_name.replace("tissue_robin_", ""),
        supply_label(supply_mult),
        f"seed{seed}",
        f"f{founders}",
        horizon_tag,
    ]
    if immigration_rate is not None:
        parts.append(f"imm{immigration_rate:.2e}".replace("+", ""))
    cell_id = "__".join(parts)
    ablation._configure_lean_summary_hdf5(cfg, f"/work/{cell_id}.h5")
    cfg["_diagnostic_only"] = True
    return {
        "cell_id": cell_id,
        "arm_id": candidate_id,
        "candidate_label": CANDIDATES[candidate_id]["label"],
        "candidate_validity": CANDIDATES[candidate_id]["validity"],
        "stratum": stratum,
        "oxygen_regime": regime_name,
        "supply_mult": supply_mult,
        "seed": seed,
        "founders": founders,
        "horizon_s": horizon_s,
        "immigration_rate": immigration_rate,
        "config": cfg,
    }


def build_screen_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    cells = []
    for candidate_id in SCREEN_CANDIDATE_IDS:
        for stratum in STRATA:
            for regime_name, _ in REGIMES:
                for sm in SCREEN_SUPPLY_MULTS:
                    cells.append(
                        make_cell(
                            by_key,
                            candidate_id=candidate_id,
                            stratum=stratum,
                            regime_name=regime_name,
                            supply_mult=sm,
                            seed=SCREEN_SEED,
                            tag="screen",
                        )
                    )
    return cells


WITNESS_CANDIDATE_IDS = (
    "M0_mandatory_only",
    "SS10_F25",
    "SS10_F30",
    "SS10_F35",
    "SS15_F25",
    "SS15_F35",
    "SS10_F10",
    "SS10_F20",
    "SS15_F20",
    "SS15_F10",
    "SS30_F10",
    "SS30_F30",
    "RT2H",
    "SS10F30_RT2H",
    "ACC20",
    "SS10F30_ACC20",
    "SS15F25_ACC20",
    "SS10F10_ACC21",
    "SS10F10_ACC20",
    "SS10F10_ACC19",
    "SS15F10_ACC21",
    "SS15F10_ACC20",
    "SS15F10_ACC19",
    "SS30F10_ACC20",
    "SS30F10_ACC19",
    "MD_DEFAULT",
    "SS10F30_MD",
    "SS10F30_MD_ACC20",
    "SS15F10_RT2H",
    "SS15F10_RT2H_ACC20",
    "SS30F10_RT2H",
    "SS30F10_RT2H_ACC20",
    "SS30F10_RT2H_ACC19",
    "AI_ONLY",
    "SS15F10_AI",
    "SS30F10_AI",
    "SS15F10_RT2H_AI",
    "SS30F10_AI_ACC19",
    "SS30F10_VSINK2X",
    "SS30F10_VSINK4X",
)


def build_low_witness_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    return [
        make_cell(
            by_key,
            candidate_id=candidate_id,
            stratum=stratum,
            regime_name="anoxic",
            supply_mult=0.25,
            seed=SCREEN_SEED,
            tag="screen",
        )
        for candidate_id in WITNESS_CANDIDATE_IDS
        for stratum in ("Crypt", "ExposedDistal")
    ]


HIGH_WITNESS_CELLS: tuple[tuple[str, str, float], ...] = (
    ("Crypt", "anoxic", 4.0),
    ("Crypt", "tissue_robin_healthy_dtn", 4.0),
    ("ExposedProximal", "tissue_robin_healthy_dtn", 1.0),
    ("ExposedDistal", "tissue_robin_healthy_dtn", 4.0),
)


def build_witness_screen_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    candidate_ids = WITNESS_CANDIDATE_IDS
    witnesses = (
        ("Crypt", "anoxic", 0.25),
        ("ExposedDistal", "anoxic", 0.25),
        *HIGH_WITNESS_CELLS,
    )
    cells = []
    for candidate_id in candidate_ids:
        for stratum, regime_name, sm in witnesses:
            cells.append(
                make_cell(
                    by_key,
                    candidate_id=candidate_id,
                    stratum=stratum,
                    regime_name=regime_name,
                    supply_mult=sm,
                    seed=SCREEN_SEED,
                    tag="screen",
                )
            )
    return cells


def build_high_witness_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    return [
        make_cell(
            by_key,
            candidate_id=candidate_id,
            stratum=stratum,
            regime_name=regime_name,
            supply_mult=sm,
            seed=SCREEN_SEED,
            tag="screen",
        )
        for candidate_id in WITNESS_CANDIDATE_IDS
        for stratum, regime_name, sm in HIGH_WITNESS_CELLS
    ]


def build_mechanism_probe_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    probes = []
    probe_corners = (
        ("Crypt", "anoxic", 0.25),
        ("ExposedDistal", "anoxic", 0.25),
        ("Crypt", "anoxic", 4.0),
        ("Crypt", "tissue_robin_healthy_dtn", 0.25),
        ("ExposedProximal", "tissue_robin_healthy_dtn", 1.0),
        ("ExposedDistal", "tissue_robin_healthy_dtn", 4.0),
    )
    for candidate_id in PROBE_CANDIDATE_IDS:
        for stratum, regime_name, sm in probe_corners:
            probes.append(
                make_cell(
                    by_key,
                    candidate_id=candidate_id,
                    stratum=stratum,
                    regime_name=regime_name,
                    supply_mult=sm,
                    seed=SCREEN_SEED,
                    tag="probe",
                )
            )
    return probes


def build_surface_bound_probe_cells(by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    cells = []
    for candidate_id in ("SS15_F10", "SS30_F10", "SS30_F30"):
        for stratum in STRATA:
            for regime_name, _ in REGIMES:
                for sm in (0.25, 4.0):
                    cells.append(
                        make_cell(
                            by_key,
                            candidate_id=candidate_id,
                            stratum=stratum,
                            regime_name=regime_name,
                            supply_mult=sm,
                            seed=SCREEN_SEED,
                            tag="surfacebound",
                        )
                    )
    return cells


def build_seed_check_cells(
    by_key: dict[tuple[str, str, float, int], Any], candidate_id: str
) -> list[dict[str, Any]]:
    return [
        make_cell(
            by_key,
            candidate_id=candidate_id,
            stratum="ExposedDistal",
            regime_name="tissue_robin_healthy_dtn",
            supply_mult=4.0,
            seed=seed,
            tag="screen" if seed == SCREEN_SEED else "seedcheck",
        )
        for seed in MULTI_SEEDS
    ]


def build_founder_check_cells(
    by_key: dict[tuple[str, str, float, int], Any], candidate_id: str
) -> list[dict[str, Any]]:
    cells = []
    for founders in (40, 200):
        for stratum in STRATA:
            for regime_name, _ in REGIMES:
                for sm in (0.25, 1.0):
                    cells.append(
                        make_cell(
                            by_key,
                            candidate_id=candidate_id,
                            stratum=stratum,
                            regime_name=regime_name,
                            supply_mult=sm,
                            seed=SCREEN_SEED,
                            founders=founders,
                            tag="screen" if founders == 40 else "foundercheck",
                        )
                    )
    return cells


def build_horizon_check_cells(
    by_key: dict[tuple[str, str, float, int], Any], candidate_id: str
) -> list[dict[str, Any]]:
    corners = (
        ("Crypt", "anoxic", 0.25),
        ("Crypt", "tissue_robin_healthy_dtn", 0.25),
        ("Crypt", "anoxic", 4.0),
        ("ExposedProximal", "tissue_robin_healthy_dtn", 1.0),
        ("ExposedDistal", "tissue_robin_healthy_dtn", 4.0),
    )
    cells = []
    for horizon_s in (HORIZON_48H_S, HORIZON_72H_S):
        for stratum, regime_name, sm in corners:
            cells.append(
                make_cell(
                    by_key,
                    candidate_id=candidate_id,
                    stratum=stratum,
                    regime_name=regime_name,
                    supply_mult=sm,
                    seed=SCREEN_SEED,
                    horizon_s=horizon_s,
                    tag="horizoncheck",
                )
            )
    return cells


def build_immigration_probe_cells(
    by_key: dict[tuple[str, str, float, int], Any], candidate_id: str
) -> list[dict[str, Any]]:
    rates = (1.0 / 21600.0, 1.0 / 3600.0)  # one cell per 6 h or per 1 h in expectation
    cells = []
    for rate in rates:
        for stratum in STRATA:
            for regime_name, _ in REGIMES:
                for sm in (0.25, 1.0):
                    cells.append(
                        make_cell(
                            by_key,
                            candidate_id=candidate_id,
                            stratum=stratum,
                            regime_name=regime_name,
                            supply_mult=sm,
                            seed=SCREEN_SEED,
                            immigration_rate=rate,
                            tag="immigration",
                        )
                    )
    return cells


def build_knot_validation_cells(
    by_key: dict[tuple[str, str, float, int], Any], candidate_id: str
) -> list[dict[str, Any]]:
    cells = []
    for stratum in STRATA:
        for regime_name, _ in REGIMES:
            for sm in ALL_SUPPLY_MULTS:
                cells.append(
                    make_cell(
                        by_key,
                        candidate_id=candidate_id,
                        stratum=stratum,
                        regime_name=regime_name,
                        supply_mult=sm,
                        seed=SCREEN_SEED,
                        tag="screen",
                    )
                )
    return cells


def auxiliary_h5_metrics(h5_path: Path) -> dict[str, Any]:
    if not h5_path.exists():
        return {"cumulative_immigrations": None}
    try:
        with h5py.File(h5_path, "r") as handle:
            summary = handle["summary"]
            last = summary[max(summary.keys())]
            events = last.get("events")
            output: dict[str, Any] = {"cumulative_immigrations": 0}
            if events is not None and "cumulative_immigrations" in events:
                output["cumulative_immigrations"] = int(
                    ablation._decode_scalar(events["cumulative_immigrations"])
                )
            if "mean_z_by_type" in last:
                output["final_mean_z_um_type1"] = float(last["mean_z_by_type"][()][1]) * 1.0e6
            if "n_in_crypt" in last:
                output["final_n_in_crypt_type1"] = int(last["n_in_crypt"][()][1])
            return output
    except (OSError, KeyError, IndexError):
        return {"cumulative_immigrations": None}


def run_one(work_dir: Path, cell: dict[str, Any], reuse_existing: bool) -> dict[str, Any]:
    result = ablation.run_cell_docker(work_dir, cell, reuse_existing=reuse_existing)
    for key in (
        "candidate_label",
        "candidate_validity",
        "seed",
        "founders",
        "horizon_s",
        "immigration_rate",
    ):
        result[key] = cell[key]
    result.update(auxiliary_h5_metrics(work_dir / f"{cell['cell_id']}.h5"))
    return result


def run_batch(
    work_dir: Path,
    cells: list[dict[str, Any]],
    *,
    workers: int,
    reuse_existing: bool,
    checkpoint_path: Path | None,
) -> list[dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    if checkpoint_path is not None and checkpoint_path.exists():
        prior = json.loads(checkpoint_path.read_text(encoding="utf-8"))
        for row in prior.get("results", []):
            results[str(row["cell_id"])] = row

    pending = [cell for cell in cells if cell["cell_id"] not in results]
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        future_map = {
            pool.submit(run_one, work_dir, cell, reuse_existing): cell for cell in pending
        }
        for done, fut in enumerate(concurrent.futures.as_completed(future_map), start=1):
            row = fut.result()
            results[row["cell_id"]] = row
            print(
                f"[{done}/{len(pending)}] {row['cell_id']}: cause={row.get('termination_cause')} "
                f"n={row.get('initial_n')}->{row.get('step1_n')}->{row.get('final_n')} "
                f"K={row.get('k_micro_per_mm2')} wall={row.get('wall_time_s')}s",
                flush=True,
            )
            if checkpoint_path is not None:
                payload = {
                    "schema": "f2a_zero_rebuild_feasibility_checkpoint.v1",
                    "updated_at_unix": time.time(),
                    "results": [results[cell["cell_id"]] for cell in cells if cell["cell_id"] in results],
                }
                write_text_file(checkpoint_path, json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return [results[cell["cell_id"]] for cell in cells]


def terminal_window_for_horizon(horizon_s: float) -> float:
    if horizon_s <= HORIZON_24H_S + 1.0:
        return FINAL_WINDOW_24H_START_S
    return horizon_s - FINAL_WINDOW_12H_FRACTION


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", allow_external=True)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--experiment",
        choices=(
            "screen",
            "witness_low",
            "witness_screen",
            "witness_high",
            "mechanism_probes",
            "surface_bound_probes",
            "seed_check",
            "founder_check",
            "horizon_check",
            "immigration_probe",
            "knot_validation",
        ),
        required=True,
    )
    parser.add_argument("--candidate", default="SS10_F30")
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--json-out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--candidates", default=None)
    parser.add_argument("--reuse-existing", action="store_true")
    parser.add_argument("--limit", type=int, default=None)
    return parser.parse_args(argv)


def build_cells(args: argparse.Namespace, by_key: dict[tuple[str, str, float, int], Any]) -> list[dict[str, Any]]:
    builders = {
        "screen": lambda: build_screen_cells(by_key),
        "witness_low": lambda: build_low_witness_cells(by_key),
        "witness_screen": lambda: build_witness_screen_cells(by_key),
        "witness_high": lambda: build_high_witness_cells(by_key),
        "mechanism_probes": lambda: build_mechanism_probe_cells(by_key),
        "surface_bound_probes": lambda: build_surface_bound_probe_cells(by_key),
        "seed_check": lambda: build_seed_check_cells(by_key, args.candidate),
        "founder_check": lambda: build_founder_check_cells(by_key, args.candidate),
        "horizon_check": lambda: build_horizon_check_cells(by_key, args.candidate),
        "immigration_probe": lambda: build_immigration_probe_cells(by_key, args.candidate),
        "knot_validation": lambda: build_knot_validation_cells(by_key, args.candidate),
    }
    try:
        cells = builders[args.experiment]()
    except KeyError as exc:
        raise ValueError(f"unknown experiment: {args.experiment}") from exc
    if args.candidates is not None:
        selected = {part.strip() for part in args.candidates.split(",") if part.strip()}
        unknown = sorted(selected.difference(CANDIDATES))
        if unknown:
            raise ValueError(f"unknown candidates: {unknown}")
        cells = [cell for cell in cells if cell["arm_id"] in selected]
    return cells if args.limit is None else cells[: args.limit]


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.candidate not in CANDIDATES:
        raise ValueError(f"unknown candidate {args.candidate}")
    image_info = ablation.docker_inspect_digest()
    if not image_info["exact_digest_present"]:
        raise RuntimeError(f"missing exact archival image digest: {image_info}")

    work_dir = prepare_output_directory(args.work_dir)
    topology = work_dir / "hwloc_topology.xml"
    if topology.is_symlink():
        raise RuntimeError(f"refusing symlinked topology path: {topology}")
    topology.write_text(TOPOLOGY_XML, encoding="utf-8")

    by_key = load_arms_by_seed(REGIMES)
    cells = build_cells(args, by_key)
    horizons = {float(cell["horizon_s"]) for cell in cells}
    if len(horizons) != 1:
        raise ValueError("each batch must use one horizon so terminal-window extraction is exact")
    ablation.TERMINAL_WINDOW_START_S = terminal_window_for_horizon(next(iter(horizons)))

    checkpoint = work_dir / f"{args.experiment}_{args.candidate}_checkpoint.json"
    started = time.monotonic()
    results = run_batch(
        work_dir,
        cells,
        workers=args.workers,
        reuse_existing=args.reuse_existing,
        checkpoint_path=checkpoint,
    )
    payload = {
        "schema": "f2a_zero_rebuild_feasibility_results.v1",
        "experiment": args.experiment,
        "candidate": args.candidate if args.experiment != "screen" else None,
        "terminal_window_start_s": ablation.TERMINAL_WINDOW_START_S,
        "image": image_info,
        "cell_count": len(results),
        "elapsed_wall_s": round(time.monotonic() - started, 3),
        "results": results,
    }
    write_json(args.json_out, payload)
    print(json.dumps({"results": len(results), "json_out": str(args.json_out)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
