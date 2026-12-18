#!/usr/bin/env python3
"""Generate the ADV-013 Layer-1 host-colicin chemostat campaign.

The campaign is deliberately zero-C++: every arm is a native Layer-1
``vitro_chemostat`` input inherited from the WS2A v2 operating point.  Rare
frequency arms use the native one-shot immigration pulse after a 24 h
resident-only equilibration interval; balanced arms are direct co-cultures.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments"))
sys.path.insert(0, str(REPO / "python"))

from campaign_numerics import pin_and_validate_campaign_numerics
from gut_ibm_tools.path_utils import write_text_file

_PREPARE_SPEC = importlib.util.spec_from_file_location(
    "spec14_sec8_prepare", REPO / "experiments/spec14_sec8/prepare.py"
)
if _PREPARE_SPEC is None or _PREPARE_SPEC.loader is None:
    raise ImportError("cannot import experiments/spec14_sec8/prepare.py")
spec14_prepare = importlib.util.module_from_spec(_PREPARE_SPEC)
_PREPARE_SPEC.loader.exec_module(spec14_prepare)

PACKAGE = "adv013_host_colicin_selection"
SEEDS = [20261201 + i for i in range(10)]
BIO_DT_S = 60.0
RESIDENT_EQUILIBRATION_H = 24.0
RESIDENT_EQUILIBRATION_S = RESIDENT_EQUILIBRATION_H * 3600.0
RESIDENT_EQUILIBRATION_STEPS = int(RESIDENT_EQUILIBRATION_S / BIO_DT_S)
H24_S = 86400.0
H72_S = 259200.0
BASELINE_DILUTION_PER_H = 0.4
# Operational resident-density scale. CPU smoke shows the locked D=0.4 h^-1
# chemostat does not reach a sub-guard equilibrium within 24 h; this choice is
# a controlled-density initial condition, not a claim of equilibrium.
RESIDENT_FOUNDERS = 3000
BALANCED_FOUNDERS_PER_STRAIN = 500
CORRINOID_TOTAL = 44.3e-6
FREE_FRACTION = 0.1
CARRIAGE_COST = 0.003
EFFECTIVE_B12_LEVELS = {"eff1pM": 1.0e-9, "eff44p3nM": 44.3e-6}
ARM_MAP = {
    "cole2_producer": "producer",
    "cole2_kill_null": "kill_null",
    "shared_null": "null",
}
ARMS = tuple(ARM_MAP)
TURNOVER_RATES_PER_H = {
    "human30h": 0.0333,
    "rat15p5h": 0.0645,
    "mouse5p5h": 0.1818,
    "baseline0p4h": 0.40,
    "rapid0p6h": 0.60,
}
# Nominal frequencies use the controlled ~3,000-cell resident density scale.
# Realized f0 is recorded from the actual post-pulse census because chemostat
# demography remains stochastic; fixed integer pulses cannot enforce an exact
# ratio against a fluctuating resident census.
COL04_INVADER_COUNTS = {"freq1p0pct": 30, "freq2p0pct": 60}
RARE_INVADER_COUNT = 15
HDF5_AGENT_SCHEDULE_STEPS = 240  # 4 h; divides both 24 h and 72 h exactly.

LOCKED_KEYS = {
    "metabolism.yield_carbon": 3.18,
    "metabolism.acid_inhibition_enabled": False,
    "metabolism.acid_inhibition_Ki": 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
    "carbon.boundary_conc": 5.0e-3,
    "metabolism.b12_growth_essential": False,
    "metabolism.plasmid_cost_per_locus": CARRIAGE_COST,
    "qssa.drift_envelope_policy": "auto",
    "closure.enforce_reaction_clip": True,
    "qssa.fmm_near_cutoff": 20.0e-6,
}


def analog_ratio(effective_b12: float) -> float:
    return CORRINOID_TOTAL * FREE_FRACTION / effective_b12


def git_sha() -> str:
    import subprocess

    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()


def validate_locked_config(cfg: dict[str, Any], tag: str) -> None:
    for key, expected in LOCKED_KEYS.items():
        actual = cfg.get(key)
        if isinstance(expected, bool):
            ok = actual is expected
        elif isinstance(expected, float):
            ok = abs(float(actual) - expected) <= max(1e-15, abs(expected) * 1e-12)
        else:
            ok = actual == expected
        if not ok:
            raise ValueError(f"{tag}: locked key {key} is {actual!r}, expected {expected!r}")
    if cfg.get("oxygen.preset") != "o2_off":
        raise ValueError(f"{tag}: WS2A vitro_chemostat requires oxygen.preset=o2_off")
    strains = cfg.get("initial_strains", [])
    if len(strains) != 2 or strains[0].get("type") != 1 or strains[1].get("type") != 2:
        raise ValueError(f"{tag}: expected type-1 invader/producer and type-2 resident/sensitive")
    pin_and_validate_campaign_numerics(cfg, "ADV-013 host colicin selection")


def base_config(treatment: str, seed: int, corrinoid: str) -> dict[str, Any]:
    effective = EFFECTIVE_B12_LEVELS[corrinoid]
    cfg = spec14_prepare.build_arm_config(
        "vitro_chemostat",
        ARM_MAP[treatment],
        seed,
        b12_growth_essential=False,
        b12_free_fraction=FREE_FRACTION,
        corrinoid_analog_kd_ratio=analog_ratio(effective),
        plasmid_cost_per_locus=CARRIAGE_COST,
    )
    cfg = copy.deepcopy(cfg)
    cfg["b12.initial_conc"] = CORRINOID_TOTAL
    cfg["hdf5"] = {
        "schedule": {"summary": HDF5_AGENT_SCHEDULE_STEPS, "agents": HDF5_AGENT_SCHEDULE_STEPS, "grid": 0, "lineage": 0, "genome": 0}
    }
    cfg["restart.enabled"] = False
    cfg["restart.interval_steps"] = 0
    return cfg


def balanced_config(treatment: str, seed: int, corrinoid: str, horizon_s: float, dilution_per_h: float) -> dict[str, Any]:
    cfg = base_config(treatment, seed, corrinoid)
    cfg["total_time"] = horizon_s
    cfg["output_interval"] = 3600.0
    cfg["culture.dilution_rate"] = dilution_per_h / 3600.0
    cfg["initial_strains"][0]["count"] = BALANCED_FOUNDERS_PER_STRAIN
    cfg["initial_strains"][1]["count"] = BALANCED_FOUNDERS_PER_STRAIN
    cfg["immigration.enabled"] = False
    cfg["immigration.count"] = 0
    return cfg


def pulsed_rare_config(
    treatment: str,
    seed: int,
    corrinoid: str,
    invader_count: int,
    post_invasion_horizon_s: float,
) -> dict[str, Any]:
    cfg = base_config(treatment, seed, corrinoid)
    cfg["total_time"] = RESIDENT_EQUILIBRATION_S + post_invasion_horizon_s
    cfg["output_interval"] = 3600.0
    cfg["culture.dilution_rate"] = BASELINE_DILUTION_PER_H / 3600.0
    cfg["initial_strains"][0]["count"] = 0
    cfg["initial_strains"][1]["count"] = RESIDENT_FOUNDERS
    cfg["immigration.enabled"] = True
    cfg["immigration.count"] = invader_count
    cfg["immigration.strain_index"] = 0
    cfg["immigration.placement"] = "uniform"
    cfg["immigration.schedule"] = "pulse"
    cfg["immigration.step"] = RESIDENT_EQUILIBRATION_STEPS - 1
    cfg["immigration.rate"] = 0.0
    return cfg


def metadata(
    *,
    block: str,
    frequency_label: str,
    corrinoid: str,
    seed: int,
    treatment: str,
    dilution_per_h: float,
    invasion_time_s: float,
    post_invasion_horizon_s: float,
    invader_pulse_count: int,
) -> dict[str, Any]:
    return {
        "block": block,
        "frequency_label": frequency_label,
        "corrinoid": corrinoid,
        "seed": seed,
        "arm": treatment,
        "dilution_per_h": dilution_per_h,
        "invasion_time_s": invasion_time_s,
        "post_invasion_horizon_s": post_invasion_horizon_s,
        "invader_pulse_count": invader_pulse_count,
        "resident_equilibration_s": RESIDENT_EQUILIBRATION_S if invasion_time_s > 0.0 else 0.0,
        "producer_type": 1,
        "sensitive_type": 2,
    }


def add_cell(
    cells: list[dict[str, Any]],
    *,
    block: str,
    frequency_label: str,
    corrinoid: str,
    seed: int,
    treatment: str,
    dilution_per_h: float,
    cfg: dict[str, Any],
    invasion_time_s: float,
    post_invasion_horizon_s: float,
    invader_pulse_count: int,
) -> None:
    tag = f"{block}_{frequency_label}_{corrinoid}_{treatment}_s{seed}"
    if dilution_per_h != BASELINE_DILUTION_PER_H:
        tag = f"{block}_{frequency_label}_d{dilution_per_h:.4f}_{corrinoid}_{treatment}_s{seed}"
    meta = metadata(
        block=block,
        frequency_label=frequency_label,
        corrinoid=corrinoid,
        seed=seed,
        treatment=treatment,
        dilution_per_h=dilution_per_h,
        invasion_time_s=invasion_time_s,
        post_invasion_horizon_s=post_invasion_horizon_s,
        invader_pulse_count=invader_pulse_count,
    )
    cfg["_adv013"] = meta
    validate_locked_config(cfg, tag)
    payload = (json.dumps(cfg, indent=1, sort_keys=True) + "\n").encode("utf-8")
    cells.append({
        "tag": tag,
        "index": len(cells),
        "config": cfg,
        "input_sha256": hashlib.sha256(payload).hexdigest(),
        **meta,
    })


def generate_cells() -> list[dict[str, Any]]:
    cells: list[dict[str, Any]] = []
    for seed in SEEDS:
        for corrinoid in EFFECTIVE_B12_LEVELS:
            for arm in ARMS:
                add_cell(
                    cells, block="col01", frequency_label="rare_lt1pct", corrinoid=corrinoid,
                    seed=seed, treatment=arm, dilution_per_h=BASELINE_DILUTION_PER_H,
                    cfg=pulsed_rare_config(arm, seed, corrinoid, RARE_INVADER_COUNT, H72_S),
                    invasion_time_s=RESIDENT_EQUILIBRATION_S, post_invasion_horizon_s=H72_S,
                    invader_pulse_count=RARE_INVADER_COUNT,
                )
                add_cell(
                    cells, block="col01", frequency_label="balanced_50pct", corrinoid=corrinoid,
                    seed=seed, treatment=arm, dilution_per_h=BASELINE_DILUTION_PER_H,
                    cfg=balanced_config(arm, seed, corrinoid, H72_S, BASELINE_DILUTION_PER_H),
                    invasion_time_s=0.0, post_invasion_horizon_s=H72_S, invader_pulse_count=0,
                )
                for frequency_label, invader_count in COL04_INVADER_COUNTS.items():
                    add_cell(
                        cells, block="col04", frequency_label=frequency_label, corrinoid=corrinoid,
                        seed=seed, treatment=arm, dilution_per_h=BASELINE_DILUTION_PER_H,
                        cfg=pulsed_rare_config(arm, seed, corrinoid, invader_count, H24_S),
                        invasion_time_s=RESIDENT_EQUILIBRATION_S, post_invasion_horizon_s=H24_S,
                        invader_pulse_count=invader_count,
                    )
                for turnover_label, dilution in TURNOVER_RATES_PER_H.items():
                    add_cell(
                        cells, block="tr12_turnover", frequency_label=f"balanced_50pct_{turnover_label}",
                        corrinoid=corrinoid, seed=seed, treatment=arm, dilution_per_h=dilution,
                        cfg=balanced_config(arm, seed, corrinoid, H24_S, dilution),
                        invasion_time_s=0.0, post_invasion_horizon_s=H24_S, invader_pulse_count=0,
                    )
    return cells


def manifest(cells: list[dict[str, Any]]) -> dict[str, Any]:
    counts: dict[str, int] = {}
    for cell in cells:
        counts[cell["block"]] = counts.get(cell["block"], 0) + 1
    return {
        "schema": "adv013_host_colicin_selection.v1",
        "execution_source_sha": git_sha(),
        "seeds": SEEDS,
        "n_seeds": len(SEEDS),
        "n_cells": len(cells),
        "block_cell_counts": counts,
        "corrinoid_levels": EFFECTIVE_B12_LEVELS,
        "corrinoid_total_mol_m3": CORRINOID_TOTAL,
        "corrinoid_free_fraction": FREE_FRACTION,
        "b12_initial_conc_mol_m3": CORRINOID_TOTAL,
        "carbon_feed_mol_m3": 5.0e-3,
        "b12_growth_essential": False,
        "plasmid_cost_per_locus": CARRIAGE_COST,
        "resident_equilibration_s": RESIDENT_EQUILIBRATION_S,
        "rare_invader_count": RARE_INVADER_COUNT,
        "col04_invader_counts": COL04_INVADER_COUNTS,
        "col04_deduplicated_freq0p5pct": "uses the 24 h slice of COL-01 rare_lt1pct at the same arm/corrinoid/seed",
        "resident_density_basis": "controlled initial density scale; locked D=0.4 h^-1 chemostat equilibrium is guard-censored/not reached in 24 h",
        "turnover_rates_per_h": TURNOVER_RATES_PER_H,
        "compiled_only_locks": {
            "colB_pI": 4.5,
            "colB_colIa_burst_size": 5.0e4,
            "colE2_burst_size": 5.0e4,
            "colicin_protease_half_life_s": 1800.0,
        },
        "engine_boundary": "Layer-1 well-mixed only; whole-gut Layer-3 TR-12 is blocked by live-patch serialization/observability under zero-C++.",
        "cells": cells,
    }


def write_outputs(manifest_data: dict[str, Any], out_dir: Path) -> None:
    jobs_dir = out_dir / "jobs"
    jobs_dir.mkdir(parents=True, exist_ok=True)
    for cell in manifest_data["cells"]:
        cell_dir = jobs_dir / str(cell["index"])
        cell_dir.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(cell["config"], indent=1, sort_keys=True) + "\n"
        write_text_file(cell_dir / "input.json", payload, allow_external=True)
    compact = dict(manifest_data)
    compact["cells"] = [
        {key: value for key, value in cell.items() if key != "config"} for cell in manifest_data["cells"]
    ]
    write_text_file(out_dir / "manifest.compact.json", json.dumps(compact, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(out_dir / "manifest.full.json", json.dumps(manifest_data, indent=1, sort_keys=True) + "\n", allow_external=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "out/generated")
    args = parser.parse_args(argv)
    cells = generate_cells()
    manifest_data = manifest(cells)
    write_outputs(manifest_data, args.output_dir)
    print(json.dumps({"n_cells": len(cells), "blocks": manifest_data["block_cell_counts"], "output_dir": str(args.output_dir)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
