#!/usr/bin/env python3
"""Prepare the dry-run-only Workstream 2A Confirmation v2 package.

The package reproduces the 280-arm confirmation geometry under locked physics,
unadjusted 5.0e-3 mol/m^3 carbon feed, and the matched 24 h horizon.  It writes
numbered Batch-array inputs plus a compact committed pre-launch manifest.  It
has no submission authority and never uploads or submits anything.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

from adv023_physics_canary.physics_pins import validate_locked_physics_pins
from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file
from prepare import CARBON_BOUNDARY_KEY, build_arm_config, validate_campaign_config

PACKAGE = "spec14_workstream2a_confirmation_v2_locked_physics"
COMPACT_MANIFEST = "WORKSTREAM2A_V2_PRELAUNCH_MANIFEST.json"
INPUT_JSON = "input.json"
ARM_METADATA_JSON = "arm_metadata.json"
OUTPUT_H5 = "output.h5"
AWS_REGION = "us-east-1"
HORIZON_S = 86400.0
CARBON_FEED = 5.0e-3
DILUTION_PER_H = 0.4
CORRINOID_TOTAL = 44.3e-6
FREE_FRACTION = 0.1
CARRIAGE_COST = 0.003
LOW_IRON = 5.0e-5
GROUPB_BURST_SIZE = 5.0e4
GROUPB_PROTEASE_HALF_LIFE = 1800.0
GROUPB_PROPHAGE_CONFIG = {
    "enabled": True,
    "lysogen_prevalence_init": 0.0,
    "active_inducible_fraction": 1.0,
    "k_spont": 2.0e-6,
    "k_max_damage": 2.0e-3,
    "K_damage": 1.0e-6,
    "hill_n": 2.0,
    "damage_stimulus": 0.0,
    "nuclease_damage_weight": 0.0,
    "ros_damage_weight": 1.0,
    "lysis_delay_s": 0.0,
    "virion_burst_size": 12.1,
    "D_virion": 4.0e-12,
    "virion_retardation": 1.0,
    "k_virion_decay": 1.0e-4,
    "virion_washout_scale": 1.0,
    "k_adsorb": 1.0e-15,
    "p_lysogeny": 0.19,
    "adsorption_receptor": "none",
}
GROUPB_PLASMID_OVERRIDES = {
    "ColIa": {
        "release_mode": "phage_lysis",
        "burst_size": GROUPB_BURST_SIZE,
        "protease_half_life": GROUPB_PROTEASE_HALF_LIFE,
    },
    "ColB": {
        "release_mode": "phage_lysis",
        "burst_size": GROUPB_BURST_SIZE,
        "protease_half_life": GROUPB_PROTEASE_HALF_LIFE,
    },
}
SEEDS = list(range(20261201, 20261221))
EFFECTIVE_B12_LEVELS = {
    "eff1pM": 1.0e-9,
    "eff3nM": 3.0e-6,
    "eff44p3nM": 44.3e-6,
}
WS2A24_MEAN_CHILD_RUNTIME_S = 1342.661388888889
WS2A24_MEDIAN_CHILD_RUNTIME_S = 690.932
G5_2XLARGE_SPOT_TABLE_USD_PER_H = 0.42
G5_2XLARGE_CONCURRENCY = 2


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()


def render_json(payload: dict[str, Any]) -> str:
    return json.dumps(payload, indent=1, sort_keys=True) + "\n"


def write_rendered_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, render_json(payload), allow_external=True)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "workstream2a_v2_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    return parser.parse_args(argv)


def analog_ratio(effective_b12: float) -> float:
    return CORRINOID_TOTAL * FREE_FRACTION / effective_b12


def apply_groupb_prophage_lock(cfg: dict[str, Any]) -> None:
    """Wire PR #542 explicit prophage-coupled Group B release into one arm."""
    cfg["fixes"] = ["metabolism", "bacteriocin", "receptor", "prophage", "mechanics"]
    cfg["sos_basal_rate"] = 0.0
    cfg["sos_lysis_prob"] = 0.0
    cfg["prophage"] = copy.deepcopy(GROUPB_PROPHAGE_CONFIG)
    cfg["plasmid_overrides"] = copy.deepcopy(GROUPB_PLASMID_OVERRIDES)
    producer = cfg["initial_strains"][0]
    producer["lysogen_prevalence"] = 1.0
    producer["active_inducible_fraction"] = 1.0


def build_row(
    *,
    block: str,
    effective_label: str,
    effective_b12: float,
    treatment: str,
    seed: int,
    sos_mode: str,
    iron_conc: float | None,
) -> tuple[str, dict[str, Any], dict[str, Any]]:
    cfg = build_arm_config(
        "vitro_chemostat",
        treatment,
        seed,
        b12_growth_essential=False,
        b12_free_fraction=FREE_FRACTION,
        corrinoid_analog_kd_ratio=analog_ratio(effective_b12),
        iron_conc=iron_conc,
        plasmid_cost_per_locus=CARRIAGE_COST,
        sos_mode=sos_mode,
    )
    cfg["total_time"] = HORIZON_S
    cfg[CARBON_BOUNDARY_KEY] = CARBON_FEED
    cfg["b12.initial_conc"] = CORRINOID_TOTAL
    if block == "lowiron_receptor_specificity":
        apply_groupb_prophage_lock(cfg)
    validate_locked_physics_pins(cfg, physical_regime="vitro_chemostat")
    validate_campaign_config(cfg)
    meta = {
        "confirmation_block": block,
        "assay": "vitro_chemostat",
        "sos_mode": sos_mode,
        "carriage_cost": CARRIAGE_COST,
        "corrinoid_total_mol_m3": CORRINOID_TOTAL,
        "effective_b12_label": effective_label,
        "effective_b12_mol_m3": effective_b12,
        "b12_free_fraction": FREE_FRACTION,
        "corrinoid_analog_kd_ratio": analog_ratio(effective_b12),
        "iron_mode": "low" if iron_conc is not None else "normal",
        "iron_conc_mol_m3": iron_conc,
        "carbon_feed_mol_m3": CARBON_FEED,
        "culture_dilution_rate_per_s": DILUTION_PER_H / 3600.0,
        "matched_horizon_s": HORIZON_S,
        "treatment": treatment,
        "seed": seed,
        "b12_growth_essential": False,
        "locked_yield_carbon": 3.18,
    }
    if block == "lowiron_receptor_specificity":
        meta.update({
            "groupb_release_coupling": "explicit_fixprophage_phage_lysis",
            "groupb_burst_size_molecules_per_lysis": GROUPB_BURST_SIZE,
            "groupb_protease_half_life_s": GROUPB_PROTEASE_HALF_LIFE,
            "producer_lysogen_prevalence": 1.0,
            "producer_active_inducible_fraction": 1.0,
            "exogenous_sos_probe_rate_per_s": 0.0,
            "exogenous_sos_lysis_prob": 0.0,
        })
    cfg["_workstream2"] = dict(meta)
    name = f"ws2av2_{block}_{effective_label}_{treatment}_s{seed}"
    return name, cfg, meta


def planned_rows() -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    rows = []
    # One shared plasmid-free null block: plasmid-free growth is B12-nonessential,
    # so duplicating identical null rows per corrinoid level adds cost without information.
    for seed in SEEDS:
        rows.append(build_row(
            block="corrinoid_bridge_legacy",
            effective_label="shared_null",
            effective_b12=1.0e-9,
            treatment="null",
            seed=seed,
            sos_mode="legacy",
            iron_conc=None,
        ))
    for effective_label, effective_b12 in EFFECTIVE_B12_LEVELS.items():
        for seed in SEEDS:
            for treatment in ("producer", "kill_null"):
                rows.append(build_row(
                    block="corrinoid_bridge_legacy",
                    effective_label=effective_label,
                    effective_b12=effective_b12,
                    treatment=treatment,
                    seed=seed,
                    sos_mode="legacy",
                    iron_conc=None,
                ))
    for seed in SEEDS:
        for treatment in ("producer", "kill_null"):
            rows.append(build_row(
                block="sos_timing_attenuation",
                effective_label="eff1pM",
                effective_b12=1.0e-9,
                treatment=treatment,
                seed=seed,
                sos_mode="nutrient_hetero60",
                iron_conc=None,
            ))
    for seed in SEEDS:
        for treatment in ("colIa_producer", "colIa_kill_null", "colB_producer", "colB_kill_null", "null"):
            rows.append(build_row(
                block="lowiron_receptor_specificity",
                effective_label="eff1pM",
                effective_b12=1.0e-9,
                treatment=treatment,
                seed=seed,
                sos_mode="legacy",
                iron_conc=LOW_IRON,
            ))
    if len(rows) != 280:
        raise AssertionError(f"WS2A v2 planned {len(rows)} arms, expected 280")
    return rows


def input_inventory_hash(rows: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for row in rows:
        digest.update(f"{row['array_index']}:{row['input_sha256']}\n".encode())
    return digest.hexdigest()


def runtime_estimate(array_size: int) -> dict[str, Any]:
    mean_gpu_hours = array_size * WS2A24_MEAN_CHILD_RUNTIME_S / 3600.0
    median_gpu_hours = array_size * WS2A24_MEDIAN_CHILD_RUNTIME_S / 3600.0
    return {
        "basis": "90/90 locked-physics WS2A 24 h bridge Batch children in adv023_adv026/WS2A24_RERUN_RECORD.json",
        "mean_child_runtime_s": WS2A24_MEAN_CHILD_RUNTIME_S,
        "median_child_runtime_s": WS2A24_MEDIAN_CHILD_RUNTIME_S,
        "array_size": array_size,
        "estimated_gpu_hours_mean_basis": round(mean_gpu_hours, 3),
        "estimated_gpu_hours_median_basis": round(median_gpu_hours, 3),
        "estimated_wall_hours_at_2x_g5_2xlarge_mean_basis": round(mean_gpu_hours / G5_2XLARGE_CONCURRENCY, 3),
        "estimated_wall_hours_at_2x_g5_2xlarge_median_basis": round(median_gpu_hours / G5_2XLARGE_CONCURRENCY, 3),
        "spot_table_usd_per_g5_2xlarge_hour": G5_2XLARGE_SPOT_TABLE_USD_PER_H,
        "estimated_cost_usd_mean_basis": round(mean_gpu_hours * G5_2XLARGE_SPOT_TABLE_USD_PER_H, 2),
        "estimated_cost_usd_median_basis": round(median_gpu_hours * G5_2XLARGE_SPOT_TABLE_USD_PER_H, 2),
        "cost_basis_caveat": "checked-in approximate us-east-1 g5.2xlarge Spot table price; live Spot-price lookup is not available to the repo role",
    }


def write_package(output_dir: Path, compact_path: Path) -> dict[str, Any]:
    out = prepare_output_directory(output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty WS2A v2 package directory: {out}")
    rows_planned = planned_rows()
    jobs = prepare_output_directory(out / "jobs")
    rows = []
    for index, (name, cfg, meta) in enumerate(rows_planned):
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = OUTPUT_H5
        write_rendered_json(job_dir / INPUT_JSON, cfg)
        write_rendered_json(job_dir / ARM_METADATA_JSON, meta)
        rows.append({
            "array_index": index,
            "arm": name,
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    full_manifest = {
        "package": PACKAGE,
        "execution_source_sha": git_head(),
        "aws_region": AWS_REGION,
        "array_size": len(rows),
        "submission_authorized": False,
        "dry_run_manifest_only": True,
        "full_campaign_launch_authorized": False,
        "matched_horizon_s": HORIZON_S,
        "carbon_feed_mol_m3": CARBON_FEED,
        "culture_dilution_rate_per_s": DILUTION_PER_H / 3600.0,
        "paired_seed_count": len(SEEDS),
        "seeds": SEEDS,
        "blocks": {
            "corrinoid_bridge_legacy": {
                "arms": 140,
                "effective_b12_mol_m3": list(EFFECTIVE_B12_LEVELS.values()),
                "shared_plasmid_free_null_effective_b12_mol_m3": 1.0e-9,
                "treatments": ["producer", "kill_null"],
            },
            "sos_timing_attenuation": {
                "arms": 40,
                "effective_b12_mol_m3": [1.0e-9],
                "sos_mode": "nutrient_hetero60",
                "treatments": ["producer", "kill_null"],
            },
            "lowiron_receptor_specificity": {
                "arms": 100,
                "effective_b12_mol_m3": [1.0e-9],
                "iron_conc_mol_m3": LOW_IRON,
                "sos_mode": "legacy",
                "release_coupling": "explicit_fixprophage_phage_lysis",
                "burst_size_molecules_per_lysis": GROUPB_BURST_SIZE,
                "protease_half_life_s": GROUPB_PROTEASE_HALF_LIFE,
                "exogenous_sos_probe_rate_per_s": 0.0,
                "exogenous_sos_lysis_prob": 0.0,
                "treatments": ["colIa_producer", "colIa_kill_null", "colB_producer", "colB_kill_null", "null"],
            },
        },
        "runtime_estimate": runtime_estimate(len(rows)),
        "arms": rows,
    }
    write_rendered_json(out / "manifest.json", full_manifest)
    manifest_bytes = (out / "manifest.json").read_bytes()
    compact = {key: value for key, value in full_manifest.items() if key != "arms"}
    compact.update({
        "compact_manifest": True,
        "full_manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "input_inventory_sha256": input_inventory_hash(rows),
        "raw_hdf5_committed": False,
        "full_package_path_is_regenerable": "workstream2a_v2_package/ (ignored; regenerate deterministically at execution_source_sha)",
    })
    write_rendered_json(compact_path, compact)
    return full_manifest


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args.output_dir, args.compact_manifest)
    print(json.dumps({
        "package": manifest["package"],
        "array_size": manifest["array_size"],
        "estimated_cost_usd_mean_basis": manifest["runtime_estimate"]["estimated_cost_usd_mean_basis"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
