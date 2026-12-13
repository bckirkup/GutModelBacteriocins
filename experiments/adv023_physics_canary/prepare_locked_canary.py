#!/usr/bin/env python3
"""Prepare the bounded locked-physics operating-point canary.

The package compares the inherited carbon operating point against a
yield-cost-scaled re-anchored point at a matched 24 h horizon.  It is a
bounded canary only: 30 prophage-vivo arms, 60 prophage-vitro arms, and 60
Workstream-2A arms (150 total), with no authority to launch a full campaign.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
EXPERIMENTS = REPO / "experiments"
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(EXPERIMENTS))
sys.path.insert(0, str(EXPERIMENTS / "prophage_biocontainment"))
sys.path.insert(0, str(EXPERIMENTS / "spec14_sec8"))

from adv023_physics_canary.physics_pins import validate_locked_physics_pins
from design import build_factorial_config
from gut_ibm_tools.path_utils import (
    prepare_output_directory as validated_output_directory,
)
from gut_ibm_tools.path_utils import write_text_file


def load_spec14_prepare():
    path = EXPERIMENTS / "spec14_sec8" / "prepare.py"
    spec = importlib.util.spec_from_file_location("spec14_sec8_prepare_for_adv023", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


SPEC14_PREPARE = load_spec14_prepare()
INPUT_JSON = "input.json"
OUTPUT_H5 = "output.h5"
CARBON_BOUNDARY_CONC = "carbon.boundary_conc"


def render_json(payload: dict) -> str:
    return json.dumps(payload, indent=1, sort_keys=True) + "\n"


def write_rendered_json(path: Path, rendered: str) -> None:
    write_text_file(path, rendered, allow_external=True)


def prepare_output_directory(path: Path) -> Path:
    return validated_output_directory(path)

YIELD_RATIO = 3.18 / 0.5
VIVO_BASE_TRANSFER = 1.3445e-7
VIVO_REANCHORED_TRANSFER = VIVO_BASE_TRANSFER * YIELD_RATIO
VITRO_BASE_CFEED = 1.0e-2
VITRO_REANCHORED_CFEED = VITRO_BASE_CFEED * YIELD_RATIO
WS2A_BASE_CFEED = 5.0e-3
WS2A_REANCHORED_CFEED = WS2A_BASE_CFEED * YIELD_RATIO
HORIZON_S = 86400.0
VIVO_SEEDS = list(range(20261211, 20261216))
VITRO_SEEDS = list(range(20261201, 20261211))
WS2A_SEEDS = list(range(20261201, 20261211))
PROPHAGE_ARMS = ["null", "cole2", "cole2_kill_null"]
WS2A_TREATMENTS = ["producer", "kill_null", "null"]
ARM_METADATA_JSON = "arm_metadata.json"


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "locked_canary_package")
    return parser.parse_args(argv)


def operating_points(kind: str) -> list[dict[str, Any]]:
    if kind == "vivo":
        return [
            {"label": "unadjusted", "carbon.epithelial_transfer_coeff": VIVO_BASE_TRANSFER},
            {"label": "reanchored_y6p36x", "carbon.epithelial_transfer_coeff": VIVO_REANCHORED_TRANSFER},
        ]
    if kind == "vitro":
        return [
            {"label": "unadjusted", CARBON_BOUNDARY_CONC: VITRO_BASE_CFEED},
            {"label": "reanchored_y6p36x", CARBON_BOUNDARY_CONC: VITRO_REANCHORED_CFEED},
        ]
    if kind == "ws2a":
        return [
            {"label": "unadjusted", CARBON_BOUNDARY_CONC: WS2A_BASE_CFEED},
            {"label": "reanchored_y6p36x", CARBON_BOUNDARY_CONC: WS2A_REANCHORED_CFEED},
        ]
    raise ValueError(f"unknown operating-point kind: {kind}")


def prophage_rows() -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    rows = []
    for regime, seeds in (("vivo", VIVO_SEEDS), ("vitro", VITRO_SEEDS)):
        for point in operating_points(regime):
            overrides = {key: value for key, value in point.items() if key != "label"}
            for seed in seeds:
                for toxin_arm in PROPHAGE_ARMS:
                    cfg, meta = build_factorial_config(
                        community="murine_monoxenic",
                        physical_regime=regime,
                        b12_label="1pM",
                        producer_state="inducible_lysogen",
                        toxin_arm=toxin_arm,
                        seed=seed,
                        local_diagnostic=False,
                    )
                    cfg["total_time"] = HORIZON_S
                    cfg.update(overrides)
                    validate_locked_physics_pins(cfg, physical_regime=regime)
                    meta.update({
                        "locked_canary_family": f"prophage_{regime}",
                        "operating_point": point["label"],
                        "matched_horizon_s": HORIZON_S,
                        "yield_reanchor_ratio": YIELD_RATIO,
                    })
                    name = (
                        f"adv023_prophage_{regime}_{point['label']}_"
                        f"{toxin_arm}_s{seed}"
                    )
                    rows.append((name, cfg, meta))
    return rows


def ws2a_rows() -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    rows = []
    for point in operating_points("ws2a"):
        for seed in WS2A_SEEDS:
            for treatment in WS2A_TREATMENTS:
                cfg = SPEC14_PREPARE.build_arm_config(
                    "vitro_chemostat", treatment, seed,
                    b12_growth_essential=False,
                    b12_free_fraction=0.1,
                    corrinoid_analog_kd_ratio=44.3e-6 * 0.1 / 1.0e-9,
                    plasmid_cost_per_locus=0.003,
                    sos_mode="nutrient_hetero60",
                )
                cfg["total_time"] = HORIZON_S
                cfg[CARBON_BOUNDARY_CONC] = point[CARBON_BOUNDARY_CONC]
                validate_locked_physics_pins(cfg, physical_regime="vitro_chemostat")
                meta = {
                    "locked_canary_family": "workstream2a",
                    "assay": "vitro_chemostat",
                    "sos_mode": "nutrient_hetero60",
                    "effective_b12_label": "eff1pM",
                    "treatment": treatment,
                    "seed": seed,
                    "operating_point": point["label"],
                    "carbon_feed_mol_m3": point[CARBON_BOUNDARY_CONC],
                    "matched_horizon_s": HORIZON_S,
                    "yield_reanchor_ratio": YIELD_RATIO,
                }
                cfg["_adv023_locked_canary"] = meta
                cfg["_workstream2"] = {
                    "assay": "vitro_chemostat",
                    "sos_mode": "nutrient_hetero60",
                    "carriage_cost": 0.003,
                    "effective_b12_mol_m3": 1.0e-9,
                    "b12_free_fraction": 0.1,
                    "corrinoid_analog_kd_ratio": 44.3e-6 * 0.1 / 1.0e-9,
                    "iron_mode": "normal",
                    "carbon_feed_mol_m3": point[CARBON_BOUNDARY_CONC],
                    "treatment": treatment,
                    "seed": seed,
                }
                rows.append((f"adv023_ws2a_{point['label']}_{treatment}_s{seed}", cfg, meta))
    return rows


def write_package(output_dir: Path) -> dict[str, Any]:
    rows = prophage_rows() + ws2a_rows()
    if len(rows) != 150:
        raise ValueError(f"bounded canary shape changed unexpectedly: {len(rows)} arms")
    out = prepare_output_directory(output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty locked canary package directory: {out}")
    jobs = prepare_output_directory(out / "jobs")
    manifest_rows = []
    for index, (name, cfg, meta) in enumerate(rows):
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = str(job_dir / OUTPUT_H5)
        write_rendered_json(job_dir / INPUT_JSON, render_json(cfg))
        write_rendered_json(job_dir / ARM_METADATA_JSON, render_json(meta))
        manifest_rows.append({
            "array_index": index,
            "arm": name,
            "seed": int(cfg["seed"]),
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    manifest = {
        "package": "adv023_locked_physics_operating_point_canary",
        "execution_source_sha": git_head(),
        "array_size": len(manifest_rows),
        "bounded_canary_only": True,
        "full_campaign_authorized": False,
        "stop_after_canary": True,
        "matched_horizon_s": HORIZON_S,
        "shape": {
            "vivo_seeds": len(VIVO_SEEDS),
            "vitro_seeds": len(VITRO_SEEDS),
            "ws2a_seeds": len(WS2A_SEEDS),
            "prophage_toxin_arms": PROPHAGE_ARMS,
            "ws2a_treatments": WS2A_TREATMENTS,
            "operating_points": ["unadjusted", "reanchored_y6p36x"],
        },
        "operating_point_values": {
            "vivo_transfer_coeff_m_s": {
                "unadjusted": VIVO_BASE_TRANSFER,
                "reanchored_y6p36x": VIVO_REANCHORED_TRANSFER,
            },
            "vitro_carbon_feed_mol_m3": {
                "unadjusted": VITRO_BASE_CFEED,
                "reanchored_y6p36x": VITRO_REANCHORED_CFEED,
            },
            "ws2a_carbon_feed_mol_m3": {
                "unadjusted": WS2A_BASE_CFEED,
                "reanchored_y6p36x": WS2A_REANCHORED_CFEED,
            },
        },
        "arms": manifest_rows,
    }
    write_rendered_json(out / "manifest.json", render_json(manifest))
    return manifest


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args.output_dir)
    print(f"wrote ADV-023 locked canary package: array_size={manifest['array_size']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
