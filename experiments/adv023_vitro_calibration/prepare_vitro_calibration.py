#!/usr/bin/env python3
"""Prepare the bounded ADV-023 in-vitro operating-point calibration.

The calibration is adaptive but hard-bounded: an 18-run screen (three candidate
feed/dilution points x two paired seeds x null/cole2/cole2_kill_null) followed
by at most a 12-run validation of one selected point (four additional paired
seeds x the same three arms), for no more than 30 GPU Batch children in total.
It is experiment tooling only and authorizes neither a full factorial nor a
multi-thousand-arm campaign.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from itertools import product
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
EXPERIMENTS = REPO / "experiments"
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(EXPERIMENTS / "prophage_biocontainment"))

from design import build_factorial_config
from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file

INPUT_JSON = "input.json"
OUTPUT_H5 = "output.h5"
ARM_METADATA_JSON = "arm_metadata.json"
HORIZON_S = 86400.0
MAX_TOTAL_RUNS = 30
SCREEN_ARRAY_SIZE = 18
VALIDATION_ARRAY_SIZE = 12
SCREEN_SEEDS = [20261201, 20261202]
VALIDATION_SEEDS = [20261203, 20261204, 20261205, 20261206]
TOXIN_ARMS = ["null", "cole2", "cole2_kill_null"]
CARBON_FEED_KEY = "carbon.boundary_conc"
DILUTION_KEY = "culture.dilution_rate"

# The screen is deliberately triangular around the crowding failure rather
# than a mechanical reapplication of the 6.36x yield ratio.  The conservative
# point matches the WS2A feed; the other two test whether stronger chemostat
# dilution can preserve a higher-throughput feed without hitting the physical
# crowding guard.
OPERATING_POINTS: dict[str, dict[str, Any]] = {
    "feed5p0_dil0p4": {
        "carbon_feed_mol_m3": 5.0e-3,
        "dilution_per_h": 0.4,
        "rationale": "conservative WS2A-matched feed at the inherited 0.4/h dilution",
    },
    "feed10p0_dil0p6": {
        "carbon_feed_mol_m3": 1.0e-2,
        "dilution_per_h": 0.6,
        "rationale": "inherited feed with stronger culture turnover",
    },
    "feed20p0_dil0p8": {
        "carbon_feed_mol_m3": 2.0e-2,
        "dilution_per_h": 0.8,
        "rationale": "2x intermediate yield re-anchor with proportional culture turnover",
    },
}


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()


def render_json(payload: dict[str, Any]) -> str:
    return json.dumps(payload, indent=1, sort_keys=True) + "\n"


def write_rendered_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, render_json(payload), allow_external=True)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("screen", "validation"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--selected-point",
        choices=tuple(OPERATING_POINTS),
        default=None,
        help="required for --stage validation; must be selected from screen evidence",
    )
    return parser.parse_args(argv)


def apply_operating_point(cfg: dict[str, Any], point_name: str) -> None:
    point = OPERATING_POINTS[point_name]
    cfg[CARBON_FEED_KEY] = float(point["carbon_feed_mol_m3"])
    cfg[DILUTION_KEY] = float(point["dilution_per_h"]) / 3600.0
    cfg["total_time"] = HORIZON_S


def build_calibration_row(
    *,
    point_name: str,
    toxin_arm: str,
    seed: int,
    stage: str,
) -> tuple[str, dict[str, Any], dict[str, Any]]:
    cfg, meta = build_factorial_config(
        community="murine_monoxenic",
        physical_regime="vitro",
        b12_label="1pM",
        producer_state="inducible_lysogen",
        toxin_arm=toxin_arm,
        seed=seed,
        local_diagnostic=False,
    )
    apply_operating_point(cfg, point_name)
    point = OPERATING_POINTS[point_name]
    meta.update({
        "calibration_stage": stage,
        "operating_point": point_name,
        "carbon_feed_mol_m3": point["carbon_feed_mol_m3"],
        "dilution_per_h": point["dilution_per_h"],
        "culture_dilution_rate_per_s": point["dilution_per_h"] / 3600.0,
        "operating_point_rationale": point["rationale"],
        "matched_horizon_s": HORIZON_S,
        "locked_yield_carbon": 3.18,
        "calibration_family": "adv023_vitro_prophage_operating_point",
    })
    name = f"adv023_vitcal_{point_name}_{toxin_arm}_s{seed}"
    return name, cfg, meta


def screen_rows(stage: str) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    return [
        build_calibration_row(point_name=point_name, toxin_arm=toxin_arm, seed=seed, stage=stage)
        for point_name, seed, toxin_arm in product(OPERATING_POINTS, SCREEN_SEEDS, TOXIN_ARMS)
    ]


def validation_rows(stage: str, selected_point: str | None) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    if selected_point is None:
        raise ValueError("--selected-point is required for the validation stage")
    return [
        build_calibration_row(point_name=selected_point, toxin_arm=toxin_arm, seed=seed, stage=stage)
        for seed, toxin_arm in product(VALIDATION_SEEDS, TOXIN_ARMS)
    ]


def planned_rows(stage: str, selected_point: str | None) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    if stage == "screen":
        rows = screen_rows(stage)
        expected = SCREEN_ARRAY_SIZE
    else:
        rows = validation_rows(stage, selected_point)
        expected = VALIDATION_ARRAY_SIZE
    if len(rows) != expected:
        raise AssertionError(f"{stage} planned {len(rows)} rows, expected {expected}")
    return rows


def write_package(output_dir: Path, *, stage: str, selected_point: str | None) -> dict[str, Any]:
    out = prepare_output_directory(output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty calibration package directory: {out}")
    rows = planned_rows(stage, selected_point)
    jobs = prepare_output_directory(out / "jobs")
    manifest_rows = []
    for index, (name, cfg, meta) in enumerate(rows):
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = str(job_dir / OUTPUT_H5)
        write_rendered_json(job_dir / INPUT_JSON, cfg)
        write_rendered_json(job_dir / ARM_METADATA_JSON, meta)
        manifest_rows.append({
            "array_index": index,
            "arm": name,
            "seed": int(cfg["seed"]),
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    point_names = list(OPERATING_POINTS) if stage == "screen" else [str(selected_point)]
    manifest = {
        "package": f"adv023_vitro_calibration_{stage}",
        "execution_source_sha": git_head(),
        "array_size": len(manifest_rows),
        "bounded_calibration_only": True,
        "bounded_calibration_stage": stage,
        "full_campaign_authorized": False,
        "stop_after_stage": True,
        "max_total_calibration_runs": MAX_TOTAL_RUNS,
        "planned_total_calibration_runs": MAX_TOTAL_RUNS,
        "screen_array_size": SCREEN_ARRAY_SIZE,
        "validation_array_size": VALIDATION_ARRAY_SIZE,
        "matched_horizon_s": HORIZON_S,
        "paired_seed_count": len(SCREEN_SEEDS) if stage == "screen" else len(VALIDATION_SEEDS),
        "screen_seeds": SCREEN_SEEDS,
        "validation_seeds": VALIDATION_SEEDS,
        "toxin_arms": TOXIN_ARMS,
        "operating_points": {name: OPERATING_POINTS[name] for name in point_names},
        "selected_point": selected_point,
        "acceptance_gates": {
            "horizon_reached_all_selected_rows": True,
            "dysbiosis_guard_fraction_lt": 0.05,
            "active_colicin_killing_required": "cole2 cumulative_mortality_colicin > 0",
            "prophage_inductions_required": "positive cumulative inductions in every toxin arm median",
            "false_zero_rate_violations": 0,
            "scope_metadata_violations": 0,
            "median_final_density_margin_fraction_of_guard": 0.8,
        },
        "arms": manifest_rows,
    }
    write_rendered_json(out / "manifest.json", manifest)
    return manifest


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args.output_dir, stage=args.stage, selected_point=args.selected_point)
    print(json.dumps({
        "package": manifest["package"],
        "array_size": manifest["array_size"],
        "operating_points": sorted(manifest["operating_points"]),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
