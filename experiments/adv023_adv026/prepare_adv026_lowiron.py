#!/usr/bin/env python3
"""Generate the bounded ADV-026 low-iron positive-control titration.

The probe makes ColIa/ColB SOS-lytic through an explicit experiment-scoped
release-mode override, disables division-coupled induction, and leaves only the
exogenous basal SOS hazard (3e-6/s, triple the shipped basal rate).  One carriage-matched ColIa kill-null is used as the
shared control because receptor killing and nuclease cross-induction are both
zeroed there, making the nominal ColB kill-null redundant.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "spec14_sec8"))

import prepare as sec8_prepare
from gut_ibm_tools.path_utils import prepare_output_directory

PACKAGE = "adv026_lowiron_positive_control_cpu"
SEEDS = list(range(20261201, 20261206))
CARBON_LEVELS = (5.0e-3, 1.0e-2)
YIELD_LEVELS = (3.18, 0.5)
IRON_CONC = 5.0e-5
TREATMENTS = ("colIa_producer", "colB_producer", "colIa_kill_null", "null")
CONTROL_TREATMENT = "colIa_kill_null"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, default=ROOT / "generated")
    return parser.parse_args(argv)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")


def build_lowiron_arm(carbon: float, yield_carbon: float, treatment: str, seed: int) -> tuple[dict[str, Any], dict[str, Any]]:
    cfg = sec8_prepare.build_arm_config(
        "vitro_chemostat",
        treatment,
        seed,
        b12_growth_essential=False,
        iron_conc=IRON_CONC,
        plasmid_cost_per_locus=0.003,
        sos_mode="legacy",
    )
    cfg["carbon.boundary_conc"] = carbon
    cfg["metabolism.yield_carbon"] = yield_carbon
    cfg["sos_basal_rate"] = 3.0e-6
    cfg["sos_lysis_prob"] = 0.0
    cfg["plasmid_overrides"] = {
        "ColIa": {"release_mode": "sos_lysis"},
        "ColB": {"release_mode": "sos_lysis"},
    }
    cell = f"adv026_fe5e-05_c{carbon:.0e}_y{yield_carbon:g}"
    metadata = {
        "arm": f"{cell}_{treatment}_s{seed}",
        "cell": cell,
        "treatment": treatment,
        "seed": seed,
        "assay": "vitro_chemostat",
        "sos_mode": "exogenous_basal_sos_probe",
        "iron_mode": "lowfe5e-05",
        "iron_conc_mol_m3": IRON_CONC,
        "carbon_boundary_conc_mol_m3": carbon,
        "yield_carbon_mol_per_kg": yield_carbon,
        "sos_basal_rate_per_s": 3.0e-6,
        "sos_lysis_prob_per_division": 0.0,
        "shared_kill_null_control": CONTROL_TREATMENT,
    }
    cfg["_workstream2"] = dict(metadata)
    return cfg, metadata


def emit_package(output_root: Path) -> Path:
    package_dir = prepare_output_directory(output_root / "adv026_lowiron_package")
    if any(package_dir.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty package directory: {package_dir}")
    jobs_root = prepare_output_directory(package_dir / "jobs")
    rows = []
    index = 0
    for carbon in CARBON_LEVELS:
        for yield_carbon in YIELD_LEVELS:
            for seed in SEEDS:
                for treatment in TREATMENTS:
                    cfg, metadata = build_lowiron_arm(carbon, yield_carbon, treatment, seed)
                    job_dir = prepare_output_directory(jobs_root / str(index))
                    cfg["hdf5_file"] = str(job_dir / "output.h5")
                    input_path = job_dir / "input.json"
                    write_json(input_path, cfg)
                    row = {
                        "array_index": index,
                        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
                        **metadata,
                    }
                    write_json(job_dir / "arm_metadata.json", row)
                    rows.append(row)
                    index += 1
    manifest = {
        "package": PACKAGE,
        "array_size": len(rows),
        "arms": rows,
        "paired_seed_count": len(SEEDS),
        "seeds": SEEDS,
        "carbon_levels_mol_m3": list(CARBON_LEVELS),
        "yield_levels": list(YIELD_LEVELS),
        "iron_conc_mol_m3": IRON_CONC,
        "treatments": list(TREATMENTS),
        "shared_kill_null_control": CONTROL_TREATMENT,
        "acceptance": {
            "min_receptor_expression": 2.7,
            "median_sos_lysis_range": [10, 30],
            "killing_p_value_lt": 0.05,
            "dysbiosis_guard_halts": 0,
        },
    }
    write_json(package_dir / "manifest.json", manifest)
    return package_dir


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    package_dir = emit_package(prepare_output_directory(args.output_root))
    print(json.dumps({"package": PACKAGE, "array_size": 80, "path": str(package_dir)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
