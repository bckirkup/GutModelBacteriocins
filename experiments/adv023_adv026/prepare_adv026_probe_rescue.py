#!/usr/bin/env python3
"""Generate a bounded high-carbon locked-yield SOS probe-strength rescue for ADV-026.

This is a follow-up to the prespecified carbon x yield screen: it holds the
best growth-permissive regime fixed (carbon 1e-2 mol/m^3, yield_carbon 3.18,
iron 5e-5 mol/m^3) and varies only the exogenous basal SOS probe rate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from gut_ibm_tools.path_utils import prepare_output_directory
from prepare_adv026_lowiron import (
    CONTROL_TREATMENT,
    SEEDS,
    TREATMENTS,
    build_lowiron_arm,
    write_json,
)

PROBE_RATES = (6.0e-6, 1.0e-5)
CARBON = 1.0e-2
YIELD_CARBON = 3.18


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, nargs="+", default=SEEDS)
    parser.add_argument("--probe-rates", type=float, nargs="+", default=list(PROBE_RATES))
    parser.add_argument("--package-dir-name", default="adv026_probe_rescue_package")
    return parser.parse_args(argv)


def emit_package(output_root: Path, seeds: list[int], probe_rates: list[float], package_dir_name: str) -> Path:
    package_dir = prepare_output_directory(output_root / package_dir_name)
    if any(package_dir.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty package directory: {package_dir}")
    jobs_root = prepare_output_directory(package_dir / "jobs")
    rows = []
    index = 0
    for rate in probe_rates:
        rate_tag = f"{rate:.0e}".replace("+", "")
        for seed in seeds:
            for treatment in TREATMENTS:
                cfg, metadata = build_lowiron_arm(CARBON, YIELD_CARBON, treatment, seed)
                cfg["sos_basal_rate"] = rate
                base_cell = metadata["cell"]
                metadata["cell"] = f"{base_cell}_r{rate_tag}"
                metadata["arm"] = f"{metadata['cell']}_{treatment}_s{seed}"
                metadata["sos_basal_rate_per_s"] = rate
                metadata["probe_rescue"] = True
                cfg["_workstream2"] = dict(metadata)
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
        "package": "adv026_probe_rescue_cpu",
        "array_size": len(rows),
        "arms": rows,
        "paired_seed_count": len(seeds),
        "seeds": seeds,
        "carbon_boundary_conc_mol_m3": CARBON,
        "yield_carbon_mol_per_kg": YIELD_CARBON,
        "probe_rates_per_s": list(probe_rates),
        "treatments": list(TREATMENTS),
        "shared_kill_null_control": CONTROL_TREATMENT,
    }
    write_json(package_dir / "manifest.json", manifest)
    return package_dir


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    package_dir = emit_package(prepare_output_directory(ROOT / "generated"), args.seeds, args.probe_rates, args.package_dir_name)
    print(json.dumps({"package": "adv026_probe_rescue_cpu", "array_size": len(args.seeds) * len(args.probe_rates) * len(TREATMENTS), "path": str(package_dir)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
