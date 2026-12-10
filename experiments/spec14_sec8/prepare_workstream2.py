#!/usr/bin/env python3
"""Workstream 2 single-cell/campaign config generator.

This is deliberately factorial-cell oriented: one invocation emits one assay
cell (assay mode x SOS preset x carriage cost x corrinoid speciation x iron
regime x receptor-Kd scale), with producer and carriage-matched control arms
across seeds.  Sweep orchestration belongs in the caller so a failed cell
cannot silently contaminate another cell.
"""
from __future__ import annotations

import argparse
import json
import pathlib

from prepare import CARBON_BOUNDARY_KEY, TREATMENTS, build_arm_config, emit

ROOT = pathlib.Path(__file__).resolve().parent
# mol/m^3; 1 nM = 1e-6 mol/m^3 in these units.
FECAL_CORRINOID_TOTAL = 44.3e-6
DEFAULT_EFFECTIVE_B12 = 10.0e-6
LOW_IRON = 5.0e-5


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=pathlib.Path, default=ROOT / "arms_workstream2")
    p.add_argument("--seeds", type=int, nargs="+", default=list(range(20261201, 20261221)))
    p.add_argument("--assay", choices=("vitro", "vitro_chemostat"), default="vitro_chemostat")
    p.add_argument("--sos-mode", choices=("legacy", "sync60", "hetero60", "nutrient_hetero60"), default="nutrient_hetero60")
    p.add_argument("--carriage-cost", type=float, default=0.003,
                   help="per-locus fractional growth cost; 0.003 is gut-attenuated, 0.01-0.03 LB-like")
    p.add_argument("--corrinoid-total", type=float, default=FECAL_CORRINOID_TOTAL,
                   help="bulk corrinoid field in mol/m^3")
    p.add_argument("--effective-b12", type=float, default=DEFAULT_EFFECTIVE_B12,
                   help="target Cbl-equivalent free BtuB competitor in mol/m^3")
    p.add_argument("--free-fraction", type=float, default=0.1,
                   help="free corrinoid fraction used to decompose effective-b12")
    p.add_argument("--analog-kd-ratio", type=float, default=None,
                   help="optional explicit Kd(analog)/Kd(Cbl); default derives it from effective-b12")
    p.add_argument("--iron-mode", choices=("normal", "low"), default="normal")
    p.add_argument("--receptor-kd-scale", type=float, default=1.0)
    p.add_argument("--treatments", nargs="+", choices=tuple(TREATMENTS.keys()),
                   default=["producer", "kill_null", "null",
                            "colIa_producer", "colIa_kill_null",
                            "colB_producer", "colB_kill_null"])
    p.add_argument("--carbon-feed", type=float, default=5.0e-3,
                   help="chemostat carbon boundary/feed in mol/m^3")
    p.add_argument("--total-time", type=float, default=None)
    p.add_argument("--founder-count", type=int, default=None)
    return p.parse_args(argv)


def derive_analog_kd_ratio(args: argparse.Namespace) -> float:
    if not 0.0 < args.free_fraction <= 1.0:
        raise ValueError("--free-fraction must be in (0, 1]")
    if args.carbon_feed <= 0.0:
        raise ValueError("--carbon-feed must be positive")
    ratio = args.analog_kd_ratio
    if ratio is None:
        ratio = args.corrinoid_total * args.free_fraction / args.effective_b12
    if ratio <= 0.0:
        raise ValueError("derived/configured analog Kd ratio must be positive")
    return ratio


def receptor_kd_overrides(treatment: str, scale: float) -> dict:
    if abs(scale - 1.0) <= 1.0e-15:
        return {}
    if treatment.startswith("colIa"):
        return {"kd_colicinIa_cirA": 3.0e-6 * scale}
    if treatment.startswith("colB"):
        return {"kd_colicinB_fepA": 2.0e-6 * scale}
    return {"kd_colicinE_btuB": 5.0e-7 * scale}


def apply_run_shape(cfg: dict, args: argparse.Namespace) -> None:
    cfg["b12.initial_conc"] = args.corrinoid_total
    if args.assay == "vitro_chemostat":
        cfg[CARBON_BOUNDARY_KEY] = args.carbon_feed
    if args.total_time is not None:
        cfg["total_time"] = args.total_time
    if args.founder_count is not None:
        for strain in cfg["initial_strains"]:
            strain["count"] = args.founder_count


def arm_name(args: argparse.Namespace, treatment: str, seed: int, carbon_feed: float) -> str:
    iron_label = f"{args.iron_mode}fe"
    if args.iron_mode == "low":
        iron_label = f"{args.iron_mode}fe{LOW_IRON:g}"
    return (f"{args.assay}_{args.sos_mode}_cost{args.carriage_cost:g}_"
            f"eff{args.effective_b12:.0e}_{iron_label}_"
            f"cfeed{carbon_feed:g}_kd{args.receptor_kd_scale:g}_{treatment}_s{seed}")


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    ratio = derive_analog_kd_ratio(args)
    iron = LOW_IRON if args.iron_mode == "low" else None
    cell = {
        "assay": args.assay,
        "sos_mode": args.sos_mode,
        "carriage_cost": args.carriage_cost,
        "corrinoid_total_mol_m3": args.corrinoid_total,
        "effective_b12_mol_m3": args.effective_b12,
        "b12_free_fraction": args.free_fraction,
        "corrinoid_analog_kd_ratio": ratio,
        "iron_mode": args.iron_mode,
        "receptor_kd_scale": args.receptor_kd_scale,
        "carbon_feed_mol_m3": args.carbon_feed,
    }
    for treatment in args.treatments:
        kd_overrides = receptor_kd_overrides(treatment, args.receptor_kd_scale)
        for seed in args.seeds:
            cfg = build_arm_config(
                args.assay, treatment, seed,
                b12_growth_essential=False,
                b12_free_fraction=args.free_fraction,
                corrinoid_analog_kd_ratio=ratio,
                iron_conc=iron,
                plasmid_cost_per_locus=args.carriage_cost,
                sos_mode=args.sos_mode,
                extra_overrides=kd_overrides,
            )
            apply_run_shape(cfg, args)
            actual_feed = cfg[CARBON_BOUNDARY_KEY]
            arm_cell = dict(cell, carbon_feed_mol_m3=actual_feed,
                            treatment=treatment, seed=seed)
            cfg["_workstream2"] = arm_cell
            emit(arm_name(args, treatment, seed, actual_feed), cfg,
                 json.dumps(arm_cell, sort_keys=True), output_root=args.output_dir)


if __name__ == "__main__":
    main()
