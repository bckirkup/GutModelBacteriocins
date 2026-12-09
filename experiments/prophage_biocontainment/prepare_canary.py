#!/usr/bin/env python3
"""Generate the bounded two-cell Spec 14 prophage AWS Batch canary package.

Cell 1 is the unjammed murine-monoxenic in-vitro chemostat contrast at 1 pM
effective free B12.  Cell 2 is the matching representative 10-day in-vivo
regime.  The package is an operational pre-factorial gate, never a full
factorial authorization.
"""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path
from typing import Any

from design import build_factorial_config
from gut_ibm_tools.path_utils import prepare_output_directory
from prepare import INPUT_JSON, OUTPUT_H5, render_json, write_rendered_json

ROOT = Path(__file__).resolve().parent
DEFAULT_SEEDS = list(range(20261211, 20261231))
VITRO_TOXIN_ARMS = ["null", "cole2", "cole2_kill_null", "cole2_sublethal_dnase"]
VIVO_TOXIN_ARMS = ["null", "cole2", "cole2_kill_null"]
ARM_METADATA_JSON = "arm_metadata.json"


def git_head() -> str:
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT.parents[1], text=True,
    ).strip()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--seeds", type=int, nargs="+", default=None)
    parser.add_argument("--community", default="murine_monoxenic")
    parser.add_argument("--physical-regimes", nargs="+", choices=["vitro", "vivo"], default=None)
    parser.add_argument("--b12-label", default="1pM")
    parser.add_argument("--producer-state", default="inducible_lysogen")
    parser.add_argument("--omit-sublethal-dnase", action="store_true")
    parser.add_argument(
        "--small-vivo-verification",
        action="store_true",
        help="bounded 5-seed vivo-only null/cole2/cole2_kill_null re-canary",
    )
    args = parser.parse_args(argv)
    if args.small_vivo_verification:
        args.seeds = args.seeds or DEFAULT_SEEDS[:5]
        args.physical_regimes = args.physical_regimes or ["vivo"]
        if args.physical_regimes != ["vivo"]:
            raise ValueError("--small-vivo-verification is vivo-only")
    else:
        args.seeds = args.seeds or DEFAULT_SEEDS
        args.physical_regimes = args.physical_regimes or ["vitro", "vivo"]
    return args


def toxin_arms_for(physical_regime: str, include_sublethal: bool) -> list[str]:
    if physical_regime == "vitro":
        arms = list(VITRO_TOXIN_ARMS)
        if not include_sublethal:
            arms.remove("cole2_sublethal_dnase")
        return arms
    return list(VIVO_TOXIN_ARMS)


def canary_cells(args: argparse.Namespace) -> list[dict[str, Any]]:
    include_sublethal = not args.omit_sublethal_dnase
    return [
        {
            "community_context": args.community,
            "physical_regime": physical_regime,
            "b12_label": args.b12_label,
            "producer_state": args.producer_state,
            "toxin_arms": toxin_arms_for(physical_regime, include_sublethal),
        }
        for physical_regime in args.physical_regimes
    ]


def arm_name(meta: dict, seed: int) -> str:
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{seed}"
    )


def planned_arms(cells: list[dict[str, Any]], seeds: list[int]) -> list[tuple[str, dict, dict]]:
    planned = []
    for cell in cells:
        for seed in seeds:
            for toxin_arm in cell["toxin_arms"]:
                cfg, meta = build_factorial_config(
                    community=cell["community_context"],
                    physical_regime=cell["physical_regime"],
                    b12_label=cell["b12_label"],
                    producer_state=cell["producer_state"],
                    toxin_arm=toxin_arm,
                    seed=seed,
                    local_diagnostic=False,
                )
                planned.append((arm_name(meta, seed), cfg, meta))
    return planned


def validate_seed_list(seeds: list[int], *, small_vivo_verification: bool = False) -> None:
    minimum = 3 if small_vivo_verification else 20
    if len(seeds) < minimum:
        raise ValueError(f"canary requires at least {minimum} paired seeds")
    if small_vivo_verification and len(seeds) > 5:
        raise ValueError("small vivo verification is bounded to at most 5 paired seeds")
    if len(set(seeds)) != len(seeds):
        raise ValueError("canary seeds must be unique; repeated seeds collide in per-arm output directories")


def write_cell_configs(
    planned: list[tuple[str, dict, dict]],
    jobs: Path,
) -> list[dict[str, Any]]:
    rows = []
    for index, (name, cfg, meta) in enumerate(planned):
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = str(job_dir / OUTPUT_H5)
        rendered_input = render_json(cfg)
        write_rendered_json(job_dir / INPUT_JSON, rendered_input)
        write_rendered_json(job_dir / ARM_METADATA_JSON, render_json(meta))
        rows.append({
            "array_index": index,
            "arm": name,
            "seed": meta_seed(cfg),
            "kind": "factorial",
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    return rows


def write_package(args: argparse.Namespace) -> dict:
    validate_seed_list(
        args.seeds,
        small_vivo_verification=bool(args.small_vivo_verification),
    )
    cells = canary_cells(args)
    out = prepare_output_directory(args.output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty canary package directory: {out}")
    jobs = prepare_output_directory(out / "jobs")
    rows = write_cell_configs(planned_arms(cells, args.seeds), jobs)
    package = (
        "spec14_prophage_biocontainment_vivo_verification"
        if args.small_vivo_verification
        else "spec14_prophage_biocontainment_two_cell_canary"
    )
    manifest = {
        "package": package,
        "execution_source_sha": git_head(),
        "small_vivo_verification": bool(args.small_vivo_verification),
        "array_size": len(rows),
        "paired_seed_count": len(args.seeds),
        "canary_cells": cells,
        "full_factorial_authorized": False,
        "stop_after_canary": True,
        "arms": rows,
    }
    write_rendered_json(out / "manifest.json", render_json(manifest))
    return manifest


def meta_seed(cfg: dict) -> int:
    return int(cfg["seed"])


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args)
    print(
        f"wrote canary package: array_size={manifest['array_size']} "
        f"seeds={manifest['paired_seed_count']} cells={len(manifest['canary_cells'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
