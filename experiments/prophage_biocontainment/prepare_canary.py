#!/usr/bin/env python3
"""Generate the authorized one-cell Spec 14 prophage canary package.

The canary is an operational pre-Batch gate, not a scientific factorial readout.
It defaults to the cheapest mechanistic B12/DNase contrast cell: murine
monoxenic in vitro at 1 pM effective free B12, with inducible-lysogen producers
and paired null/ColE2/ColE2-kill-null arms.  It never generates or authorizes
the full factorial array.
"""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path

from design import build_factorial_config
from gut_ibm_tools.path_utils import prepare_output_directory
from prepare import INPUT_JSON, OUTPUT_H5, render_json, write_rendered_json

ROOT = Path(__file__).resolve().parent
DEFAULT_SEEDS = list(range(20261211, 20261231))
DEFAULT_TOXIN_ARMS = ["null", "cole2", "cole2_kill_null"]
ARM_METADATA_JSON = "arm_metadata.json"


def git_head() -> str:
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT.parents[1], text=True,
    ).strip()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    parser.add_argument("--community", default="murine_monoxenic")
    parser.add_argument("--physical-regime", default="vitro")
    parser.add_argument("--b12-label", default="1pM")
    parser.add_argument("--producer-state", default="inducible_lysogen")
    parser.add_argument("--toxin-arms", nargs="+", default=DEFAULT_TOXIN_ARMS)
    return parser.parse_args(argv)


def arm_name(meta: dict, seed: int) -> str:
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{seed}"
    )


def planned_arms(args: argparse.Namespace) -> list[tuple[str, dict, dict]]:
    planned = []
    for seed in args.seeds:
        for toxin_arm in args.toxin_arms:
            cfg, meta = build_factorial_config(
                community=args.community,
                physical_regime=args.physical_regime,
                b12_label=args.b12_label,
                producer_state=args.producer_state,
                toxin_arm=toxin_arm,
                seed=seed,
                local_diagnostic=False,
            )
            planned.append((arm_name(meta, seed), cfg, meta))
    return planned


def write_package(args: argparse.Namespace) -> dict:
    if len(args.seeds) < 20:
        raise ValueError("canary requires at least 20 paired seeds")
    if len(set(args.seeds)) != len(args.seeds):
        raise ValueError("canary seeds must be unique; repeated seeds collide in per-arm output directories")
    out = prepare_output_directory(args.output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty canary package directory: {out}")
    jobs = prepare_output_directory(out / "jobs")
    rows = []
    for index, (name, cfg, meta) in enumerate(planned_arms(args)):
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
            "input_sha256": hashlib.sha256(rendered_input.encode()).hexdigest(),
            **meta,
        })
    manifest = {
        "package": "spec14_prophage_biocontainment_one_cell_canary",
        "execution_source_sha": git_head(),
        "array_size": len(rows),
        "paired_seed_count": len(args.seeds),
        "canary_cell": {
            "community_context": args.community,
            "physical_regime": args.physical_regime,
            "b12_label": args.b12_label,
            "producer_state": args.producer_state,
            "toxin_arms": args.toxin_arms,
        },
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
        f"seeds={manifest['paired_seed_count']} cell={manifest['canary_cell']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
