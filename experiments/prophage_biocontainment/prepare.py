#!/usr/bin/env python3
"""Generate Spec 14 prophage/biocontainment factorial arm configs.

Default generation is the B12-matched mechanistic factorial only. It does not
run anything and does not authorize AWS Batch submission. Conventional and
streptomycin-SPF niche-expansion contexts are available only by explicit
--communities selection and remain separate in arm names, manifest metadata,
and analysis columns.
"""
from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path

from design import (
    B12_LEVELS,
    COMMUNITY_CONTEXTS,
    PRODUCER_STATES,
    STRESS_BOUNDS,
    TOXIN_ARMS,
    build_factorial_config,
    build_stress_probe_config,
)

ROOT = Path(__file__).resolve().parent
DEFAULT_SEEDS = [20261211 + i for i in range(10)]
DEFAULT_COMMUNITIES = ["human_commensal", "murine_monoxenic"]
DEFAULT_PRODUCER_STATES = [
    "susceptible",
    "inducible_lysogen",
    "cryptic_only",
    "phage_immune_control",
]
DEFAULT_TOXIN_ARMS = list(TOXIN_ARMS)
OUTPUT_H5 = "output.h5"
INPUT_JSON = "input.json"
ARM_METADATA_JSON = "arm_metadata.json"


def render_json(payload: dict) -> str:
    return json.dumps(payload, indent=1, sort_keys=True) + "\n"


def write_rendered_json(path: Path, rendered: str) -> bool:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_text() == rendered:
        return False
    path.write_text(rendered)
    return True


def write_json(path: Path, payload: dict) -> bool:
    return write_rendered_json(path, render_json(payload))


def arm_name(meta: dict, seed: int) -> str:
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{seed}"
    )


def emit_arm(out_dir: Path, name: str, cfg: dict, meta: dict) -> None:
    cfg["hdf5_file"] = str(out_dir / OUTPUT_H5)
    input_path = out_dir / INPUT_JSON
    metadata_path = out_dir / ARM_METADATA_JSON
    rendered_input = render_json(cfg)
    rendered_metadata = render_json(meta)
    input_changed = not input_path.exists() or input_path.read_text() != rendered_input
    metadata_changed = not metadata_path.exists() or metadata_path.read_text() != rendered_metadata
    if (input_changed or metadata_changed) and (out_dir / OUTPUT_H5).exists():
        raise FileExistsError(
            f"refusing to regenerate changed arm over completed output: {out_dir}; "
            "use a fresh output directory or remove the result deliberately"
        )
    write_rendered_json(input_path, rendered_input)
    write_rendered_json(metadata_path, rendered_metadata)


def factorial_designs(args: argparse.Namespace):
    return product(
        args.communities,
        args.physical_regimes,
        args.b12_levels,
        args.producer_states,
        args.toxin_arms,
        args.seeds,
    )


def prepare_factorial(args: argparse.Namespace) -> list[dict]:
    rows = []
    for community, physical, b12_label, producer_state, toxin_arm, seed in factorial_designs(args):
        cfg, meta = build_factorial_config(
            community=community,
            physical_regime=physical,
            b12_label=b12_label,
            producer_state=producer_state,
            toxin_arm=toxin_arm,
            seed=seed,
            local_diagnostic=args.local_diagnostic,
        )
        name = arm_name(meta, seed)
        emit_arm(args.output_dir / name, name, cfg, meta)
        rows.append({"arm": name, "seed": seed, "kind": "factorial", **meta})
    return rows


def prepare_stress(args: argparse.Namespace) -> list[dict]:
    rows = []
    for stress_name, seed in product(args.stress_probes, args.seeds):
        cfg, meta = build_stress_probe_config(stress_name=stress_name, seed=seed)
        name = f"stress_{stress_name}_s{seed}"
        emit_arm(args.output_dir / name, name, cfg, meta)
        rows.append({"arm": name, "seed": seed, "kind": "stress_probe", **meta})
    return rows


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "generated")
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    parser.add_argument("--communities", nargs="+", choices=list(COMMUNITY_CONTEXTS), default=DEFAULT_COMMUNITIES)
    parser.add_argument("--physical-regimes", nargs="+", choices=["vitro", "vivo"], default=["vitro", "vivo"])
    parser.add_argument("--b12-levels", nargs="+", choices=list(B12_LEVELS), default=list(B12_LEVELS))
    parser.add_argument("--producer-states", nargs="+", choices=list(PRODUCER_STATES), default=DEFAULT_PRODUCER_STATES)
    parser.add_argument("--toxin-arms", nargs="+", choices=list(TOXIN_ARMS), default=DEFAULT_TOXIN_ARMS)
    parser.add_argument("--stress-probes", nargs="*", choices=list(STRESS_BOUNDS), default=[])
    parser.add_argument("--local-diagnostic", action="store_true", help="use shortened horizons, tiny domains, and 20-cell strains")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    rows = prepare_factorial(args) + prepare_stress(args)
    manifest = {
        "generated_by": "experiments/prophage_biocontainment/prepare.py",
        "local_diagnostic": args.local_diagnostic,
        "arm_count": len(rows),
        "seed_count": len(args.seeds),
        "aws_batch_authorized": False,
        "campaign_gate": "geometry/seed validation + local smoke + >=20-seed one-cell canary, then stop for user review",
        "structural_subgates": {
            "phage_immune_control": "phenocopy only; no independent non-prophage immunity agent bit",
            "majeed_cole7": "blocked; ColE7 is absent from the plasmid library",
            "kill_switch": "metadata axis only; no dynamic orthogonal kill-switch mechanism",
        },
        "arms": rows,
    }
    write_json(args.output_dir / "manifest.json", manifest)
    print(f"wrote {len(rows)} arms to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
