#!/usr/bin/env python3
"""Wave F0 orchestration CLI (config generation and dry-run verification).

Non-destructive by default: generates exact configs for F0-1..F0-6, inspects
GPU-labelled CTest coverage, and supports offline bundle/evaluator invocation
without launching any AWS Batch jobs or Docker builds.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path

from wave_f0 import WAVE_F0_GATES
from wave_f0.configs import write_wave_f0_configs
from wave_f0.evaluators import (
    CARBON_RATIONED_FRAC_MAX,
    discover_gpu_labelled_tests,
    evaluate_f0_3,
)


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Wave F0 Stage-0 verification harness")
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser("generate-configs", help="Write Wave F0 JSON configs and SHA-256 manifest")
    gen.add_argument("--output-dir", required=True, help="Target directory for generated configs")
    gen.add_argument(
        "--gates",
        nargs="+",
        choices=list(WAVE_F0_GATES),
        default=None,
        help="Subset of gates to generate (default: all F0-1..F0-6)",
    )

    gpu = sub.add_parser("list-gpu-tests", help="Print GPU-labelled CTest targets from tests/CMakeLists.txt")
    gpu.add_argument("--cmake-file", default=None, help="Optional override path to tests/CMakeLists.txt")

    f03 = sub.add_parser("evaluate-f0-3", help="Evaluate an offline F0-3 HDF5 arm manifest")
    f03.add_argument("--arms-json", required=True, help="JSON list/object with dilution_per_h,bio_dt_s,seed,h5_path")
    f03.add_argument(
        "--carbon-rationed-frac-max",
        type=float,
        default=CARBON_RATIONED_FRAC_MAX,
        help="Override the placeholder carbon domain-wide rationed-fraction ceiling",
    )
    return parser.parse_args(argv)


def _load_f0_3_arms(path: Path) -> list[tuple[float, float, int, str]]:
    payload: Any = json.loads(path.read_text(encoding="utf-8"))
    rows = payload.get("arms") if isinstance(payload, dict) else payload
    if not isinstance(rows, list):
        raise TypeError("F0-3 arms JSON must be a list or an object with an 'arms' list")
    arms: list[tuple[float, float, int, str]] = []
    for idx, row in enumerate(rows):
        if not isinstance(row, dict):
            raise TypeError(f"F0-3 arms[{idx}] must be an object")
        try:
            arms.append(
                (
                    float(row["dilution_per_h"]),
                    float(row["bio_dt_s"]),
                    int(row["seed"]),
                    str(
                        Path(row["h5_path"])
                        if Path(row["h5_path"]).is_absolute()
                        else path.parent / Path(row["h5_path"])
                    ),
                )
            )
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(
                f"F0-3 arms[{idx}] requires dilution_per_h,bio_dt_s,seed,h5_path"
            ) from exc
    return arms


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "generate-configs":
        gates = tuple(args.gates) if args.gates else None
        manifest = write_wave_f0_configs(Path(args.output_dir), gates=gates)
        print(json.dumps({"total_arms": manifest["total_arms"], "gates": manifest["gates"]}, indent=2))
        return 0
    if args.command == "list-gpu-tests":
        tests = discover_gpu_labelled_tests(args.cmake_file)
        print(json.dumps({"count": len(tests), "tests": tests}, indent=2))
        return 0
    if args.command == "evaluate-f0-3":
        try:
            arms = _load_f0_3_arms(validate_input_path(args.arms_json))
        except (OSError, json.JSONDecodeError, TypeError, ValueError) as exc:
            print(f"invalid F0-3 arms manifest: {exc}", file=sys.stderr)
            return 2
        result = evaluate_f0_3(arms, carbon_rationed_frac_max=args.carbon_rationed_frac_max)
        print(json.dumps(result, indent=2, sort_keys=True, default=str))
        return 0 if result["passed"] else 1
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
