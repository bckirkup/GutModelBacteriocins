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

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f0 import WAVE_F0_GATES
from wave_f0.configs import write_wave_f0_configs
from wave_f0.evaluators import discover_gpu_labelled_tests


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
    return parser.parse_args(argv)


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
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
