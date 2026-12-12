#!/usr/bin/env python3
"""Merge locally executed CPU prophage rows with Batch-collected GPU rows.

Local rows are appended after Batch rows and win duplicate
(physical_regime, toxin_arm, seed) keys, making the platform substitution
explicit instead of silently mixing duplicate measurements.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "adv023_adv026"))
sys.path.insert(0, str(REPO / "experiments" / "prophage_biocontainment"))

import analyze as prophage_analyze
from collect_bridge_outputs import write_rows
from gut_ibm_tools.path_utils import validate_input_path


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-csv", type=Path, required=True)
    parser.add_argument("--local-jobs-root", type=Path, required=True)
    parser.add_argument("--indices", type=int, nargs="+", required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    return parser.parse_args(argv)


def read_rows(path: Path) -> list[dict[str, Any]]:
    with validate_input_path(path).open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def local_row(arm_dir: Path) -> dict[str, Any] | None:
    if not (arm_dir / "output.h5").is_file():
        return None
    row, _series = prophage_analyze.analyze_arm(arm_dir, allow_extracted=True)
    if row is None or row.get("termination_cause") != "horizon_reached":
        return None
    cfg = json.loads((arm_dir / "input.json").read_text())
    row["seed"] = cfg["seed"]
    row["execution_platform"] = "local_cpu_serial"
    return row


def merge_rows(batch_rows: list[dict[str, Any]], local_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    merged: dict[tuple[str, str, int], dict[str, Any]] = {}
    for row in batch_rows:
        row.setdefault("execution_platform", "aws_batch_gpu")
        key = (str(row.get("physical_regime")), str(row.get("toxin_arm")), int(float(row.get("seed", "nan"))))
        merged[key] = row
    for row in local_rows:
        key = (str(row.get("physical_regime")), str(row.get("toxin_arm")), int(float(row.get("seed", "nan"))))
        merged[key] = row
    return [merged[key] for key in sorted(merged)]


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    rows = read_rows(args.batch_csv)
    local_rows = []
    for index in args.indices:
        row = local_row(args.local_jobs_root / str(index))
        if row is not None:
            local_rows.append(row)
    merged = merge_rows(rows, local_rows)
    write_rows(merged, args.output_csv)
    print(json.dumps({"batch_rows": len(rows), "local_rows": len(local_rows), "merged_rows": len(merged), "output_csv": str(args.output_csv)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
