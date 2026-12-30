#!/usr/bin/env python3
"""Aggregate non-gating mechanism diagnostics from a crypt/motility scan ledger."""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(REPO_ROOT), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from gut_ibm_tools.path_utils import (
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection-ledger", required=True)
    parser.add_argument("--ledger", required=True)
    parser.add_argument("--workers", type=int, default=8)
    return parser.parse_args()


def _final_summary_step(path: Path) -> str:
    with h5py.File(path, "r") as h5:
        keys = sorted((h5.get("summary") or {}).keys())
    if not keys:
        raise ValueError(f"{path}: no summary steps")
    return keys[-1]


def extract_final_summary(row: dict[str, Any]) -> dict[str, Any]:
    h5_path = validate_input_path_within(REPO_ROOT, Path((row.get("download") or {})["h5_path"]))
    step = _final_summary_step(h5_path)
    with h5py.File(h5_path, "r") as h5:
        summary = h5[f"summary/{step}"]
        n_by_type = np.asarray(summary["n_by_type"][:], dtype=float)
        n_in_crypt = np.asarray(summary["n_in_crypt"][:], dtype=float)
        mean_z_by_type = np.asarray(summary["mean_z_by_type"][:], dtype=float)
        attached_fraction = float(summary["attached_fraction"][0])
    population = float(np.sum(n_by_type))
    if population > 0.0:
        mean_z = float(np.sum(n_by_type * mean_z_by_type) / population)
    else:
        mean_z = float("nan")
    return {
        "arm_id": row["arm_id"],
        "final_summary_step": step,
        "population_final_summary": population,
        "n_in_crypt_final_summary": float(np.sum(n_in_crypt)),
        "attached_fraction_final": attached_fraction,
        "mean_z_final_m": mean_z,
    }


def _stats(values: list[float]) -> dict[str, Any]:
    arr = np.asarray([v for v in values if np.isfinite(v)], dtype=float)
    if arr.size == 0:
        return {"n": 0, "mean": None, "sd": None, "min": None, "max": None}
    return {
        "n": int(arr.size),
        "mean": float(np.mean(arr)),
        "sd": float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0,
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


def _metric(row: dict[str, Any], key: str) -> float:
    value = (row.get("metrics") or {}).get(key, float("nan"))
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _horizon_k(row: dict[str, Any], horizon_h: int) -> float:
    windows = (row.get("metrics") or {}).get("horizon_window_metrics") or {}
    value = (windows.get(str(horizon_h)) or {}).get("k_micro_per_mm2", float("nan"))
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def summarize_cell(rows: list[dict[str, Any]]) -> dict[str, Any]:
    fields = [
        "final_n",
        "k_micro_per_mm2",
        "terminal_window_regression_slope_per_h",
        "total_divisions",
        "total_washout",
        "n_in_crypt_final",
        "n_in_crypt_max",
        "population_final_summary",
        "n_in_crypt_final_summary",
        "attached_fraction_final",
        "mean_z_final_m",
    ]
    out: dict[str, Any] = {
        "replicates": len(rows),
        "hard_passing": sum(1 for row in rows if row.get("pass") is True),
    }
    for field in fields:
        if field in ("population_final_summary", "n_in_crypt_final_summary", "attached_fraction_final", "mean_z_final_m"):
            values = [float(row.get("final_summary", {}).get(field, float("nan"))) for row in rows]
        else:
            values = [_metric(row, field) for row in rows]
        out[field] = _stats(values)
    out["horizon_k_micro_mean_per_mm2"] = {
        str(horizon): _stats([_horizon_k(row, horizon) for row in rows]).get("mean")
        for horizon in (24, 36, 48)
    }
    return out


def main() -> int:
    args = parse_args()
    collection = json.loads(validate_input_path(Path(args.collection_ledger)).read_text(encoding="utf-8"))
    scan_rows = [row for row in collection.get("rows", []) if row.get("stage") == "diagnostic"]
    with ThreadPoolExecutor(max_workers=int(args.workers)) as pool:
        final_summaries = list(pool.map(extract_final_summary, scan_rows))
    for row, final_summary in zip(scan_rows, final_summaries, strict=True):
        row["final_summary"] = final_summary

    combinations: dict[tuple[str, float, float], dict[tuple[str, str, float], list[dict[str, Any]]]] = {}
    for row in scan_rows:
        meta = row.get("metadata") or {}
        combo = (str(meta["motility_id"]), float(meta["c_site"]), float(meta["theta_arrest"]))
        cell = (str(meta["stratum"]), str(meta["regime"]), float(meta["supply_mult"]))
        combinations.setdefault(combo, {}).setdefault(cell, []).append(row)

    combo_payloads: dict[str, Any] = {}
    for (motility_id, c_site, theta), cells in sorted(combinations.items()):
        combo_key = f"{motility_id}|{c_site:.8g}|{theta:.3f}"
        combo_payloads[combo_key] = {
            "motility_id": motility_id,
            "c_site": c_site,
            "theta_arrest": theta,
            "cells": {
                f"{stratum}|{regime}|s{supply:g}": summarize_cell(rows)
                for (stratum, regime, supply), rows in sorted(cells.items())
            },
        }

    payload = {
        "schema": "wave_f2_crypt_motility_mechanism_diagnostics_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_collection_ledger": args.collection_ledger,
        "scope": "non-gating final-summary and horizon diagnostics for all completed diagnostic scan arms",
        "combinations": combo_payloads,
    }
    write_text_file(Path(args.ledger), json.dumps(payload, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"combinations": len(combo_payloads), "ledger": args.ledger}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
