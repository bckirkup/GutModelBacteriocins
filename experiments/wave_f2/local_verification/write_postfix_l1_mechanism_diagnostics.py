#!/usr/bin/env python3
"""Extract non-gating post-fix L1 carbon/attachment diagnostics into a ledger."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(REPO_ROOT), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection-ledger", required=True)
    parser.add_argument("--ledger", required=True)
    return parser.parse_args()


def _step_key(path: Path, group: str) -> str:
    with h5py.File(path, "r") as h5:
        keys = sorted((h5.get(group) or {}).keys())
    if not keys:
        raise ValueError(f"{path}: no {group} steps")
    return keys[-1]


def extract_row(row: dict[str, Any]) -> dict[str, Any]:
    h5_path = Path((row.get("download") or {})["h5_path"])
    grid_step = _step_key(h5_path, "grid")
    summary_step = _step_key(h5_path, "summary")
    with h5py.File(h5_path, "r") as h5:
        carbon = h5[f"grid/{grid_step}/carbon"][:]
        summary = h5[f"summary/{summary_step}"]
        n_by_type = summary["n_by_type"][:]
        n_in_crypt = summary["n_in_crypt"][:]
        attached_fraction = float(summary["attached_fraction"][0])
    z_profile = carbon.mean(axis=(1, 2))
    population = int(np.sum(n_by_type))
    return {
        "arm_id": row["arm_id"],
        "seed": int(row["metadata"]["seed"]),
        "grid_step": grid_step,
        "summary_step": summary_step,
        "population": population,
        "n_in_crypt": int(np.sum(n_in_crypt)),
        "attached_fraction": attached_fraction,
        "attached_count_estimate": attached_fraction * population,
        "carbon_mean_mol_m3": float(carbon.mean()),
        "carbon_z_first_mol_m3": float(z_profile[0]),
        "carbon_z_mid_mol_m3": float(z_profile[len(z_profile) // 2]),
        "carbon_z_last_mol_m3": float(z_profile[-1]),
    }


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {"n": len(rows)}
    for key in (
        "population",
        "n_in_crypt",
        "attached_fraction",
        "attached_count_estimate",
        "carbon_mean_mol_m3",
        "carbon_z_first_mol_m3",
        "carbon_z_mid_mol_m3",
        "carbon_z_last_mol_m3",
    ):
        vals = np.asarray([float(r[key]) for r in rows], dtype=float)
        out[key] = {
            "mean": float(np.mean(vals)),
            "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
            "min": float(np.min(vals)),
            "max": float(np.max(vals)),
        }
    return out


def main() -> int:
    args = parse_args()
    collection = json.loads(validate_input_path(Path(args.collection_ledger)).read_text(encoding="utf-8"))
    groups: dict[tuple[float, float, str], list[dict[str, Any]]] = {}
    for row in collection.get("rows", []):
        meta = row.get("metadata") or {}
        if row.get("stage") != "L1" or meta.get("regime") != "anoxic" or not np.isclose(float(meta.get("supply_mult")), 4.0):
            continue
        key = (float(meta["c_site"]), float(meta["theta_arrest"]), str(meta["stratum"]))
        groups.setdefault(key, []).append(extract_row(row))
    pairs: dict[str, Any] = {}
    for (c_site, theta, stratum), rows in sorted(groups.items()):
        pair_key = f"{c_site:.8g}|{theta:.3f}"
        pairs.setdefault(pair_key, {"c_site": c_site, "theta_arrest": theta})[stratum] = {
            "summary": summarize(rows),
            "arms": rows,
        }
    payload = {
        "schema": "wave_f2_postfix_l1_mechanism_diagnostics_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_collection_ledger": args.collection_ledger,
        "scope": "non-gating final-step diagnostics for anoxic supply=4.0 L1 scan arms only",
        "pairs": pairs,
    }
    write_text_file(Path(args.ledger), json.dumps(payload, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"pairs": len(pairs), "ledger": args.ledger}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
