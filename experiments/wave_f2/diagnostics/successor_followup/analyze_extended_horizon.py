#!/usr/bin/env python3
"""Analyze 48 h successor-followup Layer-1 trajectories.

Outputs per-arm metrics and grouped statistics without changing the pre-registered
24 h gate definitions.  Window labels are explicit so measured terminal behavior is
not conflated with the original 18-24 h endpoint test.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import linregress
from scipy.stats import t as student_t

REPO_ROOT = Path(__file__).resolve().parents[4]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.path_utils import validate_path_syntax, write_text_file

PATCH_AREA_MM2 = 0.09
PACKING_CEILING_PER_MM2 = 65000.0
SLOPE_BOUND_PER_H = 0.05
WINDOW_H = 6.0
ENDPOINTS_H = (24.0, 30.0, 36.0, 42.0, 48.0)


def scalar(dataset: Any) -> float:
    return float(np.asarray(dataset).reshape(-1)[0])


def series(h5_path: Path) -> dict[str, Any]:
    with h5py.File(h5_path, "r") as handle:
        rows: list[tuple[float, float, float, float]] = []
        for name in sorted(handle["summary"]):
            grp = handle["summary"][name]
            t_h = scalar(grp["time"]) / 3600.0
            n = scalar(grp["n_total"])
            mean_o2 = scalar(grp["chem/mean_oxygen"])
            neg_o2 = scalar(grp["chem/negative_o2_excursions_cumulative"])
            rows.append((t_h, n, mean_o2, neg_o2))
        prov = handle["run_provenance"]
        termination = prov["termination_cause"][()]
        if isinstance(termination, bytes):
            termination = termination.decode()
        arr = np.asarray(rows, dtype=float)
        out: dict[str, Any] = {
            "termination_cause": termination,
            "termination_time_h": scalar(prov["termination_time"]) / 3600.0,
            "final_n": float(arr[-1, 1]),
            "max_n": float(np.max(arr[:, 1])),
            "final_mean_oxygen": float(arr[-1, 2]),
            "negative_o2_excursions": int(arr[-1, 3]),
        }
        final = handle["summary"][max(handle["summary"])]
        flux = final.get("nutrient_flux")
        if flux is not None and "species_names" in flux:
            names = [row.tobytes().decode(errors="ignore").strip("\x00 ") for row in np.asarray(flux["species_names"][()])]
            if "oxygen" in names:
                o2 = names.index("oxygen")
                out["delivery_retry_events"] = scalar(flux["delivery_retry_events_cumulative"][o2])
                out["delivery_rationing_factor_min"] = scalar(flux["delivery_rationing_factor_cumulative"][o2])
                out["delivery_infeasible"] = scalar(flux["delivery_infeasible_cumulative"][o2])
                out["delivery_reduction_mol"] = scalar(flux["delivery_reduction_cumulative"][o2])
                out["uptake_demand_mol"] = scalar(flux["uptake_demand_cumulative"][o2])
                out["agent_uptake_mol"] = scalar(flux["agent_uptake_cumulative"][o2])
        for end_h in ENDPOINTS_H:
            sel = arr[(arr[:, 0] >= end_h - WINDOW_H - 1e-8) & (arr[:, 0] <= end_h + 1e-8)]
            key = f"{int(end_h)}h"
            if len(sel) < 2 or sel[0, 1] <= 0.0 or sel[-1, 1] <= 0.0:
                continue
            ep = math.log(sel[-1, 1] / sel[0, 1]) / (sel[-1, 0] - sel[0, 0])
            lr = linregress(sel[:, 0], np.log(sel[:, 1]))
            out[f"endpoint_slope_{key}_per_h"] = float(ep)
            out[f"regression_slope_{key}_per_h"] = float(lr.slope)
            out[f"regression_slope_{key}_se"] = float(lr.stderr)
            out[f"window_mean_n_{key}"] = float(np.mean(sel[:, 1]))
            out[f"window_k_{key}_per_mm2"] = float(np.mean(sel[:, 1]) / PATCH_AREA_MM2)
            residual = np.log(sel[:, 1]) - (lr.intercept + lr.slope * sel[:, 0])
            out[f"logn_residual_rms_{key}"] = float(np.sqrt(np.mean(residual**2)))
        final_sel = arr[
            (arr[:, 0] >= 42.0 - 1e-8) & (arr[:, 0] <= 48.0 + 1e-8)
        ]
        if len(final_sel) == 0:
            raise ValueError("no samples in terminal 42-48 h window")
        out["terminal_42_48_mean_n"] = float(np.mean(final_sel[:, 1]))
        out["terminal_42_48_k_per_mm2"] = float(np.mean(final_sel[:, 1]) / PATCH_AREA_MM2)
        out["packing_bound_pass"] = bool(out["terminal_42_48_k_per_mm2"] <= PACKING_CEILING_PER_MM2)
        # Include the hourly trajectory compactly; it is the raw evidence behind all slopes.
        out["hourly_n"] = [[float(t), int(n)] for t, n, _, _ in rows]
        return out


def ci95(values: list[float]) -> dict[str, Any]:
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {"n": 0}
    sd = float(np.std(a, ddof=1)) if len(a) > 1 else 0.0
    half = float(student_t.ppf(0.975, len(a) - 1) * sd / math.sqrt(len(a))) if len(a) > 1 else 0.0
    return {
        "n": len(a),
        "mean": float(np.mean(a)),
        "sd": sd,
        "min": float(np.min(a)),
        "max": float(np.max(a)),
        "ci95_half_width": half,
        "frac_abs_le_0p05": float(np.mean(np.abs(a) <= SLOPE_BOUND_PER_H)),
        "frac_positive": float(np.mean(a > 0.0)),
    }


def group_rows(rows: list[dict[str, Any]]) -> dict[str, Any]:
    groups: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for row in rows:
        m = row.get("metadata") or {}
        key = (
            row.get("stage"), m.get("c_site"), m.get("theta_arrest"), m.get("stratum"),
            m.get("regime"), m.get("supply_mult"),
        )
        groups.setdefault(key, []).append(row)
    out: dict[str, Any] = {}
    for key, vals in sorted(groups.items(), key=lambda kv: tuple(str(x) for x in kv[0])):
        stage, c_site, theta, stratum, regime, supply = key
        label = f"{stage}|cs{c_site:.3g}|th{theta:.3g}|{stratum}|{regime}|s{supply:g}"
        entry: dict[str, Any] = {
            "stage": stage, "c_site": c_site, "theta_arrest": theta,
            "stratum": stratum, "regime": regime, "supply_mult": supply,
            "arms": len(vals),
            "negative_o2_excursions_total": int(sum((r.get("metrics") or {}).get("negative_o2_excursions", 0) for r in vals)),
            "packing_bound_failures": int(sum(not (r.get("metrics") or {}).get("packing_bound_pass", False) for r in vals)),
            "delivery_retry_events_total": float(sum((r.get("metrics") or {}).get("delivery_retry_events", 0.0) for r in vals)),
            "delivery_infeasible_total": float(sum((r.get("metrics") or {}).get("delivery_infeasible", 0.0) for r in vals)),
            "delivery_rationing_factor_min": float(min((r.get("metrics") or {}).get("delivery_rationing_factor_min", 1.0) for r in vals)),
            "delivery_reduction_mol_total": float(sum((r.get("metrics") or {}).get("delivery_reduction_mol", 0.0) for r in vals)),
        }
        for measure in (
            "endpoint_slope_24h_per_h", "endpoint_slope_48h_per_h",
            "regression_slope_24h_per_h", "regression_slope_48h_per_h",
            "terminal_42_48_mean_n", "terminal_42_48_k_per_mm2",
            "logn_residual_rms_48h",
        ):
            entry[measure] = ci95([
                float((r.get("metrics") or {}).get(measure, math.nan)) for r in vals
            ])
        out[label] = entry
    return out


def paired_l3_inv_a2(rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_key: dict[tuple[float, float, int, str], dict[str, Any]] = {}
    for row in rows:
        if row.get("stage") != "extended_L3":
            continue
        m = row.get("metadata") or {}
        by_key[(float(m["c_site"]), float(m["theta_arrest"]), int(m["seed"]), str(m["stratum"]))] = row
    out: dict[str, Any] = {}
    pairs = sorted({(k[0], k[1]) for k in by_key})
    seeds = sorted({k[2] for k in by_key})
    for c_site, theta in pairs:
        margins = []
        missing = 0
        for seed in seeds:
            e = by_key.get((c_site, theta, seed, "ExposedDistal"))
            c = by_key.get((c_site, theta, seed, "Crypt"))
            if e is None or c is None:
                missing += 1
                continue
            margins.append(
                e["metrics"]["terminal_42_48_k_per_mm2"]
                 - c["metrics"]["terminal_42_48_k_per_mm2"]
            )
        out[f"cs{c_site:.3g}|th{theta:.3g}"] = {
            "paired_total": len(margins),
            "paired_pass": int(sum(m >= 0.0 for m in margins)),
            "missing_pairs": missing,
            "min_margin_per_mm2": min(margins) if margins else None,
            "mean_margin_per_mm2": float(np.mean(margins)) if margins else None,
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--collection", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    collection = json.loads(validate_path_syntax(args.collection).read_text(encoding="utf-8"))
    rows: list[dict[str, Any]] = []
    errors = []
    for row in collection["rows"]:
        path = (row.get("download") or {}).get("path")
        if not path:
            errors.append({"arm_id": row["arm_id"], "error": "output not downloaded"})
            continue
        try:
            metrics = series(validate_path_syntax(path))
        except (OSError, KeyError, ValueError, RuntimeError) as exc:
            errors.append({"arm_id": row["arm_id"], "error": str(exc)})
            continue
        rows.append({**row, "metrics": metrics})
    payload = {
        "schema": "wave_f2_successor_extended_horizon_analysis_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "slope_bound_per_h": SLOPE_BOUND_PER_H,
        "packing_ceiling_per_mm2": PACKING_CEILING_PER_MM2,
        "window_h": WINDOW_H,
        "n_rows": len(rows),
        "n_errors": len(errors),
        "errors": errors,
        "grouped": group_rows(rows),
        "paired_l3_inv_a2_terminal_42_48": paired_l3_inv_a2(rows),
        "rows": rows,
    }
    write_text_file(args.out, json.dumps(payload, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"rows": len(rows), "errors": len(errors), "out": str(args.out)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
