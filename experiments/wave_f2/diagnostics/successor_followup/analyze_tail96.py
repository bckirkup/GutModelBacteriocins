#!/usr/bin/env python3
"""Analyze targeted 96 h successor stationarity-tail trajectories."""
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

PATCH_AREA_MM2 = 0.09
PACKING_CEILING_PER_MM2 = 65000.0
SLOPE_BOUND_PER_H = 0.05
WINDOW_H = 6.0
ENDPOINTS_H = (48.0, 54.0, 60.0, 66.0, 72.0, 78.0, 84.0, 90.0, 96.0)


def scalar(dataset: Any) -> float:
    return float(np.asarray(dataset).reshape(-1)[0])


def series(path: Path) -> dict[str, Any]:
    with h5py.File(path) as h:
        rows = []
        for name in sorted(h["summary"]):
            g = h["summary"][name]
            rows.append((
                scalar(g["time"]) / 3600.0,
                scalar(g["n_total"]),
                scalar(g["chem/mean_oxygen"]),
                scalar(g["chem/negative_o2_excursions_cumulative"]),
            ))
        arr = np.asarray(rows, dtype=float)
        prov = h["run_provenance"]
        termination = prov["termination_cause"][()]
        if isinstance(termination, bytes):
            termination = termination.decode()
        out: dict[str, Any] = {
            "termination_cause": termination,
            "termination_time_h": scalar(prov["termination_time"]) / 3600.0,
            "final_n": float(arr[-1, 1]),
            "max_n": float(np.max(arr[:, 1])),
            "final_mean_oxygen": float(arr[-1, 2]),
            "negative_o2_excursions": int(arr[-1, 3]),
            "hourly_n": [[float(t), int(n)] for t, n, _, _ in rows],
        }
        for end_h in ENDPOINTS_H:
            sel = arr[(arr[:, 0] >= end_h - WINDOW_H - 1e-8) & (arr[:, 0] <= end_h + 1e-8)]
            key = f"{int(end_h)}h"
            if len(sel) < 2 or sel[0, 1] <= 0 or sel[-1, 1] <= 0:
                continue
            ep = math.log(sel[-1, 1] / sel[0, 1]) / (sel[-1, 0] - sel[0, 0])
            lr = linregress(sel[:, 0], np.log(sel[:, 1]))
            out[f"endpoint_slope_{key}_per_h"] = float(ep)
            out[f"regression_slope_{key}_per_h"] = float(lr.slope)
            out[f"regression_slope_{key}_se"] = float(lr.stderr)
            residual = np.log(sel[:, 1]) - (lr.intercept + lr.slope * sel[:, 0])
            out[f"logn_residual_rms_{key}"] = float(np.sqrt(np.mean(residual**2)))
        final_sel = arr[arr[:, 0] >= 90.0 - 1e-8]
        out["terminal_90_96_mean_n"] = float(np.mean(final_sel[:, 1]))
        out["terminal_90_96_k_per_mm2"] = float(np.mean(final_sel[:, 1]) / PATCH_AREA_MM2)
        out["packing_bound_pass"] = bool(out["terminal_90_96_k_per_mm2"] <= PACKING_CEILING_PER_MM2)
        return out


def ci95(values: list[float]) -> dict[str, Any]:
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    if not len(a):
        return {"n": 0}
    sd = float(np.std(a, ddof=1)) if len(a) > 1 else 0.0
    half = float(student_t.ppf(0.975, len(a) - 1) * sd / math.sqrt(len(a))) if len(a) > 1 else 0.0
    return {
        "n": len(a), "mean": float(np.mean(a)), "sd": sd,
        "min": float(np.min(a)), "max": float(np.max(a)),
        "ci95_half_width": half,
        "frac_abs_le_0p05": float(np.mean(np.abs(a) <= SLOPE_BOUND_PER_H)),
        "frac_positive": float(np.mean(a > 0.0)),
    }


def group(rows: list[dict[str, Any]]) -> dict[str, Any]:
    grouped: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for row in rows:
        m = row["metadata"]
        key = (row["stage"], m["c_site"], m["theta_arrest"], m["stratum"], m["regime"], m["supply_mult"])
        grouped.setdefault(key, []).append(row)
    out = {}
    for key, vals in sorted(grouped.items(), key=lambda kv: tuple(str(x) for x in kv[0])):
        stage, c_site, theta, stratum, regime, supply = key
        label = f"{stage}|cs{c_site:.3g}|th{theta:.3g}|{stratum}|{regime}|s{supply:g}"
        entry = {
            "stage": stage, "c_site": c_site, "theta_arrest": theta,
            "stratum": stratum, "regime": regime, "supply_mult": supply,
            "arms": len(vals),
            "negative_o2_excursions_total": int(sum(v["metrics"]["negative_o2_excursions"] for v in vals)),
            "packing_bound_failures": int(sum(not v["metrics"]["packing_bound_pass"] for v in vals)),
        }
        for end in ENDPOINTS_H:
            k = f"{int(end)}h"
            entry[f"endpoint_slope_{k}_per_h"] = ci95([v["metrics"].get(f"endpoint_slope_{k}_per_h", math.nan) for v in vals])
            entry[f"regression_slope_{k}_per_h"] = ci95([v["metrics"].get(f"regression_slope_{k}_per_h", math.nan) for v in vals])
        entry["terminal_90_96_mean_n"] = ci95([v["metrics"]["terminal_90_96_mean_n"] for v in vals])
        entry["terminal_90_96_k_per_mm2"] = ci95([v["metrics"]["terminal_90_96_k_per_mm2"] for v in vals])
        out[label] = entry
    return out


def paired_inv_a2(rows: list[dict[str, Any]]) -> dict[str, Any]:
    by = {}
    for row in rows:
        if row["stage"] != "tail96_L3":
            continue
        m = row["metadata"]
        by[(m["seed"], m["stratum"])] = row
    margins = []
    for seed in sorted({k[0] for k in by}):
        if (seed, "Crypt") in by and (seed, "ExposedDistal") in by:
            margins.append(by[(seed, "ExposedDistal")]["metrics"]["terminal_90_96_k_per_mm2"] - by[(seed, "Crypt")]["metrics"]["terminal_90_96_k_per_mm2"])
    return {
        "paired_total": len(margins),
        "paired_pass": int(sum(m >= 0.0 for m in margins)),
        "min_margin_per_mm2": min(margins) if margins else None,
        "mean_margin_per_mm2": float(np.mean(margins)) if margins else None,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--collection", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    collection = json.loads(args.collection.read_text())
    rows = []
    errors = []
    for row in collection["rows"]:
        path = (row.get("download") or {}).get("path")
        if not path:
            errors.append({"arm_id": row["arm_id"], "error": "output not downloaded"})
            continue
        try:
            rows.append({**row, "metrics": series(Path(path))})
        except (OSError, KeyError, ValueError, RuntimeError) as exc:
            errors.append({"arm_id": row["arm_id"], "error": str(exc)})
    payload = {
        "schema": "wave_f2_successor_tail96_analysis_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "slope_bound_per_h": SLOPE_BOUND_PER_H,
        "packing_ceiling_per_mm2": PACKING_CEILING_PER_MM2,
        "window_h": WINDOW_H,
        "n_rows": len(rows),
        "n_errors": len(errors),
        "errors": errors,
        "grouped": group(rows),
        "paired_l3_inv_a2_terminal_90_96": paired_inv_a2(rows),
        "rows": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"rows": len(rows), "errors": len(errors), "out": str(args.out)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
