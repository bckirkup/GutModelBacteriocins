#!/usr/bin/env python3
"""Fail-closed PR #531 Spot truncation check & paired drift CI analyzer for B4."""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np

HORIZON_48H_S = 172800.0


def _read_step_groups(container: Any) -> tuple[list[float], list[float]]:
    step_pairs = sorted(
        (int(k.split("_", 1)[1]), k)
        for k in container
        if k.startswith("step_") and k.split("_", 1)[1].isdigit()
    )
    steps = [float(s) for s, _ in step_pairs]
    times: list[float] = []
    for _, key in step_pairs:
        grp = container[key]
        if "time" in grp.attrs:
            times.append(float(grp.attrs["time"]))
        elif "time" in grp:
            times.append(float(grp["time"][()]))
    return steps, times


def _read_hdf5_steps_and_times(h5_path: Path) -> tuple[list[float], list[float]]:
    with h5py.File(h5_path, "r") as fh:
        if "summary/step" in fh:
            steps = [float(x) for x in fh["summary/step"][:]]
            times = (
                [float(x) for x in fh["summary/time_s"][:]]
                if "summary/time_s" in fh
                else []
            )
            return steps, times
        if "summary" in fh and isinstance(fh["summary"], h5py.Group):
            steps, times = _read_step_groups(fh["summary"])
            if steps:
                return steps, times
        return _read_step_groups(fh)


def check_hdf5_spot_truncation(
    h5_path: Path,
    *,
    expected_horizon_s: float = HORIZON_48H_S,
) -> dict[str, Any]:
    """Fail-closed PR #531 Spot truncation check on an HDF5 output file.

    Flags ``truncated_restart_output`` if the recorded summary/step series does
    not start at step 0 (classic Spot restart overwrite), ``no_summary_rows`` if
    empty, and ``truncated_horizon`` if final time falls short of the horizon.
    """
    if not h5_path.is_file():
        return {"status": "missing_file", "ok": False, "path": str(h5_path)}

    steps, times = _read_hdf5_steps_and_times(h5_path)
    if not steps:
        return {"status": "no_summary_rows", "ok": False, "path": str(h5_path)}
    if not all(math.isfinite(s) for s in steps):
        return {"status": "invalid_summary_steps", "ok": False, "path": str(h5_path)}
    if not math.isclose(steps[0], 0.0, rel_tol=0.0, abs_tol=1e-9):
        return {
            "status": "truncated_restart_output",
            "ok": False,
            "first_step": steps[0],
            "final_step": steps[-1],
            "path": str(h5_path),
        }
    final_time = times[-1] if times else math.nan
    if times and final_time + 1e-3 < expected_horizon_s:
        return {
            "status": "truncated_horizon",
            "ok": False,
            "first_step": steps[0],
            "final_step": steps[-1],
            "final_time_s": final_time,
            "path": str(h5_path),
        }
    return {
        "status": "ok",
        "ok": True,
        "first_step": steps[0],
        "final_step": steps[-1],
        "final_time_s": final_time if times else None,
        "n_rows": len(steps),
        "path": str(h5_path),
    }


def check_timeseries_spot_truncation(
    csv_path: Path,
    *,
    expected_horizon_s: float = HORIZON_48H_S,
) -> dict[str, Any]:
    """Fail-closed PR #531 Spot truncation check on a Layer-2 timeseries CSV."""
    if not csv_path.is_file():
        return {"status": "missing_file", "ok": False, "path": str(csv_path)}
    with csv_path.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return {"status": "no_summary_rows", "ok": False, "path": str(csv_path)}
    first_step = float(rows[0].get("step", math.nan))
    final_step = float(rows[-1].get("step", math.nan))
    final_time = float(rows[-1].get("time_s", math.nan))
    if not (math.isfinite(first_step) and math.isfinite(final_step)):
        return {"status": "invalid_summary_steps", "ok": False, "path": str(csv_path)}
    if not math.isclose(first_step, 0.0, rel_tol=0.0, abs_tol=1e-9):
        return {
            "status": "truncated_restart_output",
            "ok": False,
            "first_step": first_step,
            "final_step": final_step,
            "path": str(csv_path),
        }
    if math.isfinite(final_time) and final_time + 1e-3 < expected_horizon_s:
        return {
            "status": "truncated_horizon",
            "ok": False,
            "first_step": first_step,
            "final_step": final_step,
            "final_time_s": final_time,
            "path": str(csv_path),
        }
    return {
        "status": "ok",
        "ok": True,
        "first_step": first_step,
        "final_step": final_step,
        "final_time_s": final_time,
        "n_rows": len(rows),
        "path": str(csv_path),
    }


def compute_paired_drift_summary(
    paired_records: list[dict[str, Any]],
    *,
    n_bootstrap: int = 2000,
    rng_seed: int = 20261212,
) -> dict[str, Any]:
    """Compute paired treatment-vs-null drift CIs and evaluate B4 acceptance gates.

    Operates on segment-wide lineage/occupancy drift (never single-crypt
    demographic ratios). Each record must provide:
      - ``seed``: int
      - ``treatment_drift``: float (segment-wide focal shift over 48 h)
      - ``null_drift``: float (paired null-arm segment-wide drift over 48 h)
      - ``treatment_bloom_halted_frac``: float in [0, 1]
      - ``null_bloom_halted_frac``: float in [0, 1]
      - ``null_segment_excluded``: bool (false exclusion in null arm)
      - ``truncation_ok``: bool (PR #531 fail-closed check)
    """
    if len(paired_records) < 2:
        raise ValueError(
            f"compute_paired_drift_summary requires at least 2 paired seeds, got {len(paired_records)}"
        )

    n_pairs = len(paired_records)
    truncation_failures = [r["seed"] for r in paired_records if not r.get("truncation_ok", False)]
    if truncation_failures:
        raise ValueError(
            f"PR #531 Spot truncation check failed for seeds {truncation_failures}"
        )

    deltas = np.array(
        [float(r["treatment_drift"]) - float(r["null_drift"]) for r in paired_records],
        dtype=np.float64,
    )
    null_drifts = np.array(
        [float(r["null_drift"]) for r in paired_records], dtype=np.float64
    )
    bloom_fracs = [
        float(r["treatment_bloom_halted_frac"]) for r in paired_records
    ] + [float(r["null_bloom_halted_frac"]) for r in paired_records]
    false_exclusions = sum(
        1 for r in paired_records if bool(r.get("null_segment_excluded", False))
    )

    mean_delta = float(np.mean(deltas))
    sd_null = float(np.std(null_drifts, ddof=1))
    max_bloom_frac = float(max(bloom_fracs))
    mean_bloom_frac = float(statistics.mean(bloom_fracs))

    rng = np.random.default_rng(rng_seed)
    boot_means = np.empty(n_bootstrap, dtype=np.float64)
    for idx in range(n_bootstrap):
        sample = rng.choice(deltas, size=n_pairs, replace=True)
        boot_means[idx] = float(np.mean(sample))
    ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])

    max_allowed_false_excl = 0 if n_pairs <= 20 else 1
    bloom_gate_pass = max_bloom_frac < 0.05
    false_excl_gate_pass = false_exclusions <= max_allowed_false_excl
    signal_gate_pass = abs(mean_delta) > 2.0 * sd_null if sd_null > 0.0 else abs(mean_delta) > 0.0

    return {
        "n_paired_seeds": n_pairs,
        "estimator_scope": "segment_wide_paired_drift_no_single_crypt_ratios",
        "pr531_truncation_failures": 0,
        "paired_delta_mean": round(mean_delta, 6),
        "paired_delta_ci95": [round(float(ci_lo), 6), round(float(ci_hi), 6)],
        "null_drift_sd": round(sd_null, 6),
        "signal_to_null_sd_ratio": round(abs(mean_delta) / sd_null, 4) if sd_null > 0.0 else None,
        "bloom_halted_frac_mean": round(mean_bloom_frac, 6),
        "bloom_halted_frac_max": round(max_bloom_frac, 6),
        "null_false_exclusions": false_exclusions,
        "gates": {
            "bloom_halted_lt_5pct": bloom_gate_pass,
            "false_exclusion_pass": false_excl_gate_pass,
            "treatment_delta_gt_2sd_null": signal_gate_pass,
            "all_passed": bloom_gate_pass and false_excl_gate_pass and signal_gate_pass,
        },
    }


_REQUIRED_LAYER2_CSV_COLUMNS = (
    "n_patches_crypt",
    "n_patches_exposed_proximal",
    "n_patches_exposed_distal",
    "n_halted_crypt",
    "n_halted_exposed_proximal",
    "n_halted_exposed_distal",
    "n_occupied_total",
)


def _row_segment_metrics(row: dict[str, str]) -> tuple[float, float, int]:
    missing = [c for c in _REQUIRED_LAYER2_CSV_COLUMNS if c not in row]
    if missing:
        raise ValueError(f"layer2_timeseries.csv missing required columns: {missing}")
    total_patches = (
        float(row["n_patches_crypt"])
        + float(row["n_patches_exposed_proximal"])
        + float(row["n_patches_exposed_distal"])
    )
    if total_patches <= 0.0:
        raise ValueError(f"total patch count must be positive, got {total_patches}")
    halted_total = (
        float(row["n_halted_crypt"])
        + float(row["n_halted_exposed_proximal"])
        + float(row["n_halted_exposed_distal"])
    )
    n_occ = int(float(row["n_occupied_total"]))
    return float(n_occ) / total_patches, halted_total / total_patches, n_occ


def _read_cell_metrics(
    cell_dir: Path,
    *,
    expected_horizon_s: float = HORIZON_48H_S,
) -> dict[str, Any]:
    csv_path = cell_dir / "layer2_timeseries.csv"
    h5_candidates = sorted(cell_dir.glob("*.h5"))
    trunc_csv = check_timeseries_spot_truncation(
        csv_path, expected_horizon_s=expected_horizon_s
    )
    trunc_h5 = (
        check_hdf5_spot_truncation(
            h5_candidates[0], expected_horizon_s=expected_horizon_s
        )
        if h5_candidates
        else None
    )
    trunc_ok = bool(trunc_csv["ok"]) and (trunc_h5 is None or bool(trunc_h5["ok"]))
    if not csv_path.is_file():
        return {"truncation_ok": False, "truncation_csv": trunc_csv, "truncation_h5": trunc_h5}
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return {"truncation_ok": False, "truncation_csv": trunc_csv, "truncation_h5": trunc_h5}
    occ0, _, _ = _row_segment_metrics(rows[0])
    occ1, _, n_occ_final = _row_segment_metrics(rows[-1])
    one_hour = next((row for row in rows if float(row.get("time_s") or 0.0) >= 3600.0), rows[-1])
    bloom_vals = [_row_segment_metrics(r)[1] for r in rows]
    return {
        "truncation_ok": trunc_ok,
        "truncation_csv": trunc_csv,
        "truncation_h5": trunc_h5,
        "initial_occupied_frac": occ0,
        "final_occupied_frac": occ1,
        "initial_patch_cells": int(float(rows[0].get("patch_cells") or 0)),
        "final_patch_cells": int(float(rows[-1].get("patch_cells") or 0)),
        "first_hour_time_s": float(one_hour.get("time_s") or 0.0),
        "first_hour_patch_cells": int(float(one_hour.get("patch_cells") or 0)),
        "first_hour_pool_cells": int(float(one_hour.get("pool_cells") or 0)),
        "first_hour_births_cum": int(float(one_hour.get("births_cum") or 0)),
        "first_hour_contraction_cum": int(float(one_hour.get("contraction_cum") or 0)),
        "first_hour_washout_cum": int(float(one_hour.get("washout_cum") or 0)),
        "drift": occ1 - occ0,
        "bloom_halted_frac": max(bloom_vals),
        "segment_excluded": n_occ_final <= 0,
    }


def analyze_sweep_directory(
    output_dir: Path,
    *,
    manifest_path: Path | None = None,
    expected_horizon_s: float = HORIZON_48H_S,
) -> dict[str, Any]:
    """Run PR #531 truncation checks and paired drift CI analysis over a sweep directory."""
    resolved_manifest = manifest_path or (Path(__file__).resolve().parent / "manifest.json")
    manifest = json.loads(resolved_manifest.read_text(encoding="utf-8"))
    by_seed: dict[int, dict[str, dict[str, Any]]] = {}
    for cell in manifest.get("cells", []):
        seed = int(cell["seed"])
        arm = str(cell["arm"])
        tag = str(cell["tag"])
        by_seed.setdefault(seed, {})[arm] = _read_cell_metrics(
            output_dir / tag, expected_horizon_s=expected_horizon_s
        )

    paired_records: list[dict[str, Any]] = []
    for seed in sorted(by_seed):
        arms = by_seed[seed]
        if "producer" not in arms or "null" not in arms:
            raise ValueError(f"seed {seed} is missing producer or null arm output")
        prod, null = arms["producer"], arms["null"]
        paired_records.append(
            {
                "seed": seed,
                "treatment_drift": prod.get("drift", 0.0),
                "null_drift": null.get("drift", 0.0),
                "treatment_bloom_halted_frac": prod.get("bloom_halted_frac", 1.0),
                "null_bloom_halted_frac": null.get("bloom_halted_frac", 1.0),
                "null_segment_excluded": bool(null.get("segment_excluded", True)),
                "truncation_ok": bool(prod["truncation_ok"]) and bool(null["truncation_ok"]),
            }
        )
    return compute_paired_drift_summary(paired_records)


def _safe_cli_path(path: Path) -> Path:
    if ".." in path.parts:
        raise ValueError(f"path traversal component '..' is disallowed: {path}")
    return path.resolve()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Analyze B4 48 h Layer-2 sweep outputs with PR #531 truncation checks and paired drift CIs."
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path(__file__).resolve().parent / "manifest.json",
    )
    parser.add_argument("--horizon-s", type=float, default=HORIZON_48H_S)
    parser.add_argument("--summary-out", type=Path, default=None)
    args = parser.parse_args()

    try:
        output_dir = _safe_cli_path(args.output_dir)
        manifest_path = _safe_cli_path(args.manifest)
        summary = analyze_sweep_directory(
            output_dir,
            manifest_path=manifest_path,
            expected_horizon_s=args.horizon_s,
        )
    except (OSError, ValueError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, indent=2), file=sys.stderr)
        sys.exit(2)

    rendered = json.dumps(summary, indent=2)
    if args.summary_out is not None:
        safe_out = _safe_cli_path(args.summary_out)
        safe_out.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    if not summary["gates"]["all_passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
