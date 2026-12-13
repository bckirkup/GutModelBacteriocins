#!/usr/bin/env python3
"""Fail-closed PR #531 Spot truncation check & paired drift CI analyzer for B4."""

from __future__ import annotations

import csv
import math
import statistics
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
