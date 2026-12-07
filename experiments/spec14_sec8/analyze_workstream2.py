#!/usr/bin/env python3
"""Emit lightweight per-arm Workstream 2 summaries from output.h5 files.

Each arm produces one row in summary.csv and one small provenance JSON.  The
raw HDF5 files remain local run artifacts; campaign storage should use these
summaries rather than archiving full dumps.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib

import h5py
import numpy as np


def scalar(group: h5py.Group, key: str, default=0.0):
    if key not in group:
        return default
    value = group[key][()]
    if isinstance(value, np.ndarray):
        return float(value.flat[0]) if value.size else default
    try:
        return float(value)
    except (TypeError, ValueError):
        return value


def finalized(run_dir: pathlib.Path) -> bool:
    run_log = run_dir / "run.log"
    if not run_log.exists():
        return True
    log_text = run_log.read_text(errors="replace")
    return "Simulation complete" in log_text or "Simulation ended early" in log_text


def ratio_metrics(times: np.ndarray, producer: np.ndarray, sensitive: np.ndarray) -> dict:
    valid = (producer >= 20) & (sensitive >= 20)
    nan = float("nan")
    if not np.any(valid):
        return {"final": nan, "tail_median": nan, "wave_mean": nan,
                "wave_amp": nan, "slope": nan}
    ratio = np.full_like(producer, np.nan, dtype=float)
    ratio[valid] = np.log10(producer[valid] / sensitive[valid])
    valid_ratio = ratio[valid]
    tail = valid_ratio[-min(8, valid_ratio.size):]
    end = float(times[-1])
    wave_idx = np.flatnonzero(valid & (times >= end - 3600.0))
    wave_mean = wave_amp = nan
    if wave_idx.size >= 2:
        wave_mean = float(np.mean(ratio[wave_idx]))
        wave_amp = float(np.max(ratio[wave_idx]) - np.min(ratio[wave_idx]))
    slope_end = end - min(7200.0, max(0.25 * end, 1800.0))
    slope_idx = np.flatnonzero(valid & (times >= slope_end))
    slope = nan
    if slope_idx.size >= 2:
        slope = float(np.polyfit(times[slope_idx] / 3600.0, ratio[slope_idx], 1)[0])
    return {"final": float(valid_ratio[-1]), "tail_median": float(np.median(tail)),
            "wave_mean": wave_mean, "wave_amp": wave_amp, "slope": slope}


def summarize_run(run_dir: pathlib.Path) -> dict | None:
    input_file = run_dir / "input.json"
    output_file = run_dir / "output.h5"
    if not input_file.exists() or not output_file.exists():
        return None
    if not finalized(run_dir):
        return None
    cfg = json.loads(input_file.read_text())
    meta = cfg.get("_workstream2", {})
    row = {
        "arm": run_dir.name,
        "seed": meta.get("seed", ""),
        "treatment": meta.get("treatment", ""),
        "assay": meta.get("assay", ""),
        "sos_mode": meta.get("sos_mode", ""),
        "carriage_cost": meta.get("carriage_cost", ""),
        "effective_b12_mol_m3": meta.get("effective_b12_mol_m3", ""),
        "iron_mode": meta.get("iron_mode", ""),
        "corrinoid_analog_kd_ratio": meta.get("corrinoid_analog_kd_ratio", ""),
    }
    with h5py.File(output_file, "r") as h5:
        steps = sorted((k for k in h5["summary"] if k.startswith("step_")), key=lambda k: int(k.split("_")[-1]))
        if not steps:
            row["status"] = "no_summary_steps"
            return row
        series = []
        last_events = None
        for key in steps:
            grp = h5["summary"][key]
            n_type = grp["n_by_type"][()]
            events = grp["events"]
            series.append((float(scalar(grp, "time")), n_type.astype(float)))
            last_events = events
        times = np.array([x[0] for x in series])
        producer_type = int(cfg.get("initial_strains", [{}])[0].get("type", 1))
        sensitive_type = int(cfg.get("initial_strains", [{}, {}])[1].get("type", 2))
        producer = np.array([x[1][producer_type] for x in series])
        sensitive = np.array([x[1][sensitive_type] for x in series])
        metrics = ratio_metrics(times, producer, sensitive)
        row.update({
            "final_producers": float(producer[-1]),
            "final_sensitives": float(sensitive[-1]),
            "final_log10_producer_sensitive": metrics["final"],
            "tail_median_log10_ratio": metrics["tail_median"],
            "wave_mean_last_hour_log10_ratio": metrics["wave_mean"],
            "wave_amplitude_last_hour_dec": metrics["wave_amp"],
            "late_slope_dec_per_h": metrics["slope"],
            "termination_cause": h5["run_provenance"]["termination_cause"][()].decode()
                if "termination_cause" in h5["run_provenance"] else "",
            "termination_time_s": scalar(h5["run_provenance"], "termination_time", np.nan),
            "git_sha": h5["run_provenance"]["git_sha"][()].decode()
                if "git_sha" in h5["run_provenance"] else "",
        })
        if last_events is not None:
            for key in ("cumulative_mortality_colicin", "cumulative_mortality_lysis",
                        "cumulative_mortality_cdi", "cumulative_sos_inductions",
                        "cumulative_phage_inductions", "cumulative_divisions",
                        "cumulative_outflow_dilution", "cumulative_outflow_washout",
                        "cumulative_outflow_boundary"):
                row[key.replace("cumulative_", "")] = scalar(last_events, key)
    (run_dir / "summary.json").write_text(json.dumps(row, indent=2, sort_keys=True))
    return row


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=pathlib.Path)
    p.add_argument("--output", type=pathlib.Path, default=None)
    args = p.parse_args(argv)
    rows = []
    for output in sorted(args.root.glob("*/output.h5")):
        row = summarize_run(output.parent)
        if row is not None:
            rows.append(row)
    out = args.output or args.root / "summary.csv"
    if rows:
        keys = list(rows[0].keys())
        with out.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, keys)
            writer.writeheader()
            writer.writerows(rows)
    manifest = {"arms": len(rows), "summary_csv": str(out)}
    (args.root / "summary_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
