#!/usr/bin/env python3
"""Run a fast paired local COL-01 clean kill-null verification.

This is a prelaunch smoke verification, not a substitute for the bounded Batch
closure arms: it preserves the generated COL-01 1 uM B12 configuration and
uses a transparent 10x population downscale and moves the pulse to 30 min inside a
1 h horizon so the mechanism can be checked locally before launch approval. It
does not claim full-density/full-horizon COL-01 dynamics.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

from wave_f1.configs import build_f1a_core_configs

DEFAULT_FAST_HORIZON_S = 3600.0  # 1 h fast mechanism smoke
DEFAULT_FAST_PULSE_TIME_S = 1800.0  # 30 min, preserving 30 min post-pulse exposure
FAST_COUNT_SCALE = 0.1


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, help="Non-MPI gut_ibm binary")
    parser.add_argument("--output-dir", required=True, help="Local scratch/output directory")
    parser.add_argument("--total-time-s", type=float, default=DEFAULT_FAST_HORIZON_S)
    parser.add_argument("--pulse-time-s", type=float, default=DEFAULT_FAST_PULSE_TIME_S)
    parser.add_argument("--count-scale", type=float, default=FAST_COUNT_SCALE)
    parser.add_argument("--seed", type=int, default=20270101)
    parser.add_argument("--report", required=True, help="JSON verification report path")
    return parser.parse_args(argv)


def portable_repo_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def final_summary_row(path: Path) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        summary = handle["summary"]
        names = sorted(
            [name for name in summary if name.startswith("step_")],
            key=lambda name: int(name.removeprefix("step_")),
        )
        if not names:
            raise ValueError(f"{path}: no summary rows")
        row = summary[names[-1]]
        provenance = handle["run_provenance"]
        raw_config = provenance["resolved_config"][()]
        if isinstance(raw_config, np.bytes_):
            raw_config = bytes(raw_config)
        resolved_config = json.loads(
            raw_config.decode("utf-8") if isinstance(raw_config, bytes | bytearray) else str(raw_config)
        )
        return {
            "step": int(names[-1].removeprefix("step_")),
            "time_s": float(np.array(row["time"]).reshape(-1)[0]),
            "n_by_type": [int(x) for x in row["n_by_type"][()]],
            "colicin_kills": float(np.array(row["events"]["cumulative_mortality_colicin"]).reshape(-1)[0]),
            "termination_reason_code": int(np.array(provenance["termination_reason_code"]).item()),
            "termination_time_s": float(np.array(provenance["termination_time"]).reshape(-1)[0]),
            "resolved_kill_rate_colicin": float(resolved_config.get("kill_rate_colicin", 1.0e-3)),
        }


def n_by_type_series(path: Path) -> list[dict[str, Any]]:
    with h5py.File(path, "r") as handle:
        summary = handle["summary"]
        names = sorted(
            [name for name in summary if name.startswith("step_")],
            key=lambda name: int(name.removeprefix("step_")),
        )
        return [
            {
                "step": int(name.removeprefix("step_")),
                "n_by_type": [int(x) for x in summary[name]["n_by_type"][()]],
            }
            for name in names
        ]


def trajectory_parity(rows: dict[str, Any]) -> dict[str, Any]:
    producer = n_by_type_series(REPO_ROOT / rows["cole2_producer"]["h5_path"])
    null = n_by_type_series(REPO_ROOT / rows["kill_null"]["h5_path"])
    first_divergence = None
    for left, right in zip(producer, null, strict=False):
        if left != right:
            first_divergence = {"producer": left, "kill_null": right}
            break
    return {
        "n_by_type_series_identical": first_divergence is None and len(producer) == len(null),
        "producer_summary_points": len(producer),
        "kill_null_summary_points": len(null),
        "first_divergence": first_divergence,
    }


def col01_1um_pair(seed: int) -> tuple[Any, Any]:
    arms = {
        (arm.treatment, arm.seed): arm
        for arm in build_f1a_core_configs()
        if arm.benchmark_id == "COL-01" and arm.metadata["b12_label"] == "1uM"
    }
    try:
        return arms[("cole2_producer", seed)], arms[("kill_null", seed)]
    except KeyError as exc:
        raise ValueError(f"seed {seed} does not have both COL-01 1uM treatments") from exc


def run_one_arm(
    *,
    label: str,
    arm: Any,
    binary: Path,
    output_dir: Path,
    seed: int,
    total_time_s: float,
    pulse_time_s: float,
    count_scale: float,
) -> dict[str, Any]:
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = float(total_time_s)
    cfg["gpu_enabled"] = False
    for strain in cfg["initial_strains"]:
        if int(strain["count"]) > 0:
            strain["count"] = max(1, round(int(strain["count"]) * count_scale))
    cfg["immigration"]["step"] = round(float(pulse_time_s) / float(cfg["bio_dt"]))
    cfg["immigration"]["count"] = max(1, round(int(cfg["immigration"]["count"]) * count_scale))
    h5_path = output_dir / f"{label}_{seed}.h5"
    cfg["hdf5_file"] = str(h5_path)
    input_path = output_dir / f"{label}_{seed}.input.json"
    write_text_file(input_path, json.dumps(cfg, indent=2, sort_keys=True) + "\n", allow_external=True)
    started = time.monotonic()
    completed = subprocess.run(
        [str(binary), str(input_path)],
        cwd=REPO_ROOT,
        check=False,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        timeout=7200,
    )
    row: dict[str, Any] = {
        "input_json": portable_repo_path(input_path),
        "h5_path": portable_repo_path(h5_path),
        "returncode": completed.returncode,
        "wall_time_s": round(time.monotonic() - started, 3),
    }
    if completed.returncode == 0:
        row.update(final_summary_row(h5_path))
    else:
        row["stderr_tail"] = completed.stderr[-500:]
    return row


def evaluate_rows(rows: dict[str, Any], *, total_time_s: float) -> list[str]:
    failures: list[str] = []
    for label in ("cole2_producer", "kill_null"):
        row = rows[label]
        if row["returncode"] != 0:
            failures.append(f"{label}: gut_ibm exited {row['returncode']}: {row.get('stderr_tail', '')}")
            continue
        if row["termination_reason_code"] != 0:
            failures.append(f"{label}: termination_reason_code={row['termination_reason_code']} != 0")
        if not math.isclose(row["termination_time_s"], total_time_s, rel_tol=0.0, abs_tol=1.0e-9):
            failures.append(f"{label}: termination_time={row['termination_time_s']} != {total_time_s}")
    if failures:
        return failures

    prod_types = rows["cole2_producer"]["n_by_type"]
    null_types = rows["kill_null"]["n_by_type"]
    prod_invader = float(prod_types[2] if len(prod_types) > 2 else 0)
    null_invader = float(null_types[2] if len(null_types) > 2 else 0)
    contrast = math.log10(max(prod_invader, 1.0) / max(null_invader, 1.0))
    rows["contrast"] = {
        "producer_invader_type2_final": prod_invader,
        "kill_null_invader_type2_final": null_invader,
        "producer_resident_type1_final": float(prod_types[1] if len(prod_types) > 1 else 0),
        "kill_null_resident_type1_final": float(null_types[1] if len(null_types) > 1 else 0),
        "producer_minus_null_log10_decades": contrast,
    }
    rows["trajectory_parity"] = trajectory_parity(rows)
    if not math.isclose(rows["kill_null"]["resolved_kill_rate_colicin"], 0.0, rel_tol=0.0, abs_tol=1.0e-15):
        failures.append(
            f"kill_null resolved kill_rate_colicin={rows['kill_null']['resolved_kill_rate_colicin']} != 0"
        )
    if not math.isclose(rows["kill_null"]["colicin_kills"], 0.0, rel_tol=0.0, abs_tol=1.0e-12):
        failures.append(f"kill_null colicin_kills={rows['kill_null']['colicin_kills']} != 0")
    if abs(contrast) > 0.05:
        failures.append(f"COL-01 1uM producer-null contrast={contrast} decades exceeds +/-0.05")
    return failures


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    binary = validate_input_path(args.binary)
    output_dir = prepare_output_directory(args.output_dir)
    producer, null = col01_1um_pair(args.seed)
    rows = {
        label: run_one_arm(
            label=label,
            arm=arm,
            binary=binary,
            output_dir=output_dir,
            seed=args.seed,
            total_time_s=float(args.total_time_s),
            pulse_time_s=float(args.pulse_time_s),
            count_scale=float(args.count_scale),
        )
        for label, arm in (("cole2_producer", producer), ("kill_null", null))
    }
    failures = evaluate_rows(rows, total_time_s=float(args.total_time_s))
    report = {
        "schema": "wave_f1c_clean_kill_null_local_verification.v1",
        "seed": int(args.seed),
        "b12_label": "1uM",
        "fast_truncated_horizon_s": float(args.total_time_s),
        "pulse_time_s": float(args.pulse_time_s),
        "count_scale": float(args.count_scale),
        "full_campaign_pulse_time_s": 28800.0,
        "passed": not failures,
        "failures": failures,
        "rows": rows,
    }
    write_text_file(args.report, json.dumps(report, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"passed": not failures, "failures": failures}, indent=2, sort_keys=True))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
