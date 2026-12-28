#!/usr/bin/env python3
"""Finalize the completed local L1-L3 ledger with transparent artifact provenance."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import h5py

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from gut_ibm_tools.path_utils import validate_input_path, write_json_file

PATCH_AREA_MM2 = 0.09
PACKING_WARNING_PER_MM2 = 65000.0
TERMINAL_WINDOW_TIMES_S = tuple(64800.0 + 3600.0 * i for i in range(7))
TIMEOUT_SECONDS = 7200


def sha256_file(path: Path) -> str:
    return hashlib.sha256(validate_input_path(path).read_bytes()).hexdigest()


def scalar(dataset: h5py.Dataset) -> float:
    value = dataset[()]
    try:
        return float(value)
    except TypeError:
        return float(value.flat[0])


def timeout_packing_lower_bound(h5_path: Path) -> dict[str, float | int] | None:
    """Bound terminal mean for a timed-out row by treating missing snapshots as zero."""
    if not h5_path.exists():
        return None
    observed: dict[float, float] = {}
    try:
        with h5py.File(h5_path, "r") as handle:
            summary = handle.get("summary")
            if summary is None:
                return None
            for name in summary:
                grp = summary[name]
                if "time" not in grp or "n_total" not in grp:
                    continue
                time_s = scalar(grp["time"])
                if time_s in TERMINAL_WINDOW_TIMES_S:
                    observed[time_s] = scalar(grp["n_total"])
    except (OSError, KeyError):
        return None
    if len(observed) >= len(TERMINAL_WINDOW_TIMES_S):
        return None
    lower_cells = sum(observed.values()) / len(TERMINAL_WINDOW_TIMES_S)
    lower_per_mm2 = lower_cells / PATCH_AREA_MM2
    return {
        "observed_terminal_snapshot_count": len(observed),
        "expected_terminal_snapshot_count": len(TERMINAL_WINDOW_TIMES_S),
        "missing_snapshots_assumed_zero": True,
        "lower_bound_terminal_mean_cells": lower_cells,
        "lower_bound_k_micro_per_mm2": lower_per_mm2,
    }


def finalize_rows(rows: list[dict[str, Any]], workdir: Path) -> tuple[list[dict[str, Any]], list[str]]:
    missing: list[str] = []
    finalized = []
    for source_row in rows:
        row = dict(source_row)
        cell_id = str(row["cell_id"])
        artifacts = {
            "input_config_sha256": workdir / f"{cell_id}.json",
            "artifact_sha256": workdir / f"{cell_id}.h5",
            "stdout_sha256": workdir / f"{cell_id}.stdout.txt",
            "stderr_sha256": workdir / f"{cell_id}.stderr.txt",
        }
        for key, path in artifacts.items():
            if path.exists():
                row[key] = sha256_file(path)
            else:
                row[key] = None
                missing.append(str(path))
        row["artifact_path"] = f"l1_l3/{cell_id}.h5"

        stderr_path = workdir / f"{cell_id}.stderr.txt"
        stderr_text = (
            validate_input_path(stderr_path).read_text(encoding="utf-8")
            if stderr_path.exists()
            else ""
        )
        is_timeout = (
            int(row.get("returncode", 0)) == 124
            or f"local verification cell timed out after {TIMEOUT_SECONDS} s" in stderr_text
        )
        if is_timeout:
            row["termination_cause"] = "timeout_7200s"
            row["failure_reasons"] = ["timeout_7200s"]
            row["cell_pass"] = False
            bound = timeout_packing_lower_bound(workdir / f"{cell_id}.h5")
            if bound is not None:
                row["timeout_terminal_window_lower_bound"] = bound
                if float(bound["lower_bound_k_micro_per_mm2"]) >= PACKING_WARNING_PER_MM2:
                    row["timeout_packing_failure_mathematically_certain"] = True
        finalized.append(row)
    return finalized, missing


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    ledger = json.loads(validate_input_path(args.ledger).read_text(encoding="utf-8"))
    rows = list(ledger.get("rows", []))
    l1_rows = [row for row in rows if row.get("gate") == "l1"]
    if len(l1_rows) != 96:
        raise RuntimeError(f"expected 96 completed L1 rows, found {len(l1_rows)}")
    if len(rows) != len(l1_rows):
        raise RuntimeError("refusing to finalize a partial or mixed-gate ledger")

    finalized_rows, missing = finalize_rows(rows, args.workdir)
    ledger["rows"] = finalized_rows
    ledger["finalized_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    ledger["evidence_provenance"] = {
        "raw_hdf5_committed": False,
        "raw_hdf5_omission_rationale": (
            "explicit user prohibition on committed raw .h5/.h5.gz files; "
            "artifact SHA256 digests and exact input config hashes are committed instead"
        ),
        "artifact_hash_algorithm": "sha256",
        "missing_artifact_count": len(missing),
        "timeout_label_normalization": (
            "rows whose subprocess hit the harness timeout are labeled timeout_7200s "
            "rather than startup_error; this is descriptive only and does not change any pass/fail outcome"
        ),
    }
    write_json_file(args.output, ledger, indent=2, allow_external=True)
    print(json.dumps({"rows": len(rows), "missing_artifacts": len(missing), "output": str(args.output)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
