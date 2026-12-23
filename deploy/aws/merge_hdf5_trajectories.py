#!/usr/bin/env python3
"""Merge per-attempt GutIBM HDF5 trajectories without truncating retry rows.

Inputs must be ordered oldest attempt to newest attempt.  Overlapping step
payloads are retained once only when they are bitwise identical; contradictory
rows fail closed instead of silently picking an attempt.
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
import tempfile
from pathlib import Path
from typing import Any

_SCRIPT_DIR = Path(__file__).resolve().parent
_REPO_PYTHON = _SCRIPT_DIR.parents[1] / "python"
if _REPO_PYTHON.is_dir():
    sys.path.insert(0, str(_REPO_PYTHON))
sys.path.insert(0, str(_SCRIPT_DIR))

import h5py
import numpy as np
from gut_ibm_tools.path_utils import (
    replace_file_atomically,
    validate_input_path,
    validate_output_path,
)

STEP_LAYER_NAMES = frozenset({"summary", "grid", "agents", "lineage", "genome", "provenance"})
RUN_PROVENANCE = "run_provenance"


class TrajectoryMergeError(RuntimeError):
    """Raised when retry artifacts cannot form one deterministic trajectory."""


def _step_number(name: str) -> int:
    suffix = name.removeprefix("step_")
    return int(suffix) if suffix.isdigit() else -1


def _values_equal(left: Any, right: Any) -> bool:
    l_arr = np.asarray(left)
    r_arr = np.asarray(right)
    if l_arr.shape != r_arr.shape:
        return False
    if l_arr.dtype != r_arr.dtype:
        return False
    if np.issubdtype(l_arr.dtype, np.floating):
        return bool(np.array_equal(l_arr, r_arr, equal_nan=True))
    return bool(np.array_equal(l_arr, r_arr))


def _attrs_equal(left: h5py.Group | h5py.Dataset, right: h5py.Group | h5py.Dataset) -> bool:
    if set(left.attrs.keys()) != set(right.attrs.keys()):
        return False
    return all(_values_equal(left.attrs[key], right.attrs[key]) for key in left.attrs)


def objects_equal(left: h5py.Group | h5py.Dataset, right: h5py.Group | h5py.Dataset) -> bool:
    """Exact recursive equality predicate used before deduplicating a step row."""
    if isinstance(left, h5py.Dataset) != isinstance(right, h5py.Dataset):
        return False
    if not _attrs_equal(left, right):
        return False
    if isinstance(left, h5py.Dataset) and isinstance(right, h5py.Dataset):
        if left.shape != right.shape or left.dtype != right.dtype:
            return False
        return _values_equal(left[()], right[()])
    if set(left.keys()) != set(right.keys()):
        return False
    return all(objects_equal(left[key], right[key]) for key in left)


def _merge_step_layer(src: h5py.Group, dst: h5py.Group, *, layer: str, input_label: str) -> None:
    for key in src:
        if key not in dst:
            dst.copy(src[key], dst, name=key)
            continue
        if key.startswith("step_"):
            if not objects_equal(src[key], dst[key]):
                raise TrajectoryMergeError(
                    f"contradictory duplicate {layer}/{key} while merging {input_label}"
                )
            continue
        if not objects_equal(src[key], dst[key]):
            raise TrajectoryMergeError(f"contradictory {layer}/{key} while merging {input_label}")


def _copy_root_attrs(src: h5py.File, dst: h5py.File) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def _merge_one(input_path: Path, dst: h5py.File) -> None:
    with h5py.File(input_path, "r") as src:
        _copy_root_attrs(src, dst)
        for key in src:
            if key == RUN_PROVENANCE and key in dst:
                del dst[key]
            if key not in dst:
                dst.copy(src[key], dst, name=key)
                continue
            if key in STEP_LAYER_NAMES and isinstance(src[key], h5py.Group) and isinstance(dst[key], h5py.Group):
                _merge_step_layer(src[key], dst[key], layer=key, input_label=str(input_path))
            elif key != RUN_PROVENANCE and not objects_equal(src[key], dst[key]):
                raise TrajectoryMergeError(f"contradictory top-level object /{key}")



def verify_merged_trajectory(path: Path) -> dict[str, Any]:
    """Verify the deterministic summary ordering contract after the merge."""
    with h5py.File(path, "r") as handle:
        if "summary" not in handle:
            raise TrajectoryMergeError("merged HDF5 is missing /summary")
        summary = handle["summary"]
        names = sorted(
            (name for name in summary if name.startswith("step_")),
            key=_step_number,
        )
        if not names:
            raise TrajectoryMergeError("merged HDF5 has no /summary/step_* rows")
        steps = [_step_number(name) for name in names]
        if steps[0] != 0:
            raise TrajectoryMergeError(f"merged trajectory starts at step {steps[0]}, not step 0")
        if len(set(steps)) != len(steps):
            raise TrajectoryMergeError("merged trajectory contains duplicate step numbers")
        times: list[float] = []
        for name in names:
            if "time" not in summary[name]:
                raise TrajectoryMergeError(f"merged /summary/{name} is missing time")
            arr = np.asarray(summary[name]["time"][()])
            if arr.size != 1:
                raise TrajectoryMergeError(f"merged /summary/{name}/time has shape {arr.shape}")
            time_s = float(arr.reshape(-1)[0])
            if not np.isfinite(time_s):
                raise TrajectoryMergeError(f"merged /summary/{name}/time is not finite")
            times.append(time_s)
        if any(later < earlier for earlier, later in itertools.pairwise(times)):
            raise TrajectoryMergeError("merged trajectory time axis decreases")
    return {
        "summary_rows": len(steps),
        "first_step": steps[0],
        "final_step": steps[-1],
        "restart_truncation_rows": 0,
    }


def merge_hdf5_trajectories(inputs: list[Path], output: Path) -> dict[str, Any]:
    if not inputs:
        raise TrajectoryMergeError("at least one input HDF5 is required")
    inputs = [validate_input_path(path) for path in inputs]
    output = validate_output_path(output)
    with tempfile.NamedTemporaryFile(
        prefix=f".{output.name}.", suffix=".tmp", dir=output.parent, delete=False
    ) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with h5py.File(tmp_path, "w") as dst:
            for input_path in inputs:
                _merge_one(input_path, dst)
        verification = verify_merged_trajectory(tmp_path)
        replace_file_atomically(tmp_path, output)
    except Exception:
        tmp_path.unlink(missing_ok=True)
        raise
    return {
        "output": str(output),
        "inputs": [str(path) for path in inputs],
        **verification,
    }


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Merge per-attempt GutIBM HDF5 trajectories")
    parser.add_argument("--output", required=True, help="Merged output HDF5 path")
    parser.add_argument("inputs", nargs="+", help="Input HDF5 files, oldest attempt first")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    try:
        result = merge_hdf5_trajectories(
            [Path(value) for value in args.inputs],
            Path(args.output),
        )
    except (OSError, TrajectoryMergeError, ValueError) as exc:
        print(f"trajectory merge failed: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
