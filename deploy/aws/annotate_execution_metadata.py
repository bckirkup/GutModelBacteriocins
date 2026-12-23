#!/usr/bin/env python3
"""Annotate a finalized GutIBM HDF5 output with AWS execution metadata."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Any

_SCRIPT_DIR = Path(__file__).resolve().parent
_REPO_PYTHON = _SCRIPT_DIR.parents[1] / "python"
if _REPO_PYTHON.is_dir():
    sys.path.insert(0, str(_REPO_PYTHON))
sys.path.insert(0, str(_SCRIPT_DIR))

import h5py
import numpy as np
from gut_ibm_tools.path_utils import validate_input_path, validate_output_path

METADATA_DATASET = "execution_metadata"
UNKNOWN_METADATA_VALUE = "unknown"
METADATA_KEYS = (
    "backend",
    "delivery_mode",
    "gpu_enabled",
    "omp_threads",
    "mpi_ranks",
    "hardware_queue",
    "job_definition",
    "batch_job_id",
    "batch_attempt",
)


def _decode_hdf5_text(raw: Any) -> str:
    arr = np.asarray(raw)
    if arr.size != 1:
        return ""
    value = arr.item()
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _read_existing_text(handle: h5py.File, path: str) -> str:
    if path not in handle:
        return ""
    return _decode_hdf5_text(handle[path][()])


def _config_bool(config: dict[str, Any], key: str) -> bool | None:
    value = config.get(key)
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lowered = value.lower()
        if lowered in {"true", "1", "yes"}:
            return True
        if lowered in {"false", "0", "no"}:
            return False
    return None


def build_execution_metadata(config: dict[str, Any], existing_backend: str) -> dict[str, Any]:
    """Build the execution contract recorded by the Batch entrypoint."""
    gpu_enabled = _config_bool(config, "gpu_enabled")
    delivery_mode = config.get("metabolism.uptake_limit")
    metadata = {
        "backend": existing_backend or UNKNOWN_METADATA_VALUE,
        "delivery_mode": str(delivery_mode) if delivery_mode is not None else UNKNOWN_METADATA_VALUE,
        "gpu_enabled": gpu_enabled if gpu_enabled is not None else UNKNOWN_METADATA_VALUE,
        "omp_threads": os.environ.get("OMP_NUM_THREADS", UNKNOWN_METADATA_VALUE),
        "mpi_ranks": os.environ.get("MPI_RANKS", UNKNOWN_METADATA_VALUE),
        "hardware_queue": os.environ.get("AWS_BATCH_JOB_QUEUE")
        or os.environ.get("AWS_BATCH_JQ_NAME")
        or os.environ.get("BATCH_JOB_QUEUE")
        or UNKNOWN_METADATA_VALUE,
        "job_definition": os.environ.get("AWS_BATCH_JOB_DEFINITION")
        or os.environ.get("BATCH_JOB_DEFINITION")
        or UNKNOWN_METADATA_VALUE,
        "batch_job_id": os.environ.get("AWS_BATCH_JOB_ID", UNKNOWN_METADATA_VALUE),
        "batch_attempt": os.environ.get("AWS_BATCH_JOB_ATTEMPT", "1"),
    }
    return metadata


def annotate_execution_metadata(input_json: Path, output_h5: Path) -> dict[str, Any]:
    input_json = validate_input_path(input_json)
    output_h5 = validate_output_path(output_h5)
    config = json.loads(input_json.read_text(encoding="utf-8"))
    with h5py.File(output_h5, "r+") as handle:
        if "run_provenance" not in handle:
            raise ValueError(f"{output_h5}: missing /run_provenance")
        provenance = handle["run_provenance"]
        existing_backend = _read_existing_text(handle, "run_provenance/chemistry_placement")
        metadata = build_execution_metadata(config, existing_backend)
        payload = json.dumps(metadata, sort_keys=True)
        if METADATA_DATASET in provenance:
            del provenance[METADATA_DATASET]
        provenance.create_dataset(METADATA_DATASET, data=np.bytes_(payload))
    return metadata


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Annotate GutIBM HDF5 with execution metadata")
    parser.add_argument("--input-json", required=True)
    parser.add_argument("--output-h5", required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    try:
        metadata = annotate_execution_metadata(Path(args.input_json), Path(args.output_h5))
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"execution metadata annotation failed: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(metadata, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
