#!/usr/bin/env python3
"""Merge F1c BtuB calibration outputs with explicit legacy HETERO60 overlap specs."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import (
    PathValidationError,
    validate_input_path,
    validate_path_syntax,
    write_text_file,
)

from wave_f1.configs import build_f1a_core_configs, build_f1c_cal_btub_configs
from wave_f1.manifests import dumps_strict_json

REQUIRED_EXTRACTION_FIELDS = ("producer_type_id", "sensitive_type_id", "t_start_s")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--f1c-index", required=True, help="Collected F1c calibration records JSON")
    parser.add_argument("--hetero-index", required=True, help="Existing F1a calibration index containing HETERO60 records")
    parser.add_argument("--output", required=True, help="Combined strict refit index JSON")
    return parser.parse_args(argv)


def load_index(path: str | Path) -> list[dict[str, Any]]:
    payload = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    rows = payload.get("arms") if isinstance(payload, dict) else payload
    if not isinstance(rows, list):
        raise TypeError(f"{path}: index has no arms list")
    return [dict(row) for row in rows]


def type_contract_from_config(config: dict[str, Any]) -> dict[str, float | int]:
    strains = config.get("initial_strains", [])
    producers = [s for s in strains if "ColE2" in s.get("plasmids", [])]
    sensitives = [s for s in strains if "ColE2" not in s.get("plasmids", [])]
    if len(producers) != 1 or len(sensitives) != 1:
        raise ValueError("expected exactly one ColE2 producer and one sensitive initial strain")
    return {
        "producer_type_id": int(producers[0]["type"]),
        "sensitive_type_id": int(sensitives[0]["type"]),
        "t_start_s": 0.0,
        "t_end_s": float(config["total_time"]),
    }


def repo_portable_path(value: str) -> str:
    declared = validate_path_syntax(value)
    if not declared.is_absolute():
        return declared.as_posix()
    root_parts = REPO_ROOT.parts
    if declared.parts[: len(root_parts)] != root_parts:
        raise PathValidationError(f"declared path is outside trusted root: {REPO_ROOT}")
    return Path(*declared.parts[len(root_parts) :]).as_posix()


def apply_explicit_contract(row: dict[str, Any], contract: dict[str, float | int], *, source: str) -> dict[str, Any]:
    out = dict(row)
    h5_path = out.get("h5_path")
    if isinstance(h5_path, str):
        out["h5_path"] = repo_portable_path(h5_path)
    for key, expected in contract.items():
        existing = out.get(key)
        if existing is not None and not math.isclose(float(existing), float(expected), rel_tol=0.0, abs_tol=1.0e-12):
            raise ValueError(f"{out.get('arm_id')}: {key}={existing} conflicts with {source} config {expected}")
        out[key] = expected
    missing = [key for key in REQUIRED_EXTRACTION_FIELDS if out.get(key) is None]
    if missing:
        raise ValueError(f"{out.get('arm_id')}: missing explicit extraction fields {missing}")
    return out


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    f1c_rows = load_index(args.f1c_index)
    hetero_rows = [
        row
        for row in load_index(args.hetero_index)
        if row.get("benchmark_id") == "HETERO60"
        and row.get("treatment") == "cole2_producer"
        and row.get("calibration_role") == "spatial_hetero_overlap"
    ]
    f1c_rows = [
        row
        for row in f1c_rows
        if row.get("benchmark_id") == "F1C-CAL-BTUB"
        and row.get("treatment") == "cole2_producer"
        and row.get("calibration_role") == "btub_b12_titration"
    ]
    if len(f1c_rows) != 40 or len(hetero_rows) != 10:
        raise ValueError(f"expected 40 F1c calibration rows and 10 HETERO60 rows, got {len(f1c_rows)} and {len(hetero_rows)}")

    f1c_specs = {arm.arm_id: arm for arm in build_f1c_cal_btub_configs()}
    hetero_specs = {
        arm.arm_id: arm
        for arm in build_f1a_core_configs()
        if arm.benchmark_id == "HETERO60" and arm.treatment == "cole2_producer"
    }
    combined: list[dict[str, Any]] = []
    for row in f1c_rows:
        arm = f1c_specs.get(str(row.get("arm_id")))
        if arm is None:
            raise ValueError(f"unknown F1c calibration arm_id {row.get('arm_id')!r}")
        combined.append(apply_explicit_contract(row, type_contract_from_config(arm.config), source="F1c"))
    for row in hetero_rows:
        arm = hetero_specs.get(str(row.get("arm_id")))
        if arm is None:
            raise ValueError(f"unknown HETERO60 arm_id {row.get('arm_id')!r}")
        combined.append(apply_explicit_contract(row, type_contract_from_config(arm.config), source="HETERO60"))

    payload = {
        "schema": "wave_f1c_combined_calibration_index.v1",
        "btub_arm_count": len(f1c_rows),
        "spatial_hetero_overlap_arm_count": len(hetero_rows),
        "arms": combined,
    }
    write_text_file(args.output, dumps_strict_json(payload), allow_external=True)
    print(json.dumps({"arms": len(combined), "output": args.output}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
