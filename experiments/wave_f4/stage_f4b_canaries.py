#!/usr/bin/env python3
"""Stage zero-AWS one-cell Wave F4b canary manifests from production manifests."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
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
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

from wave_f4.manifests import dumps_strict_json

CANARY_CELLS: dict[str, tuple[str, str, str]] = {
    "F4b_primary": ("susceptible", "cole2", "1pM"),
    "F4b_interaction": ("inducible_lysogen", "cole2", "1pM"),
}
CANARY_REPLICATES = 20


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, dumps_strict_json(payload) + "\n")


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(validate_input_path(path).read_bytes()).hexdigest()


def measured_f4a_unit_gpu_hours(f4a_validation_path: Path) -> tuple[float, float]:
    payload = load_json(f4a_validation_path)
    measured = payload.get("measured_cost", {})
    unit = float(measured.get("runtime_hours_mean_per_job", "nan"))
    rate = float(measured.get("fallback_spot_rate_usd_per_gpu_instance_hour", "nan"))
    if not (0.0 < unit < 1.0) or not (0.0 < rate < 10.0):
        raise ValueError(f"invalid measured F4a unit cost fields in {f4a_validation_path}")
    return unit, rate


def select_canary_arms(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    sub_wave = str(manifest.get("sub_wave"))
    if sub_wave not in CANARY_CELLS:
        raise ValueError(f"unsupported canary sub_wave {sub_wave!r}")
    producer_state, treatment, b12_label = CANARY_CELLS[sub_wave]
    matches = [
        copy.deepcopy(arm)
        for arm in manifest.get("arms", [])
        if arm.get("producer_state") == producer_state
        and arm.get("treatment") == treatment
        and arm.get("b12_label") == b12_label
    ]
    seeds = {int(arm.get("seed", -1)) for arm in matches}
    if len(matches) != CANARY_REPLICATES or len(seeds) != CANARY_REPLICATES:
        raise ValueError(f"{sub_wave}: expected {CANARY_REPLICATES} unique-seed canary arms, got {len(matches)}")
    matches.sort(key=lambda arm: int(arm["seed"]))
    for position, arm in enumerate(matches):
        arm["index"] = position
    return matches


def build_canary_manifest(
    production_manifest: dict[str, Any],
    *,
    production_manifest_sha256: str,
    measured_unit_gpu_hours: float,
    spot_rate_usd_per_gpu_hour: float,
) -> dict[str, Any]:
    sub_wave = str(production_manifest["sub_wave"])
    producer_state, treatment, b12_label = CANARY_CELLS[sub_wave]
    arms = select_canary_arms(production_manifest)
    measured_gpu_hours = measured_unit_gpu_hours * len(arms)
    full_arms = int(production_manifest["total_arms"])
    design = production_manifest.get("compute", {})
    ceiling_ratio = len(arms) / full_arms
    ceiling_gpu_hours = float(design.get("estimated_gpu_hours")) * ceiling_ratio
    ceiling_cost = float(design.get("estimated_spot_cost_usd")) * ceiling_ratio
    concurrency = float(design.get("packed_concurrency", 2))
    canary = copy.deepcopy({key: value for key, value in production_manifest.items() if key != "arms"})
    canary["arms"] = arms
    canary["total_arms"] = len(arms)
    canary["group_arm_counts"] = {
        f"{sub_wave}:{producer_state}:{treatment}:{b12_label}": len(arms),
    }
    canary["campaign_role"] = "ONE_CELL_CANARY_BEFORE_FULL_ARRAY"
    canary["canary_scope"] = {
        "producer_state": producer_state,
        "treatment": treatment,
        "b12_label": b12_label,
        "replicates": len(arms),
        "selection_reason": "highest-relevant cole2/DNase/active-prophage operational cell for immutable Batch validation",
        "source_production_manifest_sha256": production_manifest_sha256,
        "full_subwave_arm_count": full_arms,
    }
    compute = copy.deepcopy(design)
    compute["estimated_gpu_hours"] = measured_gpu_hours
    compute["estimated_spot_cost_usd"] = measured_gpu_hours * spot_rate_usd_per_gpu_hour
    compute["estimated_wall_hours_at_2x_gpu"] = measured_gpu_hours / concurrency
    compute["measured_f4a_gpu_hours_per_arm"] = measured_unit_gpu_hours
    compute["design_ceiling_gpu_hours_prorated"] = ceiling_gpu_hours
    compute["design_ceiling_spot_cost_usd_prorated"] = ceiling_cost
    canary["compute"] = compute
    return canary


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--production-manifest", action="append", required=True)
    parser.add_argument("--f4a-validation", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_dir = prepare_output_directory(args.output_dir)
    measured_unit, spot_rate = measured_f4a_unit_gpu_hours(Path(args.f4a_validation))
    outputs: list[dict[str, Any]] = []
    for manifest_arg in args.production_manifest:
        path = Path(manifest_arg)
        production = load_json(path)
        canary = build_canary_manifest(
            production,
            production_manifest_sha256=sha256_file(path),
            measured_unit_gpu_hours=measured_unit,
            spot_rate_usd_per_gpu_hour=spot_rate,
        )
        scope = canary["canary_scope"]
        filename = (
            f"manifest_{str(canary['sub_wave']).lower()}_canary_"
            f"{scope['treatment']}_{scope['b12_label']}.json"
        )
        output_path = output_dir / filename
        write_json(output_path, canary)
        outputs.append(
            {
                "sub_wave": canary["sub_wave"],
                "path": str(output_path),
                "sha256": sha256_file(output_path),
                "total_arms": canary["total_arms"],
                "cell": scope,
                "estimated_gpu_hours": canary["compute"]["estimated_gpu_hours"],
                "estimated_spot_cost_usd": canary["compute"]["estimated_spot_cost_usd"],
                "design_ceiling_gpu_hours_prorated": canary["compute"]["design_ceiling_gpu_hours_prorated"],
                "design_ceiling_spot_cost_usd_prorated": canary["compute"]["design_ceiling_spot_cost_usd_prorated"],
            }
        )
    write_json(
        Path(args.report),
        {
            "schema": "wave_f4b_canary_staging.v1",
            "aws_batch_submissions": 0,
            "aws_gpu_spend_usd": 0.0,
            "measured_f4a_gpu_hours_per_arm": measured_unit,
            "spot_rate_usd_per_gpu_hour": spot_rate,
            "outputs": outputs,
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
