#!/usr/bin/env python3
"""Enabled-mechanism checkpoint/restart and determinism supplement for Gate L0."""

from __future__ import annotations

import argparse
import copy
import json
import sys
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "experiments/wave_f2/local_verification"))

import exact_state_regression as exact
from gut_ibm_tools.path_utils import write_json_file

L0_LEGACY_COEFFICIENTS = {
    "mucosal_retention.enabled": True,
    "mucosal_retention.inward_velocity_m_per_s": 3.0e-8,
    "mucosal_retention.depth_m": 30.0e-6,
    "space_limited_growth.enabled": True,
    "space_limited_growth.probe_radius_m": 3.0e-6,
    "space_limited_growth.arrest_volume_fraction": 0.25,
}

L0_SUCCESSOR_COEFFICIENTS = {
    "mucosal_adhesion.enabled": True,
    "mucosal_adhesion.site_density_per_m3": 1.7e13,
    "mucosal_adhesion.k_on_per_s": 6.0 / 3600.0,
    "mucosal_adhesion.k_off_per_s": 0.10 / 3600.0,
    "mucosal_adhesion.binding_zone_mode": "inner_mucus",
    "mucosal_adhesion.binding_zone_depth_m": 0.0,
    "motility.enabled": True,
    "motility.swim_speed": 0.776e-6,
    "motility.energy_taxis_enabled": True,
    "motility.energy_taxis_floor": 0.1,
    "motility.surface_sensing_enabled": False,
    "motility.surface_sensing_depth": 10.0e-6,
    "motility.surface_sensing_floor": 0.3,
    "space_limited_growth.enabled": True,
    "space_limited_growth.mode": "projected_2d",
    "space_limited_growth.probe_radius_m": 8.0e-6,
    "space_limited_growth.arrest_areal_fraction": 0.045,
    "space_limited_growth.slab_height_m": 0.0,
}

# Preserve symbol name for backward compatibility with callers.
L0_COEFFICIENTS = L0_SUCCESSOR_COEFFICIENTS


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_json_file(path, payload, indent=2, allow_external=True)


def enabled_config(physics: str = "successor") -> dict[str, Any]:
    cfg = exact.fixture_f2a()
    coeffs = (
        L0_SUCCESSOR_COEFFICIENTS
        if physics == "successor"
        else L0_LEGACY_COEFFICIENTS
    )
    cfg.update(coeffs)
    return cfg


def digest_row(label: str, reference: dict[str, Any], candidate: dict[str, Any]) -> dict[str, Any]:
    equal = reference.get("digest") == candidate.get("digest")
    cpp_equal = None
    if reference.get("cpp_digest") is not None or candidate.get("cpp_digest") is not None:
        cpp_equal = (
            reference.get("cpp_digest") is not None
            and reference.get("cpp_digest") == candidate.get("cpp_digest")
        )
    return {
        "comparison": label,
        "pass": bool(
            reference.get("returncode") == 0
            and candidate.get("returncode") == 0
            and equal
            and cpp_equal is not False
        ),
        "reference_returncode": reference.get("returncode"),
        "candidate_returncode": candidate.get("returncode"),
        "reference_digest": reference.get("digest"),
        "candidate_digest": candidate.get("digest"),
        "digest_equal": bool(equal),
        "reference_cpp_digest": reference.get("cpp_digest"),
        "candidate_cpp_digest": candidate.get("cpp_digest"),
        "cpp_digest_equal": cpp_equal,
        "reference_wall_s": reference.get("wall_s"),
        "candidate_wall_s": candidate.get("wall_s"),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--digest-tool", type=Path)
    parser.add_argument(
        "--physics",
        choices=("successor", "legacy"),
        default="successor",
        help="Enabled Layer-1 mechanism set to test for repeat & restart determinism.",
    )
    args = parser.parse_args()

    coeffs = (
        L0_SUCCESSOR_COEFFICIENTS
        if args.physics == "successor"
        else L0_LEGACY_COEFFICIENTS
    )
    cfg = enabled_config(args.physics)
    root = args.workdir.resolve()
    digest_tool = args.digest_tool.resolve() if args.digest_tool else None
    continuous = exact.run_binary(
        args.binary.resolve(), cfg, root / "continuous", np=1, digest_tool=digest_tool
    )
    repeat = exact.run_binary(
        args.binary.resolve(), cfg, root / "repeat", np=1, digest_tool=digest_tool
    )
    split = exact.run_restart_split(
        args.binary.resolve(), cfg, root / "restart_split", np=1, digest_tool=digest_tool
    )
    restart_row = exact.compare_restart_split(
        fixture="f2a_crypt_healthy_s1_cpu_np1_100_steps_enabled",
        continuous=continuous,
        split=split,
    )
    restart_row["comparison"] = "enabled_continuous_vs_restart_split"
    rows = [
        digest_row("enabled_repeat_determinism", continuous, repeat),
        restart_row,
    ]
    ledger = {
        "schema": "wave_f2_successor_l0_enabled_restart_v2",
        "physics": args.physics,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "coefficients": copy.deepcopy(coeffs),
        "fixture": "f2a_crypt_healthy_s1_cpu_np1_100_steps",
        "results": rows,
        "overall_pass": all(row["pass"] for row in rows),
    }
    write_json(args.ledger, ledger)
    print(json.dumps({"pass": ledger["overall_pass"], "ledger": str(args.ledger)}, indent=2))
    return 0 if ledger["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
