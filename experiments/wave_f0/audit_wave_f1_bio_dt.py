#!/usr/bin/env python3
"""Offline audit of the signed regime-stratified Wave F1 bio_dt wiring.

This module never mutates Wave F1 defaults or submits work.  It rebuilds the
bounded sub-waves in memory, verifies the <=150-arm and <=40-CPU-hour ceilings,
and reports the exact conservative CPU-hour estimate implied by each arm's own
locked (or explicitly overridden) timestep.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f1 import MAX_ARMS_PER_SUB_WAVE, MAX_CPU_HOURS_PER_SUB_WAVE
from wave_f1.configs import WaveF1ArmSpec, build_all_wave_f1_configs
from wave_f1.manifests import CPU_SPOT_VCPUS, ESTIMATED_HOURS_PER_24H_ARM


def arm_dilution_per_h(arm: WaveF1ArmSpec) -> float:
    if "dilution_per_h" in arm.metadata:
        return float(arm.metadata["dilution_per_h"])
    return float(arm.config.get("culture.dilution_rate", 0.0)) * 3600.0


def arm_cpu_hours(arm: WaveF1ArmSpec) -> float:
    return (
        (60.0 / float(arm.config["bio_dt"]))
        * (float(arm.config["total_time"]) / 86400.0)
        * ESTIMATED_HOURS_PER_24H_ARM
    )


def _sub_wave_row(name: str, arms: list[WaveF1ArmSpec]) -> dict[str, Any]:
    cpu_hours = sum(arm_cpu_hours(arm) for arm in arms)
    dilutions = sorted({arm_dilution_per_h(arm) for arm in arms})
    return {
        "sub_wave": name,
        "total_arms": len(arms),
        "estimated_cpu_hours": round(cpu_hours, 3),
        "within_arm_ceiling": len(arms) <= MAX_ARMS_PER_SUB_WAVE,
        "within_cpu_ceiling": cpu_hours <= MAX_CPU_HOURS_PER_SUB_WAVE,
        "bio_dt_values_s": sorted({float(arm.config["bio_dt"]) for arm in arms}),
        "bio_dt_arm_counts": {
            str(dt): sum(1 for arm in arms if float(arm.config["bio_dt"]) == dt)
            for dt in sorted({float(arm.config["bio_dt"]) for arm in arms})
        },
        "dilution_rates_per_h": dilutions,
        "dilution_arm_counts": {
            str(d_val): sum(1 for arm in arms if arm_dilution_per_h(arm) == d_val)
            for d_val in dilutions
        },
        "longest_arm_wall_hours": max(
            arm_cpu_hours(arm) / CPU_SPOT_VCPUS for arm in arms
        ),
    }


def audit_wave_f1_bio_dt_lock(
    *,
    bio_dt_s: float | None = None,
    wave_f0_signed_bio_dt: float | None = None,
) -> dict[str, Any]:
    """Verify and cost the locked regime-stratified Wave F1 sub-wave layout."""
    by_wave = build_all_wave_f1_configs(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    rows = [_sub_wave_row(name, arms) for name, arms in by_wave.items()]
    failures = [
        f"{row['sub_wave']}: arms={row['total_arms']} or cpu={row['estimated_cpu_hours']} outside ceiling"
        for row in rows
        if not (row["within_arm_ceiling"] and row["within_cpu_ceiling"])
    ]
    all_arms = [arm for arms in by_wave.values() for arm in arms]
    dilutions = sorted({arm_dilution_per_h(arm) for arm in all_arms})
    return {
        "method": {
            "cpu_estimator_hours_per_24h_arm_at_60s": ESTIMATED_HOURS_PER_24H_ARM,
            "instance_vcpus": CPU_SPOT_VCPUS,
            "wall_clock_assumption": "one c6i.large per arm at full 2-vCPU utilization; fleet makespan is capacity-dependent",
            "bio_dt_policy": all_arms[0].metadata["bio_dt_policy"] if all_arms else None,
            "arm_ceiling": MAX_ARMS_PER_SUB_WAVE,
            "cpu_hour_ceiling": MAX_CPU_HOURS_PER_SUB_WAVE,
        },
        "passed": not failures,
        "failures": failures,
        "sub_waves": rows,
        "totals": {
            "total_arms": len(all_arms),
            "high_d_arms": sum(1 for arm in all_arms if arm_dilution_per_h(arm) > 0.1),
            "low_d_arms": sum(1 for arm in all_arms if arm_dilution_per_h(arm) <= 0.1),
            "estimated_cpu_hours": round(sum(arm_cpu_hours(arm) for arm in all_arms), 3),
            "dilution_arm_counts": {
                str(d_val): sum(1 for arm in all_arms if arm_dilution_per_h(arm) == d_val)
                for d_val in dilutions
            },
            "bio_dt_arm_counts": {
                str(dt): sum(1 for arm in all_arms if float(arm.config["bio_dt"]) == dt)
                for dt in sorted({float(arm.config["bio_dt"]) for arm in all_arms})
            },
        },
    }


def audit_wave_f1_bio_dt_contingency() -> dict[str, Any]:
    """Backward-compatible name for the current locked-policy audit."""
    return audit_wave_f1_bio_dt_lock()


def format_markdown_table(report: dict[str, Any]) -> str:
    lines = [
        "| Sub-wave | Arms | bio_dt values (s) | Est. CPU-h | <=150 arms | <=40 CPU-h |",
        "|---|---:|---|---:|:---:|:---:|",
    ]
    for row in report["sub_waves"]:
        lines.append(
            "| {name} | {arms} | {dts} | {cpu:.3f} | {arm_ok} | {cpu_ok} |".format(
                name=row["sub_wave"],
                arms=row["total_arms"],
                dts=", ".join(f"{dt:g}" for dt in row["bio_dt_values_s"]),
                cpu=row["estimated_cpu_hours"],
                arm_ok="PASS" if row["within_arm_ceiling"] else "FAIL",
                cpu_ok="PASS" if row["within_cpu_ceiling"] else "FAIL",
            )
        )
    lines.append(
        f"| **Total** | **{report['totals']['total_arms']}** |  | "
        f"**{report['totals']['estimated_cpu_hours']:.3f}** |  |  |"
    )
    return "\n".join(lines)


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Offline Wave F1 locked bio_dt budget audit")
    parser.add_argument("--format", choices=("json", "markdown"), default="markdown")
    parser.add_argument("--bio-dt-s", type=float, default=None, help="Optional scalar override audit")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    report = audit_wave_f1_bio_dt_lock(bio_dt_s=args.bio_dt_s)
    if args.format == "json":
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(format_markdown_table(report))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
