#!/usr/bin/env python3
"""Report-only Wave F1 high-dilution bio_dt contingency cost audit.

This module never mutates Wave F1 defaults or submits work.  CPU-hour estimates
use the same bounded estimator as the Wave F1 manifests; wall-clock values are
single-instance critical-path estimates at full c6i.large utilization.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f1.configs import WaveF1ArmSpec, build_all_wave_f1_configs
from wave_f1.manifests import CPU_SPOT_VCPUS, ESTIMATED_HOURS_PER_24H_ARM

LOW_D_MAX_PER_H = 0.1
HIGH_D_MIN_PER_H = 0.4
BASELINE_BIO_DT_S = 60.0


@dataclass(frozen=True)
class ContingencyRow:
    bio_dt_s: float
    high_d_cpu_hours: float
    unchanged_cpu_hours: float
    total_cpu_hours: float
    delta_cpu_hours: float
    high_d_24h_arm_cpu_hours: float
    high_d_24h_arm_wall_hours: float
    longest_high_d_arm_wall_hours: float


def arm_dilution_per_h(arm: WaveF1ArmSpec) -> float:
    if "dilution_per_h" in arm.metadata:
        return float(arm.metadata["dilution_per_h"])
    return float(arm.config.get("culture.dilution_rate", 0.0)) * 3600.0


def _cpu_hours(arms: list[WaveF1ArmSpec], dt_factor: float) -> float:
    total_24h_equiv = sum(float(arm.config["total_time"]) / 86400.0 for arm in arms)
    return total_24h_equiv * ESTIMATED_HOURS_PER_24H_ARM * dt_factor


def audit_wave_f1_bio_dt_contingency() -> dict[str, Any]:
    """Compute exact bounded-estimate costs for high-D-only bio_dt tightening."""
    by_wave = build_all_wave_f1_configs()
    wave_rows: list[dict[str, Any]] = []
    high_arms: list[WaveF1ArmSpec] = []
    unchanged_arms: list[WaveF1ArmSpec] = []

    for wave_name, arms in by_wave.items():
        wave_high = [arm for arm in arms if arm_dilution_per_h(arm) >= HIGH_D_MIN_PER_H]
        wave_unchanged = [arm for arm in arms if arm_dilution_per_h(arm) < HIGH_D_MIN_PER_H]
        high_arms.extend(wave_high)
        unchanged_arms.extend(wave_unchanged)
        wave_rows.append(
            {
                "sub_wave": wave_name,
                "total_arms": len(arms),
                "high_d_arms": len(wave_high),
                "unchanged_arms": len(wave_unchanged),
                "dilution_rates_per_h": sorted({arm_dilution_per_h(arm) for arm in arms}),
                "dilution_arm_counts": {
                    str(d_val): sum(1 for arm in arms if arm_dilution_per_h(arm) == d_val)
                    for d_val in sorted({arm_dilution_per_h(arm) for arm in arms})
                },
                "baseline_cpu_hours": _cpu_hours(arms, 1.0),
            }
        )

    baseline_high_cpu = _cpu_hours(high_arms, 1.0)
    unchanged_cpu = _cpu_hours(unchanged_arms, 1.0)
    baseline_total_cpu = baseline_high_cpu + unchanged_cpu
    longest_high_days = max(float(arm.config["total_time"]) / 86400.0 for arm in high_arms)

    rows: list[ContingencyRow] = []
    for bio_dt_s in (15.0, 5.0):
        factor = BASELINE_BIO_DT_S / bio_dt_s
        high_cpu = baseline_high_cpu * factor
        total_cpu = unchanged_cpu + high_cpu
        high_24h_cpu = ESTIMATED_HOURS_PER_24H_ARM * factor
        longest_cpu = ESTIMATED_HOURS_PER_24H_ARM * longest_high_days * factor
        rows.append(
            ContingencyRow(
                bio_dt_s=bio_dt_s,
                high_d_cpu_hours=high_cpu,
                unchanged_cpu_hours=unchanged_cpu,
                total_cpu_hours=total_cpu,
                delta_cpu_hours=total_cpu - baseline_total_cpu,
                high_d_24h_arm_cpu_hours=high_24h_cpu,
                high_d_24h_arm_wall_hours=high_24h_cpu / CPU_SPOT_VCPUS,
                longest_high_d_arm_wall_hours=longest_cpu / CPU_SPOT_VCPUS,
            )
        )

    return {
        "method": {
            "cpu_estimator_hours_per_24h_arm_at_60s": ESTIMATED_HOURS_PER_24H_ARM,
            "instance_vcpus": CPU_SPOT_VCPUS,
            "wall_clock_assumption": "one c6i.large per arm at full 2-vCPU utilization; fleet makespan is capacity-dependent",
            "low_d_criterion": f"D <= {LOW_D_MAX_PER_H} h^-1",
            "high_d_criterion": f"D >= {HIGH_D_MIN_PER_H} h^-1",
            "unchanged_scope": "Wave F1 D < 0.4 h^-1 plus all Wave F2/F4 remain at bio_dt=60 s",
        },
        "sub_waves": wave_rows,
        "totals": {
            "dilution_arm_counts": {
                str(d_val): sum(
                    1 for arms in by_wave.values() for arm in arms if arm_dilution_per_h(arm) == d_val
                )
                for d_val in sorted({arm_dilution_per_h(arm) for arms in by_wave.values() for arm in arms})
            },
            "total_arms": len(high_arms) + len(unchanged_arms),
            "high_d_arms": len(high_arms),
            "unchanged_arms": len(unchanged_arms),
            "baseline_high_d_cpu_hours": baseline_high_cpu,
            "baseline_unchanged_cpu_hours": unchanged_cpu,
            "baseline_total_cpu_hours": baseline_total_cpu,
            "baseline_high_d_24h_arm_wall_hours": ESTIMATED_HOURS_PER_24H_ARM / CPU_SPOT_VCPUS,
            "baseline_longest_high_d_arm_wall_hours": (
                ESTIMATED_HOURS_PER_24H_ARM * longest_high_days / CPU_SPOT_VCPUS
            ),
        },
        "contingencies": [row.__dict__ for row in rows],
    }


def format_markdown_table(report: dict[str, Any]) -> str:
    lines = [
        "| D (h^-1) | Wave F1 arms |",
        "|---:|---:|",
    ]
    for d_val, count in sorted(report["totals"]["dilution_arm_counts"].items(), key=lambda item: float(item[0])):
        lines.append(f"| {float(d_val):g} | {count} |")
    lines.extend(
        [
            "",
            "| bio_dt for D>=0.4 | Wave F1 CPU-h | delta CPU-h | 24h high-D arm CPU-h | 24h wall-h/arm | longest high-D wall-h |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    totals = report["totals"]
    lines.append(
        "| 60 s baseline | {total:.3f} | 0.000 | 0.080 | {short:.3f} | {long:.3f} |".format(
            total=totals["baseline_total_cpu_hours"],
            short=totals["baseline_high_d_24h_arm_wall_hours"],
            long=totals["baseline_longest_high_d_arm_wall_hours"],
        )
    )
    for row in report["contingencies"]:
        lines.append(
            "| {dt:.0f} s | {total:.3f} | +{delta:.3f} | {cpu24:.3f} | {wall24:.3f} | {long:.3f} |".format(
                dt=row["bio_dt_s"],
                total=row["total_cpu_hours"],
                delta=row["delta_cpu_hours"],
                cpu24=row["high_d_24h_arm_cpu_hours"],
                wall24=row["high_d_24h_arm_wall_hours"],
                long=row["longest_high_d_arm_wall_hours"],
            )
        )
    return "\n".join(lines)


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Report-only Wave F1 bio_dt contingency audit")
    parser.add_argument("--format", choices=("json", "markdown"), default="markdown")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    report = audit_wave_f1_bio_dt_contingency()
    if args.format == "json":
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(format_markdown_table(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
