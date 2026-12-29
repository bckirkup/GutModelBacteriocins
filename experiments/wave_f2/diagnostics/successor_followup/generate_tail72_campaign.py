#!/usr/bin/env python3
"""Generate the targeted 72 h stationarity-tail diagnostic campaign.

Scope is deliberately narrower than the 48 h scan: the Crypt/healthy/s=0.5 L2
cell across the three L1-passing neighbouring parameter pairs, plus the paired
L3 anoxic canary at the PR #648 selected pair.  Diagnostic only; no production
manifests or gate definitions are edited.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

THIS = Path(__file__).resolve()
spec = importlib.util.spec_from_file_location("followup_gen", THIS.with_name("generate_followup_campaigns.py"))
followup = importlib.util.module_from_spec(spec)
sys.modules["followup_gen"] = followup
spec.loader.exec_module(followup)


def build_tail72_arms() -> list[followup.FollowupArm]:
    horizon_s = 72.0 * 3600.0
    arms: list[followup.FollowupArm] = []
    for c_site, theta in followup.FOLLOWUP_PAIRS:
        plabel = followup.pair_label(c_site, theta)
        for seed in followup.L2_SEEDS:
            arm_id = f"X72_L2_{plabel}_Crypt_tissue_robin_healthy_dtn_s0p5_seed{seed}"
            cfg = followup.successor_config(
                "Crypt", "tissue_robin_healthy_dtn", 0.5, seed,
                c_site, theta, horizon_s, arm_id,
            )
            arms.append(followup.FollowupArm(
                arm_id=arm_id,
                batch_id="X3_TAIL72_L2_CRYPT",
                stage="tail72_L2_crypt",
                metadata={
                    "c_site": c_site,
                    "theta_arrest": theta,
                    "stratum": "Crypt",
                    "regime": "tissue_robin_healthy_dtn",
                    "supply_mult": 0.5,
                    "seed": seed,
                    "horizon_h": 72.0,
                    "original_seed": seed == 20262001,
                },
                config=cfg,
            ))
    c_site, theta = followup.SELECTED_PAIR
    plabel = followup.pair_label(c_site, theta)
    for stratum in ("Crypt", "ExposedDistal"):
        for seed in followup.L3_SEEDS:
            arm_id = f"X72_L3_{plabel}_{stratum}_anoxic_s0p25_seed{seed}"
            cfg = followup.successor_config(
                stratum, "anoxic", 0.25, seed,
                c_site, theta, horizon_s, arm_id,
            )
            arms.append(followup.FollowupArm(
                arm_id=arm_id,
                batch_id="X4_TAIL72_L3",
                stage="tail72_L3",
                metadata={
                    "c_site": c_site,
                    "theta_arrest": theta,
                    "stratum": stratum,
                    "regime": "anoxic",
                    "supply_mult": 0.25,
                    "seed": seed,
                    "horizon_h": 72.0,
                },
                config=cfg,
            ))
    return arms


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    arms = build_tail72_arms()
    entries = followup.write_arm_configs(args.output_dir, arms, "tail72")
    paths = followup.write_batch_manifests(args.output_dir, entries, "tail72")
    payload = {
        "families": {"tail72": {key: str(value) for key, value in paths.items()}},
        "arm_counts": {"tail72": len(arms)},
        "horizon_hours": 72.0,
    }
    followup.write_json_file(args.output_dir / "tail72_generation_summary.json", payload, indent=2, allow_external=True)
    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
