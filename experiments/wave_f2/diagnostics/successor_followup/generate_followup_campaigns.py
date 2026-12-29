#!/usr/bin/env python3
"""Generate scoped Wave F2 successor follow-up diagnostic CPU-Spot manifests.

The generated arms are diagnostics only: they do not edit production Wave F2
manifests or relax the pre-registered successor gates.  Two experiment families
are emitted:

* extended-horizon (default 48 h) convergence arms for the four marginal L2
  cells and the paired L3 Crypt/ExposedDistal canary, across the selected pair
  and two one-factor neighboring L1-passing pairs;
* 24 h high-corner oxygen diagnostic inputs for successor and stripped-mechanism
  archival-baseline contrasts.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[4]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
LOCAL_VERIF_DIR = EXPERIMENTS_DIR / "wave_f2" / "local_verification"
for path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(LOCAL_VERIF_DIR)):
    if path not in sys.path:
        sys.path.insert(0, path)

import run_l1_l3_verification as l1l3
import run_successor_verification as succ
from gut_ibm_tools.path_utils import write_json_file, write_text_file

SCHEMA_VERSION = succ.SCHEMA_VERSION
BIO_DT_S = 60.0
SUMMARY_INTERVAL_STEPS = 60
SELECTED_PAIR = (1.00e13, 0.030)
FOLLOWUP_PAIRS = (
    (1.00e13, 0.030),  # PR #648 selected pair
    (1.00e13, 0.045),  # theta one-factor neighbour, L1-passing
    (1.35e13, 0.030),  # c_site one-factor neighbour, L1-passing
)
L2_SEEDS = (20262001, *range(20262201, 20262210))  # original + nine replicates
L3_SEEDS = succ.L3_SEEDS
FAILING_L2_CELLS = (
    ("Crypt", "tissue_robin_healthy_dtn", 0.5),
    ("ExposedDistal", "tissue_robin_healthy_dtn", 1.0),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 0.5),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 1.0),
)
O2_CELL = ("ExposedProximal", "tissue_robin_inflamed_dtn", 4.0)
O2_SEEDS = (20262001, *range(20262201, 20262205))


@dataclass(frozen=True)
class FollowupArm:
    arm_id: str
    batch_id: str
    stage: str
    metadata: dict[str, Any]
    config: dict[str, Any]


def pair_label(c_site: float, theta: float) -> str:
    return f"cs{c_site:.2e}_th{theta:.3f}".replace("+", "").replace(".", "p")


def successor_config(
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
    c_site: float,
    theta: float,
    horizon_s: float,
    arm_id: str,
) -> dict[str, Any]:
    base = l1l3.base_config(stratum, regime, supply, seed)
    cfg = succ.apply_successor_mechanisms(base, c_site=c_site, theta_arrest=theta)
    cfg = succ._configure_layer1_output(cfg, arm_id)
    cfg["total_time"] = float(horizon_s)
    cfg["hdf5.schedule.summary"] = SUMMARY_INTERVAL_STEPS
    return cfg


def strip_successor_mechanisms(cfg: dict[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    prefixes = ("mucosal_adhesion", "mucosal_retention", "space_limited_growth")
    for key in tuple(out):
        if key in prefixes or any(key.startswith(f"{prefix}.") for prefix in prefixes):
            del out[key]
    return out


def build_extended_arms(horizon_s: float) -> list[FollowupArm]:
    arms: list[FollowupArm] = []
    for c_site, theta in FOLLOWUP_PAIRS:
        plabel = pair_label(c_site, theta)
        for stratum, regime, supply in FAILING_L2_CELLS:
            for seed in L2_SEEDS:
                arm_id = (
                    f"XH_L2_{plabel}_{stratum}_{regime}_s{l1l3.supply_label(supply)}_seed{seed}"
                )
                cfg = successor_config(stratum, regime, supply, seed, c_site, theta, horizon_s, arm_id)
                arms.append(FollowupArm(
                    arm_id=arm_id,
                    batch_id="X1_EXTENDED_L2",
                    stage="extended_L2",
                    metadata={
                        "c_site": c_site,
                        "theta_arrest": theta,
                        "stratum": stratum,
                        "regime": regime,
                        "supply_mult": supply,
                        "seed": seed,
                        "horizon_h": horizon_s / 3600.0,
                        "original_seed": seed == 20262001,
                    },
                    config=cfg,
                ))
        for stratum in ("Crypt", "ExposedDistal"):
            for seed in L3_SEEDS:
                arm_id = f"XH_L3_{plabel}_{stratum}_anoxic_s0p25_seed{seed}"
                cfg = successor_config(stratum, "anoxic", 0.25, seed, c_site, theta, horizon_s, arm_id)
                arms.append(FollowupArm(
                    arm_id=arm_id,
                    batch_id="X2_EXTENDED_L3",
                    stage="extended_L3",
                    metadata={
                        "c_site": c_site,
                        "theta_arrest": theta,
                        "stratum": stratum,
                        "regime": "anoxic",
                        "supply_mult": 0.25,
                        "seed": seed,
                        "horizon_h": horizon_s / 3600.0,
                    },
                    config=cfg,
                ))
    return arms


def build_o2_arms() -> tuple[list[FollowupArm], list[FollowupArm]]:
    successor_arms: list[FollowupArm] = []
    baseline_arms: list[FollowupArm] = []
    stratum, regime, supply = O2_CELL
    c_site, theta = SELECTED_PAIR
    for seed in O2_SEEDS:
        base_id = f"O2D_{stratum}_{regime}_s4p0_seed{seed}"
        succ_id = f"{base_id}_successor"
        cfg = successor_config(stratum, regime, supply, seed, c_site, theta, 86400.0, succ_id)
        metadata = {
            "c_site": c_site,
            "theta_arrest": theta,
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "seed": seed,
            "horizon_h": 24.0,
        }
        successor_arms.append(FollowupArm(
            arm_id=succ_id,
            batch_id="D1_O2_SUCCESSOR",
            stage="o2_successor",
            metadata=metadata,
            config=cfg,
        ))
        baseline_id = f"{base_id}_archival_default_off"
        baseline_cfg = strip_successor_mechanisms(cfg)
        baseline_cfg["hdf5_file"] = f"{baseline_id}.h5"
        baseline_arms.append(FollowupArm(
            arm_id=baseline_id,
            batch_id="D2_O2_ARCHIVAL_BASELINE",
            stage="o2_archival_default_off",
            metadata={**metadata, "mechanisms": "omitted_archival_default_off"},
            config=baseline_cfg,
        ))
    return successor_arms, baseline_arms


def write_arm_configs(output_dir: Path, arms: list[FollowupArm], family: str) -> list[dict[str, Any]]:
    entries = []
    for arm in arms:
        text = l1l3.serialize_config(arm.config)
        rel = Path("configs") / family / f"{arm.arm_id}.json"
        path = output_dir / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        write_text_file(path, text, allow_external=True)
        entries.append({
            "arm_id": arm.arm_id,
            "stage": arm.stage,
            "batch_id": arm.batch_id,
            "kind": "layer1",
            "relative_config_path": str(rel),
            "config_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "metadata": arm.metadata,
        })
    return entries


def write_batch_manifests(output_dir: Path, entries: list[dict[str, Any]], family: str) -> dict[str, Path]:
    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)
    paths: dict[str, Path] = {}
    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    for batch_id, rows in sorted(batches.items()):
        if len(rows) > 150:
            raise ValueError(f"{batch_id} has {len(rows)} arms above the 150-arm ceiling")
        payload = {
            "schema": SCHEMA_VERSION,
            "generated_utc": generated,
            "batch_id": batch_id,
            "arm_count": len(rows),
            "aws_batch_ceiling_per_submission": 150,
            "diagnostic_only": True,
            "compute_profile": {"architecture": "cpu_spot", "vcpus_per_arm": 2, "memory_mib_per_arm": 3500, "timeout_s": 3600},
            "arms": rows,
        }
        path = output_dir / f"manifest_{family}_{batch_id}.json"
        write_json_file(path, payload, indent=2, allow_external=True)
        paths[batch_id] = path
    return paths


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--horizon-hours", type=float, default=48.0)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    horizon_s = args.horizon_hours * 3600.0
    args.output_dir.mkdir(parents=True, exist_ok=True)
    extended = build_extended_arms(horizon_s)
    o2_successor, o2_baseline = build_o2_arms()
    outputs: dict[str, Any] = {"families": {}, "arm_counts": {}}
    for family, arms in (
        ("extended_horizon", extended),
        ("o2_successor", o2_successor),
        ("o2_archival_baseline", o2_baseline),
    ):
        entries = write_arm_configs(args.output_dir, arms, family)
        paths = write_batch_manifests(args.output_dir, entries, family)
        outputs["families"][family] = {key: str(path) for key, path in paths.items()}
        outputs["arm_counts"][family] = len(arms)
    outputs["extended_horizon_hours"] = args.horizon_hours
    outputs["followup_pairs"] = [{"c_site": c, "theta_arrest": t} for c, t in FOLLOWUP_PAIRS]
    write_json_file(args.output_dir / "generation_summary.json", outputs, indent=2, allow_external=True)
    print(json.dumps(outputs, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
