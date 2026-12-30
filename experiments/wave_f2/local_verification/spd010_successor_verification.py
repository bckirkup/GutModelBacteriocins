#!/usr/bin/env python3
"""SPD010_SURF0 Wave F2 successor verification campaign harness.

Pre-registers and evaluates the clean-main CPU-Spot verification campaign for
the crypt/motility diagnostic successor corner: ``motility.swim_speed =
0.776e-6 m/s`` with ``motility.surface_sensing_enabled = false``.  The campaign
is a 720-arm multi-seed L1 coefficient/plateau/horizon scan followed by a
multi-seed L2/L3/L4 confirmation at the selected coefficients and stationary
horizon.  It carries forward the amended oxygen-closure contract and the
PR #655 crypt-capacity hard gate without reusing diagnostic outcomes as
confirmation evidence.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from collections.abc import Callable
from itertools import pairwise
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _p in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amended_successor_verification as a96
import crypt_motility_diagnostic as cryptdiag
import postfix_motility_verification as postfix
import run_l1_l3_verification as l1l3
import run_successor_verification as succ
from gut_ibm_tools.path_utils import write_json_file, write_text_file
from wave_f2 import MAX_ARMS_PER_SUB_WAVE
from wave_f2.configs import (
    assert_strict_cpp_config_keys,
    validate_spd010_motility_config,
)

SCHEMA_VERSION = "wave_f2_spd010_successor_verification_v1"
COLLECTION_SCHEMA_VERSION = "wave_f2_spd010_successor_collection_v1"

MOTILITY_ID = "SPD010_SURF0"
MOTILITY_SWIM_SPEED_M_PER_S = 0.776e-6
MOTILITY_SURFACE_SENSING_ENABLED = False
MOTILITY_ENERGY_TAXIS_ENABLED = True
MOTILITY_ENERGY_TAXIS_FLOOR = 0.1
MOTILITY_SURFACE_DEPTH_M = 10.0e-6
MOTILITY_SURFACE_FLOOR = 0.3

SCAN_SIMULATION_HORIZON_H = 96.0
SCAN_EVALUATION_HORIZON_H = 92.0
HORIZON_CANDIDATES_H = (48.0, 60.0, 72.0, 92.0)
TERMINAL_WINDOW_H = 6.0
ROBUSTNESS_TAIL_H = 4.0
BIO_DT_S = 60.0
SUMMARY_INTERVAL_STEPS = 60

CENTER_C_SITE = 1.7e13
CENTER_THETA_ARREST = 0.045
C_SITE_GRID = (1.0e13, 1.7e13, 2.4e13)
THETA_ARREST_GRID = (0.015, 0.045, 0.075)

L1_SEEDS = a96.REPLICATE_SEEDS
CONFIRMATION_SEEDS = a96.REPLICATE_SEEDS
CANARY_SEEDS = tuple(range(20262601, 20262621))
L3_SEEDS = succ.L3_SEEDS
L1_BATCH_SIZE = 144
PRIMARY_BATCH_SIZE = 150
DYNAMIC_RANGE_SCREEN_MIN = 1.5
CRYPT_CARRYING_CAPACITY = 50

ArmTransform = Callable[[dict[str, Any]], dict[str, Any]]


def apply_spd010_motility(cfg: dict[str, Any]) -> dict[str, Any]:
    """Apply the flat-key SPD010_SURF0 motility regime to a Layer-1 config."""
    out = dict(cfg)
    out.update({
        "motility.enabled": True,
        "motility.swim_speed": MOTILITY_SWIM_SPEED_M_PER_S,
        "motility.energy_taxis_enabled": MOTILITY_ENERGY_TAXIS_ENABLED,
        "motility.energy_taxis_floor": MOTILITY_ENERGY_TAXIS_FLOOR,
        "motility.surface_sensing_enabled": MOTILITY_SURFACE_SENSING_ENABLED,
        "motility.surface_sensing_depth": MOTILITY_SURFACE_DEPTH_M,
        "motility.surface_sensing_floor": MOTILITY_SURFACE_FLOOR,
    })
    validate_spd010_motility_config(out, context="SPD010_SURF0 verification")
    return out


def motility_metadata() -> dict[str, Any]:
    return {
        "motility_id": MOTILITY_ID,
        "swim_speed_m_per_s": MOTILITY_SWIM_SPEED_M_PER_S,
        "surface_sensing_enabled": MOTILITY_SURFACE_SENSING_ENABLED,
        "surface_sensing_depth_m": MOTILITY_SURFACE_DEPTH_M,
        "surface_sensing_floor": MOTILITY_SURFACE_FLOOR,
        "energy_taxis_enabled": MOTILITY_ENERGY_TAXIS_ENABLED,
        "energy_taxis_floor": MOTILITY_ENERGY_TAXIS_FLOOR,
    }


def layer1_config(
    *,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
    c_site: float,
    theta_arrest: float,
    arm_id: str,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    record_final_carbon_grid: bool = False,
) -> dict[str, Any]:
    base = l1l3.base_config(stratum, regime, supply, seed)
    cfg = succ.apply_successor_mechanisms(base, c_site=c_site, theta_arrest=theta_arrest)
    cfg = apply_spd010_motility(cfg)
    cfg = postfix.configure_postfix_layer1_output(
        cfg,
        arm_id,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        record_final_carbon_grid=record_final_carbon_grid,
    )
    assert_strict_cpp_config_keys(cfg, context=f"SPD010_SURF0 {arm_id}")
    return cfg


def _coeff_tag(c_site: float, theta: float) -> str:
    return f"cs{c_site:.2e}_th{theta:.3f}".replace("+", "").replace(".", "p")


def build_l1_scan_arms() -> list[postfix.PostfixArm]:
    """Build 720 arms: 9 coefficient pairs x 8 extreme cells x 10 matched seeds."""
    arms: list[postfix.PostfixArm] = []
    for c_site in C_SITE_GRID:
        for theta in THETA_ARREST_GRID:
            for stratum in succ.L1_STRATA:
                for regime in succ.L1_REGIMES:
                    for supply in succ.L1_SUPPLIES:
                        for seed in L1_SEEDS:
                            pair = _coeff_tag(c_site, theta)
                            arm_id = (
                                f"SPD_L1_{pair}_{stratum}_{regime}_"
                                f"s{l1l3.supply_label(supply)}_seed{seed}"
                            )
                            carbon_diag = bool(regime == "anoxic" and math.isclose(supply, 4.0))
                            cfg = layer1_config(
                                stratum=stratum,
                                regime=regime,
                                supply=supply,
                                seed=seed,
                                c_site=c_site,
                                theta_arrest=theta,
                                arm_id=arm_id,
                                evaluation_horizon_h=SCAN_EVALUATION_HORIZON_H,
                                simulation_horizon_h=SCAN_SIMULATION_HORIZON_H,
                                record_final_carbon_grid=carbon_diag,
                            )
                            metadata = {
                                "subset": "spd010_l1_plateau_horizon_scan",
                                "evaluation_tier": "replicate_ensemble",
                                "c_site": c_site,
                                "theta_arrest": theta,
                                "stratum": stratum,
                                "regime": regime,
                                "supply_mult": supply,
                                "seed": seed,
                                "carbon_z_diagnostic": carbon_diag,
                                "simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
                                "evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
                                "horizon_candidates_h": list(HORIZON_CANDIDATES_H),
                                **motility_metadata(),
                            }
                            arms.append(postfix.PostfixArm(
                                arm_id=arm_id,
                                stage="L1",
                                batch_id="",
                                kind="layer1",
                                metadata=metadata,
                                config=cfg,
                            ))
    if len(arms) != 720:
        raise RuntimeError(f"L1 scan construction drifted: {len(arms)} arms")
    batched: list[postfix.PostfixArm] = []
    for start in range(0, len(arms), L1_BATCH_SIZE):
        batch_no = start // L1_BATCH_SIZE + 1
        batched.extend(
            postfix._with_batch(arm, f"SPD_L1_B{batch_no}")
            for arm in arms[start:start + L1_BATCH_SIZE]
        )
    return batched


def make_confirmation_layer1_arm(
    *,
    stage: str,
    subset: str,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
    c_site: float,
    theta_arrest: float,
    evaluation_horizon_h: float,
    evaluation_tier: str,
) -> postfix.PostfixArm:
    simulation_horizon_h = evaluation_horizon_h + ROBUSTNESS_TAIL_H
    prefix = "SPD_L2" if stage == "L2" else "SPD_L3"
    arm_id = (
        f"{prefix}_{subset}_{stratum}_{regime}_s{l1l3.supply_label(supply)}_seed{seed}"
    )
    cfg = layer1_config(
        stratum=stratum,
        regime=regime,
        supply=supply,
        seed=seed,
        c_site=c_site,
        theta_arrest=theta_arrest,
        arm_id=arm_id,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
    )
    return postfix.PostfixArm(
        arm_id=arm_id,
        stage=stage,
        batch_id="",
        kind="layer1",
        metadata={
            "subset": subset,
            "evaluation_tier": evaluation_tier,
            "c_site": c_site,
            "theta_arrest": theta_arrest,
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "seed": seed,
            "simulation_horizon_h": simulation_horizon_h,
            "evaluation_horizon_h": evaluation_horizon_h,
            **motility_metadata(),
        },
        config=cfg,
    )


def build_l2_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float
) -> list[postfix.PostfixArm]:
    arms: list[postfix.PostfixArm] = []
    for stratum in succ.ALL_STRATA:
        for regime in succ.ALL_REGIMES:
            for supply in succ.PRIMARY_SUPPLIES:
                for seed in CONFIRMATION_SEEDS:
                    arms.append(make_confirmation_layer1_arm(
                        stage="L2",
                        subset="primary_knots",
                        stratum=stratum,
                        regime=regime,
                        supply=supply,
                        seed=seed,
                        c_site=c_site,
                        theta_arrest=theta_arrest,
                        evaluation_horizon_h=evaluation_horizon_h,
                        evaluation_tier="replicate_ensemble",
                    ))
    for supply in succ.MIDPOINT_SUPPLIES:
        for seed in CONFIRMATION_SEEDS:
            arms.append(make_confirmation_layer1_arm(
                stage="L2",
                subset="midpoints",
                stratum="ExposedProximal",
                regime="tissue_robin_healthy_dtn",
                supply=supply,
                seed=seed,
                c_site=c_site,
                theta_arrest=theta_arrest,
                evaluation_horizon_h=evaluation_horizon_h,
                evaluation_tier="replicate_ensemble",
            ))
    if len(arms) != 640:
        raise RuntimeError(f"L2 confirmation construction drifted: {len(arms)} arms")
    return arms


def build_l3_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float
) -> list[postfix.PostfixArm]:
    return [
        make_confirmation_layer1_arm(
            stage="L3",
            subset="dual_stratum_stochastic_canary",
            stratum=stratum,
            regime="anoxic",
            supply=0.25,
            seed=seed,
            c_site=c_site,
            theta_arrest=theta_arrest,
            evaluation_horizon_h=evaluation_horizon_h,
            evaluation_tier="paired_stochastic_canary",
        )
        for stratum in ("Crypt", "ExposedDistal")
        for seed in L3_SEEDS
    ]


def build_l4_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float,
    output_dir: Path | None = None,
) -> list[postfix.PostfixArm]:
    arms = postfix.build_l4_confirmation_arms(
        c_site=c_site,
        theta_arrest=theta_arrest,
        evaluation_horizon_h=evaluation_horizon_h,
        output_dir=output_dir,
    )
    out: list[postfix.PostfixArm] = []
    for arm in arms:
        cfg = dict(arm.config)
        metadata = dict(arm.metadata)
        metadata.update(motility_metadata())
        if arm.kind == "f2b":
            cfg = apply_spd010_motility(cfg)
        elif arm.kind == "f2c_dead_key_rejection":
            cfg = apply_spd010_motility(cfg)
            tokens = list(metadata.get("required_stderr_tokens", []))
            if "motility" not in tokens:
                tokens.append("motility")
            metadata["required_stderr_tokens"] = tokens
        arm_id = arm.arm_id.replace("PF_L4_", "SPD_L4_", 1)
        out.append(postfix.PostfixArm(
            arm_id=arm_id,
            stage=arm.stage,
            batch_id=arm.batch_id,
            kind=arm.kind,
            metadata=metadata,
            config=cfg,
        ))
    return out


def build_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float,
    output_dir: Path | None = None,
) -> list[postfix.PostfixArm]:
    l2 = build_l2_confirmation_arms(
        c_site=c_site, theta_arrest=theta_arrest, evaluation_horizon_h=evaluation_horizon_h
    )
    rest = (
        build_l3_confirmation_arms(
            c_site=c_site, theta_arrest=theta_arrest, evaluation_horizon_h=evaluation_horizon_h
        )
        + build_l4_confirmation_arms(
            c_site=c_site,
            theta_arrest=theta_arrest,
            evaluation_horizon_h=evaluation_horizon_h,
            output_dir=output_dir,
        )
    )
    primary = [a for a in l2 if a.metadata["subset"] == "primary_knots"]
    midpoint = [a for a in l2 if a.metadata["subset"] == "midpoints"]
    batched: list[postfix.PostfixArm] = []
    for start in range(0, len(primary), PRIMARY_BATCH_SIZE):
        batch_no = start // PRIMARY_BATCH_SIZE + 1
        batched.extend(
            postfix._with_batch(arm, f"SPD_C_B{batch_no}")
            for arm in primary[start:start + PRIMARY_BATCH_SIZE]
        )
    final_batch = f"SPD_C_B{len(primary) // PRIMARY_BATCH_SIZE + 1}"
    batched.extend(postfix._with_batch(arm, final_batch) for arm in midpoint + rest)
    counts: dict[str, int] = {}
    for arm in batched:
        counts[arm.batch_id] = counts.get(arm.batch_id, 0) + 1
    too_large = {bid: n for bid, n in counts.items() if n > MAX_ARMS_PER_SUB_WAVE}
    if too_large:
        raise RuntimeError(f"confirmation batch ceiling violation: {too_large}")
    return batched


def write_arm_configs(output_dir: Path, arms: list[postfix.PostfixArm]) -> list[dict[str, Any]]:
    entries = []
    for arm in arms:
        text = l1l3.serialize_config(arm.config)
        rel = Path("configs") / arm.batch_id.lower() / f"{arm.arm_id}.json"
        write_text_file(output_dir / rel, text, allow_external=True)
        entries.append({
            "arm_id": arm.arm_id,
            "stage": arm.stage,
            "batch_id": arm.batch_id,
            "kind": arm.kind,
            "relative_config_path": str(rel),
            "config_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "metadata": arm.metadata,
        })
    return entries


def write_manifests(output_dir: Path, entries: list[dict[str, Any]], spec: dict[str, Any]) -> dict[str, Any]:
    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)
    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest = {
        "schema": SCHEMA_VERSION,
        "generated_utc": generated,
        "spd010_spec": spec,
        "total_arms": len(entries),
        "batch_counts": {key: len(rows) for key, rows in sorted(batches.items())},
        "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
        "compute_profile": {"architecture": "cpu_spot", "vcpus_per_arm": 2, "memory_mib_per_arm": 3500, "timeout_s": 3600},
        "arms": entries,
    }
    write_json_file(output_dir / "manifest.json", manifest, indent=2, allow_external=True)
    for batch_id, rows in sorted(batches.items()):
        payload = {
            "schema": SCHEMA_VERSION,
            "generated_utc": generated,
            "batch_id": batch_id,
            "arm_count": len(rows),
            "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
            "spd010_spec": spec,
            "compute_profile": manifest["compute_profile"],
            "arms": rows,
        }
        write_json_file(output_dir / f"manifest_{batch_id}.json", payload, indent=2, allow_external=True)
    return manifest


def build_canary_arms() -> list[postfix.PostfixArm]:
    """Build an operational 20-seed canary at the strict central low-supply cell."""
    arms: list[postfix.PostfixArm] = []
    for seed in CANARY_SEEDS:
        arm_id = f"SPDCANARY_CRYPT_HEALTHY_S025_seed{seed}"
        cfg = layer1_config(
            stratum="Crypt",
            regime="tissue_robin_healthy_dtn",
            supply=0.25,
            seed=seed,
            c_site=CENTER_C_SITE,
            theta_arrest=CENTER_THETA_ARREST,
            arm_id=arm_id,
            evaluation_horizon_h=SCAN_EVALUATION_HORIZON_H,
            simulation_horizon_h=SCAN_SIMULATION_HORIZON_H,
            record_final_carbon_grid=True,
        )
        metadata = {
            "stage": "canary",
            "carbon_z_diagnostic": True,
            "c_site": CENTER_C_SITE,
            "theta_arrest": CENTER_THETA_ARREST,
            "stratum": "Crypt",
            "regime": "tissue_robin_healthy_dtn",
            "supply_mult": 0.25,
            "seed": seed,
            "evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
            "simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
            "evaluation_tier": "replicate",
            "operational_canary": True,
            **motility_metadata(),
        }
        arms.append(postfix.PostfixArm(arm_id, "canary", "SPD_CANARY", "layer1", metadata, cfg))
    return arms


def generate_canary_manifest(output_dir: Path) -> dict[str, Any]:
    entries = write_arm_configs(output_dir, build_canary_arms())
    spec = {
        "stage": "operational_canary",
        "scan_evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
        "scan_simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
        "motility": motility_metadata(),
        "canary_cell": {
            "c_site": CENTER_C_SITE,
            "theta_arrest": CENTER_THETA_ARREST,
            "stratum": "Crypt",
            "regime": "tissue_robin_healthy_dtn",
            "supply_mult": 0.25,
        },
        "canary_seeds": list(CANARY_SEEDS),
        "canary_note": "operational validation only; these seeds are disjoint from the pre-registered L1 scientific scan",
    }
    return write_manifests(output_dir, entries, spec)


def generate_l1_manifest(output_dir: Path) -> dict[str, Any]:
    entries = write_arm_configs(output_dir, build_l1_scan_arms())
    spec = {
        "stage": "L1_plateau_horizon_scan",
        "motility": motility_metadata(),
        "coefficient_grid": {
            "c_site": list(C_SITE_GRID),
            "theta_arrest": list(THETA_ARREST_GRID),
            "center": {"c_site": CENTER_C_SITE, "theta_arrest": CENTER_THETA_ARREST},
        },
        "matched_seeds": list(L1_SEEDS),
        "simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
        "evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
        "terminal_window_h": TERMINAL_WINDOW_H,
        "horizon_candidates_h": list(HORIZON_CANDIDATES_H),
        "pair_gate": "80/80 hard-passing arms per pair, ensemble stationarity in all 8 cells, positive paired lower-CI95 INV-A2 margins in all 4 contexts, and responsive mean K(4.0)/K(0.25) >= 1.5 in both ExposedDistal oxygen contexts",
        "plateau_gate": ">=3 passing pairs and >=1 orthogonally edge-adjacent passing neighbor around the selected pair",
        "horizon_rule": "shortest candidate horizon whose zero-compatible ensemble stationarity passes all 8 selected-pair cells and remains passing at every later candidate horizon",
    }
    return write_manifests(output_dir, entries, spec)


def generate_confirmation_manifest(
    output_dir: Path,
    *,
    c_site: float,
    theta_arrest: float,
    evaluation_horizon_h: float,
) -> dict[str, Any]:
    if evaluation_horizon_h not in HORIZON_CANDIDATES_H:
        raise ValueError(f"evaluation horizon must be one of {HORIZON_CANDIDATES_H}")
    arms = build_confirmation_arms(
        c_site=c_site,
        theta_arrest=theta_arrest,
        evaluation_horizon_h=evaluation_horizon_h,
        output_dir=output_dir,
    )
    entries = write_arm_configs(output_dir, arms)
    spec = {
        "stage": "L2_L3_L4_spd010_confirmation",
        "motility": motility_metadata(),
        "selected_coefficients": {
            "mucosal_adhesion.site_density_per_m3": c_site,
            "space_limited_growth.arrest_areal_fraction": theta_arrest,
        },
        "evaluation_horizon_h": evaluation_horizon_h,
        "simulation_horizon_h": evaluation_horizon_h + ROBUSTNESS_TAIL_H,
        "terminal_window_h": TERMINAL_WINDOW_H,
        "primary_seeds": list(CONFIRMATION_SEEDS),
        "l3_seeds": list(L3_SEEDS),
        "l2_gate": "60/60 primary cells hard+ensemble stationary across n=10 seeds, 40/40 positive paired lower-CI95 INV-A2 margins, 12/12 supply-responsive mean ratios >= 1.5, and 4/4 midpoint cells hard-passing with monotone bracketing",
        "l3_gate": "40/40 hard arms, ensemble stationarity, positive paired lower-CI95 ExposedDistal-Crypt margin",
        "l4_gate": "6/6 F2b live-inherit plus clean F2c smoke and rc=2 dead-key rejection",
    }
    return write_manifests(output_dir, entries, spec)


def extract_spd010_hdf5_metrics(
    h5_path: Path,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    include_scan_windows: bool = False,
) -> dict[str, Any]:
    metrics = a96.extract_amended_hdf5_metrics(
        h5_path,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        terminal_window_h=TERMINAL_WINDOW_H,
        extra_evaluation_windows_h=HORIZON_CANDIDATES_H if include_scan_windows else (),
    )
    crypt_counts: list[float] = []
    with h5py.File(h5_path, "r") as handle:
        summary = handle.get("summary")
        if isinstance(summary, h5py.Group):
            for step_name in sorted(summary.keys()):
                dataset = summary[step_name].get("n_in_crypt")
                if isinstance(dataset, h5py.Dataset):
                    crypt_counts.append(float(cryptdiag.sum_crypt_dataset(dataset)))
    if crypt_counts:
        metrics["n_in_crypt_final"] = crypt_counts[-1]
        metrics["n_in_crypt_max"] = max(crypt_counts)
    return metrics


def evaluate_spd010_layer1_arm(metrics: dict[str, Any], *, require_oxygen: bool) -> dict[str, Any]:
    gate = a96.evaluate_amended_layer1_arm(
        metrics, include_slope=False, require_oxygen=require_oxygen
    )
    n_crypt = metrics.get("n_in_crypt_max")
    if n_crypt is not None and float(n_crypt) > CRYPT_CARRYING_CAPACITY + 1.0e-9:
        gate["failure_reasons"].append("crypt_carrying_capacity_exceeded")
        gate["pass"] = False
    return gate


def _ensemble_stationarity(
    slopes: list[float], *, min_replicates: int, require_zero_compatible: bool = False
) -> dict[str, Any]:
    finite = [float(s) for s in slopes if math.isfinite(float(s))]
    ci = a96.mean_ci95(finite)
    inside = bool(
        ci["n"] is not None and int(ci["n"]) >= min_replicates
        and ci["lower"] is not None and ci["upper"] is not None
        and float(ci["lower"]) >= -a96.SLOPE_BOUND_PER_H
        and float(ci["upper"]) <= a96.SLOPE_BOUND_PER_H
    )
    zero_compatible = bool(
        ci["lower"] is not None and ci["upper"] is not None
        and float(ci["lower"]) <= 0.0 <= float(ci["upper"])
    )
    return {
        "pass": bool(inside and (zero_compatible or not require_zero_compatible)),
        "slope_mean_ci95": ci,
        "per_seed_slopes": finite,
        "inside_preregistered_bounds": inside,
        "zero_compatible": zero_compatible,
    }


def _scan_cell_report(group: list[dict[str, Any]]) -> dict[str, Any]:
    first = (group[0].get("metadata") or {}) if group else {}
    ensemble = _ensemble_stationarity(
        [postfix._slope(row) for row in group], min_replicates=len(L1_SEEDS)
    )
    hard_pass = all(bool(row.get("pass")) for row in group)
    stats = postfix._cell_stats([postfix._k_micro(row) for row in group])
    return {
        "stratum": first.get("stratum"),
        "regime": first.get("regime"),
        "supply_mult": first.get("supply_mult"),
        "n_rows": len(group),
        "hard_per_arm_pass": hard_pass,
        "ensemble_stationarity": ensemble,
        "k_micro_stats": stats,
        "pass": bool(len(group) == len(L1_SEEDS) and hard_pass and ensemble["pass"]),
    }


def _dynamic_range_report(group: list[dict[str, Any]], *, stratum: str) -> list[dict[str, Any]]:
    reports: list[dict[str, Any]] = []
    for regime in succ.L1_REGIMES:
        low_rows = {
            int((r.get("metadata") or {})["seed"]): r for r in group
            if str((r.get("metadata") or {}).get("stratum")) == stratum
            and str((r.get("metadata") or {}).get("regime")) == regime
            and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 0.25)
        }
        high_rows = {
            int((r.get("metadata") or {})["seed"]): r for r in group
            if str((r.get("metadata") or {}).get("stratum")) == stratum
            and str((r.get("metadata") or {}).get("regime")) == regime
            and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 4.0)
        }
        ratios: list[float] = []
        for seed in L1_SEEDS:
            if seed not in low_rows or seed not in high_rows:
                continue
            lo = postfix._k_micro(low_rows[seed])
            hi = postfix._k_micro(high_rows[seed])
            if math.isfinite(lo) and math.isfinite(hi) and lo > 0.0:
                ratios.append(hi / lo)
        ci = a96.mean_ci95(ratios)
        reports.append({
            "stratum": stratum,
            "regime": regime,
            "ratio_mean_ci95": ci,
            "per_seed_ratios": ratios,
            "screen_min_ratio": DYNAMIC_RANGE_SCREEN_MIN,
            "pass": bool(
                ci["n"] == len(L1_SEEDS)
                and ci["mean"] is not None
                and float(ci["mean"]) >= DYNAMIC_RANGE_SCREEN_MIN
            ),
        })
    return reports


def evaluate_l1_scan(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l1_rows = [r for r in rows if r.get("stage") == "L1"]
    pair_rows: dict[tuple[float, float], list[dict[str, Any]]] = {}
    for row in l1_rows:
        meta = row.get("metadata") or {}
        pair_rows.setdefault((float(meta["c_site"]), float(meta["theta_arrest"])), []).append(row)

    pair_reports = []
    for (c_site, theta), group in sorted(pair_rows.items()):
        cells: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
        for row in group:
            meta = row.get("metadata") or {}
            cells.setdefault((str(meta["stratum"]), str(meta["regime"]), float(meta["supply_mult"])), []).append(row)
        cell_reports = [_scan_cell_report(cell_group) for _key, cell_group in sorted(cells.items())]
        inv_reports = []
        for regime in succ.L1_REGIMES:
            for supply in succ.L1_SUPPLIES:
                crypt = [r for r in group if (r.get("metadata") or {}).get("stratum") == "Crypt"
                         and (r.get("metadata") or {}).get("regime") == regime
                         and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                exposed = [r for r in group if (r.get("metadata") or {}).get("stratum") == "ExposedDistal"
                           and (r.get("metadata") or {}).get("regime") == regime
                           and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                report = postfix._paired_margin_report(crypt, exposed, tuple(L1_SEEDS))
                report.update({"regime": regime, "supply_mult": supply, "exposed_stratum": "ExposedDistal"})
                inv_reports.append(report)
        dynamic_reports = _dynamic_range_report(group, stratum="ExposedDistal")
        means = [abs(float(c["ensemble_stationarity"]["slope_mean_ci95"]["mean"]))
                 for c in cell_reports
                 if c["ensemble_stationarity"]["slope_mean_ci95"]["mean"] is not None]
        lower_margins = [float(r["margin_mean_ci95"]["lower"]) for r in inv_reports
                         if r["margin_mean_ci95"]["lower"] is not None]
        pair_pass = bool(
            len(group) == 720 // 9
            and len(cell_reports) == 8
            and all(c["pass"] for c in cell_reports)
            and all(r["pass"] for r in inv_reports)
            and len(dynamic_reports) == 2
            and all(r["pass"] for r in dynamic_reports)
        )
        pair_reports.append({
            "c_site": c_site,
            "theta_arrest": theta,
            "n_rows": len(group),
            "cells": cell_reports,
            "inv_a2": inv_reports,
            "supply_dynamic_range": dynamic_reports,
            "max_abs_mean_slope_per_h": max(means) if means else None,
            "min_inv_a2_lower_margin_per_mm2": min(lower_margins) if lower_margins else None,
            "pair_pass": pair_pass,
        })

    c_vals = list(C_SITE_GRID)
    t_vals = list(THETA_ARREST_GRID)
    passing_coords = [
        (c_vals.index(p["c_site"]), t_vals.index(p["theta_arrest"]))
        for p in pair_reports if p["pair_pass"] and p["c_site"] in c_vals and p["theta_arrest"] in t_vals
    ]
    passing_set = set(passing_coords)

    def adj_count(coord: tuple[int, int]) -> int:
        return sum((coord[0] + dc, coord[1] + dt) in passing_set for dc, dt in ((-1, 0), (1, 0), (0, -1), (0, 1)))

    scan_complete = bool(
        {(p["c_site"], p["theta_arrest"]) for p in pair_reports} == {(c, t) for c in c_vals for t in t_vals}
        and all(int(p["n_rows"]) == 720 // 9 for p in pair_reports)
        and all(postfix._measurement_complete(row) for row in l1_rows)
    )
    eligible = [coord for coord in passing_coords if adj_count(coord) >= 1]
    plateau_pass = scan_complete and len(passing_coords) >= 3 and bool(eligible)
    selected = None
    if plateau_pass:
        central = (c_vals.index(CENTER_C_SITE), t_vals.index(CENTER_THETA_ARREST))
        winner = central if central in eligible else max(
            eligible,
            key=lambda coord: (
                adj_count(coord),
                -next(p for p in pair_reports if p["c_site"] == c_vals[coord[0]] and p["theta_arrest"] == t_vals[coord[1]])["max_abs_mean_slope_per_h"],
                next(p for p in pair_reports if p["c_site"] == c_vals[coord[0]] and p["theta_arrest"] == t_vals[coord[1]])["min_inv_a2_lower_margin_per_mm2"] or -1.0,
            ),
        )
        selected = {
            "c_site": c_vals[winner[0]],
            "theta_arrest": t_vals[winner[1]],
            "adjacent_passing_neighbors": adj_count(winner),
        }
    return {
        "pass": plateau_pass,
        "scan_complete": scan_complete,
        "passing_pair_count": len(passing_coords),
        "selected_pair": selected,
        "pairs": pair_reports,
    }


def evaluate_horizon_windows(rows: list[dict[str, Any]], selected_pair: dict[str, Any] | None) -> dict[str, Any]:
    if not selected_pair:
        return {"pass": False, "reason": "no selected L1 pair", "windows": []}
    selected_rows = [
        row for row in rows
        if row.get("stage") == "L1"
        and math.isclose(float((row.get("metadata") or {}).get("c_site")), float(selected_pair["c_site"]))
        and math.isclose(float((row.get("metadata") or {}).get("theta_arrest")), float(selected_pair["theta_arrest"]))
    ]
    cells = sorted({
        (str((r.get("metadata") or {})["stratum"]), str((r.get("metadata") or {})["regime"]), float((r.get("metadata") or {})["supply_mult"]))
        for r in selected_rows
    })
    window_reports = []
    for horizon in HORIZON_CANDIDATES_H:
        cell_reports = []
        for stratum, regime, supply in cells:
            group = [
                r for r in selected_rows
                if str((r.get("metadata") or {})["stratum"]) == stratum
                and str((r.get("metadata") or {})["regime"]) == regime
                and math.isclose(float((r.get("metadata") or {})["supply_mult"]), supply)
            ]
            slopes = [postfix._window_value(r, horizon, "terminal_window_regression_slope_per_h") for r in group]
            ks = [postfix._window_value(r, horizon, "k_micro_per_mm2") for r in group]
            ensemble = _ensemble_stationarity(
                slopes, min_replicates=len(L1_SEEDS), require_zero_compatible=True
            )
            cell_reports.append({
                "stratum": stratum,
                "regime": regime,
                "supply_mult": supply,
                "ensemble_stationarity": ensemble,
                "k_micro_stats": postfix._cell_stats(ks),
                "pass": ensemble["pass"],
            })
        window_reports.append({
            "evaluation_horizon_h": horizon,
            "terminal_window_h": [horizon - TERMINAL_WINDOW_H, horizon],
            "all_cells_pass": all(c["pass"] for c in cell_reports),
            "cells": cell_reports,
        })
    sustained = []
    for idx, report in enumerate(window_reports):
        report["sustained_through_later_windows"] = bool(
            report["all_cells_pass"] and all(r["all_cells_pass"] for r in window_reports[idx:])
        )
        if report["sustained_through_later_windows"]:
            sustained.append(float(report["evaluation_horizon_h"]))
    selected_h = min(sustained) if sustained else None
    return {
        "pass": selected_h is not None,
        "selected_evaluation_horizon_h": selected_h,
        "windows": window_reports,
    }


def evaluate_scan_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l1 = evaluate_l1_scan(rows)
    horizon = evaluate_horizon_windows(rows, l1.get("selected_pair"))
    return {
        "overall_pass": bool(l1["pass"] and horizon["pass"]),
        "stages": {"L1": l1, "horizon": horizon},
    }


def evaluate_canary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    canary = [r for r in rows if r.get("stage") == "canary"]
    ensemble = _ensemble_stationarity(
        [postfix._slope(r) for r in canary], min_replicates=len(CANARY_SEEDS)
    )
    return {
        "pass": bool(len(canary) == len(CANARY_SEEDS) and all(r.get("pass") is True for r in canary)),
        "passed": sum(1 for r in canary if r.get("pass") is True),
        "total": len(canary),
        "expected": len(CANARY_SEEDS),
        "ensemble_stationarity_diagnostic": ensemble,
    }


def evaluate_l2_confirmation(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l2_rows = [r for r in rows if r.get("stage") == "L2"]
    primary = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "primary_knots"]
    midpoint = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "midpoints"]
    groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    for row in primary:
        meta = row.get("metadata") or {}
        groups.setdefault((str(meta["stratum"]), str(meta["regime"]), float(meta["supply_mult"])), []).append(row)
    cell_reports = []
    for (stratum, regime, supply), group in sorted(groups.items()):
        ensemble = _ensemble_stationarity(
            [postfix._slope(r) for r in group], min_replicates=len(CONFIRMATION_SEEDS)
        )
        stats = postfix._cell_stats([postfix._k_micro(r) for r in group])
        hard = all(bool(r.get("pass")) for r in group)
        cell_reports.append({
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "n_rows": len(group),
            "hard_per_arm_pass": hard,
            "ensemble_stationarity": ensemble,
            "k_micro_stats": stats,
            "pass": bool(len(group) == len(CONFIRMATION_SEEDS) and hard and ensemble["pass"]),
        })
    inv_reports = []
    for regime in succ.ALL_REGIMES:
        for supply in succ.PRIMARY_SUPPLIES:
            for exposed_stratum in ("ExposedProximal", "ExposedDistal"):
                crypt = [r for r in primary if (r.get("metadata") or {}).get("stratum") == "Crypt"
                         and (r.get("metadata") or {}).get("regime") == regime
                         and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                exposed = [r for r in primary if (r.get("metadata") or {}).get("stratum") == exposed_stratum
                           and (r.get("metadata") or {}).get("regime") == regime
                           and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                report = postfix._paired_margin_report(crypt, exposed, tuple(CONFIRMATION_SEEDS))
                report.update({"regime": regime, "supply_mult": supply, "exposed_stratum": exposed_stratum})
                inv_reports.append(report)

    dynamic_reports: list[dict[str, Any]] = []
    for stratum in succ.ALL_STRATA:
        for regime in succ.ALL_REGIMES:
            low_rows = {
                int((r.get("metadata") or {})["seed"]): r for r in primary
                if str((r.get("metadata") or {}).get("stratum")) == stratum
                and str((r.get("metadata") or {}).get("regime")) == regime
                and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 0.25)
            }
            high_rows = {
                int((r.get("metadata") or {})["seed"]): r for r in primary
                if str((r.get("metadata") or {}).get("stratum")) == stratum
                and str((r.get("metadata") or {}).get("regime")) == regime
                and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 4.0)
            }
            ratios = []
            for seed in CONFIRMATION_SEEDS:
                if seed in low_rows and seed in high_rows:
                    lo = postfix._k_micro(low_rows[seed])
                    hi = postfix._k_micro(high_rows[seed])
                    if math.isfinite(lo) and math.isfinite(hi) and lo > 0.0:
                        ratios.append(hi / lo)
            ci = a96.mean_ci95(ratios)
            dynamic_reports.append({
                "stratum": stratum,
                "regime": regime,
                "ratio_mean_ci95": ci,
                "per_seed_ratios": ratios,
                "screen_min_ratio": DYNAMIC_RANGE_SCREEN_MIN,
                "pass": bool(ci["n"] == len(CONFIRMATION_SEEDS) and ci["mean"] is not None and float(ci["mean"]) >= DYNAMIC_RANGE_SCREEN_MIN),
            })

    midpoint_groups: dict[float, list[dict[str, Any]]] = {}
    for row in midpoint:
        midpoint_groups.setdefault(float((row.get("metadata") or {})["supply_mult"]), []).append(row)
    midpoint_reports = []
    for supply, group in sorted(midpoint_groups.items()):
        ensemble = _ensemble_stationarity(
            [postfix._slope(r) for r in group], min_replicates=len(CONFIRMATION_SEEDS)
        )
        stats = postfix._cell_stats([postfix._k_micro(r) for r in group])
        hard = all(bool(r.get("pass")) for r in group)
        midpoint_reports.append({
            "supply_mult": supply,
            "n_rows": len(group),
            "hard_per_arm_pass": hard,
            "ensemble_stationarity": ensemble,
            "k_micro_stats": stats,
            "pass": bool(len(group) == len(CONFIRMATION_SEEDS) and hard and ensemble["pass"]),
        })
    means = [
        (report["supply_mult"], report["k_micro_stats"]["mean"])
        for report in midpoint_reports
    ]
    monotone = all(
        a[1] is not None
        and b[1] is not None
        and math.isfinite(float(a[1]))
        and math.isfinite(float(b[1]))
        and float(b[1]) >= float(a[1])
        for a, b in pairwise(means)
    )
    midpoint_pass = len(midpoint_reports) == 4 and all(r["pass"] for r in midpoint_reports)
    complete = len(cell_reports) == 60 and len(midpoint_reports) == 4
    estimates = [
        int(c["k_micro_stats"]["estimated_n_for_ci15"])
        for c in cell_reports
        if c["k_micro_stats"]["estimated_n_for_ci15"] is not None
    ]
    worst_cell = max(
        cell_reports,
        key=lambda c: int(c["k_micro_stats"]["estimated_n_for_ci15"] or 0),
        default=None,
    )
    recommended_n = max([len(CONFIRMATION_SEEDS), *estimates]) if estimates else None
    return {
        "pass": bool(
            complete
            and all(c["pass"] for c in cell_reports)
            and len(inv_reports) == 40
            and all(r["pass"] for r in inv_reports)
            and len(dynamic_reports) == 12
            and all(r["pass"] for r in dynamic_reports)
            and midpoint_pass
            and monotone
        ),
        "complete_cell_matrix": complete,
        "cells": cell_reports,
        "inv_a2_passed": sum(1 for r in inv_reports if r["pass"]),
        "inv_a2_total": len(inv_reports),
        "inv_a2_comparisons": inv_reports,
        "supply_dynamic_range": dynamic_reports,
        "midpoint_cells": midpoint_reports,
        "midpoint_pass": midpoint_pass,
        "monotone_bracketing": monotone,
        "replicate_sizing_by_cell": [
            {
                "stratum": c["stratum"],
                "regime": c["regime"],
                "supply_mult": c["supply_mult"],
                **c["k_micro_stats"],
            }
            for c in cell_reports
        ],
        "wave_f2a_replicate_sizing": {
            "method": "ceil((1.96*CV/0.15)^2) per primary cell; recommended n is the maximum across cells, floored at the 10-seed verification base",
            "max_estimated_n_for_ci15": max(estimates) if estimates else None,
            "recommended_seeds_per_cell": recommended_n,
            "worst_cell": (
                {
                    "stratum": worst_cell["stratum"],
                    "regime": worst_cell["regime"],
                    "supply_mult": worst_cell["supply_mult"],
                    "cv": worst_cell["k_micro_stats"]["cv"],
                    "estimated_n_for_ci15": worst_cell["k_micro_stats"]["estimated_n_for_ci15"],
                }
                if worst_cell is not None
                else None
            ),
        },
    }


def evaluate_confirmation_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    stages: dict[str, Any] = {}
    verdicts: list[bool] = []
    if any(r.get("stage") == "L2" for r in rows):
        stages["L2"] = evaluate_l2_confirmation(rows)
        verdicts.append(bool(stages["L2"]["pass"]))
    if any(r.get("stage") == "L3" for r in rows):
        stages["L3"] = a96.evaluate_l3_amended(rows)
        verdicts.append(bool(stages["L3"]["pass"]))
    l4_rows = [r for r in rows if r.get("stage") == "L4"]
    if l4_rows:
        stages["L4"] = {
            "pass": len(l4_rows) == 8 and all(bool(r.get("pass")) for r in l4_rows),
            "passed": sum(1 for r in l4_rows if r.get("pass")),
            "total": len(l4_rows),
        }
        verdicts.append(bool(stages["L4"]["pass"]))
    complete = {"L2", "L3", "L4"}.issubset(stages)
    return {
        "overall_pass": bool(complete and verdicts and all(verdicts)),
        "complete_evidence": complete,
        "stages": stages,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("generate-canary-manifest", "generate-l1-manifest", "generate-confirmation-manifest"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--c-site", type=float)
    parser.add_argument("--theta-arrest", type=float)
    parser.add_argument("--evaluation-horizon-h", type=float)
    args = parser.parse_args(argv)
    if args.mode == "generate-canary-manifest":
        manifest = generate_canary_manifest(args.output_dir)
    elif args.mode == "generate-l1-manifest":
        manifest = generate_l1_manifest(args.output_dir)
    else:
        if args.c_site is None or args.theta_arrest is None or args.evaluation_horizon_h is None:
            raise ValueError("confirmation generation requires --c-site, --theta-arrest, --evaluation-horizon-h")
        manifest = generate_confirmation_manifest(
            args.output_dir,
            c_site=args.c_site,
            theta_arrest=args.theta_arrest,
            evaluation_horizon_h=args.evaluation_horizon_h,
        )
    print(json.dumps({"total_arms": manifest["total_arms"], "batch_counts": manifest["batch_counts"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
