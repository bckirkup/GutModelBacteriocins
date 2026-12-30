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

import math
import sys
from collections.abc import Callable
from itertools import pairwise
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[3]
for _p in (REPO_ROOT, REPO_ROOT / "experiments", REPO_ROOT / "python", Path(__file__).resolve().parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import amended_successor_verification as a96
import crypt_motility_diagnostic as cryptdiag
import postfix_motility_verification as postfix
import run_l1_l3_verification as l1l3
import run_successor_verification as succ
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


def layer1_config(**kwargs: Any) -> dict[str, Any]:
    cfg = postfix._layer1_config(
        **kwargs,
        config_transform=apply_spd010_motility,
    )
    assert_strict_cpp_config_keys(cfg, context=f"SPD010_SURF0 {kwargs['arm_id']}")
    return cfg


def _coeff_tag(c_site: float, theta: float) -> str:
    return f"cs{c_site:.2e}_th{theta:.3f}".replace("+", "").replace(".", "p")


def build_l1_scan_arms() -> list[postfix.PostfixArm]:
    return postfix.build_l1_scan_arms_core(
        c_site_grid=C_SITE_GRID,
        theta_grid=THETA_ARREST_GRID,
        config_builder=layer1_config,
        arm_prefix="SPD",
        batch_prefix="SPD",
        subset="spd010_l1_plateau_horizon_scan",
        horizon_candidates=HORIZON_CANDIDATES_H,
        metadata_extra=motility_metadata,
    )


def make_confirmation_layer1_arm(*, evaluation_horizon_h: float, **kwargs: Any) -> postfix.PostfixArm:
    return postfix._make_confirmation_layer1_arm(
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=evaluation_horizon_h + ROBUSTNESS_TAIL_H,
        arm_prefix="SPD",
        config_builder=layer1_config,
        metadata_extra=motility_metadata,
        **kwargs,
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
    entries = postfix.write_arm_configs(output_dir, build_canary_arms())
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
    return postfix.write_campaign_manifests(
        output_dir,
        entries,
        spec,
        schema=SCHEMA_VERSION,
        spec_key="spd010_spec",
    )


def generate_l1_manifest(output_dir: Path) -> dict[str, Any]:
    entries = postfix.write_arm_configs(output_dir, build_l1_scan_arms())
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
    return postfix.write_campaign_manifests(
        output_dir,
        entries,
        spec,
        schema=SCHEMA_VERSION,
        spec_key="spd010_spec",
    )


def generate_confirmation_manifest(
    output_dir: Path,
    *,
    c_site: float,
    theta_arrest: float,
    evaluation_horizon_h: float,
) -> dict[str, Any]:
    return postfix.generate_confirmation_manifest_core(
        output_dir,
        c_site=c_site,
        theta_arrest=theta_arrest,
        evaluation_horizon_h=evaluation_horizon_h,
        valid_horizons=HORIZON_CANDIDATES_H,
        build_arms=build_confirmation_arms,
        spec_extra={
            "stage": "L2_L3_L4_spd010_confirmation",
            "motility": motility_metadata(),
            "l2_gate": "60/60 primary cells hard+ensemble stationary across n=10 seeds, 40/40 positive paired lower-CI95 INV-A2 margins, 12/12 supply-responsive mean ratios >= 1.5, and 4/4 midpoint cells hard-passing with monotone bracketing",
            "l3_gate": "40/40 hard arms, ensemble stationarity, positive paired lower-CI95 ExposedDistal-Crypt margin",
            "l4_gate": "6/6 F2b live-inherit plus clean F2c smoke and rc=2 dead-key rejection",
        },
        schema=SCHEMA_VERSION,
        spec_key="spd010_spec",
    )


def extract_spd010_hdf5_metrics(
    h5_path: Path,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    include_scan_windows: bool = False,
) -> dict[str, Any]:
    return cryptdiag.extract_hdf5_metrics_with_crypt(
        h5_path,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        terminal_window_h=TERMINAL_WINDOW_H,
        scan_windows_h=HORIZON_CANDIDATES_H if include_scan_windows else (),
    )


def evaluate_spd010_layer1_arm(metrics: dict[str, Any], *, require_oxygen: bool) -> dict[str, Any]:
    return cryptdiag.evaluate_layer1_arm_with_crypt_cap(
        metrics, require_oxygen=require_oxygen, crypt_capacity=CRYPT_CARRYING_CAPACITY
    )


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
    return postfix.evaluate_l1_scan_core(
        rows,
        c_vals=list(C_SITE_GRID),
        t_vals=list(THETA_ARREST_GRID),
        center_c_site=CENTER_C_SITE,
        center_theta_arrest=CENTER_THETA_ARREST,
        ensemble_builder=lambda slopes, min_replicates: _ensemble_stationarity(
            slopes, min_replicates=min_replicates
        ),
        dynamic_report_builder=lambda group: _dynamic_range_report(group, stratum="ExposedDistal"),
    )


def evaluate_horizon_windows(rows: list[dict[str, Any]], selected_pair: dict[str, Any] | None) -> dict[str, Any]:
    return postfix.evaluate_horizon_windows_core(
        rows,
        selected_pair,
        horizons_h=tuple(HORIZON_CANDIDATES_H),
        terminal_window_h=TERMINAL_WINDOW_H,
        min_replicates=len(L1_SEEDS),
        ensemble_builder=lambda slopes, min_replicates: _ensemble_stationarity(
            slopes,
            min_replicates=min_replicates,
            require_zero_compatible=True,
        ),
    )


def evaluate_scan_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return postfix.evaluate_scan_campaign_core(
        rows, l1_evaluator=evaluate_l1_scan, horizon_evaluator=evaluate_horizon_windows
    )


def evaluate_canary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return postfix.evaluate_canary_core(
        rows,
        expected_seeds=len(CANARY_SEEDS),
        ensemble_builder=lambda slopes, min_replicates: _ensemble_stationarity(
            slopes, min_replicates=min_replicates
        ),
    )


def evaluate_l2_confirmation(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l2_rows = [r for r in rows if r.get("stage") == "L2"]
    primary = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "primary_knots"]
    midpoint = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "midpoints"]
    cell_reports = postfix.primary_cell_reports(primary, expected_seeds=tuple(CONFIRMATION_SEEDS))
    inv_reports = postfix.l2_inv_a2_reports(primary, seeds=tuple(CONFIRMATION_SEEDS))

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
    return postfix.evaluate_confirmation_campaign_core(rows, l2_evaluator=evaluate_l2_confirmation)


if __name__ == "__main__":
    raise SystemExit(postfix.manifest_generation_main(
        generate_canary=generate_canary_manifest,
        generate_l1=generate_l1_manifest,
        generate_confirmation=generate_confirmation_manifest,
        description=__doc__ or "",
    ))
