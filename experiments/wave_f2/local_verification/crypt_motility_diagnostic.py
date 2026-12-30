#!/usr/bin/env python3
"""Crypt-capacity/post-fix mucus-motility diagnostic campaign harness.

Pre-registers a bounded CPU-Spot diagnostic over stratum-uniform motility
parameterizations and endpoint mucosal-adhesion/space-limited-growth
coefficients.  This is a diagnostic scan only: it is not the L1/L2/L3/L4
confirmation campaign and does not generate production PatchTableV2 data.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _p in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amended_successor_verification as a96
import postfix_motility_verification as postfix
import run_l1_l3_verification as l1l3
import run_successor_verification as succ
from gut_ibm_tools.path_utils import write_json_file, write_text_file
from wave_f2 import MAX_ARMS_PER_SUB_WAVE
from wave_f2.configs import assert_strict_cpp_config_keys

SCHEMA_VERSION = "wave_f2_crypt_motility_diagnostic_v1"
COLLECTION_SCHEMA_VERSION = "wave_f2_crypt_motility_diagnostic_collection_v1"

EVALUATION_HORIZON_H = 48.0
SIMULATION_HORIZON_H = 52.0
HORIZON_CANDIDATES_H = (24.0, 36.0, 48.0)
TERMINAL_WINDOW_H = 6.0
BIO_DT_S = 60.0
SUMMARY_INTERVAL_STEPS = 60
DIAGNOSTIC_SEEDS = tuple(range(20262401, 20262406))
CANARY_SEEDS = tuple(range(20262501, 20262521))
STRATA = ("Crypt", "ExposedDistal", "ExposedProximal")
REGIMES = ("anoxic", "tissue_robin_healthy_dtn")
SUPPLIES = (0.25, 0.5, 4.0)
C_SITE_GRID = (1.0e13, 1.7e13)
THETA_GRID = (0.015, 0.045)
DEFAULT_SWIM_SPEED = 7.76e-6
STRONG_MUCUS_SPEED = 0.776e-6
SURFACE_DEPTH_M = 30.0e-6
SURFACE_FLOOR = 0.10
DYNAMIC_RANGE_SCREEN_MIN = 1.5
MAX_CELL_CV = 0.25
CRYPT_CARRYING_CAPACITY = 50

MOTILITY_CASES: dict[str, dict[str, Any]] = {
    "SPD100_SURF0": {
        "label": "undamped control",
        "swim_speed": DEFAULT_SWIM_SPEED,
        "surface_sensing_enabled": False,
        "surface_sensing_depth": 10.0e-6,
        "surface_sensing_floor": 0.3,
    },
    "SPD010_SURF0": {
        "label": "10% effective in-mucus swim speed",
        "swim_speed": STRONG_MUCUS_SPEED,
        "surface_sensing_enabled": False,
        "surface_sensing_depth": 10.0e-6,
        "surface_sensing_floor": 0.3,
    },
    "SPD100_SURF30F10": {
        "label": "undamped speed plus 30 um/floor-0.10 epithelial surface sensing",
        "swim_speed": DEFAULT_SWIM_SPEED,
        "surface_sensing_enabled": True,
        "surface_sensing_depth": SURFACE_DEPTH_M,
        "surface_sensing_floor": SURFACE_FLOOR,
    },
    "SPD010_SURF30F10": {
        "label": "10% effective in-mucus speed plus epithelial surface sensing",
        "swim_speed": STRONG_MUCUS_SPEED,
        "surface_sensing_enabled": True,
        "surface_sensing_depth": SURFACE_DEPTH_M,
        "surface_sensing_floor": SURFACE_FLOOR,
    },
}

EXPECTED_SCAN_ARMS = (
    len(MOTILITY_CASES) * len(C_SITE_GRID) * len(THETA_GRID)
    * len(STRATA) * len(REGIMES) * len(SUPPLIES) * len(DIAGNOSTIC_SEEDS)
)


@dataclass(frozen=True)
class DiagnosticArm:
    arm_id: str
    stage: str
    batch_id: str
    kind: str
    metadata: dict[str, Any]
    config: dict[str, Any]


def _with_batch(arm: DiagnosticArm, batch_id: str) -> DiagnosticArm:
    return DiagnosticArm(arm.arm_id, arm.stage, batch_id, arm.kind, arm.metadata, arm.config)


def _coeff_tag(c_site: float, theta: float) -> str:
    return f"cs{c_site:.2e}_th{theta:.3f}".replace("+", "").replace(".", "p")


def configure_diagnostic_layer1_output(cfg: dict[str, Any]) -> dict[str, Any]:
    out = succ._configure_layer1_output(cfg, "diagnostic")
    total_s = float(SIMULATION_HORIZON_H * 3600.0)
    final_step = int(total_s // BIO_DT_S)
    out["total_time"] = total_s
    out["hdf5.schedule.summary"] = SUMMARY_INTERVAL_STEPS
    out["hdf5.schedule.grid"] = final_step
    out["hdf5.schedule.grid_species"] = ["oxygen"]
    return out


def apply_motility_case(cfg: dict[str, Any], motility_id: str) -> dict[str, Any]:
    case = MOTILITY_CASES[motility_id]
    out = dict(cfg)
    out.update({
        "motility.enabled": True,
        "motility.swim_speed": float(case["swim_speed"]),
        "motility.energy_taxis_enabled": True,
        "motility.energy_taxis_floor": 0.1,
        "motility.surface_sensing_enabled": bool(case["surface_sensing_enabled"]),
        "motility.surface_sensing_depth": float(case["surface_sensing_depth"]),
        "motility.surface_sensing_floor": float(case["surface_sensing_floor"]),
    })
    return out


def diagnostic_config(
    *,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
    c_site: float,
    theta_arrest: float,
    motility_id: str,
) -> dict[str, Any]:
    base = l1l3.base_config(stratum, regime, supply, seed)
    cfg = succ.apply_successor_mechanisms(base, c_site=c_site, theta_arrest=theta_arrest)
    cfg = apply_motility_case(cfg, motility_id)
    cfg = configure_diagnostic_layer1_output(cfg)
    assert_strict_cpp_config_keys(cfg, context=f"crypt motility diagnostic {motility_id}/{stratum}")
    return cfg


def diagnostic_metadata(
    *,
    stage: str,
    motility_id: str,
    c_site: float,
    theta_arrest: float,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
) -> dict[str, Any]:
    case = MOTILITY_CASES[motility_id]
    return {
        "stage": stage,
        "subset": "crypt_capacity_motility_diagnostic",
        "evaluation_tier": "replicate_ensemble",
        "motility_id": motility_id,
        "motility_label": case["label"],
        "swim_speed_m_per_s": float(case["swim_speed"]),
        "surface_sensing_enabled": bool(case["surface_sensing_enabled"]),
        "surface_sensing_depth_m": float(case["surface_sensing_depth"]),
        "surface_sensing_floor": float(case["surface_sensing_floor"]),
        "energy_taxis_enabled": True,
        "energy_taxis_floor": 0.1,
        "c_site": c_site,
        "theta_arrest": theta_arrest,
        "stratum": stratum,
        "regime": regime,
        "supply_mult": supply,
        "seed": seed,
        "simulation_horizon_h": SIMULATION_HORIZON_H,
        "evaluation_horizon_h": EVALUATION_HORIZON_H,
        "horizon_candidates_h": list(HORIZON_CANDIDATES_H),
    }


def build_scan_arms() -> list[DiagnosticArm]:
    arms: list[DiagnosticArm] = []
    for seed in DIAGNOSTIC_SEEDS:
        for supply in SUPPLIES:
            for regime in REGIMES:
                for stratum in STRATA:
                    for motility_id in MOTILITY_CASES:
                        for c_site in C_SITE_GRID:
                            for theta in THETA_GRID:
                                pair = _coeff_tag(c_site, theta)
                                arm_id = (
                                    f"CMD_{motility_id}_{pair}_{stratum}_{regime}_"
                                    f"s{l1l3.supply_label(supply)}_seed{seed}"
                                )
                                arms.append(DiagnosticArm(
                                    arm_id=arm_id,
                                    stage="diagnostic",
                                    batch_id="",
                                    kind="layer1",
                                    metadata=diagnostic_metadata(
                                        stage="diagnostic",
                                        motility_id=motility_id,
                                        c_site=c_site,
                                        theta_arrest=theta,
                                        stratum=stratum,
                                        regime=regime,
                                        supply=supply,
                                        seed=seed,
                                    ),
                                    config=diagnostic_config(
                                        stratum=stratum,
                                        regime=regime,
                                        supply=supply,
                                        seed=seed,
                                        c_site=c_site,
                                        theta_arrest=theta,
                                        motility_id=motility_id,
                                    ),
                                ))
    if len(arms) != EXPECTED_SCAN_ARMS:
        raise RuntimeError(f"diagnostic construction drifted: {len(arms)} != {EXPECTED_SCAN_ARMS}")
    batched: list[DiagnosticArm] = []
    for start in range(0, len(arms), MAX_ARMS_PER_SUB_WAVE):
        batch_no = start // MAX_ARMS_PER_SUB_WAVE + 1
        batched.extend(
            _with_batch(arm, f"CMD_B{batch_no:02d}")
            for arm in arms[start:start + MAX_ARMS_PER_SUB_WAVE]
        )
    return batched


def build_canary_arms() -> list[DiagnosticArm]:
    motility_id = "SPD010_SURF30F10"
    c_site = 1.7e13
    theta = 0.045
    arms: list[DiagnosticArm] = []
    for seed in CANARY_SEEDS:
        arm_id = f"CMDCANARY_CRYPT_HEALTHY_S025_seed{seed}"
        metadata = diagnostic_metadata(
            stage="canary",
            motility_id=motility_id,
            c_site=c_site,
            theta_arrest=theta,
            stratum="Crypt",
            regime="tissue_robin_healthy_dtn",
            supply=0.25,
            seed=seed,
        )
        metadata["operational_canary"] = True
        arms.append(DiagnosticArm(
            arm_id=arm_id,
            stage="canary",
            batch_id="CMD_CANARY",
            kind="layer1",
            metadata=metadata,
            config=diagnostic_config(
                stratum="Crypt",
                regime="tissue_robin_healthy_dtn",
                supply=0.25,
                seed=seed,
                c_site=c_site,
                theta_arrest=theta,
                motility_id=motility_id,
            ),
        ))
    return arms


def write_arm_configs(output_dir: Path, arms: list[DiagnosticArm]) -> list[dict[str, Any]]:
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


def _write_manifests(output_dir: Path, entries: list[dict[str, Any]], spec: dict[str, Any]) -> dict[str, Any]:
    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)
    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest = {
        "schema": SCHEMA_VERSION,
        "generated_utc": generated,
        "diagnostic_spec": spec,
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
            "diagnostic_spec": spec,
            "compute_profile": manifest["compute_profile"],
            "arms": rows,
        }
        write_json_file(output_dir / f"manifest_{batch_id}.json", payload, indent=2, allow_external=True)
    return manifest


def diagnostic_spec(stage: str) -> dict[str, Any]:
    return {
        "stage": stage,
        "motility_cases": MOTILITY_CASES,
        "coefficient_grid": {"c_site": list(C_SITE_GRID), "theta_arrest": list(THETA_GRID)},
        "strata": list(STRATA),
        "oxygen_regimes": list(REGIMES),
        "supplies": list(SUPPLIES),
        "diagnostic_seeds": list(DIAGNOSTIC_SEEDS),
        "simulation_horizon_h": SIMULATION_HORIZON_H,
        "evaluation_horizon_h": EVALUATION_HORIZON_H,
        "terminal_window_h": TERMINAL_WINDOW_H,
        "horizon_candidates_h": list(HORIZON_CANDIDATES_H),
        "screen_gates": {
            "hard_and_stationary_cells": "all 5 replicate arms pass amended hard gates and ensemble slope CI95 is within +/-0.05/h in every stratum/regime/supply cell",
            "inv_a2": "paired Exposed-Crypt K_micro mean-difference CI95 lower bound > 0 for both exposed strata in every regime/supply context",
            "supply_dynamic_range": f"paired seed K(4.0)/K(0.25) mean ratio >= {DYNAMIC_RANGE_SCREEN_MIN} in ExposedDistal and ExposedProximal in each oxygen regime",
            "between_seed_cv": f"cell K_micro between-seed CV <= {MAX_CELL_CV}",
            "packing": "amended hard gate enforces K_micro <= 6.5e4 cells/mm2",
        },
        "nongoal": "diagnostic only; no L2/L3/L4 confirmation, release promotion, or production PatchTableV2 generation",
    }


def generate_scan_manifest(output_dir: Path) -> dict[str, Any]:
    entries = write_arm_configs(output_dir, build_scan_arms())
    return _write_manifests(output_dir, entries, diagnostic_spec("crypt_capacity_motility_scan"))


def generate_canary_manifest(output_dir: Path) -> dict[str, Any]:
    entries = write_arm_configs(output_dir, build_canary_arms())
    spec = diagnostic_spec("operational_canary")
    spec["canary_cell"] = {
        "motility_id": "SPD010_SURF30F10",
        "c_site": 1.7e13,
        "theta_arrest": 0.045,
        "stratum": "Crypt",
        "regime": "tissue_robin_healthy_dtn",
        "supply_mult": 0.25,
    }
    spec["canary_seeds"] = list(CANARY_SEEDS)
    spec["canary_note"] = "operational validation only; canary seeds are disjoint from the pre-registered diagnostic seeds"
    return _write_manifests(output_dir, entries, spec)


def extract_hdf5_metrics_with_crypt(
    h5_path: Path,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    terminal_window_h: float,
    scan_windows_h: tuple[float, ...] = (),
) -> dict[str, Any]:
    metrics = a96.extract_amended_hdf5_metrics(
        h5_path,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        terminal_window_h=terminal_window_h,
        extra_evaluation_windows_h=scan_windows_h,
    )
    crypt_counts: list[float] = []
    with h5py.File(h5_path, "r") as handle:
        summary = handle.get("summary")
        if isinstance(summary, h5py.Group):
            for step_name in sorted(summary.keys()):
                dataset = summary[step_name].get("n_in_crypt")
                if isinstance(dataset, h5py.Dataset):
                    crypt_counts.append(float(sum_crypt_dataset(dataset)))
    if crypt_counts:
        metrics["n_in_crypt_final"] = crypt_counts[-1]
        metrics["n_in_crypt_max"] = max(crypt_counts)
    return metrics


def extract_diagnostic_hdf5_metrics(
    h5_path: Path,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    include_scan_windows: bool = False,
) -> dict[str, Any]:
    return extract_hdf5_metrics_with_crypt(
        h5_path,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        terminal_window_h=TERMINAL_WINDOW_H,
        scan_windows_h=HORIZON_CANDIDATES_H if include_scan_windows else (),
    )


def sum_crypt_dataset(dataset: h5py.Dataset) -> float:
    return float(np.asarray(dataset[()], dtype=float).sum())


def evaluate_layer1_arm_with_crypt_cap(
    metrics: dict[str, Any], *, require_oxygen: bool, crypt_capacity: float
) -> dict[str, Any]:
    gate = a96.evaluate_amended_layer1_arm(
        metrics, include_slope=False, require_oxygen=require_oxygen
    )
    n_crypt = metrics.get("n_in_crypt_max")
    if n_crypt is not None and float(n_crypt) > crypt_capacity + 1.0e-9:
        gate["failure_reasons"].append("crypt_carrying_capacity_exceeded")
        gate["pass"] = False
    return gate


def evaluate_diagnostic_layer1_arm(metrics: dict[str, Any], *, require_oxygen: bool) -> dict[str, Any]:
    return evaluate_layer1_arm_with_crypt_cap(
        metrics, require_oxygen=require_oxygen, crypt_capacity=CRYPT_CARRYING_CAPACITY
    )


def _combo_key(row: dict[str, Any]) -> tuple[str, float, float]:
    m = row.get("metadata") or {}
    return (str(m["motility_id"]), float(m["c_site"]), float(m["theta_arrest"]))


def _cell_key(row: dict[str, Any]) -> tuple[str, str, float]:
    m = row.get("metadata") or {}
    return (str(m["stratum"]), str(m["regime"]), float(m["supply_mult"]))


def _measurement_complete(row: dict[str, Any]) -> bool:
    return postfix._measurement_complete(row)


def _evaluate_cell(group: list[dict[str, Any]]) -> dict[str, Any]:
    first = (group[0].get("metadata") or {}) if group else {}
    slopes = [postfix._slope(r) for r in group]
    ensemble = postfix._ensemble_from_slopes(slopes, min_replicates=len(DIAGNOSTIC_SEEDS))
    k_stats = postfix._cell_stats([postfix._k_micro(r) for r in group])
    hard_passing = sum(1 for r in group if r.get("pass") is True)
    complete = len(group) == len(DIAGNOSTIC_SEEDS) and all(_measurement_complete(r) for r in group)
    cv = k_stats.get("cv")
    cv_pass = cv is not None and math.isfinite(float(cv)) and float(cv) <= MAX_CELL_CV
    hard_pass = hard_passing == len(DIAGNOSTIC_SEEDS)
    return {
        "stratum": first.get("stratum"),
        "regime": first.get("regime"),
        "supply_mult": first.get("supply_mult"),
        "n_rows": len(group),
        "hard_passing": hard_passing,
        "hard_pass": hard_pass,
        "complete": complete,
        "ensemble_stationarity": ensemble,
        "k_micro_stats": k_stats,
        "cv_pass": cv_pass,
        "pass": bool(complete and hard_pass and ensemble["pass"] and cv_pass),
    }


def _rows_by_seed(rows: list[dict[str, Any]]) -> dict[int, dict[str, Any]]:
    return {int((r.get("metadata") or {})["seed"]): r for r in rows}


def _evaluate_dynamic_range(combo_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    reports: list[dict[str, Any]] = []
    for stratum in ("ExposedDistal", "ExposedProximal"):
        for regime in REGIMES:
            low = _rows_by_seed([
                r for r in combo_rows
                if str((r.get("metadata") or {}).get("stratum")) == stratum
                and str((r.get("metadata") or {}).get("regime")) == regime
                and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 0.25)
            ])
            high = _rows_by_seed([
                r for r in combo_rows
                if str((r.get("metadata") or {}).get("stratum")) == stratum
                and str((r.get("metadata") or {}).get("regime")) == regime
                and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), 4.0)
            ])
            ratios: list[float] = []
            for seed in DIAGNOSTIC_SEEDS:
                if seed not in low or seed not in high:
                    continue
                lo = postfix._k_micro(low[seed])
                hi = postfix._k_micro(high[seed])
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
                    ci["n"] == len(DIAGNOSTIC_SEEDS)
                    and ci["mean"] is not None
                    and float(ci["mean"]) >= DYNAMIC_RANGE_SCREEN_MIN
                ),
            })
    return reports


def _evaluate_combination(key: tuple[str, float, float], rows: list[dict[str, Any]]) -> dict[str, Any]:
    motility_id, c_site, theta = key
    cell_groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    for row in rows:
        cell_groups.setdefault(_cell_key(row), []).append(row)
    cells = [
        _evaluate_cell(group)
        for _key, group in sorted(cell_groups.items(), key=lambda item: (str(item[0][0]), str(item[0][1]), float(item[0][2])))
    ]
    inv_reports: list[dict[str, Any]] = []
    for exposed in ("ExposedDistal", "ExposedProximal"):
        for regime in REGIMES:
            for supply in SUPPLIES:
                crypt_rows = [
                    r for r in rows
                    if str((r.get("metadata") or {}).get("stratum")) == "Crypt"
                    and str((r.get("metadata") or {}).get("regime")) == regime
                    and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)
                ]
                exposed_rows = [
                    r for r in rows
                    if str((r.get("metadata") or {}).get("stratum")) == exposed
                    and str((r.get("metadata") or {}).get("regime")) == regime
                    and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)
                ]
                report = postfix._paired_margin_report(crypt_rows, exposed_rows, DIAGNOSTIC_SEEDS)
                report.update({
                    "exposed_stratum": exposed,
                    "reference_stratum": "Crypt",
                    "regime": regime,
                    "supply_mult": supply,
                })
                inv_reports.append(report)
    dynamic_reports = _evaluate_dynamic_range(rows)
    expected_cells = len(STRATA) * len(REGIMES) * len(SUPPLIES)
    expected_arms = expected_cells * len(DIAGNOSTIC_SEEDS)
    cells_pass = len(cells) == expected_cells and all(c["pass"] for c in cells)
    inv_pass = len(inv_reports) == 12 and all(r["pass"] for r in inv_reports)
    dynamic_pass = len(dynamic_reports) == 4 and all(r["pass"] for r in dynamic_reports)
    return {
        "motility_id": motility_id,
        "motility_label": MOTILITY_CASES[motility_id]["label"],
        "c_site": c_site,
        "theta_arrest": theta,
        "arms": len(rows),
        "expected_arms": expected_arms,
        "complete_arm_matrix": len(rows) == expected_arms,
        "cells_passing": sum(1 for c in cells if c["pass"]),
        "cells_total": len(cells),
        "cells": cells,
        "inv_a2_passed": sum(1 for r in inv_reports if r["pass"]),
        "inv_a2_total": len(inv_reports),
        "inv_a2_comparisons": inv_reports,
        "supply_dynamic_range": dynamic_reports,
        "hard_and_stationary_pass": cells_pass,
        "inv_a2_pass": inv_pass,
        "dynamic_range_pass": dynamic_pass,
        "pass": bool(len(rows) == expected_arms and cells_pass and inv_pass and dynamic_pass),
    }


def evaluate_diagnostic_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    scan_rows = [r for r in rows if r.get("stage") == "diagnostic"]
    groups: dict[tuple[str, float, float], list[dict[str, Any]]] = {}
    for row in scan_rows:
        groups.setdefault(_combo_key(row), []).append(row)
    combinations = [
        _evaluate_combination(key, group)
        for key, group in sorted(groups.items(), key=lambda item: (item[0][0], item[0][1], item[0][2]))
    ]
    passing = [c for c in combinations if c["pass"]]
    return {
        "overall_pass": bool(passing),
        "passing_combinations": [
            {"motility_id": c["motility_id"], "c_site": c["c_site"], "theta_arrest": c["theta_arrest"]}
            for c in passing
        ],
        "combinations": combinations,
        "combinations_passing": len(passing),
        "combinations_total": len(combinations),
    }


def evaluate_canary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    canary = [r for r in rows if r.get("stage") == "canary"]
    slopes = [postfix._slope(r) for r in canary]
    ensemble = postfix._ensemble_from_slopes(slopes, min_replicates=len(CANARY_SEEDS))
    return {
        "pass": bool(len(canary) == len(CANARY_SEEDS) and all(r.get("pass") is True for r in canary)),
        "passed": sum(1 for r in canary if r.get("pass") is True),
        "total": len(canary),
        "expected": len(CANARY_SEEDS),
        "ensemble_stationarity_diagnostic": ensemble,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("generate-canary-manifest", "generate-scan-manifest"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = (
        generate_canary_manifest(args.output_dir)
        if args.mode == "generate-canary-manifest"
        else generate_scan_manifest(args.output_dir)
    )
    print(json.dumps({"total_arms": manifest["total_arms"], "batch_counts": manifest["batch_counts"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
