#!/usr/bin/env python3
"""Post-fix motility Wave F2 verification campaign harness.

Pre-registers and evaluates the clean-main post-motility-fix CPU-Spot campaign:
a 720-arm multi-seed L1 coefficient/plateau/horizon scan followed by a
multi-seed L2/L3/L4 confirmation at the empirically selected coefficients and
horizon.  The module deliberately carries forward the amended O2-closure and
stochastic-stationarity semantics without reusing any pre-fix measurement.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _p in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amended_successor_verification as a96
import run_l1_l3_verification as l1l3
import run_successor_verification as succ
from gut_ibm_tools.path_utils import write_json_file, write_text_file
from wave_f2 import MAX_ARMS_PER_SUB_WAVE

POSTFIX_SCHEMA_VERSION = "wave_f2_postfix_motility_verification_v1"
POSTFIX_COLLECTION_SCHEMA_VERSION = "wave_f2_postfix_motility_collection_v1"

SCAN_EVALUATION_HORIZON_H = 92.0
SCAN_SIMULATION_HORIZON_H = 96.0
HORIZON_CANDIDATES_H = (24.0, 48.0, 72.0, 92.0)
TERMINAL_WINDOW_H = 6.0
ROBUSTNESS_TAIL_H = 4.0
BIO_DT_S = 60.0
SUMMARY_INTERVAL_STEPS = 60
L1_SEEDS = a96.REPLICATE_SEEDS
CONFIRMATION_SEEDS = a96.REPLICATE_SEEDS
CANARY_SEEDS = tuple(range(20262301, 20262321))
L3_SEEDS = succ.L3_SEEDS
L4_F2B_SEED = succ.L4_F2B_SEED

L1_BATCH_SIZE = 144
PRIMARY_BATCH_SIZE = 150


@dataclass(frozen=True)
class PostfixArm:
    arm_id: str
    stage: str
    batch_id: str
    kind: str
    metadata: dict[str, Any]
    config: dict[str, Any]


def _with_batch(arm: PostfixArm, batch_id: str) -> PostfixArm:
    return PostfixArm(arm.arm_id, arm.stage, batch_id, arm.kind, arm.metadata, arm.config)


def configure_postfix_layer1_output(
    cfg: dict[str, Any],
    arm_id: str,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    record_final_carbon_grid: bool = False,
) -> dict[str, Any]:
    out = succ._configure_layer1_output(cfg, arm_id)
    total_s = float(simulation_horizon_h * 3600.0)
    final_step = int(total_s // BIO_DT_S)
    out["total_time"] = total_s
    out["hdf5.schedule.summary"] = SUMMARY_INTERVAL_STEPS
    out["hdf5.schedule.grid"] = final_step
    species = ["oxygen"]
    if record_final_carbon_grid:
        species.append("carbon")
    out["hdf5.schedule.grid_species"] = species
    return out


def _layer1_config(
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
    config_transform: Callable[[dict[str, Any]], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    base = l1l3.base_config(stratum, regime, supply, seed)
    cfg = succ.apply_successor_mechanisms(base, c_site=c_site, theta_arrest=theta_arrest)
    if config_transform is not None:
        cfg = config_transform(cfg)
    return configure_postfix_layer1_output(
        cfg,
        arm_id,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        record_final_carbon_grid=record_final_carbon_grid,
    )


def coefficient_tag(c_site: float, theta: float) -> str:
    return f"cs{c_site:.2e}_th{theta:.3f}".replace("+", "").replace(".", "p")


def build_l1_scan_arms_core(
    *,
    c_site_grid: tuple[float, ...],
    theta_grid: tuple[float, ...],
    config_builder: Callable[..., dict[str, Any]],
    arm_prefix: str,
    batch_prefix: str,
    subset: str,
    horizon_candidates: tuple[float, ...] = HORIZON_CANDIDATES_H,
    metadata_extra: Callable[[], dict[str, Any]] | None = None,
) -> list[PostfixArm]:
    """Build 720 arms: 9 coefficient pairs x 8 extreme cells x 10 matched seeds."""
    arms: list[PostfixArm] = []
    for c_site in c_site_grid:
        for theta in theta_grid:
            for stratum in succ.L1_STRATA:
                for regime in succ.L1_REGIMES:
                    for supply in succ.L1_SUPPLIES:
                        for seed in L1_SEEDS:
                            pair = coefficient_tag(c_site, theta)
                            arm_id = (
                                f"{arm_prefix}_L1_{pair}_{stratum}_{regime}_"
                                f"s{l1l3.supply_label(supply)}_seed{seed}"
                            )
                            carbon_diag = bool(regime == "anoxic" and math.isclose(supply, 4.0))
                            cfg = config_builder(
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
                                "subset": subset,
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
                                "horizon_candidates_h": list(horizon_candidates),
                            }
                            if metadata_extra is not None:
                                metadata.update(metadata_extra())
                            arms.append(PostfixArm(
                                arm_id=arm_id,
                                stage="L1",
                                batch_id="",
                                kind="layer1",
                                metadata=metadata,
                                config=cfg,
                            ))
    if len(arms) != 720:
        raise RuntimeError(f"L1 scan construction drifted: {len(arms)} arms")
    batched: list[PostfixArm] = []
    for start in range(0, len(arms), L1_BATCH_SIZE):
        batch_no = start // L1_BATCH_SIZE + 1
        batched.extend(
            _with_batch(arm, f"{batch_prefix}_L1_B{batch_no}")
            for arm in arms[start:start + L1_BATCH_SIZE]
        )
    return batched


def build_l1_scan_arms() -> list[PostfixArm]:
    return build_l1_scan_arms_core(
        c_site_grid=tuple(succ.DEFAULT_C_SITE_GRID),
        theta_grid=tuple(succ.DEFAULT_THETA_ARREST_GRID),
        config_builder=_layer1_config,
        arm_prefix="PF",
        batch_prefix="PF",
        subset="postfix_l1_plateau_horizon_scan",
    )


def _make_confirmation_layer1_arm(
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
    simulation_horizon_h: float,
    evaluation_tier: str,
    arm_prefix: str = "PF",
    config_builder: Callable[..., dict[str, Any]] | None = None,
    metadata_extra: Callable[[], dict[str, Any]] | None = None,
) -> PostfixArm:
    prefix = f"{arm_prefix}_L2" if stage == "L2" else f"{arm_prefix}_L3"
    arm_id = (
        f"{prefix}_{subset}_{stratum}_{regime}_s{l1l3.supply_label(supply)}_seed{seed}"
    )
    builder = config_builder or _layer1_config
    cfg = builder(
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
    metadata = {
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
    }
    if metadata_extra is not None:
        metadata.update(metadata_extra())
    return PostfixArm(
        arm_id=arm_id,
        stage=stage,
        batch_id="",
        kind="layer1",
        metadata=metadata,
        config=cfg,
    )


def build_l2_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float
) -> list[PostfixArm]:
    simulation_horizon_h = evaluation_horizon_h + ROBUSTNESS_TAIL_H
    arms: list[PostfixArm] = []
    for stratum in succ.ALL_STRATA:
        for regime in succ.ALL_REGIMES:
            for supply in succ.PRIMARY_SUPPLIES:
                for seed in CONFIRMATION_SEEDS:
                    arms.append(_make_confirmation_layer1_arm(
                        stage="L2",
                        subset="primary_knots",
                        stratum=stratum,
                        regime=regime,
                        supply=supply,
                        seed=seed,
                        c_site=c_site,
                        theta_arrest=theta_arrest,
                        evaluation_horizon_h=evaluation_horizon_h,
                        simulation_horizon_h=simulation_horizon_h,
                        evaluation_tier="replicate_ensemble",
                    ))
    for supply in succ.MIDPOINT_SUPPLIES:
        arms.append(_make_confirmation_layer1_arm(
            stage="L2",
            subset="midpoints",
            stratum="ExposedProximal",
            regime="tissue_robin_healthy_dtn",
            supply=supply,
            seed=succ.L2_SEED,
            c_site=c_site,
            theta_arrest=theta_arrest,
            evaluation_horizon_h=evaluation_horizon_h,
            simulation_horizon_h=simulation_horizon_h,
            evaluation_tier="fixed_seed",
        ))
    if len(arms) != 604:
        raise RuntimeError(f"L2 confirmation construction drifted: {len(arms)} arms")
    return arms


def build_l3_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float
) -> list[PostfixArm]:
    simulation_horizon_h = evaluation_horizon_h + ROBUSTNESS_TAIL_H
    arms: list[PostfixArm] = []
    for stratum in ("Crypt", "ExposedDistal"):
        for seed in L3_SEEDS:
            arms.append(_make_confirmation_layer1_arm(
                stage="L3",
                subset="dual_stratum_stochastic_canary",
                stratum=stratum,
                regime="anoxic",
                supply=0.25,
                seed=seed,
                c_site=c_site,
                theta_arrest=theta_arrest,
                evaluation_horizon_h=evaluation_horizon_h,
                simulation_horizon_h=simulation_horizon_h,
                evaluation_tier="paired_stochastic_canary",
            ))
    return arms


def build_l4_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float,
    output_dir: Path | None = None,
) -> list[PostfixArm]:
    simulation_horizon_h = evaluation_horizon_h + ROBUSTNESS_TAIL_H
    base_arms = succ.build_l4_arms(
        c_site=c_site,
        theta_arrest=theta_arrest,
        output_dir=output_dir,
        manifest_relative_table=output_dir is not None,
    )
    arms: list[PostfixArm] = []
    for arm in base_arms:
        cfg = dict(arm.config)
        metadata = dict(arm.metadata)
        if arm.kind in {"f2b", "f2c_smoke"}:
            cfg["total_time"] = float(simulation_horizon_h * 3600.0)
        metadata["c_site"] = c_site
        metadata["theta_arrest"] = theta_arrest
        metadata["simulation_horizon_h"] = (
            simulation_horizon_h if arm.kind != "f2c_dead_key_rejection" else None
        )
        metadata["evaluation_horizon_h"] = (
            evaluation_horizon_h if arm.kind != "f2c_dead_key_rejection" else None
        )
        arms.append(PostfixArm(
            arm_id=f"PF_{arm.arm_id}",
            stage="L4",
            batch_id="",
            kind=arm.kind,
            metadata=metadata,
            config=cfg,
        ))
    return arms


def build_confirmation_arms(
    *, c_site: float, theta_arrest: float, evaluation_horizon_h: float,
    output_dir: Path | None = None,
) -> list[PostfixArm]:
    l2 = build_l2_confirmation_arms(
        c_site=c_site, theta_arrest=theta_arrest, evaluation_horizon_h=evaluation_horizon_h
    )
    rest = (
        build_l3_confirmation_arms(
            c_site=c_site, theta_arrest=theta_arrest, evaluation_horizon_h=evaluation_horizon_h
        )
        + build_l4_confirmation_arms(
            c_site=c_site, theta_arrest=theta_arrest,
            evaluation_horizon_h=evaluation_horizon_h, output_dir=output_dir,
        )
    )
    primary = [a for a in l2 if a.metadata["subset"] == "primary_knots"]
    midpoint = [a for a in l2 if a.metadata["subset"] == "midpoints"]
    batched: list[PostfixArm] = []
    for start in range(0, len(primary), PRIMARY_BATCH_SIZE):
        batch_no = start // PRIMARY_BATCH_SIZE + 1
        batched.extend(
            _with_batch(arm, f"PF_C_B{batch_no}")
            for arm in primary[start:start + PRIMARY_BATCH_SIZE]
        )
    final_batch = f"PF_C_B{len(primary) // PRIMARY_BATCH_SIZE + 1}"
    batched.extend(_with_batch(arm, final_batch) for arm in midpoint + rest)
    counts: dict[str, int] = {}
    for arm in batched:
        counts[arm.batch_id] = counts.get(arm.batch_id, 0) + 1
    too_large = {bid: n for bid, n in counts.items() if n > MAX_ARMS_PER_SUB_WAVE}
    if too_large:
        raise RuntimeError(f"confirmation batch ceiling violation: {too_large}")
    return batched


def write_arm_configs(output_dir: Path, arms: list[PostfixArm]) -> list[dict[str, Any]]:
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


def write_campaign_manifests(
    output_dir: Path,
    entries: list[dict[str, Any]],
    spec: dict[str, Any],
    *,
    schema: str,
    spec_key: str,
) -> dict[str, Any]:
    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)
    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest = {
        "schema": schema,
        "generated_utc": generated,
        spec_key: spec,
        "total_arms": len(entries),
        "batch_counts": {key: len(rows) for key, rows in sorted(batches.items())},
        "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
        "compute_profile": {"architecture": "cpu_spot", "vcpus_per_arm": 2, "memory_mib_per_arm": 3500, "timeout_s": 3600},
        "arms": entries,
    }
    write_json_file(output_dir / "manifest.json", manifest, indent=2, allow_external=True)
    for batch_id, rows in sorted(batches.items()):
        payload = {
            "schema": schema,
            "generated_utc": generated,
            "batch_id": batch_id,
            "arm_count": len(rows),
            "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
            spec_key: spec,
            "compute_profile": manifest["compute_profile"],
            "arms": rows,
        }
        write_json_file(output_dir / f"manifest_{batch_id}.json", payload, indent=2, allow_external=True)
    return manifest


def _write_manifests(output_dir: Path, entries: list[dict[str, Any]], spec: dict[str, Any]) -> dict[str, Any]:
    return write_campaign_manifests(
        output_dir,
        entries,
        spec,
        schema=POSTFIX_SCHEMA_VERSION,
        spec_key="postfix_spec",
    )



def build_canary_arms() -> list[PostfixArm]:
    """Build an operational 20-seed canary at one strict oxygenated low-supply cell."""
    arms: list[PostfixArm] = []
    for seed in CANARY_SEEDS:
        seed_tag = f"_seed{seed}"
        arm_id = f"L0CANARY_CRYPT_HEALTHY_S025{seed_tag}"
        cfg = _layer1_config(
            stratum="Crypt",
            regime="tissue_robin_healthy_dtn",
            supply=0.25,
            seed=seed,
            c_site=1.0e13,
            theta_arrest=0.030,
            arm_id=arm_id,
            evaluation_horizon_h=SCAN_EVALUATION_HORIZON_H,
            simulation_horizon_h=SCAN_SIMULATION_HORIZON_H,
            record_final_carbon_grid=True,
        )
        metadata = {
            "stage": "canary",
            "carbon_z_diagnostic": True,
            "c_site": 1.0e13,
            "theta_arrest": 0.030,
            "stratum": "Crypt",
            "regime": "tissue_robin_healthy_dtn",
            "supply_mult": 0.25,
            "seed": seed,
            "evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
            "simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
            "evaluation_tier": "replicate",
            "operational_canary": True,
        }
        arms.append(PostfixArm(arm_id, "canary", "PF_CANARY", "layer1", metadata, cfg))
    return arms


def generate_canary_manifest(output_dir: Path) -> dict[str, Any]:
    entries = write_arm_configs(output_dir, build_canary_arms())
    spec = {
        "stage": "operational_canary",
        "scan_evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
        "scan_simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
        "canary_cell": {"c_site": 1.0e13, "theta_arrest": 0.030, "stratum": "Crypt", "regime": "tissue_robin_healthy_dtn", "supply_mult": 0.25},
        "canary_seeds": list(CANARY_SEEDS),
        "canary_note": "operational validation only; these seeds are disjoint from the pre-registered L1 scientific scan",
    }
    return _write_manifests(output_dir, entries, spec)

def generate_l1_manifest(output_dir: Path) -> dict[str, Any]:
    arms = build_l1_scan_arms()
    entries = write_arm_configs(output_dir, arms)
    spec = {
        "stage": "L1_plateau_dynamics_recheck",
        "coefficient_grid": {
            "c_site": list(succ.DEFAULT_C_SITE_GRID),
            "theta_arrest": list(succ.DEFAULT_THETA_ARREST_GRID),
        },
        "matched_seeds": list(L1_SEEDS),
        "simulation_horizon_h": SCAN_SIMULATION_HORIZON_H,
        "evaluation_horizon_h": SCAN_EVALUATION_HORIZON_H,
        "terminal_window_h": TERMINAL_WINDOW_H,
        "horizon_candidates_h": list(HORIZON_CANDIDATES_H),
        "pair_gate": "80/80 hard-passing arms per pair, ensemble stationarity in all 8 cells, and positive paired lower-CI95 INV-A2 margins in all 4 contexts",
        "plateau_gate": ">=3 passing pairs and >=1 orthogonally edge-adjacent passing neighbor around the selected pair",
        "horizon_rule": "shortest candidate horizon whose ensemble stationarity passes all 8 selected-pair cells and remains passing at every later candidate horizon",
    }
    return _write_manifests(output_dir, entries, spec)


def generate_confirmation_manifest_core(
    output_dir: Path,
    *,
    c_site: float,
    theta_arrest: float,
    evaluation_horizon_h: float,
    valid_horizons: tuple[float, ...],
    build_arms: Callable[..., list[PostfixArm]],
    spec_extra: dict[str, Any],
    schema: str,
    spec_key: str,
) -> dict[str, Any]:
    if evaluation_horizon_h not in valid_horizons:
        raise ValueError(f"evaluation horizon must be one of {valid_horizons}")
    arms = build_arms(
        c_site=c_site,
        theta_arrest=theta_arrest,
        evaluation_horizon_h=evaluation_horizon_h,
        output_dir=output_dir,
    )
    entries = write_arm_configs(output_dir, arms)
    spec = {
        "selected_coefficients": {
            "mucosal_adhesion.site_density_per_m3": c_site,
            "space_limited_growth.arrest_areal_fraction": theta_arrest,
        },
        "evaluation_horizon_h": evaluation_horizon_h,
        "simulation_horizon_h": evaluation_horizon_h + ROBUSTNESS_TAIL_H,
        "terminal_window_h": TERMINAL_WINDOW_H,
        "primary_seeds": list(CONFIRMATION_SEEDS),
        "l3_seeds": list(L3_SEEDS),
        **spec_extra,
    }
    return write_campaign_manifests(output_dir, entries, spec, schema=schema, spec_key=spec_key)


def generate_confirmation_manifest(
    output_dir: Path,
    *,
    c_site: float,
    theta_arrest: float,
    evaluation_horizon_h: float,
) -> dict[str, Any]:
    return generate_confirmation_manifest_core(
        output_dir,
        c_site=c_site,
        theta_arrest=theta_arrest,
        evaluation_horizon_h=evaluation_horizon_h,
        valid_horizons=HORIZON_CANDIDATES_H,
        build_arms=build_confirmation_arms,
        spec_extra={
            "stage": "L2_L3_L4_postfix_confirmation",
            "l2_gate": "60/60 primary cells hard+ensemble stationary, 40/40 positive paired lower-CI95 INV-A2 margins, 4/4 midpoint arms and monotone bracketing",
            "l3_gate": "40/40 hard arms, ensemble stationarity, positive paired lower-CI95 ExposedDistal-Crypt margin",
            "l4_gate": "6/6 F2b live-inherit plus clean F2c smoke and rc=2 dead-key rejection",
        },
        schema=POSTFIX_SCHEMA_VERSION,
        spec_key="postfix_spec",
    )


def extract_postfix_hdf5_metrics(
    h5_path: Path,
    *,
    evaluation_horizon_h: float,
    simulation_horizon_h: float,
    include_scan_windows: bool = False,
) -> dict[str, Any]:
    return a96.extract_amended_hdf5_metrics(
        h5_path,
        evaluation_horizon_h=evaluation_horizon_h,
        simulation_horizon_h=simulation_horizon_h,
        terminal_window_h=TERMINAL_WINDOW_H,
        extra_evaluation_windows_h=HORIZON_CANDIDATES_H if include_scan_windows else (),
    )


def _k_micro(row: dict[str, Any]) -> float:
    value = (row.get("metrics") or {}).get("k_micro_per_mm2")
    return float(value) if value is not None else math.nan


def _slope(row: dict[str, Any]) -> float:
    value = (row.get("metrics") or {}).get("terminal_window_regression_slope_per_h")
    return float(value) if value is not None else math.nan


def _window_value(row: dict[str, Any], horizon_h: float, key: str) -> float:
    windows = (row.get("metrics") or {}).get("horizon_window_metrics") or {}
    value = (windows.get(f"{horizon_h:g}") or {}).get(key)
    return float(value) if value is not None else math.nan


def _cell_stats(values: list[float]) -> dict[str, Any]:
    arr = np.asarray([v for v in values if math.isfinite(float(v))], dtype=float)
    if len(arr) == 0:
        return {"n": 0, "mean": None, "sd": None, "cv": None, "estimated_n_for_ci15": None}
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    cv = sd / mean if mean > 0.0 else math.nan
    est = math.ceil((1.96 * cv / 0.15) ** 2) if math.isfinite(cv) else None
    ci = a96.mean_ci95([float(v) for v in arr])
    return {
        "n": len(arr),
        "mean": mean,
        "sd": sd,
        "cv": cv,
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "ci95": ci,
        "estimated_n_for_ci15": est,
    }


def _ensemble_from_slopes(slopes: list[float], min_replicates: int = 10) -> dict[str, Any]:
    finite = [float(s) for s in slopes if math.isfinite(float(s))]
    ci = a96.mean_ci95(finite)
    inside = bool(
        ci["n"] is not None and int(ci["n"]) >= min_replicates
        and ci["lower"] is not None and ci["upper"] is not None
        and float(ci["lower"]) >= -a96.SLOPE_BOUND_PER_H
        and float(ci["upper"]) <= a96.SLOPE_BOUND_PER_H
    )
    return {"pass": inside, "slope_mean_ci95": ci, "per_seed_slopes": finite}


def _paired_margin_report(
    crypt_rows: list[dict[str, Any]], exposed_rows: list[dict[str, Any]], expected_seeds: tuple[int, ...]
) -> dict[str, Any]:
    crypt = {int((r.get("metadata") or {})["seed"]): r for r in crypt_rows}
    exposed = {int((r.get("metadata") or {})["seed"]): r for r in exposed_rows}
    diffs: list[float] = []
    inversions: list[int] = []
    for seed in expected_seeds:
        if seed not in crypt or seed not in exposed:
            continue
        diff = _k_micro(exposed[seed]) - _k_micro(crypt[seed])
        if math.isfinite(diff):
            diffs.append(diff)
            if diff < 0.0:
                inversions.append(seed)
    ci = a96.mean_ci95(diffs)
    return {
        "pass": bool(ci["n"] == len(expected_seeds) and ci["lower"] is not None and float(ci["lower"]) > 0.0),
        "margin_mean_ci95": ci,
        "per_seed_positive": len(diffs) - len(inversions),
        "per_seed_total": len(diffs),
        "realization_level_inversion_seeds": inversions,
    }


def _measurement_complete(row: dict[str, Any]) -> bool:
    gate = row.get("gate")
    return bool(
        row.get("output_present") is True
        and row.get("job_status") == "SUCCEEDED"
        and isinstance(row.get("metrics"), dict)
        and isinstance(gate, dict)
        and gate.get("pass") is not None
    )


def plateau_pair_selection(
    pair_reports: list[dict[str, Any]],
    *,
    c_vals: list[float],
    t_vals: list[float],
    center_c_site: float,
    center_theta_arrest: float,
) -> dict[str, Any]:
    passing_coords = [
        (c_vals.index(p["c_site"]), t_vals.index(p["theta_arrest"]))
        for p in pair_reports if p["pair_pass"] and p["c_site"] in c_vals and p["theta_arrest"] in t_vals
    ]
    passing_set = set(passing_coords)

    def adj_count(coord: tuple[int, int]) -> int:
        return sum((coord[0] + dc, coord[1] + dt) in passing_set for dc, dt in ((-1, 0), (1, 0), (0, -1), (0, 1)))

    eligible = [coord for coord in passing_coords if adj_count(coord) >= 1]
    selected = None
    if eligible:
        central = (c_vals.index(center_c_site), t_vals.index(center_theta_arrest))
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
        "passing_coords": passing_coords,
        "eligible_coords": eligible,
        "selected_pair": selected,
    }


def scan_cell_report_core(
    cell_group: list[dict[str, Any]],
    *,
    stratum: str,
    regime: str,
    supply: float,
    expected_seeds: int,
    ensemble_builder: Callable[[list[float], int], dict[str, Any]],
) -> dict[str, Any]:
    ensemble = ensemble_builder([_slope(row) for row in cell_group], expected_seeds)
    hard_pass = all(bool(row.get("pass")) for row in cell_group)
    stats = _cell_stats([_k_micro(row) for row in cell_group])
    return {
        "stratum": stratum,
        "regime": regime,
        "supply_mult": supply,
        "n_rows": len(cell_group),
        "hard_per_arm_pass": hard_pass,
        "ensemble_stationarity": ensemble,
        "k_micro_stats": stats,
        "pass": bool(len(cell_group) == expected_seeds and hard_pass and ensemble["pass"]),
    }


def evaluate_l1_scan_core(
    rows: list[dict[str, Any]],
    *,
    c_vals: list[float],
    t_vals: list[float],
    center_c_site: float,
    center_theta_arrest: float,
    ensemble_builder: Callable[[list[float], int], dict[str, Any]],
    dynamic_report_builder: Callable[[list[dict[str, Any]]], list[dict[str, Any]]] | None = None,
) -> dict[str, Any]:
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
        cell_reports = [
            scan_cell_report_core(
                cell_group,
                stratum=stratum,
                regime=regime,
                supply=supply,
                expected_seeds=len(L1_SEEDS),
                ensemble_builder=ensemble_builder,
            )
            for (stratum, regime, supply), cell_group in sorted(cells.items())
        ]
        inv_reports = []
        for regime in succ.L1_REGIMES:
            for supply in succ.L1_SUPPLIES:
                crypt = [r for r in group if (r.get("metadata") or {}).get("stratum") == "Crypt"
                         and (r.get("metadata") or {}).get("regime") == regime
                         and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                exposed = [r for r in group if (r.get("metadata") or {}).get("stratum") == "ExposedDistal"
                           and (r.get("metadata") or {}).get("regime") == regime
                           and math.isclose(float((r.get("metadata") or {}).get("supply_mult")), supply)]
                report = _paired_margin_report(crypt, exposed, tuple(L1_SEEDS))
                report.update({"regime": regime, "supply_mult": supply, "exposed_stratum": "ExposedDistal"})
                inv_reports.append(report)
        dynamic_reports = dynamic_report_builder(group) if dynamic_report_builder is not None else []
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
            and (dynamic_report_builder is None or (len(dynamic_reports) == 2 and all(r["pass"] for r in dynamic_reports)))
        )
        pair_report = {
            "c_site": c_site,
            "theta_arrest": theta,
            "n_rows": len(group),
            "cells": cell_reports,
            "inv_a2": inv_reports,
            "max_abs_mean_slope_per_h": max(means) if means else None,
            "min_inv_a2_lower_margin_per_mm2": min(lower_margins) if lower_margins else None,
            "pair_pass": pair_pass,
        }
        if dynamic_report_builder is not None:
            pair_report["supply_dynamic_range"] = dynamic_reports
        pair_reports.append(pair_report)

    selection = plateau_pair_selection(
        pair_reports,
        c_vals=c_vals,
        t_vals=t_vals,
        center_c_site=center_c_site,
        center_theta_arrest=center_theta_arrest,
    )
    passing_coords = selection["passing_coords"]
    eligible = selection["eligible_coords"]
    expected_pairs = {(c, t) for c in c_vals for t in t_vals}
    measured_pairs = {(p["c_site"], p["theta_arrest"]) for p in pair_reports}
    scan_complete = bool(
        measured_pairs == expected_pairs
        and all(int(p["n_rows"]) == 720 // 9 for p in pair_reports)
        and all(_measurement_complete(row) for row in l1_rows)
    )
    plateau_pass = scan_complete and len(passing_coords) >= 3 and bool(eligible)
    selected = selection["selected_pair"] if plateau_pass else None
    return {
        "pass": plateau_pass,
        "scan_complete": scan_complete,
        "passing_pair_count": len(passing_coords),
        "selected_pair": selected,
        "pairs": pair_reports,
    }


def evaluate_l1_scan(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return evaluate_l1_scan_core(
        rows,
        c_vals=list(succ.DEFAULT_C_SITE_GRID),
        t_vals=list(succ.DEFAULT_THETA_ARREST_GRID),
        center_c_site=succ.CENTRAL_C_SITE,
        center_theta_arrest=succ.CENTRAL_THETA_ARREST,
        ensemble_builder=lambda slopes, min_replicates: _ensemble_from_slopes(
            slopes, min_replicates=min_replicates
        ),
    )


def evaluate_horizon_windows_core(
    rows: list[dict[str, Any]],
    selected_pair: dict[str, Any] | None,
    *,
    horizons_h: tuple[float, ...],
    terminal_window_h: float,
    min_replicates: int,
    ensemble_builder: Callable[[list[float], int], dict[str, Any]],
) -> dict[str, Any]:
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
    for horizon in horizons_h:
        cell_reports = []
        for stratum, regime, supply in cells:
            group = [
                r for r in selected_rows
                if str((r.get("metadata") or {})["stratum"]) == stratum
                and str((r.get("metadata") or {})["regime"]) == regime
                and math.isclose(float((r.get("metadata") or {})["supply_mult"]), supply)
            ]
            slopes = [_window_value(r, horizon, "terminal_window_regression_slope_per_h") for r in group]
            ks = [_window_value(r, horizon, "k_micro_per_mm2") for r in group]
            ensemble = ensemble_builder(slopes, min_replicates)
            cell_reports.append({
                "stratum": stratum,
                "regime": regime,
                "supply_mult": supply,
                "ensemble_stationarity": ensemble,
                "k_micro_stats": _cell_stats(ks),
                "pass": ensemble["pass"],
            })
        window_reports.append({
            "evaluation_horizon_h": horizon,
            "terminal_window_h": [horizon - terminal_window_h, horizon],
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


def evaluate_horizon_windows(rows: list[dict[str, Any]], selected_pair: dict[str, Any] | None) -> dict[str, Any]:
    return evaluate_horizon_windows_core(
        rows,
        selected_pair,
        horizons_h=tuple(HORIZON_CANDIDATES_H),
        terminal_window_h=TERMINAL_WINDOW_H,
        min_replicates=len(L1_SEEDS),
        ensemble_builder=lambda slopes, min_replicates: _ensemble_from_slopes(
            slopes, min_replicates=min_replicates
        ),
    )


def primary_cell_reports(
    primary: list[dict[str, Any]],
    *,
    expected_seeds: tuple[int, ...],
) -> list[dict[str, Any]]:
    groups: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    for row in primary:
        meta = row.get("metadata") or {}
        groups.setdefault((str(meta["stratum"]), str(meta["regime"]), float(meta["supply_mult"])), []).append(row)
    cell_reports = []
    for (stratum, regime, supply), group in sorted(groups.items()):
        ensemble = _ensemble_from_slopes([_slope(r) for r in group], min_replicates=len(expected_seeds))
        stats = _cell_stats([_k_micro(r) for r in group])
        hard = all(bool(r.get("pass")) for r in group)
        cell_reports.append({
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "n_rows": len(group),
            "hard_per_arm_pass": hard,
            "ensemble_stationarity": ensemble,
            "k_micro_stats": stats,
            "pass": bool(len(group) == len(expected_seeds) and hard and ensemble["pass"]),
        })
    return cell_reports


def l2_inv_a2_reports(primary: list[dict[str, Any]], *, seeds: tuple[int, ...]) -> list[dict[str, Any]]:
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
                report = _paired_margin_report(crypt, exposed, seeds)
                report.update({"regime": regime, "supply_mult": supply, "exposed_stratum": exposed_stratum})
                inv_reports.append(report)
    return inv_reports


def evaluate_l2_confirmation(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l2_rows = [r for r in rows if r.get("stage") == "L2"]
    primary = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "primary_knots"]
    midpoint = [r for r in l2_rows if (r.get("metadata") or {}).get("subset") == "midpoints"]
    cell_reports = primary_cell_reports(primary, expected_seeds=tuple(CONFIRMATION_SEEDS))
    inv_reports = l2_inv_a2_reports(primary, seeds=tuple(CONFIRMATION_SEEDS))
    midpoint_pass = len(midpoint) == 4 and all(bool(r.get("pass")) for r in midpoint)
    healthy_rows = [
        r for r in l2_rows
        if (r.get("metadata") or {}).get("stratum") == "ExposedProximal"
        and (r.get("metadata") or {}).get("regime") == "tissue_robin_healthy_dtn"
    ]
    means_by_supply: dict[float, list[float]] = {}
    for row in healthy_rows:
        supply = float((row.get("metadata") or {})["supply_mult"])
        means_by_supply.setdefault(supply, []).append(_k_micro(row))
    ordered = []
    for supply in sorted(means_by_supply):
        vals = [v for v in means_by_supply[supply] if math.isfinite(v)]
        ordered.append((supply, float(np.mean(vals)) if vals else math.nan))
    monotone = all(
        math.isfinite(a[1]) and math.isfinite(b[1]) and b[1] >= a[1]
        for a, b in __import__("itertools").pairwise(ordered)
    )
    complete = len(cell_reports) == 60 and len(midpoint) == 4
    return {
        "pass": bool(
            complete
            and all(c["pass"] for c in cell_reports)
            and len(inv_reports) == 40
            and all(r["pass"] for r in inv_reports)
            and midpoint_pass
            and monotone
        ),
        "complete_cell_matrix": complete,
        "cells": cell_reports,
        "inv_a2_passed": sum(1 for r in inv_reports if r["pass"]),
        "inv_a2_total": len(inv_reports),
        "inv_a2_comparisons": inv_reports,
        "midpoint_pass": midpoint_pass,
        "healthy_exposedproximal_supply_series": [{"supply_mult": s, "mean_k_micro_per_mm2": k} for s, k in ordered],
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
    }


def evaluate_confirmation_campaign_core(
    rows: list[dict[str, Any]],
    *,
    l2_evaluator: Callable[[list[dict[str, Any]]], dict[str, Any]],
) -> dict[str, Any]:
    stages: dict[str, Any] = {}
    verdicts: list[bool] = []
    if any(r.get("stage") == "L2" for r in rows):
        stages["L2"] = l2_evaluator(rows)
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


def evaluate_confirmation_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return evaluate_confirmation_campaign_core(rows, l2_evaluator=evaluate_l2_confirmation)



def evaluate_canary_core(
    rows: list[dict[str, Any]],
    *,
    expected_seeds: int,
    ensemble_builder: Callable[[list[float], int], dict[str, Any]],
) -> dict[str, Any]:
    canary = [r for r in rows if r.get("stage") == "canary"]
    slopes = [_slope(r) for r in canary]
    ensemble = ensemble_builder(slopes, expected_seeds)
    return {
        "pass": bool(len(canary) == expected_seeds and all(r.get("pass") is True for r in canary)),
        "passed": sum(1 for r in canary if r.get("pass") is True),
        "total": len(canary),
        "expected": expected_seeds,
        "ensemble_stationarity_diagnostic": ensemble,
    }


def evaluate_canary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return evaluate_canary_core(
        rows,
        expected_seeds=len(CANARY_SEEDS),
        ensemble_builder=lambda slopes, min_replicates: _ensemble_from_slopes(
            slopes, min_replicates=min_replicates
        ),
    )

def evaluate_scan_campaign_core(
    rows: list[dict[str, Any]],
    *,
    l1_evaluator: Callable[[list[dict[str, Any]]], dict[str, Any]],
    horizon_evaluator: Callable[[list[dict[str, Any]], dict[str, Any] | None], dict[str, Any]],
) -> dict[str, Any]:
    l1 = l1_evaluator(rows)
    horizon = horizon_evaluator(rows, l1.get("selected_pair"))
    return {
        "overall_pass": bool(l1["pass"] and horizon["pass"]),
        "stages": {"L1": l1, "horizon": horizon},
    }


def evaluate_scan_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return evaluate_scan_campaign_core(
        rows, l1_evaluator=evaluate_l1_scan, horizon_evaluator=evaluate_horizon_windows
    )


def manifest_generation_main(
    *,
    generate_canary: Callable[[Path], dict[str, Any]],
    generate_l1: Callable[[Path], dict[str, Any]],
    generate_confirmation: Callable[..., dict[str, Any]],
    description: str,
    argv: list[str] | None = None,
) -> int:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--mode", choices=("generate-canary-manifest", "generate-l1-manifest", "generate-confirmation-manifest"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--c-site", type=float)
    parser.add_argument("--theta-arrest", type=float)
    parser.add_argument("--evaluation-horizon-h", type=float)
    args = parser.parse_args(argv)
    if args.mode == "generate-canary-manifest":
        manifest = generate_canary(args.output_dir)
    elif args.mode == "generate-l1-manifest":
        manifest = generate_l1(args.output_dir)
    else:
        if args.c_site is None or args.theta_arrest is None or args.evaluation_horizon_h is None:
            raise ValueError("confirmation generation requires --c-site, --theta-arrest, --evaluation-horizon-h")
        manifest = generate_confirmation(
            args.output_dir,
            c_site=args.c_site,
            theta_arrest=args.theta_arrest,
            evaluation_horizon_h=args.evaluation_horizon_h,
        )
    print(json.dumps({"total_arms": manifest["total_arms"], "batch_counts": manifest["batch_counts"]}, indent=2, sort_keys=True))
    return 0


def main(argv: list[str] | None = None) -> int:
    return manifest_generation_main(
        generate_canary=generate_canary_manifest,
        generate_l1=generate_l1_manifest,
        generate_confirmation=generate_confirmation_manifest,
        description=__doc__ or "",
        argv=argv,
    )


if __name__ == "__main__":
    raise SystemExit(main())
