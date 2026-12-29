#!/usr/bin/env python3
"""Pre-registered amended Wave F2 successor verification harness.

This module implements the researcher-approved Option A+D+E amendment:
92 h equilibrium evaluation inside a 96 h confirmation run, ensemble
stationarity for replicate-tier stochastic cells, end-of-step/closure O2
criteria, and paired mean-Kmicro INV-A2 statistics.
"""
from __future__ import annotations

import hashlib
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import linregress
from scipy.stats import t as student_t

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _p in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import run_l1_l3_verification as l1l3
import run_successor_verification as succ
from gut_ibm_tools.path_utils import write_json_file, write_text_file
from wave_f2 import MAX_ARMS_PER_SUB_WAVE

AMENDED_SCHEMA_VERSION = "wave_f2_successor_amended_verification_v1"
AMENDED_COLLECTION_SCHEMA_VERSION = "wave_f2_successor_amended_collection_v1"
SELECTED_C_SITE = 1.00e13
SELECTED_THETA_ARREST = 0.030
SIMULATION_HORIZON_H = 96.0
EVALUATION_HORIZON_H = 92.0
TERMINAL_WINDOW_START_H = 86.0
ROBUSTNESS_WINDOW_START_H = 90.0
BIO_DT_S = 60.0
SIMULATION_HORIZON_S = SIMULATION_HORIZON_H * 3600.0
FINAL_GRID_STEP = int(SIMULATION_HORIZON_S // BIO_DT_S)
SUMMARY_INTERVAL_STEPS = 60
SMALL_N_THRESHOLD_CELLS = 100.0
MIN_REPLICATES = 10
SLOPE_BOUND_PER_H = 0.05
PACKING_CEILING_PER_MM2 = 65000.0
FIXED_SEED = succ.L2_SEED
REPLICATE_SEEDS = (FIXED_SEED, *range(20262201, 20262210))
L3_SEEDS = succ.L3_SEEDS

# Static replicate tier pre-registered from the PR #648 fixed-seed evidence:
# all primary cells whose measured terminal-window mean population was below
# 100 cells, plus the four marginal fixed-seed slope cells.  Union size is 11
# because Crypt/healthy/s=0.5 belongs to both classes.
SMALL_N_CRYPT_REPLICATE_CELLS = (
    ("Crypt", "anoxic", 0.25),
    ("Crypt", "anoxic", 0.5),
    ("Crypt", "tissue_robin_healthy_dtn", 0.25),
    ("Crypt", "tissue_robin_healthy_dtn", 0.5),
    ("Crypt", "tissue_robin_antibiotic_dtn", 0.25),
    ("Crypt", "tissue_robin_antibiotic_dtn", 0.5),
    ("Crypt", "tissue_robin_inflamed_dtn", 0.25),
    ("Crypt", "tissue_robin_inflamed_dtn", 0.5),
)
MARGINAL_FIXED_SEED_REPLICATE_CELLS = (
    ("Crypt", "tissue_robin_healthy_dtn", 0.5),
    ("ExposedDistal", "tissue_robin_healthy_dtn", 1.0),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 0.5),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 1.0),
)
REPLICATE_L2_CELLS = SMALL_N_CRYPT_REPLICATE_CELLS + tuple(
    cell for cell in MARGINAL_FIXED_SEED_REPLICATE_CELLS
    if cell not in SMALL_N_CRYPT_REPLICATE_CELLS
)


@dataclass(frozen=True)
class AmendedArm:
    arm_id: str
    stage: str
    batch_id: str
    kind: str
    metadata: dict[str, Any]
    config: dict[str, Any]


def _is_close(a: float, b: float) -> bool:
    return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=1e-12)


def is_replicate_l2_cell(stratum: str, regime: str, supply: float, subset: str) -> bool:
    """Return whether a breadth cell is in the pre-registered replicate tier."""
    if subset != "primary_knots":
        return False
    return any(
        stratum == s and regime == r and _is_close(supply, supply_mult)
        for s, r, supply_mult in REPLICATE_L2_CELLS
    )


def configure_amended_layer1_output(cfg: dict[str, Any], arm_id: str) -> dict[str, Any]:
    out = succ._configure_layer1_output(cfg, arm_id)
    out["total_time"] = float(SIMULATION_HORIZON_S)
    out["hdf5.schedule.summary"] = SUMMARY_INTERVAL_STEPS
    out["hdf5.schedule.grid"] = FINAL_GRID_STEP
    out["hdf5.schedule.grid_species"] = ["oxygen"]
    return out


def build_l2_amended_arms() -> list[AmendedArm]:
    arms: list[AmendedArm] = []
    for stratum in succ.ALL_STRATA:
        for regime in succ.ALL_REGIMES:
            for supply in succ.PRIMARY_SUPPLIES:
                replicate = is_replicate_l2_cell(stratum, regime, supply, "primary_knots")
                seeds = REPLICATE_SEEDS if replicate else (FIXED_SEED,)
                for seed in seeds:
                    arm_id = (
                        f"A96_L2_primary_{stratum}_{regime}_s{l1l3.supply_label(supply)}_seed{seed}"
                    )
                    base = l1l3.base_config(stratum, regime, supply, seed)
                    cfg = succ.apply_successor_mechanisms(
                        base, c_site=SELECTED_C_SITE, theta_arrest=SELECTED_THETA_ARREST
                    )
                    cfg = configure_amended_layer1_output(cfg, arm_id)
                    arms.append(AmendedArm(
                        arm_id=arm_id,
                        stage="L2",
                        batch_id="",
                        kind="layer1",
                        metadata={
                            "subset": "primary_knots",
                            "evaluation_tier": "replicate_ensemble" if replicate else "fixed_seed",
                            "c_site": SELECTED_C_SITE,
                            "theta_arrest": SELECTED_THETA_ARREST,
                            "stratum": stratum,
                            "regime": regime,
                            "supply_mult": supply,
                            "seed": seed,
                            "simulation_horizon_h": SIMULATION_HORIZON_H,
                            "evaluation_horizon_h": EVALUATION_HORIZON_H,
                        },
                        config=cfg,
                    ))
    for supply in succ.MIDPOINT_SUPPLIES:
        stratum = "ExposedProximal"
        regime = "tissue_robin_healthy_dtn"
        seed = FIXED_SEED
        arm_id = f"A96_L2_midpoint_{stratum}_{regime}_s{l1l3.supply_label(supply)}_seed{seed}"
        base = l1l3.base_config(stratum, regime, supply, seed)
        cfg = succ.apply_successor_mechanisms(
            base, c_site=SELECTED_C_SITE, theta_arrest=SELECTED_THETA_ARREST
        )
        cfg = configure_amended_layer1_output(cfg, arm_id)
        arms.append(AmendedArm(
            arm_id=arm_id,
            stage="L2",
            batch_id="",
            kind="layer1",
            metadata={
                "subset": "midpoints",
                "evaluation_tier": "fixed_seed",
                "c_site": SELECTED_C_SITE,
                "theta_arrest": SELECTED_THETA_ARREST,
                "stratum": stratum,
                "regime": regime,
                "supply_mult": supply,
                "seed": seed,
                "simulation_horizon_h": SIMULATION_HORIZON_H,
                "evaluation_horizon_h": EVALUATION_HORIZON_H,
            },
            config=cfg,
        ))
    return arms


def build_l3_amended_arms() -> list[AmendedArm]:
    arms: list[AmendedArm] = []
    for stratum in ("Crypt", "ExposedDistal"):
        for seed in L3_SEEDS:
            arm_id = f"A96_L3_{stratum}_anoxic_s0p25_seed{seed}"
            base = l1l3.base_config(stratum, "anoxic", 0.25, seed)
            cfg = succ.apply_successor_mechanisms(
                base, c_site=SELECTED_C_SITE, theta_arrest=SELECTED_THETA_ARREST
            )
            cfg = configure_amended_layer1_output(cfg, arm_id)
            arms.append(AmendedArm(
                arm_id=arm_id,
                stage="L3",
                batch_id="",
                kind="layer1",
                metadata={
                    "evaluation_tier": "paired_stochastic_canary",
                    "c_site": SELECTED_C_SITE,
                    "theta_arrest": SELECTED_THETA_ARREST,
                    "stratum": stratum,
                    "regime": "anoxic",
                    "supply_mult": 0.25,
                    "seed": seed,
                    "simulation_horizon_h": SIMULATION_HORIZON_H,
                    "evaluation_horizon_h": EVALUATION_HORIZON_H,
                },
                config=cfg,
            ))
    return arms


def build_l4_amended_arms(output_dir: Path | None = None) -> list[AmendedArm]:
    base_arms = succ.build_l4_arms(
        c_site=SELECTED_C_SITE,
        theta_arrest=SELECTED_THETA_ARREST,
        output_dir=output_dir,
        manifest_relative_table=output_dir is not None,
    )
    arms: list[AmendedArm] = []
    for arm in base_arms:
        cfg = dict(arm.config)
        metadata = dict(arm.metadata)
        if arm.kind in {"f2b", "f2c_smoke"}:
            cfg["total_time"] = float(SIMULATION_HORIZON_S)
        metadata["simulation_horizon_h"] = SIMULATION_HORIZON_H if arm.kind != "f2c_dead_key_rejection" else None
        arms.append(AmendedArm(
            arm_id=f"A96_{arm.arm_id}",
            stage="L4",
            batch_id="",
            kind=arm.kind,
            metadata=metadata,
            config=cfg,
        ))
    return arms


def build_all_amended_arms(output_dir: Path | None = None) -> list[AmendedArm]:
    """Build the complete 211-arm amended confirmation campaign.

    Deterministic batch packing: 110 replicate-tier L2 arms, 53 fixed-seed
    L2/midpoint arms, and 48 L3/L4 arms.  Every batch is below the
    150-arm submission ceiling.
    """
    l2 = build_l2_amended_arms()
    replicate = [a for a in l2 if a.metadata["evaluation_tier"] == "replicate_ensemble"]
    fixed = [a for a in l2 if a.metadata["evaluation_tier"] != "replicate_ensemble"]
    l3 = build_l3_amended_arms()
    l4 = build_l4_amended_arms(output_dir=output_dir)
    groups = [
        ("A96_B1_L2_REPLICATE", replicate[:150]),
        ("A96_B2_L2_REPLICATE_FIXED", replicate[150:] + fixed),
        ("A96_B3_L3_L4", l3 + l4),
    ]
    out: list[AmendedArm] = []
    for batch_id, group in groups:
        if len(group) > MAX_ARMS_PER_SUB_WAVE:
            raise ValueError(f"{batch_id} has {len(group)} arms above the 150-arm ceiling")
        for arm in group:
            out.append(AmendedArm(arm.arm_id, arm.stage, batch_id, arm.kind, arm.metadata, arm.config))
    return out


def write_arm_configs(output_dir: Path, arms: list[AmendedArm]) -> list[dict[str, Any]]:
    entries = []
    for arm in arms:
        text = l1l3.serialize_config(arm.config)
        rel = Path("configs") / arm.batch_id.lower() / f"{arm.arm_id}.json"
        path = output_dir / rel
        write_text_file(path, text, allow_external=True)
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


def generate_aws_batch_manifest(output_dir: Path) -> dict[str, Any]:
    arms = build_all_amended_arms(output_dir=output_dir)
    entries = write_arm_configs(output_dir, arms)
    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)
    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    amendment = {
        "simulation_horizon_h": SIMULATION_HORIZON_H,
        "evaluation_horizon_h": EVALUATION_HORIZON_H,
        "terminal_window_h": [TERMINAL_WINDOW_START_H, EVALUATION_HORIZON_H],
        "robustness_window_h": [ROBUSTNESS_WINDOW_START_H, SIMULATION_HORIZON_H],
        "slope_bound_per_h": SLOPE_BOUND_PER_H,
        "small_n_threshold_cells": SMALL_N_THRESHOLD_CELLS,
        "min_replicates": MIN_REPLICATES,
        "replicate_seeds": list(REPLICATE_SEEDS),
        "l3_seeds": list(L3_SEEDS),
        "o2_gate": "terminal end-of-step positivity + delivery_infeasible==0 + strict-zero reaction_clip + unchanged closure",
    }
    manifest = {
        "schema": AMENDED_SCHEMA_VERSION,
        "generated_utc": generated,
        "selected_coefficients": {
            "mucosal_adhesion.site_density_per_m3": SELECTED_C_SITE,
            "space_limited_growth.arrest_areal_fraction": SELECTED_THETA_ARREST,
        },
        "amendment": amendment,
        "total_arms": len(entries),
        "batch_counts": {key: len(rows) for key, rows in batches.items()},
        "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
        "compute_profile": {"architecture": "cpu_spot", "vcpus_per_arm": 2, "memory_mib_per_arm": 3500, "timeout_s": 3600},
        "arms": entries,
    }
    write_json_file(output_dir / "manifest.json", manifest, indent=2, allow_external=True)
    for batch_id, rows in sorted(batches.items()):
        payload = {
            "schema": AMENDED_SCHEMA_VERSION,
            "generated_utc": generated,
            "batch_id": batch_id,
            "arm_count": len(rows),
            "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
            "selected_coefficients": manifest["selected_coefficients"],
            "amendment": amendment,
            "compute_profile": manifest["compute_profile"],
            "arms": rows,
        }
        write_json_file(output_dir / f"manifest_{batch_id}.json", payload, indent=2, allow_external=True)
    return manifest


def _species_index(names: Any, target: str) -> int | None:
    arr = np.asarray(names)
    for idx in range(arr.shape[0]):
        raw = arr[idx]
        if isinstance(raw, np.bytes_):
            text = raw.tobytes().decode(errors="ignore")
        elif isinstance(raw, bytes):
            text = raw.decode(errors="ignore")
        elif isinstance(raw, np.ndarray):
            text = raw.tobytes().decode(errors="ignore")
        else:
            text = str(raw)
        if text.strip("\x00 ").lower() == target:
            return idx
    return None


def _decode(value: Any) -> float:
    return float(np.asarray(value).reshape(-1)[0])


def _window_metrics(times: np.ndarray, populations: np.ndarray, start_h: float, end_h: float) -> dict[str, float | int | None]:
    sel = (times >= start_h * 3600.0 - 1e-8) & (times <= end_h * 3600.0 + 1e-8) & (populations > 0)
    if int(np.sum(sel)) < 2:
        return {
            "samples": int(np.sum(sel)),
            "k_micro_cells": None,
            "k_micro_per_mm2": None,
            "terminal_window_log_slope_per_h": None,
            "terminal_window_regression_slope_per_h": None,
            "terminal_window_regression_slope_se": None,
            "terminal_window_logn_residual_rms": None,
        }
    x = times[sel] / 3600.0
    y = populations[sel].astype(float)
    logy = np.log(y)
    reg = linregress(x, logy)
    residual = logy - (reg.intercept + reg.slope * x)
    endpoint = math.log(y[-1] / y[0]) / (x[-1] - x[0]) if x[-1] > x[0] else math.nan
    k_cells = float(np.mean(y))
    return {
        "samples": int(np.sum(sel)),
        "k_micro_cells": k_cells,
        "k_micro_per_mm2": k_cells / succ.PATCH_AREA_MM2,
        "terminal_window_log_slope_per_h": float(endpoint),
        "terminal_window_regression_slope_per_h": float(reg.slope),
        "terminal_window_regression_slope_se": float(reg.stderr),
        "terminal_window_logn_residual_rms": float(np.sqrt(np.mean(residual**2))),
    }


def extract_amended_hdf5_metrics(h5_path: Path) -> dict[str, Any]:
    """Extract amended 86–92 h gate metrics and 90–96 h robustness diagnostics."""
    base = l1l3.ablation.extract_hdf5_metrics(h5_path)
    with h5py.File(h5_path, "r") as h5:
        summary = h5["summary"]
        step_names = sorted(summary.keys())
        times = []
        pops = []
        wash = []
        mus = []
        o2_rationing_min = 1.0
        for name in step_names:
            grp = summary[name]
            step_idx = int(name.split("_")[1])
            t_s = _decode(grp["time"]) if "time" in grp else step_idx * BIO_DT_S
            times.append(t_s)
            pops.append(_decode(grp["n_total"]))
            wash.append(float(np.asarray(grp["events"]["cumulative_outflow_washout"][()]).reshape(-1)[0]))
            mu = l1l3.ablation._weighted_mu(grp)
            mus.append(mu)
            flux = grp.get("nutrient_flux")
            if flux is not None and "delivery_rationing_factor_interval" in flux and "species_names" in flux:
                idx = _species_index(flux["species_names"][()], "oxygen")
                if idx is not None:
                    vals = np.asarray(flux["delivery_rationing_factor_interval"][()], dtype=float)
                    if idx < len(vals):
                        o2_rationing_min = min(o2_rationing_min, float(vals[idx]))
        times_arr = np.asarray(times, dtype=float)
        pops_arr = np.asarray(pops, dtype=float)
        gate = _window_metrics(times_arr, pops_arr, TERMINAL_WINDOW_START_H, EVALUATION_HORIZON_H)
        robust = _window_metrics(times_arr, pops_arr, ROBUSTNESS_WINDOW_START_H, SIMULATION_HORIZON_H)

        last = summary[step_names[-1]]
        flux = last.get("nutrient_flux")
        delivery: dict[str, float | int | None] = {
            "o2_delivery_infeasible_cumulative": None,
            "o2_delivery_retry_events_cumulative": None,
            "o2_delivery_reduction_cumulative": None,
            "o2_min_rationing_factor_interval": o2_rationing_min,
        }
        if flux is not None and "species_names" in flux:
            idx = _species_index(flux["species_names"][()], "oxygen")
            if idx is not None:
                for key, out_key in (
                    ("delivery_infeasible_cumulative", "o2_delivery_infeasible_cumulative"),
                    ("delivery_retry_events_cumulative", "o2_delivery_retry_events_cumulative"),
                    ("delivery_reduction_cumulative", "o2_delivery_reduction_cumulative"),
                ):
                    if key in flux:
                        vals = np.asarray(flux[key][()], dtype=float)
                        if idx < len(vals):
                            delivery[out_key] = float(vals[idx])
        chem = last.get("chem")
        negative_o2 = 0
        if chem is not None and "negative_o2_excursions_cumulative" in chem:
            negative_o2 = int(l1l3.decode_scalar(chem["negative_o2_excursions_cumulative"]))
        cumulative_immigration = int(l1l3.decode_scalar(last["events"]["cumulative_immigrations"]))
        halt_reason_code = int(l1l3.decode_scalar(last["halt_reason_code"])) if "halt_reason_code" in last else 0
        clip_ratio, strict_zero_violation = l1l3.max_clip_ratio(h5)
        grid = h5.get("grid")
        oxygen_min = None
        oxygen_negative_cells = None
        oxygen_grid_present = False
        terminal_grid_name = f"step_{FINAL_GRID_STEP:06d}"
        if grid is not None and terminal_grid_name in grid:
            terminal_grid = grid[terminal_grid_name]
            if "oxygen" in terminal_grid:
                arr = np.asarray(terminal_grid["oxygen"][()], dtype=float)
                oxygen_grid_present = True
                oxygen_min = float(np.min(arr))
                oxygen_negative_cells = int(np.sum(arr < 0.0))

    gate_prefix = {k: v for k, v in gate.items() if k != "samples"}
    robust_prefix = {
        f"robustness_{k}": v for k, v in robust.items() if k != "samples"
    }
    metrics = dict(base)
    metrics.pop("terminal_window_rel_drift", None)
    metrics.pop("stationary_positive", None)
    metrics.update(gate_prefix)
    metrics.update(robust_prefix)
    metrics.update(delivery)
    # Population flux means use the amended gate window, matching K_micro.
    gate_times = times_arr[(times_arr >= TERMINAL_WINDOW_START_H * 3600.0 - 1e-8) & (times_arr <= EVALUATION_HORIZON_H * 3600.0 + 1e-8)]
    if len(gate_times) >= 2 and metrics.get("k_micro_cells"):
        indices = np.where((times_arr >= TERMINAL_WINDOW_START_H * 3600.0 - 1e-8) & (times_arr <= EVALUATION_HORIZON_H * 3600.0 + 1e-8))[0]
        window_mus = [mus[int(i)] for i in indices if mus[int(i)] is not None]
        metrics["mu_gross_per_s"] = float(np.mean(window_mus)) if window_mus else 0.0
        dt = times_arr[indices[-1]] - times_arr[indices[0]]
        metrics["shed_rate_per_s"] = float(wash[indices[-1]] - wash[indices[0]]) / (dt * float(metrics["k_micro_cells"])) if dt > 0 else 0.0
    mu = metrics.get("mu_gross_per_s")
    shed = metrics.get("shed_rate_per_s")
    metrics.update({
        "negative_o2_excursions": negative_o2,
        "cumulative_immigrations": cumulative_immigration,
        "halt_reason_code": halt_reason_code,
        "max_clip_to_flux_ratio": clip_ratio,
        "strict_zero_clip_violation": strict_zero_violation,
        "finite_nonnegative_rates": bool(
            mu is not None and shed is not None
            and math.isfinite(float(mu)) and math.isfinite(float(shed))
            and float(mu) >= 0.0 and float(shed) >= 0.0
        ),
        "oxygen_grid_present": oxygen_grid_present,
        "terminal_o2_grid_min": oxygen_min,
        "terminal_o2_negative_cells": oxygen_negative_cells,
        "gate_window_h": [TERMINAL_WINDOW_START_H, EVALUATION_HORIZON_H],
        "gate_window_samples": gate["samples"],
        "robustness_window_samples": robust["samples"],
    })
    return metrics


def evaluate_amended_layer1_arm(metrics: dict[str, Any], *, include_slope: bool) -> dict[str, Any]:
    """Evaluate per-arm hard gates; slope is included only for fixed-seed cells."""
    reasons: list[str] = []
    if metrics.get("termination_cause") != "horizon_reached":
        reasons.append("horizon_not_reached")
    if metrics.get("final_n") is None or int(metrics["final_n"]) < 20:
        reasons.append("final_population_below_20")
    if metrics.get("k_micro_cells") is None or float(metrics["k_micro_cells"]) < 20.0:
        reasons.append("terminal_window_mean_below_20")
    if metrics.get("k_micro_per_mm2") is None or float(metrics["k_micro_per_mm2"]) >= PACKING_CEILING_PER_MM2:
        reasons.append("packing_warning_or_missing_k")
    if not metrics.get("finite_nonnegative_rates"):
        reasons.append("invalid_growth_or_shedding_statistics")
    if int(metrics.get("cumulative_immigrations", 1)) != 0:
        reasons.append("nonzero_immigration")
    if int(metrics.get("halt_reason_code", 1)) != 0:
        reasons.append("population_stop")
    if metrics.get("o2_delivery_infeasible_cumulative") is None or float(metrics["o2_delivery_infeasible_cumulative"]) != 0.0:
        reasons.append("o2_delivery_infeasible")
    if not metrics.get("oxygen_grid_present"):
        reasons.append("missing_terminal_o2_grid")
    elif metrics.get("terminal_o2_negative_cells") is None or int(metrics["terminal_o2_negative_cells"]) != 0:
        reasons.append("terminal_o2_not_positive")
    if metrics.get("strict_zero_clip_violation"):
        reasons.append("strict_zero_reaction_clip")
    if float(metrics.get("max_clip_to_flux_ratio", 1.0)) > 1.0e-4:
        reasons.append("clip_flux_above_1e_4")
    if include_slope:
        slope = metrics.get("terminal_window_regression_slope_per_h")
        if slope is None or not math.isfinite(float(slope)) or abs(float(slope)) > SLOPE_BOUND_PER_H:
            reasons.append("nonstationary_terminal_window")
    return {"pass": not reasons, "failure_reasons": reasons}


def mean_ci95(values: list[float]) -> dict[str, float | int | None]:
    arr = np.asarray([v for v in values if v is not None and math.isfinite(float(v))], dtype=float)
    if len(arr) == 0:
        return {"n": 0, "mean": None, "ci95_half_width": None, "lower": None, "upper": None, "sd": None}
    mean = float(np.mean(arr))
    if len(arr) == 1:
        return {"n": 1, "mean": mean, "ci95_half_width": 0.0, "lower": mean, "upper": mean, "sd": 0.0}
    sd = float(np.std(arr, ddof=1))
    half = float(student_t.ppf(0.975, len(arr) - 1) * sd / math.sqrt(len(arr)))
    return {"n": len(arr), "mean": mean, "ci95_half_width": half, "lower": mean - half, "upper": mean + half, "sd": sd}


def evaluate_ensemble_slopes(rows: list[dict[str, Any]]) -> dict[str, Any]:
    slopes = []
    for row in rows:
        metrics = row.get("metrics") or {}
        slope = metrics.get("terminal_window_regression_slope_per_h")
        if slope is not None and math.isfinite(float(slope)):
            slopes.append(float(slope))
    ci = mean_ci95(slopes)
    inside = bool(
        ci["n"] is not None and int(ci["n"]) >= MIN_REPLICATES
        and ci["lower"] is not None and ci["upper"] is not None
        and float(ci["lower"]) >= -SLOPE_BOUND_PER_H
        and float(ci["upper"]) <= SLOPE_BOUND_PER_H
    )
    return {
        "pass": inside,
        "slope_mean_ci95": ci,
        "per_seed_slopes": slopes,
        "per_seed_within_tolerance": sum(1 for s in slopes if abs(s) <= SLOPE_BOUND_PER_H),
        "per_seed_min": min(slopes) if slopes else None,
        "per_seed_max": max(slopes) if slopes else None,
    }


def _group_key(row: dict[str, Any]) -> tuple[str, str, float, str]:
    m = row.get("metadata") or {}
    return (str(m["stratum"]), str(m["regime"]), float(m["supply_mult"]), str(m["subset"]))


def evaluate_l2_amended(rows: list[dict[str, Any]]) -> dict[str, Any]:
    groups: dict[tuple[str, str, float, str], list[dict[str, Any]]] = {}
    for row in rows:
        if row.get("stage") == "L2":
            groups.setdefault(_group_key(row), []).append(row)
    cell_reports = []
    all_pass = True
    for key, group in sorted(groups.items()):
        stratum, regime, supply, subset = key
        replicate = is_replicate_l2_cell(stratum, regime, supply, subset)
        hard_pass = all(bool(row.get("pass")) for row in group)
        report: dict[str, Any] = {
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "subset": subset,
            "evaluation_tier": "replicate_ensemble" if replicate else "fixed_seed",
            "n_rows": len(group),
            "hard_per_arm_pass": hard_pass,
        }
        if replicate:
            ensemble = evaluate_ensemble_slopes(group)
            report["ensemble_stationarity"] = ensemble
            cell_pass = bool(hard_pass and len(group) >= MIN_REPLICATES and ensemble["pass"])
        else:
            slope_passes = []
            for row in group:
                slope = (row.get("metrics") or {}).get("terminal_window_regression_slope_per_h")
                slope_passes.append(slope is not None and math.isfinite(float(slope)) and abs(float(slope)) <= SLOPE_BOUND_PER_H)
            report["fixed_seed_slope_pass_count"] = sum(slope_passes)
            cell_pass = bool(hard_pass and len(group) == 1 and all(slope_passes))
        report["pass"] = cell_pass
        all_pass = all_pass and cell_pass
        cell_reports.append(report)

    expected_primary = 3 * 4 * 5
    expected_midpoints = 4
    primary_count = sum(1 for r in cell_reports if r["subset"] == "primary_knots")
    midpoint_count = sum(1 for r in cell_reports if r["subset"] == "midpoints")
    complete = primary_count == expected_primary and midpoint_count == expected_midpoints

    inv_reports = []
    inv_pass_count = 0
    inv_total = 0
    primary_rows = [
        r for r in rows
        if r.get("stage") == "L2"
        and (r.get("metadata") or {}).get("subset") == "primary_knots"
        and int((r.get("metadata") or {}).get("seed", -1)) == FIXED_SEED
    ]
    for regime in succ.ALL_REGIMES:
        for supply in succ.PRIMARY_SUPPLIES:
            crypt_group = [r for r in primary_rows if (r.get("metadata") or {}).get("stratum") == "Crypt" and (r.get("metadata") or {}).get("regime") == regime and _is_close((r.get("metadata") or {}).get("supply_mult"), supply)]
            crypt_k = [float((r.get("metrics") or {}).get("k_micro_per_mm2")) for r in crypt_group if (r.get("metrics") or {}).get("k_micro_per_mm2") is not None]
            crypt_mean = float(np.mean(crypt_k)) if crypt_k else math.nan
            for exposed in ("ExposedProximal", "ExposedDistal"):
                inv_total += 1
                exp_group = [r for r in primary_rows if (r.get("metadata") or {}).get("stratum") == exposed and (r.get("metadata") or {}).get("regime") == regime and _is_close((r.get("metadata") or {}).get("supply_mult"), supply)]
                exp_k = [float((r.get("metrics") or {}).get("k_micro_per_mm2")) for r in exp_group if (r.get("metrics") or {}).get("k_micro_per_mm2") is not None]
                exp_mean = float(np.mean(exp_k)) if exp_k else math.nan
                passed = bool(math.isfinite(crypt_mean) and math.isfinite(exp_mean) and exp_mean >= crypt_mean)
                inv_pass_count += int(passed)
                inv_reports.append({
                    "oxygen_regime": regime,
                    "supply_mult": supply,
                    "exposed_stratum": exposed,
                    "crypt_mean_k_micro_per_mm2": crypt_mean,
                    "exposed_mean_k_micro_per_mm2": exp_mean,
                    "margin_per_mm2": exp_mean - crypt_mean if math.isfinite(crypt_mean) and math.isfinite(exp_mean) else None,
                    "pass": passed,
                })
    return {
        "pass": bool(complete and all_pass and inv_total == 40 and inv_pass_count == 40),
        "complete_cell_matrix": complete,
        "all_cells_pass": all_pass,
        "cells": cell_reports,
        "inv_a2_passed": inv_pass_count,
        "inv_a2_total": inv_total,
        "inv_a2_comparisons": inv_reports,
    }


def evaluate_l3_amended(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l3_rows = [r for r in rows if r.get("stage") == "L3"]
    by_stratum: dict[str, dict[int, dict[str, Any]]] = {"Crypt": {}, "ExposedDistal": {}}
    for row in l3_rows:
        m = row.get("metadata") or {}
        stratum = str(m.get("stratum"))
        if stratum in by_stratum:
            by_stratum[stratum][int(m["seed"])] = row
    strata: dict[str, Any] = {}
    hard_all = bool(l3_rows) and all(bool(r.get("pass")) for r in l3_rows)
    for stratum, seed_map in by_stratum.items():
        group = [seed_map[seed] for seed in sorted(seed_map)]
        ensemble = evaluate_ensemble_slopes(group)
        ks = [float((r.get("metrics") or {}).get("k_micro_per_mm2")) for r in group if (r.get("metrics") or {}).get("k_micro_per_mm2") is not None]
        kstats = mean_ci95(ks)
        mean_k = kstats["mean"]
        cv = (float(kstats["sd"]) / float(mean_k)) if mean_k and float(mean_k) > 0 and kstats["sd"] is not None else None
        strata[stratum] = {
            "n": len(group),
            "hard_per_arm_pass": all(bool(r.get("pass")) for r in group),
            "ensemble_stationarity": ensemble,
            "k_micro_mean_ci95": kstats,
            "k_micro_cv": cv,
        }
    differences = []
    per_seed_positive = 0
    inversion_seeds = []
    for seed in L3_SEEDS:
        crypt = by_stratum["Crypt"].get(seed)
        exposed = by_stratum["ExposedDistal"].get(seed)
        if crypt is None or exposed is None:
            continue
        kc = (crypt.get("metrics") or {}).get("k_micro_per_mm2")
        ke = (exposed.get("metrics") or {}).get("k_micro_per_mm2")
        if kc is None or ke is None:
            continue
        diff = float(ke) - float(kc)
        differences.append(diff)
        if diff >= 0.0:
            per_seed_positive += 1
        else:
            inversion_seeds.append(seed)
    margin_ci = mean_ci95(differences)
    inv_pass = bool(
        margin_ci["n"] == len(L3_SEEDS)
        and margin_ci["lower"] is not None
        and float(margin_ci["lower"]) > 0.0
    )
    stationarity_pass = all(strata[s]["ensemble_stationarity"]["pass"] for s in strata)
    return {
        "pass": bool(hard_all and len(l3_rows) == 40 and stationarity_pass and inv_pass),
        "hard_per_arm_pass": hard_all,
        "strata": strata,
        "paired_inv_a2": {
            "pass": inv_pass,
            "margin_mean_ci95": margin_ci,
            "per_seed_positive": per_seed_positive,
            "per_seed_total": len(differences),
            "per_seed_pass_rate": per_seed_positive / len(differences) if differences else None,
            "realization_level_inversion_seeds": inversion_seeds,
        },
    }


def evaluate_amended_campaign(rows: list[dict[str, Any]]) -> dict[str, Any]:
    stages: dict[str, Any] = {}
    verdicts = []
    l2_rows = [r for r in rows if r.get("stage") == "L2"]
    if l2_rows:
        stages["L2"] = evaluate_l2_amended(rows)
        verdicts.append(bool(stages["L2"]["pass"]))
    l3_rows = [r for r in rows if r.get("stage") == "L3"]
    if l3_rows:
        stages["L3"] = evaluate_l3_amended(rows)
        verdicts.append(bool(stages["L3"]["pass"]))
    l4_rows = [r for r in rows if r.get("stage") == "L4"]
    if l4_rows:
        stages["L4"] = {
            "pass": len(l4_rows) == 8 and all(bool(r.get("pass")) for r in l4_rows),
            "passed": sum(1 for r in l4_rows if r.get("pass")),
            "total": len(l4_rows),
        }
        verdicts.append(bool(stages["L4"]["pass"]))
    required_stages = {"L2", "L3", "L4"}
    complete_evidence = required_stages.issubset(stages)
    return {
        "overall_pass": bool(complete_evidence and verdicts and all(verdicts)),
        "complete_evidence": complete_evidence,
        "required_stages": sorted(required_stages),
        "stages": stages,
    }


def main(argv: list[str] | None = None) -> int:
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("generate-aws-manifest",), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = generate_aws_batch_manifest(args.output_dir)
    print(json.dumps({
        "total_arms": manifest["total_arms"],
        "batch_counts": manifest["batch_counts"],
        "schema": manifest["schema"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
