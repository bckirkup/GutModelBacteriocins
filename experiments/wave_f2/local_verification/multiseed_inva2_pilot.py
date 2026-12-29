#!/usr/bin/env python3
"""Pre-registered multi-seed INV-A2, high-supply CV, and Crypt seed-locking diagnostic pilot.

Generates, validates, and collects a focused AWS CPU-Spot pilot for the selected
Wave F2 successor coefficients (c_site=1.0e13, theta_arrest=0.030). The historical
execution SHA 19568a0d diagnostic rows remain immutable archival evidence:

1. Multi-seed INV-A2 & high-supply CV matrix:
   - 3 strata (Crypt, ExposedProximal, ExposedDistal)
   - 2 representative oxygen regimes (tissue_robin_healthy_dtn, tissue_robin_inflamed_dtn)
   - 4 supply multipliers (0.5, 1.0, 2.0, 4.0)
   - 10 matched seeds (20262001, 20262201..20262209) -> 240 cell-seed evaluations
   - Legacy amended96 rows are not reused by default: they were produced by the
     exact-reversal diagnostic build and their committed config hashes predate the
     amended loader/builder contract.
2. Spatial agent-snapshot diagnostics (8 arms, hdf5.schedule.agents=360 every 6 h):
   - Contrasting low vs mid vs high Crypt and ExposedDistal seeds at s=0.5.
3. Config-only mechanistic ablations (12 arms, 4 contrasting Crypt/healthy/s=0.5 seeds):
   - no_crypt_refuge: crypts_enabled=False
   - exposed_carbon: carbon_z_gradient=False + lumen_top_carbon_robin=True
   - zslab_above_crypt: initial_population.placement="z_slab", z_min=12e-6, z_max=30e-6
"""
from __future__ import annotations

import argparse
import copy
import gzip
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import t as student_t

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
from gut_ibm_tools.path_utils import (
    validate_input_path,
    write_json_file,
    write_text_file,
)
from wave_f2 import MAX_ARMS_PER_SUB_WAVE

PILOT_COLLECTION_SCHEMA_VERSION = "wave_f2_multiseed_inva2_pilot_collection_v1"
MANIFEST_FILENAME = "manifest.json"
PILOT_STRATA = ("Crypt", "ExposedProximal", "ExposedDistal")
PILOT_REGIMES = ("tissue_robin_healthy_dtn", "tissue_robin_inflamed_dtn")
PILOT_SUPPLIES = (0.5, 1.0, 2.0, 4.0)
PILOT_SEEDS = a96.REPLICATE_SEEDS

DIAG_SNAPSHOT_SPECS = (
    ("Crypt", "tissue_robin_healthy_dtn", 0.5, 20262202, "crypt_low"),
    ("Crypt", "tissue_robin_healthy_dtn", 0.5, 20262001, "crypt_low"),
    ("Crypt", "tissue_robin_healthy_dtn", 0.5, 20262206, "crypt_mid"),
    ("Crypt", "tissue_robin_healthy_dtn", 0.5, 20262207, "crypt_high"),
    ("Crypt", "tissue_robin_healthy_dtn", 0.5, 20262208, "crypt_high"),
    ("Crypt", "tissue_robin_inflamed_dtn", 0.5, 20262207, "crypt_inflamed_high"),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 0.5, 20262202, "expd_inflamed_low"),
    ("ExposedDistal", "tissue_robin_inflamed_dtn", 0.5, 20262208, "expd_inflamed_high"),
)

ABLATION_SEEDS = (20262202, 20262001, 20262207, 20262208)
ABLATION_MODES = ("no_crypt_refuge", "exposed_carbon", "zslab_above_crypt")

DEFAULT_AMENDED96_LAUNCH_RECORD = (
    LOCAL_VERIF_DIR / "ledgers" / "successor" / "amended96_launch_record.json"
)
DEFAULT_AMENDED96_COLLECTION_LEDGER = (
    LOCAL_VERIF_DIR / "ledgers" / "successor" / "amended96_collection_ledger.json"
)


@dataclass(frozen=True)
class PilotArm:
    arm_id: str
    stage: str
    batch_id: str
    kind: str
    metadata: dict[str, Any]
    config: dict[str, Any]


def _amended96_arm_id(stratum: str, regime: str, supply: float, seed: int) -> str:
    return (
        f"A96_L2_primary_{stratum}_{regime}_"
        f"s{l1l3.supply_label(supply)}_seed{seed}"
    )


def _pilot_arm_id(stratum: str, regime: str, supply: float, seed: int) -> str:
    return (
        f"P_INVA2_{stratum}_{regime}_"
        f"s{l1l3.supply_label(supply)}_seed{seed}"
    )


def load_amended96_config_hashes(launch_record_path: Path) -> dict[str, str]:
    record = json.loads(validate_input_path(launch_record_path).read_text(encoding="utf-8"))
    hashes: dict[str, str] = {}
    for job in record.get("array_jobs", []):
        hashes.update(job.get("arm_config_sha256", {}))
    return hashes


def load_amended96_rows_by_arm_id(
    collection_ledger_path: Path,
) -> tuple[dict[str, dict[str, Any]], dict[str, str]]:
    ledger = json.loads(validate_input_path(collection_ledger_path).read_text(encoding="utf-8"))
    rows = {row["arm_id"]: row for row in ledger.get("rows", [])}
    provenance = {
        "execution_sha": str(ledger.get("execution_sha", "")),
        "candidate_image": str(ledger.get("candidate_image", "")),
    }
    return rows, provenance


def verify_reused_provenance_match(
    launch: dict[str, Any], a96_provenance: dict[str, str]
) -> None:
    """Fail closed if a pilot launch mixes a different build/image with reused amended96 rows."""
    for field in ("execution_sha", "candidate_image"):
        launch_val = str(launch.get(field, ""))
        reused_val = str(a96_provenance.get(field, ""))
        if not launch_val or not reused_val or launch_val != reused_val:
            raise ValueError(
                f"Cannot reuse amended96 rows across mismatched {field}: "
                f"launch={launch_val!r} != amended96={reused_val!r}"
            )


def _make_standard_layer1_config(
    stratum: str, regime: str, supply: float, seed: int, arm_id: str
) -> dict[str, Any]:
    base = l1l3.base_config(stratum, regime, supply, seed)
    cfg = succ.apply_successor_mechanisms(
        base, c_site=a96.SELECTED_C_SITE, theta_arrest=a96.SELECTED_THETA_ARREST
    )
    return a96.configure_amended_layer1_output(cfg, arm_id)


def _apply_ablation(cfg: dict[str, Any], mode: str, supply: float) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    if mode == "no_crypt_refuge":
        out["crypts_enabled"] = False
    elif mode == "exposed_carbon":
        out["carbon_z_gradient"] = False
        out["mucus_dualzone.lumen_top_carbon_robin"] = True
        out["mucus_dualzone.lumen_top_carbon_conc_mol_m3"] = 5.0e-3 * float(supply)
    elif mode == "zslab_above_crypt":
        out["initial_population.placement"] = "z_slab"
        out["initial_population.z_min"] = 12.0e-6
        out["initial_population.z_max"] = 30.0e-6
    else:
        raise ValueError(f"Unknown ablation mode: {mode!r}")
    succ.validate_layer1_mechanism_pairing(out, context=f"ablation:{mode}")
    succ.validate_successor_physics_config(out, context=f"ablation:{mode}")
    return out


def _build_matrix_arms(
    a96_hashes: dict[str, str],
) -> tuple[list[PilotArm], list[PilotArm], list[dict[str, Any]]]:
    reused_arms: list[dict[str, Any]] = []
    healthy_arms: list[PilotArm] = []
    inflamed_arms: list[PilotArm] = []
    combos = (
        (stratum, regime, supply, seed)
        for stratum in PILOT_STRATA
        for regime in PILOT_REGIMES
        for supply in PILOT_SUPPLIES
        for seed in PILOT_SEEDS
    )
    for stratum, regime, supply, seed in combos:
        a96_id = _amended96_arm_id(stratum, regime, supply, seed)
        if a96_id in a96_hashes:
            repro_cfg = _make_standard_layer1_config(stratum, regime, supply, seed, a96_id)
            repro_sha = hashlib.sha256(
                l1l3.serialize_config(repro_cfg).encode("utf-8")
            ).hexdigest()
            if repro_sha != a96_hashes[a96_id]:
                raise ValueError(
                    f"Config SHA-256 mismatch for reused arm {a96_id}: "
                    f"recomputed {repro_sha} != committed {a96_hashes[a96_id]}"
                )
            reused_arms.append(
                {
                    "amended96_arm_id": a96_id,
                    "stratum": stratum,
                    "regime": regime,
                    "supply_mult": supply,
                    "seed": seed,
                    "config_sha256": repro_sha,
                }
            )
            continue
        arm_id = _pilot_arm_id(stratum, regime, supply, seed)
        cfg = _make_standard_layer1_config(stratum, regime, supply, seed, arm_id)
        is_healthy = regime == "tissue_robin_healthy_dtn"
        arm = PilotArm(
            arm_id=arm_id,
            stage="PILOT_INVA2_CV",
            batch_id="P1_INVA2_HEALTHY" if is_healthy else "P2_INVA2_INFLAMED_DIAG",
            kind="layer1",
            metadata={
                "subset": "multiseed_inva2_cv",
                "c_site": a96.SELECTED_C_SITE,
                "theta_arrest": a96.SELECTED_THETA_ARREST,
                "stratum": stratum,
                "regime": regime,
                "supply_mult": supply,
                "seed": seed,
                "simulation_horizon_h": a96.SIMULATION_HORIZON_H,
                "evaluation_horizon_h": a96.EVALUATION_HORIZON_H,
            },
            config=cfg,
        )
        (healthy_arms if is_healthy else inflamed_arms).append(arm)
    return healthy_arms, inflamed_arms, reused_arms


def _build_snapshot_arms() -> list[PilotArm]:
    diag_arms: list[PilotArm] = []
    for stratum, regime, supply, seed, role in DIAG_SNAPSHOT_SPECS:
        arm_id = (
            f"P_DIAG_SNAP_{role}_{stratum}_{regime}_"
            f"s{l1l3.supply_label(supply)}_seed{seed}"
        )
        cfg = _make_standard_layer1_config(stratum, regime, supply, seed, arm_id)
        cfg["hdf5.schedule.agents"] = 360  # every 6 h (0..96 h)
        diag_arms.append(
            PilotArm(
                arm_id=arm_id,
                stage="PILOT_DIAG_SNAPSHOT",
                batch_id="P2_INVA2_INFLAMED_DIAG",
                kind="layer1",
                metadata={
                    "subset": "diag_agent_snapshot",
                    "role": role,
                    "stratum": stratum,
                    "regime": regime,
                    "supply_mult": supply,
                    "seed": seed,
                    "agent_snapshot_interval_steps": 360,
                    "simulation_horizon_h": a96.SIMULATION_HORIZON_H,
                    "evaluation_horizon_h": a96.EVALUATION_HORIZON_H,
                },
                config=cfg,
            )
        )
    return diag_arms


def _build_ablation_arms() -> list[PilotArm]:
    ablation_arms: list[PilotArm] = []
    stratum = "Crypt"
    regime = "tissue_robin_healthy_dtn"
    supply = 0.5
    for mode in ABLATION_MODES:
        for seed in ABLATION_SEEDS:
            arm_id = f"P_DIAG_ABL_{mode}_Crypt_healthy_s0p5_seed{seed}"
            cfg = _make_standard_layer1_config(stratum, regime, supply, seed, arm_id)
            cfg = _apply_ablation(cfg, mode, supply)
            cfg["hdf5.schedule.agents"] = 720  # every 12 h
            ablation_arms.append(
                PilotArm(
                    arm_id=arm_id,
                    stage="PILOT_DIAG_ABLATION",
                    batch_id="P2_INVA2_INFLAMED_DIAG",
                    kind="layer1",
                    metadata={
                        "subset": "diag_ablation",
                        "ablation_mode": mode,
                        "stratum": stratum,
                        "regime": regime,
                        "supply_mult": supply,
                        "seed": seed,
                        "agent_snapshot_interval_steps": 720,
                        "simulation_horizon_h": a96.SIMULATION_HORIZON_H,
                        "evaluation_horizon_h": a96.EVALUATION_HORIZON_H,
                    },
                    config=cfg,
                )
            )
    return ablation_arms


def build_pilot_arms(
    *,
    amended96_launch_record: Path = DEFAULT_AMENDED96_LAUNCH_RECORD,
    allow_legacy_amended96_reuse: bool = False,
) -> tuple[list[PilotArm], list[dict[str, Any]]]:
    """Build pilot arms, optionally reusing exact-hash amended96 rows.

    Legacy reuse is opt-in because the committed amended96 rows predate both the
    unconditional motility correction and the amended loader/builder contract.
    """
    a96_hashes = (
        load_amended96_config_hashes(amended96_launch_record)
        if allow_legacy_amended96_reuse
        else {}
    )
    healthy_arms, inflamed_arms, reused_arms = _build_matrix_arms(a96_hashes)
    diag_arms = _build_snapshot_arms()
    ablation_arms = _build_ablation_arms()

    b1 = healthy_arms
    b2 = inflamed_arms + diag_arms + ablation_arms
    for bid, group in (("P1_INVA2_HEALTHY", b1), ("P2_INVA2_INFLAMED_DIAG", b2)):
        if len(group) > MAX_ARMS_PER_SUB_WAVE:
            raise ValueError(
                f"Batch {bid} has {len(group)} arms exceeding {MAX_ARMS_PER_SUB_WAVE}"
            )
    return b1 + b2, reused_arms


def generate_pilot_manifest(
    output_dir: Path,
    *,
    amended96_launch_record: Path = DEFAULT_AMENDED96_LAUNCH_RECORD,
) -> dict[str, Any]:
    arms, reused_arms = build_pilot_arms(amended96_launch_record=amended96_launch_record)
    entries: list[dict[str, Any]] = []
    for arm in arms:
        text = l1l3.serialize_config(arm.config)
        rel = Path("configs") / arm.batch_id.lower() / f"{arm.arm_id}.json"
        write_text_file(output_dir / rel, text, allow_external=True)
        entries.append(
            {
                "arm_id": arm.arm_id,
                "stage": arm.stage,
                "batch_id": arm.batch_id,
                "kind": arm.kind,
                "relative_config_path": str(rel),
                "config_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
                "metadata": arm.metadata,
            }
        )

    batches: dict[str, list[dict[str, Any]]] = {}
    for entry in entries:
        batches.setdefault(entry["batch_id"], []).append(entry)

    generated = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    pilot_spec = {
        "strata": list(PILOT_STRATA),
        "regimes": list(PILOT_REGIMES),
        "supplies": list(PILOT_SUPPLIES),
        "matched_seeds": list(PILOT_SEEDS),
        "total_matrix_cell_seeds": len(PILOT_STRATA) * len(PILOT_REGIMES) * len(PILOT_SUPPLIES) * len(PILOT_SEEDS),
        "reused_amended96_arms": len(reused_arms),
        "new_matrix_arms": sum(1 for e in entries if e["stage"] == "PILOT_INVA2_CV"),
        "diag_snapshot_arms": sum(1 for e in entries if e["stage"] == "PILOT_DIAG_SNAPSHOT"),
        "diag_ablation_arms": sum(1 for e in entries if e["stage"] == "PILOT_DIAG_ABLATION"),
        "simulation_horizon_h": a96.SIMULATION_HORIZON_H,
        "evaluation_horizon_h": a96.EVALUATION_HORIZON_H,
        "terminal_window_h": [a96.TERMINAL_WINDOW_START_H, a96.EVALUATION_HORIZON_H],
    }

    manifest = {
        "schema": a96.AMENDED_SCHEMA_VERSION,
        "pilot_id": "wave_f2_multiseed_inva2_cv_diag_pilot_v1",
        "generated_utc": generated,
        "selected_coefficients": {
            "mucosal_adhesion.site_density_per_m3": a96.SELECTED_C_SITE,
            "space_limited_growth.arrest_areal_fraction": a96.SELECTED_THETA_ARREST,
        },
        "pilot_spec": pilot_spec,
        "total_arms": len(entries),
        "batch_counts": {k: len(v) for k, v in sorted(batches.items())},
        "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
        "compute_profile": {
            "architecture": "cpu_spot",
            "vcpus_per_arm": 2,
            "memory_mib_per_arm": 3500,
            "timeout_s": 3600,
        },
        "reused_amended96_arms": reused_arms,
        "arms": entries,
    }
    write_json_file(output_dir / MANIFEST_FILENAME, manifest, indent=2, allow_external=True)
    for batch_id, rows in sorted(batches.items()):
        payload = {
            "schema": a96.AMENDED_SCHEMA_VERSION,
            "pilot_id": manifest["pilot_id"],
            "generated_utc": generated,
            "batch_id": batch_id,
            "arm_count": len(rows),
            "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
            "selected_coefficients": manifest["selected_coefficients"],
            "pilot_spec": pilot_spec,
            "compute_profile": manifest["compute_profile"],
            "arms": rows,
        }
        write_json_file(
            output_dir / f"manifest_{batch_id}.json", payload, indent=2, allow_external=True
        )
    return manifest


def validate_manifest_dir(manifest_dir: Path) -> dict[str, Any]:
    """Verify every config file exists and matches its recorded SHA-256 hash."""
    manifest = json.loads(
        validate_input_path(manifest_dir / MANIFEST_FILENAME).read_text(encoding="utf-8")
    )
    checked = 0
    for arm in manifest["arms"]:
        cfg_path = manifest_dir / arm["relative_config_path"]
        raw = validate_input_path(cfg_path).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest != arm["config_sha256"]:
            raise ValueError(
                f"Hash mismatch for {arm['arm_id']}: {digest} != {arm['config_sha256']}"
            )
        cfg = json.loads(raw.decode("utf-8"))
        succ.validate_layer1_mechanism_pairing(cfg, context=arm["arm_id"])
        succ.validate_successor_physics_config(cfg, context=arm["arm_id"])
        checked += 1
    for batch_id, count in manifest["batch_counts"].items():
        if count > MAX_ARMS_PER_SUB_WAVE:
            raise ValueError(f"Batch {batch_id} count {count} > {MAX_ARMS_PER_SUB_WAVE}")
        b_manifest = json.loads(
            validate_input_path(manifest_dir / f"manifest_{batch_id}.json").read_text(
                encoding="utf-8"
            )
        )
        if len(b_manifest["arms"]) != count:
            raise ValueError(f"Batch {batch_id} arm count mismatch")
    return {
        "validated_arms": checked,
        "reused_amended96_arms": len(manifest.get("reused_amended96_arms", [])),
        "batch_counts": manifest["batch_counts"],
    }


def compute_cell_stats(values: list[float]) -> dict[str, Any]:
    arr = np.asarray(values, dtype=float)
    n = int(arr.size)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    cv = float(sd / mean) if mean > 0.0 else float("nan")
    t_crit = float(student_t.ppf(0.975, df=n - 1)) if n > 1 else float("nan")
    ci95_rel_hw_pct = (
        float(100.0 * t_crit * sd / (math.sqrt(n) * mean))
        if n > 1 and mean > 0.0
        else float("nan")
    )
    # Normal-approx seeds required for CI95 half-width <= 15% (z=1.96)
    req_n_ci15 = math.ceil((1.96 * cv / 0.15) ** 2) if math.isfinite(cv) else None
    return {
        "n": n,
        "mean": round(mean, 3),
        "sd": round(sd, 3),
        "cv": round(cv, 4) if math.isfinite(cv) else None,
        "min": round(float(np.min(arr)), 3),
        "median": round(float(np.median(arr)), 3),
        "max": round(float(np.max(arr)), 3),
        "ci95_rel_half_width_pct": (
            round(ci95_rel_hw_pct, 2) if math.isfinite(ci95_rel_hw_pct) else None
        ),
        "estimated_n_for_ci15": req_n_ci15,
    }


def _extract_snapshot_positions(group: h5py.Group) -> np.ndarray | None:
    if "x" in group and "y" in group and "z" in group:
        return np.column_stack(
            [
                np.asarray(group["x"], dtype=float),
                np.asarray(group["y"], dtype=float),
                np.asarray(group["z"], dtype=float),
            ]
        )
    if "pos" in group:
        return np.asarray(group["pos"], dtype=float)
    return None


def _summarize_dir_z(
    group: h5py.Group, n: int
) -> tuple[float | None, float | None, float | None, int | None]:
    if "motility_dir_z" not in group:
        return None, None, None, None
    dir_z_abs = np.abs(np.asarray(group["motility_dir_z"], dtype=float))
    if dir_z_abs.size == 0:
        return None, None, None, None
    u_dz, c_dz = np.unique(np.round(dir_z_abs, 5), return_counts=True)
    best_i = int(np.argmax(c_dz))
    return (
        round(float(np.min(dir_z_abs)), 5),
        float(u_dz[best_i]),
        round(float(c_dz[best_i]) / float(n), 4),
        int(u_dz.size),
    )


def _summarize_single_snapshot(group: h5py.Group, step: int, hour: float) -> dict[str, Any] | None:
    pos = _extract_snapshot_positions(group)
    if pos is None:
        return None
    n = int(pos.shape[0])
    if n == 0:
        return {"step": step, "hour": hour, "n": 0}
    z_um = pos[:, 2] * 1.0e6
    in_crypt = (
        np.asarray(group["in_crypt"], dtype=bool)
        if "in_crypt" in group
        else np.zeros(n, dtype=bool)
    )
    attached = (
        np.asarray(group["mucosal_attached"], dtype=bool)
        if "mucosal_attached" in group
        else np.zeros(n, dtype=bool)
    )
    min_dz, dom_dz, dom_share, unique_dz = _summarize_dir_z(group, n)
    xy_std = math.sqrt(float(np.var(pos[:, 0] * 1e6)) + float(np.var(pos[:, 1] * 1e6)))
    return {
        "step": step,
        "hour": hour,
        "n": n,
        "n_in_crypt": int(np.sum(in_crypt)),
        "n_attached": int(np.sum(attached)),
        "n_free_noncrypt": int(np.sum((~in_crypt) & (~attached))),
        "n_z_lt_10um": int(np.sum(z_um < 10.0)),
        "n_z_10_30um": int(np.sum((z_um >= 10.0) & (z_um < 30.0))),
        "n_z_ge_30um": int(np.sum(z_um >= 30.0)),
        "z_min_um": round(float(np.min(z_um)), 3),
        "z_median_um": round(float(np.median(z_um)), 3),
        "z_max_um": round(float(np.max(z_um)), 3),
        "min_abs_dir_z": min_dz,
        "dominant_abs_dir_z": dom_dz,
        "dominant_abs_dir_z_share": dom_share,
        "unique_abs_dir_z_count": unique_dz,
        "xy_std_um": round(float(xy_std), 2),
    }


def summarize_agent_snapshots(h5_path: Path) -> list[dict[str, Any]]:
    """Extract spatial z-profile, crypt occupancy, and attachment summary per agent snapshot."""
    snapshots: list[dict[str, Any]] = []
    with h5py.File(h5_path, "r") as f:
        if "agents" not in f:
            return snapshots
        ag_group = f["agents"]
        for step_key in sorted(ag_group.keys()):
            step = int(step_key.replace("step_", ""))
            summary = _summarize_single_snapshot(ag_group[step_key], step, round(step / 60.0, 2))
            if summary is not None:
                snapshots.append(summary)
    return snapshots


def _grade_single_inva2_pair(
    regime: str,
    supply: float,
    exposed: str,
    crypt_map: dict[int, float],
    exp_map: dict[int, float],
) -> dict[str, Any]:
    diffs = [exp_map[s] - crypt_map[s] for s in PILOT_SEEDS]
    crypt_mean = float(np.mean([crypt_map[s] for s in PILOT_SEEDS]))
    exp_mean = float(np.mean([exp_map[s] for s in PILOT_SEEDS]))
    return {
        "regime": regime,
        "supply_mult": supply,
        "exposed_stratum": exposed,
        "n_matched_seeds": len(PILOT_SEEDS),
        "crypt_mean_k": round(crypt_mean, 3),
        "exposed_mean_k": round(exp_mean, 3),
        "paired_mean_diff": round(exp_mean - crypt_mean, 3),
        "paired_min_diff": round(float(min(diffs)), 3),
        "paired_max_diff": round(float(max(diffs)), 3),
        "n_negative_pairs": sum(1 for d in diffs if d < 0.0),
        "multiseed_mean_pass": exp_mean >= crypt_mean,
    }


def grade_multiseed_inva2(
    cell_seed_k: dict[tuple[str, str, float], dict[int, float]],
) -> dict[str, Any]:
    """Compute per-cell stats and paired multi-seed INV-A2 across all strata/regimes/supplies."""
    cell_stats: dict[str, dict[str, Any]] = {}
    for stratum, regime, supply in (
        (st, rg, sp)
        for st in PILOT_STRATA
        for rg in PILOT_REGIMES
        for sp in PILOT_SUPPLIES
    ):
        seed_map = cell_seed_k.get((stratum, regime, supply), {})
        missing = [s for s in PILOT_SEEDS if s not in seed_map]
        if missing:
            raise ValueError(
                f"Incomplete pilot cell ({stratum}, {regime}, s={supply}): "
                f"missing {len(missing)}/{len(PILOT_SEEDS)} matched seeds ({missing})"
            )
        vals = [seed_map[s] for s in PILOT_SEEDS]
        cell_stats[f"{stratum}|{regime}|s{l1l3.supply_label(supply)}"] = compute_cell_stats(vals)

    inv_a2_pairs = [
        _grade_single_inva2_pair(
            regime,
            supply,
            exposed,
            cell_seed_k[("Crypt", regime, supply)],
            cell_seed_k[(exposed, regime, supply)],
        )
        for regime in PILOT_REGIMES
        for supply in PILOT_SUPPLIES
        for exposed in ("ExposedProximal", "ExposedDistal")
    ]
    n_pass = sum(1 for p in inv_a2_pairs if p["multiseed_mean_pass"])
    return {
        "cell_stats": cell_stats,
        "inv_a2_pairs": inv_a2_pairs,
        "inv_a2_passed_count": n_pass,
        "inv_a2_total_count": len(inv_a2_pairs),
        "inv_a2_all_pass": n_pass == len(inv_a2_pairs),
    }


def _parse_s3_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://"):
        raise ValueError(f"Expected s3:// URI, got {uri!r}")
    bucket, _, key = uri[5:].partition("/")
    return bucket, key


def _collect_single_arm(
    *,
    s3_client: Any,
    expected_bucket_owner: str,
    tmp_dir: Path,
    idx: int,
    arm_id: str,
    out_prefix: str,
    arm_entry: dict[str, Any],
) -> tuple[dict[str, Any], list[dict[str, Any]] | None]:
    uri = f"{out_prefix}/{idx}/output.h5.gz"
    bucket, s3_key = _parse_s3_uri(uri)
    gz_path = tmp_dir / f"arm_{idx:04d}.h5.gz"
    h5_path = tmp_dir / f"arm_{idx:04d}.h5"
    try:
        s3_client.download_file(
            bucket,
            s3_key,
            str(gz_path),
            ExtraArgs={"ExpectedBucketOwner": expected_bucket_owner},
        )
        with gzip.open(gz_path, "rb") as src, h5_path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        metrics = a96.extract_amended_hdf5_metrics(h5_path)
        snaps = (
            summarize_agent_snapshots(h5_path)
            if arm_entry["stage"] in ("PILOT_DIAG_SNAPSHOT", "PILOT_DIAG_ABLATION")
            else None
        )
    finally:
        gz_path.unlink(missing_ok=True)
        h5_path.unlink(missing_ok=True)
    row_record = {
        "arm_id": arm_id,
        "stage": arm_entry["stage"],
        "batch_id": arm_entry["batch_id"],
        "output_uri": uri,
        "metadata": arm_entry["metadata"],
        "metrics": metrics,
    }
    return row_record, snaps


def collect_pilot_results(
    *,
    launch_record_path: Path,
    manifest_dir: Path,
    output_ledger_path: Path,
    amended96_collection_ledger: Path = DEFAULT_AMENDED96_COLLECTION_LEDGER,
) -> dict[str, Any]:
    import boto3

    launch = json.loads(validate_input_path(launch_record_path).read_text(encoding="utf-8"))
    manifest = json.loads(
        validate_input_path(manifest_dir / MANIFEST_FILENAME).read_text(encoding="utf-8")
    )
    a96_rows, a96_provenance = load_amended96_rows_by_arm_id(amended96_collection_ledger)
    if manifest.get("reused_amended96_arms"):
        verify_reused_provenance_match(launch, a96_provenance)

    region = os.environ.get("AWS_DEFAULT_REGION") or os.environ.get("AWS_REGION")
    s3 = boto3.client("s3", region_name=region)
    expected_owner = (
        os.environ.get("AWS_ACCOUNT_ID")
        or boto3.client("sts", region_name=region).get_caller_identity()["Account"]
    )

    arm_meta_by_id = {a["arm_id"]: a for a in manifest["arms"]}
    new_rows: list[dict[str, Any]] = []
    cell_seed_k: dict[tuple[str, str, float], dict[int, float]] = {}
    snapshot_summaries: dict[str, list[dict[str, Any]]] = {}
    ablation_rows: list[dict[str, Any]] = []

    for reused in manifest["reused_amended96_arms"]:
        a96_id = reused["amended96_arm_id"]
        if a96_id not in a96_rows:
            raise KeyError(f"Reused arm {a96_id} missing from {amended96_collection_ledger}")
        k_val = float(a96_rows[a96_id]["metrics"]["k_micro_per_mm2"])
        key = (reused["stratum"], reused["regime"], float(reused["supply_mult"]))
        cell_seed_k.setdefault(key, {})[int(reused["seed"])] = k_val

    with tempfile.TemporaryDirectory(prefix="pilot_collect_") as tmp_dir_str:
        tmp_dir = Path(tmp_dir_str)
        for job in launch["array_jobs"]:
            out_prefix = job["output_prefix"].rstrip("/")
            for idx, arm_id in enumerate(job["arm_ids"]):
                arm_entry = arm_meta_by_id[arm_id]
                meta = arm_entry["metadata"]
                row_record, snaps = _collect_single_arm(
                    s3_client=s3,
                    expected_bucket_owner=expected_owner,
                    tmp_dir=tmp_dir,
                    idx=idx,
                    arm_id=arm_id,
                    out_prefix=out_prefix,
                    arm_entry=arm_entry,
                )
                metrics = row_record["metrics"]
                if arm_entry["stage"] == "PILOT_INVA2_CV":
                    key = (meta["stratum"], meta["regime"], float(meta["supply_mult"]))
                    cell_seed_k.setdefault(key, {})[int(meta["seed"])] = float(
                        metrics["k_micro_per_mm2"]
                    )
                elif arm_entry["stage"] == "PILOT_DIAG_SNAPSHOT" and snaps is not None:
                    snapshot_summaries[arm_id] = snaps
                elif arm_entry["stage"] == "PILOT_DIAG_ABLATION":
                    ablation_rows.append(
                        {
                            "arm_id": arm_id,
                            "ablation_mode": meta["ablation_mode"],
                            "seed": int(meta["seed"]),
                            "k_micro_per_mm2": float(metrics["k_micro_per_mm2"]),
                            "final_n": int(metrics["final_n"]),
                            "slope_per_h": metrics.get("terminal_window_log_slope_per_h"),
                            "final_snapshot": snaps[-1] if snaps else None,
                            "t0_snapshot": snaps[0] if snaps else None,
                        }
                    )
                new_rows.append(row_record)

    grading = grade_multiseed_inva2(cell_seed_k)
    ledger = {
        "schema_version": PILOT_COLLECTION_SCHEMA_VERSION,
        "collected_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "launch_id": launch["launch_id"],
        "execution_sha": launch["execution_sha"],
        "candidate_image": launch["candidate_image"],
        "reused_amended96_arm_count": len(manifest["reused_amended96_arms"]),
        "new_arm_count": len(new_rows),
        "grading": grading,
        "ablation_rows": ablation_rows,
        "snapshot_summaries": snapshot_summaries,
        "rows": new_rows,
    }
    write_json_file(output_ledger_path, ledger, indent=2, allow_external=True)
    return ledger


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_gen = sub.add_parser("generate-manifest")
    p_gen.add_argument("--output-dir", required=True, type=Path)

    p_val = sub.add_parser("validate-manifest")
    p_val.add_argument("--manifest-dir", required=True, type=Path)

    p_col = sub.add_parser("collect")
    p_col.add_argument("--launch-record", required=True, type=Path)
    p_col.add_argument("--manifest-dir", required=True, type=Path)
    p_col.add_argument("--output-ledger", required=True, type=Path)

    args = parser.parse_args(argv)
    if args.cmd == "generate-manifest":
        m = generate_pilot_manifest(args.output_dir)
        print(
            json.dumps(
                {
                    "total_new_arms": m["total_arms"],
                    "reused_amended96_arms": len(m["reused_amended96_arms"]),
                    "batch_counts": m["batch_counts"],
                },
                indent=2,
            )
        )
        return 0
    if args.cmd == "validate-manifest":
        res = validate_manifest_dir(args.manifest_dir)
        print(json.dumps(res, indent=2))
        return 0
    if args.cmd == "collect":
        ledger = collect_pilot_results(
            launch_record_path=args.launch_record,
            manifest_dir=args.manifest_dir,
            output_ledger_path=args.output_ledger,
        )
        print(
            json.dumps(
                {
                    "new_arm_count": ledger["new_arm_count"],
                    "reused_amended96_arm_count": ledger["reused_amended96_arm_count"],
                    "inv_a2_passed": ledger["grading"]["inv_a2_passed_count"],
                    "inv_a2_total": ledger["grading"]["inv_a2_total_count"],
                },
                indent=2,
            )
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
