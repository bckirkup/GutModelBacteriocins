#!/usr/bin/env python3
"""L1-L4 Successor Physics Verification Harness & AWS CPU-Spot Manifest Generator.

Implements the 248-arm verification campaign defined in
``experiments/wave_f2/rfc/PATCHTABLE_V2_SUCCESSOR_PHYSICS_RFC.md`` (Section 6):

  - L1  (72 arms): 3x3 grid (c_site x theta_arrest) x 2 strata (Crypt, ExposedDistal)
                   x 2 supply extremes (0.25, 4.0) x 2 oxygen regimes (anoxic,
                   tissue_robin_healthy_dtn) x 1 seed (20262001), 24 h.
                   All s=4.0/anoxic arms record a single t=24 h z-resolved carbon
                   grid snapshot (hdf5.schedule.grid=1440) to separate geometric
                   crowding arrest from carbon-diffusion limitation.
  - L2  (64 arms): Selected (c_site, theta_arrest) across 3 strata x 4 Stage-0 DtN
                   oxygen regimes x 5 primary knots {0.25, 0.5, 1.0, 2.0, 4.0} (60)
                   + 4 midpoint knots {0.35, 0.71, 1.41, 2.83} on
                   ExposedProximal/tissue_robin_healthy_dtn (4), 24 h.
  - L2a (64 arms): 8 OFAT structural/kinetic sensitivity tails
                   (k_on in {3, 12} h^-1, k_off in {0.05, 0.20} h^-1, R_2D in
                   {5, 10} um, slab_height in {10, 30} um) x 8 corner cells, 24 h.
  - L3  (40 arms): Dual-stratum low-supply stochastic persistence & INV-A2 canary:
                   20 paired seeds (20262101..20262120) on ExposedDistal/anoxic/s=0.25 +
                   20 paired seeds (20262101..20262120) on Crypt/anoxic/s=0.25, 24 h.
  - L4   (8 arms): 6 F2b SPAT microscopy conditions (live_physics_mode="inherit",
                   seed 20262501) + 2 F2c pure-tabulated smoke/dead-key rejection
                   arms (confirming rc=2 on explicit-false successor keys).

AWS CPU-Spot Batch Partitioning (every batch strictly <= 150 arms):
  - Batch B1 (L1):      72 arms  -> evaluate grid, select winning (c_site, theta_arrest)
  - Batch B2 (L2+L2a): 128 arms  -> full breadth, midpoints, and 8 OFAT tails
  - Batch B3 (L3+L4):   48 arms  -> 20+20 stochastic canaries + F2b/F2c parity
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import hashlib
import json
import math
import subprocess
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

import run_l1_l3_verification as l1l3
from gut_ibm_tools.path_utils import (
    write_json_file,
    write_text_file,
)
from wave_f2 import MAX_ARMS_PER_SUB_WAVE
from wave_f2.configs import (
    TUnitPatchInjection,
    build_f2b_spat_microscopy_configs,
    build_f2c_b4_v2_paired_configs,
    validate_layer1_mechanism_pairing,
    validate_successor_physics_config,
)

SCHEMA_VERSION = "wave_f2_successor_verification_v1"
PATCH_AREA_MM2 = 0.09
PACKING_CEILING_PER_MM2 = 65000.0
STATIONARY_SLOPE_PER_H = 0.05
HORIZON_S = 86400.0
BIO_DT_S = 60.0
SUMMARY_INTERVAL_STEPS = 60  # hourly
FINAL_GRID_STEP = int(HORIZON_S // BIO_DT_S)  # 1440 -> t = 24 h

# RFC Section 2 & Section 6.1 parameter specification
DEFAULT_C_SITE_GRID: tuple[float, ...] = (1.00e13, 1.35e13, 1.70e13)
DEFAULT_THETA_ARREST_GRID: tuple[float, ...] = (0.030, 0.045, 0.060)
CENTRAL_C_SITE: float = 1.35e13
CENTRAL_THETA_ARREST: float = 0.045
CENTRAL_K_ON_PER_S: float = 6.0 / 3600.0      # 1.6667e-3 s^-1
CENTRAL_K_OFF_PER_S: float = 0.10 / 3600.0    # 2.7778e-5 s^-1
CENTRAL_PROBE_RADIUS_M: float = 8.0e-6
CENTRAL_SLAB_HEIGHT_M: float = 0.0

L1_SEED = 20262001
L2_SEED = 20262001
L2A_SEED = 20262001
L3_SEEDS: tuple[int, ...] = tuple(range(20262101, 20262121))  # 20 paired seeds
L3_EXPOSED_SEEDS: tuple[int, ...] = L3_SEEDS
L3_CRYPT_SEEDS: tuple[int, ...] = L3_SEEDS
L4_F2B_SEED = 20262501
L4_F2C_SMOKE_S = 3600.0

L1_STRATA: tuple[str, ...] = ("Crypt", "ExposedDistal")
L1_REGIMES: tuple[str, ...] = ("anoxic", "tissue_robin_healthy_dtn")
L1_SUPPLIES: tuple[float, ...] = (0.25, 4.0)
ALL_STRATA: tuple[str, ...] = ("Crypt", "ExposedProximal", "ExposedDistal")
ALL_REGIMES: tuple[str, ...] = (
    "anoxic",
    "tissue_robin_healthy_dtn",
    "tissue_robin_antibiotic_dtn",
    "tissue_robin_inflamed_dtn",
)
PRIMARY_SUPPLIES: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0, 4.0)
MIDPOINT_SUPPLIES: tuple[float, ...] = (0.35, 0.71, 1.41, 2.83)


@dataclass(frozen=True)
class OFATTail:
    tail_id: str
    k_on_per_s: float = CENTRAL_K_ON_PER_S
    k_off_per_s: float = CENTRAL_K_OFF_PER_S
    probe_radius_m: float = CENTRAL_PROBE_RADIUS_M
    slab_height_m: float = CENTRAL_SLAB_HEIGHT_M


L2A_OFAT_TAILS: tuple[OFATTail, ...] = (
    OFATTail("kon_3perh", k_on_per_s=3.0 / 3600.0),
    OFATTail("kon_12perh", k_on_per_s=12.0 / 3600.0),
    OFATTail("koff_0p05perh", k_off_per_s=0.05 / 3600.0),
    OFATTail("koff_0p20perh", k_off_per_s=0.20 / 3600.0),
    OFATTail("r2d_5um", probe_radius_m=5.0e-6),
    OFATTail("r2d_10um", probe_radius_m=10.0e-6),
    OFATTail("slab_10um", slab_height_m=10.0e-6),
    OFATTail("slab_30um", slab_height_m=30.0e-6),
)


@dataclass(frozen=True)
class SuccessorArmSpec:
    arm_id: str
    stage: str
    batch_id: str
    kind: str  # "layer1", "f2b", "f2c_smoke", "f2c_dead_key_rejection"
    metadata: dict[str, Any]
    config: dict[str, Any]


def _fmt_c_site(val: float) -> str:
    return f"{val:.2e}".replace("+", "").replace(".", "p")


def _fmt_theta(val: float) -> str:
    return f"{val:.3f}".replace(".", "p")


def apply_successor_mechanisms(
    cfg: dict[str, Any],
    *,
    c_site: float,
    theta_arrest: float,
    k_on_per_s: float = CENTRAL_K_ON_PER_S,
    k_off_per_s: float = CENTRAL_K_OFF_PER_S,
    probe_radius_m: float = CENTRAL_PROBE_RADIUS_M,
    slab_height_m: float = CENTRAL_SLAB_HEIGHT_M,
    binding_zone_mode: str = "inner_mucus",
    binding_zone_depth_m: float = 0.0,
) -> dict[str, Any]:
    """Attach successor Layer-1 mechanisms (mucosal_adhesion + projected_2d) to a config."""
    out = copy.deepcopy(cfg)
    for key in list(out):
        if key == "mucosal_retention" or key.startswith("mucosal_retention."):
            del out[key]
    out.update(
        {
            "mucosal_adhesion.enabled": True,
            "mucosal_adhesion.site_density_per_m3": float(c_site),
            "mucosal_adhesion.k_on_per_s": float(k_on_per_s),
            "mucosal_adhesion.k_off_per_s": float(k_off_per_s),
            "mucosal_adhesion.binding_zone_mode": binding_zone_mode,
            "mucosal_adhesion.binding_zone_depth_m": float(binding_zone_depth_m),
            "space_limited_growth.enabled": True,
            "space_limited_growth.mode": "projected_2d",
            "space_limited_growth.probe_radius_m": float(probe_radius_m),
            "space_limited_growth.arrest_areal_fraction": float(theta_arrest),
            "space_limited_growth.slab_height_m": float(slab_height_m),
        }
    )
    validate_layer1_mechanism_pairing(out, context="apply_successor_mechanisms")
    validate_successor_physics_config(out, context="apply_successor_mechanisms")
    return out


def _configure_layer1_output(
    cfg: dict[str, Any],
    arm_id: str,
    *,
    record_final_carbon_grid: bool = False,
) -> dict[str, Any]:
    out = l1l3.configure_output(cfg, arm_id)
    if record_final_carbon_grid:
        out["hdf5.schedule.grid"] = FINAL_GRID_STEP
        out["hdf5.schedule.grid_species"] = ["carbon"]
    return out


def build_l1_arms() -> list[SuccessorArmSpec]:
    """Build the 72 L1 grid arms (3x3 x 2 strata x 2 supply x 2 oxygen)."""
    arms: list[SuccessorArmSpec] = []
    for c_site in DEFAULT_C_SITE_GRID:
        for theta in DEFAULT_THETA_ARREST_GRID:
            for stratum in L1_STRATA:
                for regime in L1_REGIMES:
                    for supply in L1_SUPPLIES:
                        arm_id = (
                            f"L1_cs{_fmt_c_site(c_site)}_th{_fmt_theta(theta)}_"
                            f"{stratum}_{regime}_s{l1l3.supply_label(supply)}"
                        )
                        base = l1l3.base_config(stratum, regime, supply, L1_SEED)
                        cfg = apply_successor_mechanisms(
                            base, c_site=c_site, theta_arrest=theta
                        )
                        carbon_diag = bool(regime == "anoxic" and math.isclose(supply, 4.0))
                        cfg = _configure_layer1_output(
                            cfg, arm_id, record_final_carbon_grid=carbon_diag
                        )
                        arms.append(
                            SuccessorArmSpec(
                                arm_id=arm_id,
                                stage="L1",
                                batch_id="B1_L1_grid",
                                kind="layer1",
                                metadata={
                                    "c_site": c_site,
                                    "theta_arrest": theta,
                                    "stratum": stratum,
                                    "regime": regime,
                                    "supply_mult": supply,
                                    "seed": L1_SEED,
                                    "carbon_z_diagnostic": carbon_diag,
                                },
                                config=cfg,
                            )
                        )
    return arms


def build_l2_arms(
    *, c_site: float = CENTRAL_C_SITE, theta_arrest: float = CENTRAL_THETA_ARREST
) -> list[SuccessorArmSpec]:
    """Build the 64 L2 breadth & midpoint arms (60 primary + 4 midpoints)."""
    arms: list[SuccessorArmSpec] = []
    for stratum in ALL_STRATA:
        for regime in ALL_REGIMES:
            for supply in PRIMARY_SUPPLIES:
                arm_id = (
                    f"L2_primary_{stratum}_{regime}_s{l1l3.supply_label(supply)}"
                )
                base = l1l3.base_config(stratum, regime, supply, L2_SEED)
                cfg = apply_successor_mechanisms(
                    base, c_site=c_site, theta_arrest=theta_arrest
                )
                cfg = _configure_layer1_output(cfg, arm_id)
                arms.append(
                    SuccessorArmSpec(
                        arm_id=arm_id,
                        stage="L2",
                        batch_id="B2_L2_L2a",
                        kind="layer1",
                        metadata={
                            "subset": "primary_knots",
                            "c_site": c_site,
                            "theta_arrest": theta_arrest,
                            "stratum": stratum,
                            "regime": regime,
                            "supply_mult": supply,
                            "seed": L2_SEED,
                        },
                        config=cfg,
                    )
                )
    for supply in MIDPOINT_SUPPLIES:
        stratum = "ExposedProximal"
        regime = "tissue_robin_healthy_dtn"
        arm_id = f"L2_midpoint_{stratum}_{regime}_s{l1l3.supply_label(supply)}"
        base = l1l3.base_config(stratum, regime, supply, L2_SEED)
        cfg = apply_successor_mechanisms(
            base, c_site=c_site, theta_arrest=theta_arrest
        )
        cfg = _configure_layer1_output(cfg, arm_id)
        arms.append(
            SuccessorArmSpec(
                arm_id=arm_id,
                stage="L2",
                batch_id="B2_L2_L2a",
                kind="layer1",
                metadata={
                    "subset": "midpoints",
                    "c_site": c_site,
                    "theta_arrest": theta_arrest,
                    "stratum": stratum,
                    "regime": regime,
                    "supply_mult": supply,
                    "seed": L2_SEED,
                },
                config=cfg,
            )
        )
    return arms


def build_l2a_arms(
    *, c_site: float = CENTRAL_C_SITE, theta_arrest: float = CENTRAL_THETA_ARREST
) -> list[SuccessorArmSpec]:
    """Build the 64 L2a OFAT sensitivity tail arms (8 tails x 8 corner cells)."""
    arms: list[SuccessorArmSpec] = []
    for tail in L2A_OFAT_TAILS:
        for stratum in L1_STRATA:
            for regime in L1_REGIMES:
                for supply in L1_SUPPLIES:
                    arm_id = (
                        f"L2a_{tail.tail_id}_{stratum}_{regime}_"
                        f"s{l1l3.supply_label(supply)}"
                    )
                    base = l1l3.base_config(stratum, regime, supply, L2A_SEED)
                    cfg = apply_successor_mechanisms(
                        base,
                        c_site=c_site,
                        theta_arrest=theta_arrest,
                        k_on_per_s=tail.k_on_per_s,
                        k_off_per_s=tail.k_off_per_s,
                        probe_radius_m=tail.probe_radius_m,
                        slab_height_m=tail.slab_height_m,
                    )
                    cfg = _configure_layer1_output(cfg, arm_id)
                    arms.append(
                        SuccessorArmSpec(
                            arm_id=arm_id,
                            stage="L2a",
                            batch_id="B2_L2_L2a",
                            kind="layer1",
                            metadata={
                                "tail_id": tail.tail_id,
                                "c_site": c_site,
                                "theta_arrest": theta_arrest,
                                "k_on_per_s": tail.k_on_per_s,
                                "k_off_per_s": tail.k_off_per_s,
                                "probe_radius_m": tail.probe_radius_m,
                                "slab_height_m": tail.slab_height_m,
                                "stratum": stratum,
                                "regime": regime,
                                "supply_mult": supply,
                                "seed": L2A_SEED,
                            },
                            config=cfg,
                        )
                    )
    return arms


def build_l3_arms(
    *, c_site: float = CENTRAL_C_SITE, theta_arrest: float = CENTRAL_THETA_ARREST
) -> list[SuccessorArmSpec]:
    """Build the 40 L3 dual-stratum low-supply stochastic canary arms (20 + 20)."""
    arms: list[SuccessorArmSpec] = []
    stratum_seed_pairs = (
        ("ExposedDistal", L3_EXPOSED_SEEDS),
        ("Crypt", L3_CRYPT_SEEDS),
    )
    for stratum, seeds in stratum_seed_pairs:
        for seed in seeds:
            arm_id = f"L3_{stratum}_anoxic_s0p25_seed{seed}"
            base = l1l3.base_config(stratum, "anoxic", 0.25, seed)
            cfg = apply_successor_mechanisms(
                base, c_site=c_site, theta_arrest=theta_arrest
            )
            cfg = _configure_layer1_output(cfg, arm_id)
            arms.append(
                SuccessorArmSpec(
                    arm_id=arm_id,
                    stage="L3",
                    batch_id="B3_L3_L4",
                    kind="layer1",
                    metadata={
                        "c_site": c_site,
                        "theta_arrest": theta_arrest,
                        "stratum": stratum,
                        "regime": "anoxic",
                        "supply_mult": 0.25,
                        "seed": seed,
                    },
                    config=cfg,
                )
            )
    return arms


def build_l4_arms(
    *,
    c_site: float = CENTRAL_C_SITE,
    theta_arrest: float = CENTRAL_THETA_ARREST,
    reference_table: Path | None = None,
) -> list[SuccessorArmSpec]:
    """Build the 8 L4 parity arms (6 F2b live-inherit + 2 F2c smoke/rejection)."""
    arms: list[SuccessorArmSpec] = []
    f2b_all = build_f2b_spat_microscopy_configs()
    f2b_selected = [a for a in f2b_all if a.seed == L4_F2B_SEED]
    if len(f2b_selected) != 6:
        raise RuntimeError(f"expected 6 F2b arms for seed {L4_F2B_SEED}, got {len(f2b_selected)}")
    for arm in f2b_selected:
        cfg = apply_successor_mechanisms(
            arm.config, c_site=c_site, theta_arrest=theta_arrest
        )
        cfg["total_time"] = HORIZON_S
        arm_id = f"L4_f2b_{arm.arm_id}"
        arms.append(
            SuccessorArmSpec(
                arm_id=arm_id,
                stage="L4",
                batch_id="B3_L3_L4",
                kind="f2b",
                metadata={
                    "condition_id": arm.metadata.get("condition_id", arm.arm_id),
                    "seed": arm.seed,
                    "c_site": c_site,
                    "theta_arrest": theta_arrest,
                    "expected_crypt_z_bind_m": 30.0e-6,
                    "expected_exposed_z_bind_m": 100.0e-6,
                },
                config=cfg,
            )
        )

    ref_table_path = (
        reference_table
        if reference_table is not None
        else REPO_ROOT / "tests/fixtures/patch_table_v2_reference.json"
    )
    if ref_table_path.exists():
        ref_sha = hashlib.sha256(ref_table_path.read_bytes()).hexdigest()
    else:
        ref_sha = "0" * 64
    injection = TUnitPatchInjection(
        value_mol_m3=3.0e-8,
        source_status="PENDING_POST_TRACK_D_RECALIBRATION",
        schema_v2_status="PENDING_POST_TRACK_D_RECALIBRATION",
        source_path=str(ref_table_path),
        source_sha256=ref_sha,
    )
    f2c_all = build_f2c_b4_v2_paired_configs(
        patch_table_v2_path=str(ref_table_path),
        t_unit_injection=injection,
    )
    # 1 clean F2c producer smoke arm + 1 F2c dead-key explicit-false rejection arm = 2 arms
    producer_arm = next(
        a for a in f2c_all if a.metadata.get("treatment") == "cole2_producer"
    )
    smoke_cfg = copy.deepcopy(producer_arm.config)
    smoke_cfg["total_time"] = L4_F2C_SMOKE_S
    arms.append(
        SuccessorArmSpec(
            arm_id="L4_f2c_pure_tabulated_smoke",
            stage="L4",
            batch_id="B3_L3_L4",
            kind="f2c_smoke",
            metadata={"arm_name": "cole2_producer", "expect_returncode": 0},
            config=smoke_cfg,
        )
    )
    reject_cfg = copy.deepcopy(smoke_cfg)
    reject_cfg.update(
        {
            "mucosal_adhesion.enabled": False,
            "mucosal_adhesion.site_density_per_m3": 0.0,
            "mucosal_adhesion.k_on_per_s": 0.0,
            "mucosal_adhesion.k_off_per_s": 0.0,
            "mucosal_adhesion.binding_zone_mode": "inner_mucus",
            "mucosal_adhesion.binding_zone_depth_m": 0.0,
            "mucosal_retention.enabled": False,
            "space_limited_growth.enabled": False,
            "space_limited_growth.mode": "projected_2d",
            "space_limited_growth.probe_radius_m": 0.0,
            "space_limited_growth.arrest_areal_fraction": 0.0,
            "space_limited_growth.slab_height_m": 0.0,
        }
    )
    arms.append(
        SuccessorArmSpec(
            arm_id="L4_f2c_dead_key_rejection",
            stage="L4",
            batch_id="B3_L3_L4",
            kind="f2c_dead_key_rejection",
            metadata={
                "arm_name": "cole2_producer_explicit_false_dead_keys",
                "expect_returncode": 2,
                "required_stderr_tokens": [
                    "mucosal_adhesion",
                    "mucosal_retention",
                    "space_limited_growth",
                ],
            },
            config=reject_cfg,
        )
    )
    return arms


def build_all_successor_arms(
    *,
    c_site: float = CENTRAL_C_SITE,
    theta_arrest: float = CENTRAL_THETA_ARREST,
    reference_table: Path | None = None,
) -> list[SuccessorArmSpec]:
    """Build the complete 248-arm L1-L4 successor verification campaign."""
    arms = (
        build_l1_arms()
        + build_l2_arms(c_site=c_site, theta_arrest=theta_arrest)
        + build_l2a_arms(c_site=c_site, theta_arrest=theta_arrest)
        + build_l3_arms(c_site=c_site, theta_arrest=theta_arrest)
        + build_l4_arms(
            c_site=c_site,
            theta_arrest=theta_arrest,
            reference_table=reference_table,
        )
    )
    if len(arms) != 248:
        raise RuntimeError(f"expected 248 total successor verification arms, got {len(arms)}")
    return arms


def generate_aws_batch_manifest(
    output_dir: Path,
    *,
    c_site: float = CENTRAL_C_SITE,
    theta_arrest: float = CENTRAL_THETA_ARREST,
    reference_table: Path | None = None,
    stage_filter: str = "all",
) -> dict[str, Any]:
    """Emit per-arm JSON configs and an AWS CPU-Spot Batch manifest (no AWS calls)."""
    all_arms = build_all_successor_arms(
        c_site=c_site, theta_arrest=theta_arrest, reference_table=reference_table
    )
    if stage_filter != "all":
        wanted = {s.strip().upper() for s in stage_filter.split(",") if s.strip()}
        arms = [a for a in all_arms if a.stage.upper() in wanted]
    else:
        arms = all_arms

    output_dir.mkdir(parents=True, exist_ok=True)
    configs_dir = output_dir / "configs"
    configs_dir.mkdir(parents=True, exist_ok=True)

    batch_counts: dict[str, int] = {}
    stage_counts: dict[str, int] = {}
    arm_entries: list[dict[str, Any]] = []

    for arm in arms:
        cfg_text = l1l3.serialize_config(arm.config)
        cfg_sha = l1l3.config_sha(cfg_text)
        rel_cfg = Path("configs") / arm.stage / f"{arm.arm_id}.json"
        cfg_path = output_dir / rel_cfg
        cfg_path.parent.mkdir(parents=True, exist_ok=True)
        write_text_file(cfg_path, cfg_text, allow_external=True)
        batch_counts[arm.batch_id] = batch_counts.get(arm.batch_id, 0) + 1
        stage_counts[arm.stage] = stage_counts.get(arm.stage, 0) + 1
        arm_entries.append(
            {
                "arm_id": arm.arm_id,
                "stage": arm.stage,
                "batch_id": arm.batch_id,
                "kind": arm.kind,
                "relative_config_path": str(rel_cfg),
                "config_sha256": cfg_sha,
                "metadata": arm.metadata,
            }
        )

    for batch_id, count in batch_counts.items():
        if count > MAX_ARMS_PER_SUB_WAVE:
            raise ValueError(
                f"batch {batch_id} has {count} arms, exceeding AWS sub-wave ceiling "
                f"{MAX_ARMS_PER_SUB_WAVE}"
            )

    manifest = {
        "schema": SCHEMA_VERSION,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "stage_filter": stage_filter,
        "selected_coefficients": {
            "mucosal_adhesion.site_density_per_m3": c_site,
            "mucosal_adhesion.k_on_per_s": CENTRAL_K_ON_PER_S,
            "mucosal_adhesion.k_off_per_s": CENTRAL_K_OFF_PER_S,
            "mucosal_adhesion.binding_zone_mode": "inner_mucus",
            "space_limited_growth.mode": "projected_2d",
            "space_limited_growth.probe_radius_m": CENTRAL_PROBE_RADIUS_M,
            "space_limited_growth.arrest_areal_fraction": theta_arrest,
            "space_limited_growth.slab_height_m": CENTRAL_SLAB_HEIGHT_M,
        },
        "total_arms": len(arm_entries),
        "stage_counts": stage_counts,
        "batch_counts": batch_counts,
        "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
        "compute_profile": {
            "architecture": "cpu_spot",
            "vcpus_per_arm": 2,
            "memory_mib_per_arm": 4096,
            "timeout_s": 3600,
        },
        "arms": arm_entries,
    }
    write_json_file(output_dir / "manifest.json", manifest, indent=2, allow_external=True)
    for batch_id in sorted(batch_counts):
        batch_arms = [entry for entry in arm_entries if entry["batch_id"] == batch_id]
        batch_payload = {
            "schema": SCHEMA_VERSION,
            "generated_utc": manifest["generated_utc"],
            "batch_id": batch_id,
            "arm_count": len(batch_arms),
            "aws_batch_ceiling_per_submission": MAX_ARMS_PER_SUB_WAVE,
            "selected_coefficients": manifest["selected_coefficients"],
            "compute_profile": manifest["compute_profile"],
            "arms": batch_arms,
        }
        write_json_file(
            output_dir / f"manifest_{batch_id}.json",
            batch_payload,
            indent=2,
            allow_external=True,
        )
    return manifest


def extract_successor_hdf5_metrics(h5_path: Path) -> dict[str, Any]:
    """Extract summary trajectory, attached_fraction, and optional t=24h carbon profile."""
    with h5py.File(h5_path, "r") as h5:
        summary = h5.get("summary")
        if summary is None:
            raise ValueError(f"{h5_path}: missing /summary group")
        step_names = sorted(summary.keys())
        times_h: list[float] = []
        n_total: list[int] = []
        attached_frac: list[float] = []
        for sname in step_names:
            grp = summary[sname]
            times_h.append(float(grp["time"][()]) / 3600.0)
            n_total.append(int(grp["n_total"][()]))
            if "attached_fraction" in grp:
                attached_frac.append(float(grp["attached_fraction"][()]))

        times_arr = np.asarray(times_h, dtype=float)
        n_arr = np.asarray(n_total, dtype=float)
        mask_tail = times_arr >= 18.0
        slope_18_24 = math.nan
        if np.count_nonzero(mask_tail) >= 2 and np.all(n_arr[mask_tail] > 0.0):
            slope_18_24 = float(
                np.polyfit(times_arr[mask_tail], np.log(n_arr[mask_tail]), 1)[0]
            )

        n_final = int(n_total[-1]) if n_total else 0
        k_24h_per_mm2 = n_final / PATCH_AREA_MM2
        n_min = int(min(n_total)) if n_total else 0
        attached_final = attached_frac[-1] if attached_frac else None

        carbon_diag: dict[str, Any] | None = None
        grid_group = h5.get("grid")
        if grid_group is not None and len(grid_group) > 0:
            last_grid_key = max(grid_group.keys())
            g_step = grid_group[last_grid_key]
            if "carbon" in g_step:
                c_arr = np.asarray(g_step["carbon"][()], dtype=float)
                if c_arr.ndim == 3 and c_arr.shape[2] >= 2:
                    z_profile = c_arr.mean(axis=(0, 1))
                    c_epi = float(z_profile[0])
                    c_top = float(z_profile[-1])
                    carbon_diag = {
                        "step_key": last_grid_key,
                        "nz": int(c_arr.shape[2]),
                        "c_epi_mol_m3": c_epi,
                        "c_top_mol_m3": c_top,
                        "c_min_mol_m3": float(np.min(z_profile)),
                        "c_epi_to_top_ratio": (c_epi / c_top) if c_top > 0.0 else math.nan,
                    }

    return {
        "n_steps_recorded": len(step_names),
        "t_final_h": times_h[-1] if times_h else 0.0,
        "n_final": n_final,
        "n_min": n_min,
        "k_24h_per_mm2": k_24h_per_mm2,
        "slope_18_24_per_h": slope_18_24,
        "attached_fraction_24h": attached_final,
        "carbon_z_diagnostic": carbon_diag,
    }


def evaluate_layer1_arm(metrics: dict[str, Any]) -> dict[str, Any]:
    """Evaluate RFC Section 6.2 per-cell L1/L2/L2a/L3 criteria."""
    k_val = float(metrics["k_24h_per_mm2"])
    slope = float(metrics["slope_18_24_per_h"])
    n_min = int(metrics["n_min"])
    pass_k_lo = k_val >= 200.0
    pass_k_hi = k_val <= PACKING_CEILING_PER_MM2
    pass_slope = math.isfinite(slope) and abs(slope) <= STATIONARY_SLOPE_PER_H
    pass_trough = n_min >= 10
    return {
        "pass": bool(pass_k_lo and pass_k_hi and pass_slope and pass_trough),
        "pass_k_lo": pass_k_lo,
        "pass_k_hi": pass_k_hi,
        "pass_slope": pass_slope,
        "pass_trough": pass_trough,
    }


def _run_single_arm(
    binary: Path, arm: SuccessorArmSpec, workdir: Path
) -> dict[str, Any]:
    arm_dir = workdir / arm.stage / arm.arm_id
    arm_dir.mkdir(parents=True, exist_ok=True)
    cfg = copy.deepcopy(arm.config)
    if arm.kind == "layer1":
        cfg["hdf5_file"] = str((arm_dir / f"{arm.arm_id}.h5").resolve())
    elif arm.kind == "f2b":
        cfg["layer2"]["provenance_file"] = str((arm_dir / "provenance.json").resolve())
        cfg["layer2"]["lean_snapshot_file"] = str((arm_dir / "lean_snapshots.h5").resolve())
    cfg_path = arm_dir / "config.json"
    cfg_text = l1l3.serialize_config(cfg)
    write_text_file(cfg_path, cfg_text, allow_external=True)

    t0 = time.monotonic()
    proc = subprocess.run(
        [str(binary), str(cfg_path)],
        cwd=str(arm_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    wall_s = time.monotonic() - t0
    write_text_file(arm_dir / "stdout.log", proc.stdout, allow_external=True)
    write_text_file(arm_dir / "stderr.log", proc.stderr, allow_external=True)

    row: dict[str, Any] = {
        "arm_id": arm.arm_id,
        "stage": arm.stage,
        "batch_id": arm.batch_id,
        "kind": arm.kind,
        "metadata": arm.metadata,
        "returncode": proc.returncode,
        "wall_s": round(wall_s, 3),
        "config_sha256": l1l3.config_sha(cfg_text),
    }

    if arm.kind == "layer1":
        h5_path = arm_dir / f"{arm.arm_id}.h5"
        if proc.returncode == 0 and h5_path.exists():
            metrics = extract_successor_hdf5_metrics(h5_path)
            row["metrics"] = metrics
            row["gate"] = evaluate_layer1_arm(metrics)
            row["pass"] = row["gate"]["pass"]
        else:
            row["pass"] = False
    elif arm.kind == "f2c_dead_key_rejection":
        tokens = arm.metadata.get("required_stderr_tokens", [])
        row["pass"] = bool(
            proc.returncode != 0 and all(tok in proc.stderr for tok in tokens)
        )
    elif arm.kind == "f2c_smoke":
        row["pass"] = bool(proc.returncode == 0)
    elif arm.kind == "f2b":
        prov_path = arm_dir / "provenance.json"
        failures: list[str] = []
        if proc.returncode != 0:
            failures.append(f"returncode={proc.returncode}")
        if prov_path.exists():
            prov = json.loads(prov_path.read_text(encoding="utf-8"))
            patches = prov.get("audit_live_patches", [])
            if not patches:
                failures.append("no audit_live_patches in provenance")
            for p in patches:
                adh = p.get("mucosal_adhesion", {})
                slg = p.get("space_limited_growth", {})
                if not adh.get("enabled") or float(adh.get("effective_binding_zone_depth_m", 0.0)) <= 0.0:
                    failures.append(f"patch {p.get('patch')}: invalid mucosal_adhesion provenance")
                if not slg.get("enabled") or slg.get("mode") != "projected_2d":
                    failures.append(f"patch {p.get('patch')}: invalid projected_2d provenance")
        else:
            failures.append("missing provenance.json")
        row["failures"] = failures
        row["pass"] = not failures
    return row


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode",
        choices=("generate-aws-manifest", "run-local"),
        required=True,
    )
    parser.add_argument(
        "--stage",
        default="all",
        help="Comma-separated subset of stages (L1,L2,L2a,L3,L4) or 'all'.",
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--reference-table", type=Path)
    parser.add_argument("--c-site", type=float, default=CENTRAL_C_SITE)
    parser.add_argument("--theta-arrest", type=float, default=CENTRAL_THETA_ARREST)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args(argv)

    if args.mode == "generate-aws-manifest":
        manifest = generate_aws_batch_manifest(
            args.output_dir.resolve(),
            c_site=args.c_site,
            theta_arrest=args.theta_arrest,
            reference_table=args.reference_table,
            stage_filter=args.stage,
        )
        print(
            json.dumps(
                {
                    "schema": manifest["schema"],
                    "total_arms": manifest["total_arms"],
                    "stage_counts": manifest["stage_counts"],
                    "batch_counts": manifest["batch_counts"],
                    "manifest_path": str((args.output_dir / "manifest.json").resolve()),
                },
                indent=2,
            )
        )
        return 0

    if args.binary is None:
        parser.error("--binary is required for --mode run-local")

    all_arms = build_all_successor_arms(
        c_site=args.c_site,
        theta_arrest=args.theta_arrest,
        reference_table=args.reference_table,
    )
    if args.stage != "all":
        wanted = {s.strip().upper() for s in args.stage.split(",") if s.strip()}
        arms = [a for a in all_arms if a.stage.upper() in wanted]
    else:
        arms = all_arms

    workdir = args.output_dir.resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    binary = args.binary.resolve()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        rows = list(pool.map(lambda a: _run_single_arm(binary, a, workdir), arms))

    ledger = {
        "schema": SCHEMA_VERSION,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "stage_filter": args.stage,
        "total_arms": len(rows),
        "passed_arms": sum(1 for r in rows if r.get("pass")),
        "overall_pass": all(r.get("pass") for r in rows),
        "results": rows,
    }
    ledger_path = workdir / "successor_verification_ledger.json"
    write_json_file(ledger_path, ledger, indent=2, allow_external=True)
    print(
        json.dumps(
            {
                "overall_pass": ledger["overall_pass"],
                "passed_arms": ledger["passed_arms"],
                "total_arms": ledger["total_arms"],
                "ledger": str(ledger_path),
            },
            indent=2,
        )
    )
    return 0 if ledger["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
