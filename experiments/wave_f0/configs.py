"""Exact config generators for Wave F0 gates F0-1 through F0-6.

Generates deterministic JSON simulation inputs from:
- docs/stage0/WAVE_F0_VERIFICATION_PROTOCOL.md (§3, §3.1)
- docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md (§1, §2, §3)
"""

from __future__ import annotations

import hashlib
import json
import sys
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from adv023_physics_canary.physics_pins import (
    apply_locked_physics_pins,
    validate_locked_physics_pins,
)
from campaign_numerics import (
    pin_and_validate_campaign_numerics,
    validate_campaign_numerics,
)
from gut_ibm_tools.path_utils import write_text_file
from prophage_biocontainment.design import build_factorial_config

CAMPAIGN_TAG = "Wave F0"
OXYGEN_PRESET_KEY = "oxygen.preset"
OXYGEN_PRESET_DTN = "tissue_robin_healthy_dtn"
OXYGEN_PRESET_OFF = "o2_off"
B12_1PM_MOL_M3 = 1.0e-9
B12_1UM_MOL_M3 = 1.0e-3
TRACK_D_DOMAIN_M = 1.0e-4  # 100 um
TRACK_D_GRID_DX_M = 2.0e-6  # 50^3 grid
TRACK_D_SUMMARY_CADENCE_S = 300.0
VIVO_REANCHORED_CARBON_TRANSFER_M_S = 8.55102e-7
VIVO_STAGE0_DOMAIN_Z_M = 1.5e-4  # 150 um
VIVO_STAGE0_GRID_DX_M = 5.0e-6  # exact nz = 30

F0_1_DEFAULT_SEED = 20261201
F0_2_DEFAULT_SEEDS: tuple[int, ...] = (20261201, 20261202)
F0_3_DILUTION_RATES_PER_H: tuple[float, ...] = (0.0333, 0.40, 0.60)
F0_3_BIO_DT_S: tuple[float, ...] = (60.0, 15.0, 5.0)
F0_3_DEFAULT_SEEDS: tuple[int, ...] = (20261201, 20261202, 20261203)
F0_4_DEFAULT_SEED = 20261201
F0_5_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20261201, 20261211))
F0_6_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20261201, 20261206))

COMMON_VIVO_STAGE0_DELTA: dict[str, Any] = {
    "domain_x": 0.0002,
    "domain_y": 0.0002,
    "domain_z": VIVO_STAGE0_DOMAIN_Z_M,
    "mucus_thickness": VIVO_STAGE0_DOMAIN_Z_M,
    "grid_dx": VIVO_STAGE0_GRID_DX_M,
    "bio_dt": 60.0,
    "output_interval": 3600.0,
    OXYGEN_PRESET_KEY: OXYGEN_PRESET_DTN,
    "oxygen.luminal_robin_enabled": True,
    "oxygen.luminal_dtn_auto": True,
    "oxygen.robin_face_extrapolated": True,
    "closure.enforce_reaction_clip": True,
    "closure.reaction_clip_tolerance_fraction": 0.0,
    "closure.all_species_clip_to_flux_max": 1.0e-4,
    "qssa.drift_envelope_policy": "auto",
    "qssa.fmm_near_cutoff": 2.0e-5,
    "siderophore.enabled": True,
}


@dataclass(frozen=True)
class WaveF0ArmSpec:
    """Single simulation arm configuration and metadata."""

    gate: str
    arm_id: str
    seed: int
    config: dict[str, Any]
    metadata: dict[str, Any]


def _build_vivo_stage0_base(
    *,
    seed: int,
    b12_label: str = "1uM",
    community: str = "human_commensal",
    producer_state: str = "susceptible",
    toxin_arm: str = "cole2",
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build Core v2 vivo baseline and apply the common Stage-0 vivo delta."""
    cfg, meta = build_factorial_config(
        community=community,
        physical_regime="vivo",
        b12_label=b12_label,
        producer_state=producer_state,
        toxin_arm=toxin_arm,
        seed=seed,
        operating_point_version="v2_locked",
    )
    cfg.update(deepcopy(COMMON_VIVO_STAGE0_DELTA))
    cfg["prophage"]["enabled"] = True
    cfg["prophage.enabled"] = True
    # Normalize BtuB competitor key to the exact spec spelling.
    b12_val = B12_1PM_MOL_M3 if b12_label == "1pM" else B12_1UM_MOL_M3
    cfg.pop("receptor.btub_competitor_conc", None)
    cfg["b12_initial_conc"] = b12_val
    cfg["receptor.btuB_competitor_conc"] = b12_val
    validate_campaign_numerics(cfg, f"{CAMPAIGN_TAG} vivo base")
    return cfg, meta


def build_f0_1_timing_configs(seed: int = F0_1_DEFAULT_SEED) -> list[WaveF0ArmSpec]:
    """Build the 50-step F0-1 T4 wall-clock timing pair (dtn vs o2_off)."""
    dtn_cfg, base_meta = _build_vivo_stage0_base(seed=seed)
    dtn_cfg["gpu_enabled"] = True
    dtn_cfg["total_time"] = 3000.0
    dtn_cfg["output_interval"] = 3000.0
    dtn_cfg["hdf5"]["schedule"]["summary"] = 50
    dtn_cfg["hdf5"]["schedule"]["agents"] = 0
    dtn_cfg["hdf5"]["schedule"]["grid"] = 0
    validate_campaign_numerics(dtn_cfg, "F0-1 dtn")

    o2_off_cfg = deepcopy(dtn_cfg)
    o2_off_cfg[OXYGEN_PRESET_KEY] = OXYGEN_PRESET_OFF
    o2_off_cfg["oxygen.enabled"] = False
    o2_off_cfg["oxygen.luminal_robin_enabled"] = False
    o2_off_cfg["oxygen.luminal_dtn_auto"] = False
    o2_off_cfg["oxygen.robin_face_extrapolated"] = False
    validate_campaign_numerics(o2_off_cfg, "F0-1 o2_off")

    return [
        WaveF0ArmSpec(
            gate="F0-1",
            arm_id=f"f0_1_timing_dtn_s{seed}",
            seed=seed,
            config=dtn_cfg,
            metadata={
                **base_meta,
                "benchmark_role": "dtn",
                "steps": 50,
            },
        ),
        WaveF0ArmSpec(
            gate="F0-1",
            arm_id=f"f0_1_timing_o2_off_s{seed}",
            seed=seed,
            config=o2_off_cfg,
            metadata={
                **base_meta,
                "benchmark_role": "o2_off",
                "steps": 50,
            },
        ),
    ]


def build_f0_2_sigterm_configs(
    seeds: tuple[int, ...] = F0_2_DEFAULT_SEEDS,
    *,
    checkpoint_dir: str = "restart",
) -> list[WaveF0ArmSpec]:
    """Build F0-2 paired 6 h control and forced-SIGTERM restart configs."""
    arms: list[WaveF0ArmSpec] = []
    for seed in seeds:
        seed_ckpt_dir = f"{checkpoint_dir}/s{seed}"
        ctrl_cfg, base_meta = _build_vivo_stage0_base(seed=seed)
        ctrl_cfg["total_time"] = 21600.0
        ctrl_cfg["output_interval"] = 3600.0
        ctrl_cfg["gpu_enabled"] = False
        ctrl_cfg["hdf5"]["file"] = f"f0_2_control_s{seed}.h5"
        ctrl_cfg["hdf5"]["schedule"]["summary"] = 60
        ctrl_cfg["hdf5"]["schedule"]["grid"] = 60
        ctrl_cfg["hdf5"]["schedule"]["grid_species"] = ["all"]
        ctrl_cfg["hdf5"]["schedule"]["agents"] = 360
        ctrl_cfg["restart"] = {
            "enabled": False,
            "directory": seed_ckpt_dir,
            "interval_steps": 60,
        }
        validate_campaign_numerics(ctrl_cfg, f"F0-2 control s{seed}")

        test_cfg = deepcopy(ctrl_cfg)
        test_cfg["hdf5"]["file"] = f"f0_2_sigterm_phase1_s{seed}.h5"
        test_cfg["restart"] = {
            "enabled": True,
            "directory": seed_ckpt_dir,
            "interval_steps": 60,
        }
        validate_campaign_numerics(test_cfg, f"F0-2 sigterm s{seed}")

        common_meta = {
            **base_meta,
            "checkpoint_interval_s": 3600.0,
            "sigterm_trigger_step": 180,
            "total_steps": 360,
            "target_batch_instance_type": "c6i.large",
            "required_execution_mode": "deterministic_1rank_cpu",
            "required_gpu_enabled": False,
            "required_omp_threads": 1,
            "required_mpi_ranks": 1,
        }
        arms.append(
            WaveF0ArmSpec(
                gate="F0-2",
                arm_id=f"f0_2_control_s{seed}",
                seed=seed,
                config=ctrl_cfg,
                metadata={**common_meta, "role": "control"},
            )
        )
        arms.append(
            WaveF0ArmSpec(
                gate="F0-2",
                arm_id=f"f0_2_sigterm_s{seed}",
                seed=seed,
                config=test_cfg,
                metadata={**common_meta, "role": "sigterm_test"},
            )
        )
    return arms


def _build_track_d_base(
    *,
    seed: int,
    bio_dt: float,
    total_time: float,
    dilution_per_h: float,
    carbon_boundary_mode: str,
    carbon_boundary_conc: float,
    carbon_epithelial_flux: float = 0.0,
    initial_strains: list[dict[str, Any]],
    couple_dilution_washout: bool = False,
) -> dict[str, Any]:
    """Build Section-1 Track D base config passing locked physics & numerics pins."""
    d_per_s = dilution_per_h / 3600.0
    k_transfer = d_per_s * TRACK_D_DOMAIN_M if carbon_boundary_mode == "robin" else 0.0
    summary_steps = max(1, round(TRACK_D_SUMMARY_CADENCE_S / bio_dt))

    cfg: dict[str, Any] = {
        "seed": seed,
        "bio_dt": float(bio_dt),
        "total_time": float(total_time),
        "output_interval": TRACK_D_SUMMARY_CADENCE_S,
        "domain_x": TRACK_D_DOMAIN_M,
        "domain_y": TRACK_D_DOMAIN_M,
        "domain_z": TRACK_D_DOMAIN_M,
        "mucus_thickness": TRACK_D_DOMAIN_M,
        "grid_dx": TRACK_D_GRID_DX_M,
        "motility.enabled": False,
        "peristaltic_enabled": False,
        "crypts_enabled": False,
        "radial_turnover": 1.0e9,
        "distal_transit": 1.0e9,
        "vbf_density": 0.0,
        "vbf_nutrient_sink": 0.0,
        "vbf_mucin_liberation": 0.0,
        "vbf_carbon_sink_vmax": 0.0,
        "vbf.agent_carbon_coupling": 0.0,
        "carbon_z_gradient": False,
        "carbon.epithelial_boundary": carbon_boundary_mode,
        "carbon.boundary_conc": float(carbon_boundary_conc),
        "carbon.initial_conc": float(carbon_boundary_conc),
        "carbon.epithelial_transfer_coeff": float(k_transfer),
        "carbon.epithelial_flux": float(carbon_epithelial_flux),
        "culture.dilution_rate": float(d_per_s),
        "metabolism.uptake_limit": "delivery",
        "metabolism.b12_growth_essential": False,
        "b12.initial_conc": B12_1PM_MOL_M3,
        OXYGEN_PRESET_KEY: OXYGEN_PRESET_OFF,
        "closure.enforce_reaction_clip": True,
        "closure.reaction_clip_tolerance_fraction": 0.0,
        "closure.all_species_clip_to_flux_max": 1.0e-4,
        "qssa.use_fmm": True,
        "qssa.fmm_near_cutoff": 20.0e-6,
        "qssa.drift_envelope_policy": "auto",
        "dysbiosis_threshold": 1.0e10,
        "bacteriocin.couple_dilution_washout": bool(couple_dilution_washout),
        "initial_population.placement": "z_slab",
        "initial_population.z_min": 0.0,
        "initial_population.z_max": TRACK_D_DOMAIN_M,
        "fixes": ["metabolism", "bacteriocin", "receptor", "mechanics"],
        "initial_strains": initial_strains,
        "hdf5": {
            "schedule": {
                "summary": summary_steps,
                "agents": 0,
                "grid": 0,
                "lineage": 0,
                "genome": 0,
                "provenance": 0,
            }
        },
    }
    apply_locked_physics_pins(cfg, physical_regime="vitro")
    validate_locked_physics_pins(cfg, physical_regime="vitro")
    pin_and_validate_campaign_numerics(
        cfg,
        "Track D Wave F0",
        default_domain=(TRACK_D_DOMAIN_M, TRACK_D_DOMAIN_M, TRACK_D_DOMAIN_M),
    )
    return cfg


def _cole2_sensitive_strains(n_producer: int = 60, n_sensitive: int = 60) -> list[dict[str, Any]]:
    return [
        {"type": 1, "count": n_producer, "mu_max": 5.5e-4, "plasmids": ["ColE2"], "conjugative": False},
        {"type": 2, "count": n_sensitive, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
    ]


def build_f0_3_track_d_convergence_configs(
    *,
    dilution_rates_per_h: tuple[float, ...] = F0_3_DILUTION_RATES_PER_H,
    bio_dts_s: tuple[float, ...] = F0_3_BIO_DT_S,
    seeds: tuple[int, ...] = F0_3_DEFAULT_SEEDS,
) -> list[WaveF0ArmSpec]:
    """Build the 27-run F0-3 Track D bio_dt convergence matrix."""
    arms: list[WaveF0ArmSpec] = []
    for d_per_h in dilution_rates_per_h:
        d_tag = f"{d_per_h:.4f}".rstrip("0").rstrip(".").replace(".", "p")
        for bio_dt in bio_dts_s:
            dt_tag = f"{int(bio_dt)}s"
            for seed in seeds:
                cfg = _build_track_d_base(
                    seed=seed,
                    bio_dt=bio_dt,
                    total_time=259200.0,
                    dilution_per_h=d_per_h,
                    carbon_boundary_mode="robin",
                    carbon_boundary_conc=5.0,
                    initial_strains=_cole2_sensitive_strains(60, 60),
                    couple_dilution_washout=True,
                )
                arms.append(
                    WaveF0ArmSpec(
                        gate="F0-3",
                        arm_id=f"f0_3_D{d_tag}_dt{dt_tag}_s{seed}",
                        seed=seed,
                        config=cfg,
                        metadata={
                            "dilution_per_h": d_per_h,
                            "dilution_per_s": d_per_h / 3600.0,
                            "bio_dt_s": bio_dt,
                            "summary_schedule_steps": cfg["hdf5"]["schedule"]["summary"],
                        },
                    )
                )
    return arms


def build_f0_4_track_d_smoke_configs(seed: int = F0_4_DEFAULT_SEED) -> list[WaveF0ArmSpec]:
    """Build the 4 Track D smoke configs S1..S4 verbatim from §2 of the Track D spec."""
    s1_cfg = _build_track_d_base(
        seed=seed,
        bio_dt=60.0,
        total_time=86400.0,
        dilution_per_h=0.0,
        carbon_boundary_mode="flux",
        carbon_boundary_conc=10.0,
        carbon_epithelial_flux=0.0,
        initial_strains=[
            {"type": 1, "count": 500, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
            {"type": 2, "count": 500, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
        ],
        couple_dilution_washout=False,
    )

    s2_cfg = _build_track_d_base(
        seed=seed,
        bio_dt=60.0,
        total_time=86400.0,
        dilution_per_h=0.0333,
        carbon_boundary_mode="robin",
        carbon_boundary_conc=5.0,
        initial_strains=[
            {"type": 1, "count": 120, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
        ],
        couple_dilution_washout=False,
    )

    s3_cfg = _build_track_d_base(
        seed=seed,
        bio_dt=60.0,
        total_time=259200.0,
        dilution_per_h=0.40,
        carbon_boundary_mode="robin",
        carbon_boundary_conc=5.0,
        initial_strains=[
            {"type": 1, "count": 1950, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
            {"type": 2, "count": 0, "mu_max": 5.5e-4, "plasmids": [], "conjugative": False},
        ],
        couple_dilution_washout=False,
    )
    s3_cfg["immigration"] = {
        "enabled": True,
        "schedule": "pulse",
        "step": 480,
        "count": 10,
        "strain_index": 1,
    }

    s4_cfg = _build_track_d_base(
        seed=seed,
        bio_dt=60.0,
        total_time=86400.0,
        dilution_per_h=0.60,
        carbon_boundary_mode="robin",
        carbon_boundary_conc=5.0,
        initial_strains=_cole2_sensitive_strains(60, 60),
        couple_dilution_washout=True,
    )

    return [
        WaveF0ArmSpec(
            gate="F0-4",
            arm_id=f"f0_4_S1_col04_batch_s{seed}",
            seed=seed,
            config=s1_cfg,
            metadata={"smoke_id": "S1", "benchmark_analog": "COL-04 Closed Batch"},
        ),
        WaveF0ArmSpec(
            gate="F0-4",
            arm_id=f"f0_4_S2_tr12_lowD_s{seed}",
            seed=seed,
            config=s2_cfg,
            metadata={"smoke_id": "S2", "benchmark_analog": "TR-12 Low-Turnover Robin"},
        ),
        WaveF0ArmSpec(
            gate="F0-4",
            arm_id=f"f0_4_S3_col01_pulse_s{seed}",
            seed=seed,
            config=s3_cfg,
            metadata={"smoke_id": "S3", "benchmark_analog": "COL-01 Part A +8h Pulse"},
        ),
        WaveF0ArmSpec(
            gate="F0-4",
            arm_id=f"f0_4_S4_tr12_highD_washout_s{seed}",
            seed=seed,
            config=s4_cfg,
            metadata={"smoke_id": "S4", "benchmark_analog": "TR-12 High-Turnover Robin + Coupled Washout"},
        ),
    ]


def build_f0_5_conservation_configs(
    seeds: tuple[int, ...] = F0_5_DEFAULT_SEEDS,
) -> list[WaveF0ArmSpec]:
    """Build the 10-seed 24 h F0-5 siderophore & O2 conservation canary configs."""
    arms: list[WaveF0ArmSpec] = []
    for seed in seeds:
        cfg, base_meta = _build_vivo_stage0_base(seed=seed)
        cfg["total_time"] = 86400.0
        cfg["output_interval"] = 3600.0
        cfg["hdf5"]["schedule"]["summary"] = 60
        cfg["hdf5"]["schedule"]["grid"] = 60
        cfg["hdf5"]["schedule"]["grid_species"] = ["oxygen"]
        cfg["hdf5"]["schedule"]["agents"] = 1440
        validate_campaign_numerics(cfg, f"F0-5 s{seed}")
        arms.append(
            WaveF0ArmSpec(
                gate="F0-5",
                arm_id=f"f0_5_conservation_s{seed}",
                seed=seed,
                config=cfg,
                metadata={
                    **base_meta,
                    "steady_state_window_s": [43200.0, 86400.0],
                    "expected_steady_state_snapshots": 13,
                },
            )
        )
    return arms


def build_f0_6_btub_shielding_configs(
    seeds: tuple[int, ...] = F0_6_DEFAULT_SEEDS,
) -> list[WaveF0ArmSpec]:
    """Build the n=5 paired 1 pM vs 1 uM B12 shielding probe configs for F0-6."""
    arms: list[WaveF0ArmSpec] = []
    for seed in seeds:
        for b12_label in ("1pM", "1uM"):
            cfg, base_meta = _build_vivo_stage0_base(
                seed=seed,
                b12_label=b12_label,
                community="human_commensal",
                producer_state="susceptible",
                toxin_arm="cole2",
            )
            cfg["total_time"] = 86400.0
            cfg["output_interval"] = 3600.0
            cfg["hdf5"]["schedule"]["summary"] = 60
            cfg["hdf5"]["schedule"]["grid"] = 0
            cfg["hdf5"]["schedule"]["agents"] = 1440
            validate_campaign_numerics(cfg, f"F0-6 {b12_label} s{seed}")
            arms.append(
                WaveF0ArmSpec(
                    gate="F0-6",
                    arm_id=f"f0_6_btub_{b12_label}_s{seed}",
                    seed=seed,
                    config=cfg,
                    metadata={
                        **base_meta,
                        "pair_seed": seed,
                        "b12_label": b12_label,
                        "btuB_competitor_conc_mol_m3": cfg["receptor.btuB_competitor_conc"],
                    },
                )
            )
    return arms


def build_all_wave_f0_configs() -> dict[str, list[WaveF0ArmSpec]]:
    """Build complete config sets for all six Wave F0 gates."""
    return {
        "F0-1": build_f0_1_timing_configs(),
        "F0-2": build_f0_2_sigterm_configs(),
        "F0-3": build_f0_3_track_d_convergence_configs(),
        "F0-4": build_f0_4_track_d_smoke_configs(),
        "F0-5": build_f0_5_conservation_configs(),
        "F0-6": build_f0_6_btub_shielding_configs(),
    }


def write_wave_f0_configs(
    output_dir: str | Path,
    *,
    gates: tuple[str, ...] | None = None,
) -> dict[str, Any]:
    """Write generated Wave F0 configs and a SHA-256 index manifest to output_dir."""
    all_specs = build_all_wave_f0_configs()
    selected = list(gates) if gates is not None else list(all_specs.keys())
    base = Path(output_dir)
    entries: list[dict[str, Any]] = []

    for gate in selected:
        if gate not in all_specs:
            raise ValueError(f"Unknown Wave F0 gate: {gate!r}")
        gate_dir = gate.lower().replace("-", "_")
        for spec in all_specs[gate]:
            rel_path = Path(gate_dir) / f"{spec.arm_id}.json"
            payload = json.dumps(spec.config, indent=2, sort_keys=True) + "\n"
            write_text_file(base / rel_path, payload, allow_external=True)
            sha256 = hashlib.sha256(payload.encode("utf-8")).hexdigest()
            entries.append(
                {
                    "gate": spec.gate,
                    "arm_id": spec.arm_id,
                    "seed": spec.seed,
                    "relative_path": rel_path.as_posix(),
                    "sha256": sha256,
                    "metadata": spec.metadata,
                }
            )

    manifest = {
        "schema_version": "1.0.0",
        "gates": selected,
        "total_arms": len(entries),
        "arms": entries,
    }
    write_text_file(
        base / "config_manifest.json",
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        allow_external=True,
    )
    return manifest
