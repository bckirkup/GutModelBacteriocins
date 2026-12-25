"""Bounded Track D in vitro configuration generators for Cycle 7 Wave F1.

The unchanged 400-arm Wave F1 population is partitioned into bounded
submission sub-waves at manifest generation time.  The signed PR #613 Wave F0
regime lock selects bio_dt=60 s for D <= 0.1 h^-1 and bio_dt=15 s for
D > 0.1 h^-1 unless an explicit scalar override is supplied.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, cast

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

from wave_f1 import (
    ALLOWED_BIO_DT_S,
    DEFAULT_BIO_DT_S,
    EXCLUDED_POSITIVE_CONTROLS,
    HIGH_D_BIO_DT_S,
    LOW_D_BIO_DT_S,
    LOW_D_MAX_DILUTION_PER_H,
    MAX_ARMS_PER_SUB_WAVE,
    SIGNED_WAVE_F0_BIO_DT_POLICY,
    WAVE_F1_SUB_WAVES,
    WAVE_F1C_SUB_WAVES,
)

CAMPAIGN_TAG = "Wave F1"
DOMAIN_CUBE_M = 1.0e-4  # 100 um
DOMAIN_2D_Z_M = 2.0e-5  # 20 um quasi-2D lattice slab for COL-06
GRID_DX_M = 2.0e-6
SUMMARY_CADENCE_S = 300.0
ROBIN_C_FEED_MM = 5.0  # 5.0 mol/m^3 == 5.0 mM
BATCH_C0_MM = 10.0  # 10.0 mol/m^3 == 10.0 mM (M9 closed batch)
COL01_PULSE_TIME_S = 28800.0  # +8 h delayed 0.5% invader pulse
BASE_PROTEASE_HALF_LIFE_S = 1800.0  # uncoupled luminal ColE2 half-life

# B12 titration levels in mol/m^3 (1 nM == 1e-6 mol/m^3).
B12_TITRATION_MOL_M3: tuple[tuple[str, float], ...] = (
    ("1pM", 1.0e-9),
    ("3nM", 3.0e-6),
    ("44p3nM", 44.3e-6),
    ("1uM", 1.0e-3),
)

TR12_DILUTION_RATES_PER_H: tuple[float, ...] = (0.0333, 0.15, 0.40, 0.60)

# Verified Group B binding constants (mol/m^3): Payne et al. 1997 (PMID 9268330).
COLIA_CIRA_KD_MOL_M3 = 3.0e-6  # 3.0 nM
LIN_ENTEROBACTIN_KD_MOL_M3 = 7.3e-3  # 7.3 uM
PAYNE_1997_COLB_KD_BOUNDS_MOL_M3: dict[str, tuple[float, float]] = {
    "nominal": (1.85e-4, 2.4e-5),  # ColB 185 nM, FeEnt 24 nM
    "high_shield": (2.30e-4, 1.6e-5),  # ColB 185+45 nM, FeEnt 24-8 nM
    "low_shield": (1.40e-4, 3.2e-5),  # ColB 185-45 nM, FeEnt 24+8 nM
}
LOW_FE_CONC_MOL_M3 = 1.0e-7  # 0.1 uM low-iron Track D regime

# COL-04 closed-batch founder schedule: (label, n_producer, n_sensitive, n_replicates, tier)
COL04_FOUNDER_SCHEDULE: tuple[tuple[str, int, int, int, str], ...] = (
    ("0p5pct", 5, 995, 20, "tier2"),
    ("1p0pct", 10, 990, 20, "tier2"),
    ("2p0pct", 20, 980, 10, "tier1"),
    ("50pct", 500, 500, 10, "tier1"),
)

TIER1_N = 10
TIER2_N = 20

# Deterministic non-overlapping seed blocks per benchmark family.
SEED_BASE_COL01 = 20270101
SEED_BASE_HETERO60 = 20270201
SEED_BASE_TR12 = 20270301
SEED_BASE_GROUPB = 20270401
SEED_BASE_COL04 = 20270501
SEED_BASE_COL05 = 20270601
SEED_BASE_COL06 = 20270701
SEED_BASE_F1C_CAL_BTUB = 20270801

F1C_CAL_B12_TITRATION_MOL_M3: tuple[tuple[str, float], ...] = (
    ("1pM", 1.0e-9),
    ("3nM", 3.0e-6),
    ("20nM", 20.0e-6),
    ("100nM", 100.0e-6),
)
# A BtuB knockout is not a clean kill-null control: fix_metabolism applies the
# metE penalty whenever expr_btuB < 0.5, even when B12 is not growth-essential.
CLEAN_KILL_NULL_RECEPTORS = {"BtuB": 1.0}


@dataclass(frozen=True)
class WaveF1ArmSpec:
    """Single Cycle 7 Wave F1 simulation arm specification."""

    sub_wave: str
    benchmark_id: str
    arm_id: str
    treatment: str
    seed: int
    tier: str
    config: dict[str, Any]
    metadata: dict[str, Any]


def locked_bio_dt_for_dilution(dilution_per_h: float) -> float:
    """Signed Wave F0 regime-stratified bio_dt lock from PR #613."""
    if not math.isfinite(dilution_per_h) or dilution_per_h < 0.0:
        raise ValueError(f"dilution_per_h must be finite and non-negative, got {dilution_per_h!r}")
    if dilution_per_h <= LOW_D_MAX_DILUTION_PER_H:
        return LOW_D_BIO_DT_S
    return HIGH_D_BIO_DT_S


def resolve_bio_dt(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> tuple[float | None, bool]:
    """Validate an optional scalar override.

    ``None`` selects the signed regime-stratified Wave F0 lock.  The boolean is
    retained for manifest compatibility and is always ``False`` because PR #613
    signed the 27/27 Wave F0 readout.
    """
    if (
        bio_dt_s is not None
        and wave_f0_signed_bio_dt is not None
        and not math.isclose(float(bio_dt_s), float(wave_f0_signed_bio_dt), rel_tol=0.0, abs_tol=1.0e-12)
    ):
        raise ValueError("--bio-dt-s and --wave-f0-signed-bio-dt disagree")
    chosen = wave_f0_signed_bio_dt if wave_f0_signed_bio_dt is not None else bio_dt_s
    if chosen is None:
        return None, False
    chosen_f = float(chosen)
    if not math.isfinite(chosen_f) or chosen_f not in ALLOWED_BIO_DT_S:
        raise ValueError(
            f"bio_dt_s must be one of {ALLOWED_BIO_DT_S}, got {chosen_f!r}"
        )
    return chosen_f, False


def bio_dt_for_arm(dilution_per_h: float, override_dt_s: float | None) -> float:
    """Return explicit scalar override or the signed regime lock for one arm."""
    if override_dt_s is not None:
        return float(override_dt_s)
    return locked_bio_dt_for_dilution(dilution_per_h)


def washout_coupled_protease_half_life_s(
    dilution_per_h: float,
    *,
    base_half_life_s: float = BASE_PROTEASE_HALF_LIFE_S,
) -> float:
    """Compute effective ColE2 half-life coupling protease decay and chemostat washout.

    Formula: ``t_half(D) = ln(2) / (ln(2) / base_half_life_s + D_per_s)``.
    """
    if not math.isfinite(dilution_per_h) or dilution_per_h < 0.0:
        raise ValueError(f"dilution_per_h must be finite and non-negative, got {dilution_per_h!r}")
    if not math.isfinite(base_half_life_s) or base_half_life_s <= 0.0:
        raise ValueError(f"base_half_life_s must be finite and positive, got {base_half_life_s!r}")
    d_per_s = dilution_per_h / 3600.0
    k_eff = (math.log(2.0) / base_half_life_s) + d_per_s
    return float(math.log(2.0) / k_eff)


def _format_rate_tag(value: float) -> str:
    return f"{value:.4f}".rstrip("0").rstrip(".").replace(".", "p")


def _make_strain(
    *,
    strain_type: int,
    count: int,
    plasmids: list[str] | None = None,
    receptor_expression: dict[str, float] | None = None,
    growth_rate_multiplier: float | None = None,
) -> dict[str, Any]:
    strain: dict[str, Any] = {
        "type": strain_type,
        "count": int(count),
        "mu_max": 5.5e-4,
        "plasmids": list(plasmids) if plasmids else [],
        "conjugative": False,
        "is_lysogen": False,
    }
    if receptor_expression is not None:
        strain["receptor_expression"] = dict(receptor_expression)
    if growth_rate_multiplier is not None:
        strain["growth_rate_multiplier"] = float(growth_rate_multiplier)
    return strain


def _build_track_d_vitro_config(
    *,
    seed: int,
    bio_dt_s: float,
    total_time_s: float,
    dilution_per_h: float,
    carbon_boundary_mode: str,
    carbon_conc_mm: float,
    b12_conc_mol_m3: float,
    initial_strains: list[dict[str, Any]],
    domain_z_m: float = DOMAIN_CUBE_M,
    siderophore_enabled: bool = False,
    mix_positions_each_step: bool = False,
    extra_keys: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build a parser-verified Track D in vitro config passing all physics & numeric gates."""
    d_per_s = dilution_per_h / 3600.0
    k_transfer = d_per_s * domain_z_m if carbon_boundary_mode == "robin" else 0.0
    summary_steps = max(1, round(SUMMARY_CADENCE_S / bio_dt_s))

    cfg: dict[str, Any] = {
        "seed": int(seed),
        "bio_dt": float(bio_dt_s),
        "total_time": float(total_time_s),
        "output_interval": SUMMARY_CADENCE_S,
        "domain_x": DOMAIN_CUBE_M,
        "domain_y": DOMAIN_CUBE_M,
        "domain_z": float(domain_z_m),
        "mucus_thickness": float(domain_z_m),
        "grid_dx": GRID_DX_M,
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
        "carbon.boundary_conc": float(carbon_conc_mm),
        "carbon.initial_conc": float(carbon_conc_mm),
        "carbon.epithelial_transfer_coeff": float(k_transfer),
        "carbon.epithelial_flux": 0.0,
        "culture.dilution_rate": float(d_per_s),
        "culture.mix_positions_each_step": bool(mix_positions_each_step),
        "metabolism.uptake_limit": "delivery",
        "metabolism.b12_growth_essential": False,
        "b12.initial_conc": float(b12_conc_mol_m3),
        "receptor.btuB_competitor_conc": float(b12_conc_mol_m3),
        "siderophore.enabled": bool(siderophore_enabled),
        "prophage.enabled": False,
        "closure.enforce_reaction_clip": True,
        "closure.reaction_clip_tolerance_fraction": 0.0,
        "closure.all_species_clip_to_flux_max": 1.0e-4,
        "qssa.use_fmm": True,
        "qssa.fmm_near_cutoff": 20.0e-6,
        "qssa.drift_envelope_policy": "auto",
        "dysbiosis_threshold": 1.0e10,
        "bacteriocin.couple_dilution_washout": False,
        "initial_population.placement": "z_slab",
        "initial_population.z_min": 0.0,
        "initial_population.z_max": float(domain_z_m),
        "initial_population.async_cell_cycle": True,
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
    if extra_keys:
        cfg.update(extra_keys)

    apply_locked_physics_pins(cfg, physical_regime="vitro")
    validate_locked_physics_pins(cfg, physical_regime="vitro")
    pin_and_validate_campaign_numerics(
        cfg,
        CAMPAIGN_TAG,
        default_domain=(DOMAIN_CUBE_M, DOMAIN_CUBE_M, float(domain_z_m)),
    )
    validate_campaign_numerics(cfg, CAMPAIGN_TAG)
    return cfg


def _build_col01_titration_arms(
    *,
    dt_s: float,
    pulse_step: int,
    pending_lock: bool,
) -> list[WaveF1ArmSpec]:
    """Build COL-01 Robin chemostat B12 titration arms (4 x 2 x 10 = 80)."""
    arms: list[WaveF1ArmSpec] = []
    for b12_label, b12_conc in B12_TITRATION_MOL_M3:
        for treatment in ("cole2_producer", "kill_null"):
            resident_receptors = dict(CLEAN_KILL_NULL_RECEPTORS) if treatment == "kill_null" else None
            for idx in range(TIER1_N):
                seed = SEED_BASE_COL01 + idx
                cfg = _build_track_d_vitro_config(
                    seed=seed,
                    bio_dt_s=dt_s,
                    total_time_s=259200.0,  # 72 h
                    dilution_per_h=0.40,
                    carbon_boundary_mode="robin",
                    carbon_conc_mm=ROBIN_C_FEED_MM,
                    b12_conc_mol_m3=b12_conc,
                    initial_strains=[
                        _make_strain(
                            strain_type=1,
                            count=1950,
                            plasmids=[],
                            receptor_expression=resident_receptors,
                        ),
                        _make_strain(
                            strain_type=2,
                            count=0,
                            plasmids=["ColE2"],
                            receptor_expression=(
                                dict(CLEAN_KILL_NULL_RECEPTORS) if treatment == "kill_null" else None
                            ),
                        ),
                    ],
                    extra_keys={
                        "immigration": {
                            "enabled": True,
                            "schedule": "pulse",
                            "step": pulse_step,
                            "count": 10,
                            "strain_index": 1,
                        },
                        **({"kill_rate_colicin": 0.0} if treatment == "kill_null" else {}),
                    },
                )
                arms.append(
                    WaveF1ArmSpec(
                        sub_wave="F1a_core",
                        benchmark_id="COL-01",
                        arm_id=f"f1a_col01_b12_{b12_label}_{treatment}_s{seed}",
                        treatment=treatment,
                        seed=seed,
                        tier="tier1",
                        config=cfg,
                        metadata={
                            "b12_label": b12_label,
                            "b12_conc_mol_m3": b12_conc,
                            "dilution_per_h": 0.40,
                            "pulse_time_s": COL01_PULSE_TIME_S,
                            "pulse_step": pulse_step,
                            "pulse_fraction_pct": 0.5,
                            "calibration_role": "btub_b12_titration",
                            "pending_wave_f0_lock": pending_lock,
                            "bio_dt_s": dt_s,
                            "n_replicates_arm": TIER1_N,
                        },
                    )
                )

    return arms


def build_f1a_core_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build F1a_core (100 arms): COL-01 B12 titration + hetero60 calibration."""
    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    dt_s = bio_dt_for_arm(0.40, override_dt_s)
    pulse_step = round(COL01_PULSE_TIME_S / dt_s)
    arms: list[WaveF1ArmSpec] = []

    arms.extend(_build_col01_titration_arms(dt_s=dt_s, pulse_step=pulse_step, pending_lock=pending_lock))

    # 2. hetero60 spatial heterogeneity calibration (2 x 10 = 20 arms)
    for treatment in ("cole2_producer", "kill_null"):
        sens_receptors = {"BtuB": 0.0} if treatment == "kill_null" else None
        for idx in range(TIER1_N):
            seed = SEED_BASE_HETERO60 + idx
            cfg = _build_track_d_vitro_config(
                seed=seed,
                bio_dt_s=dt_s,
                total_time_s=86400.0,  # 24 h
                dilution_per_h=0.40,
                carbon_boundary_mode="robin",
                carbon_conc_mm=ROBIN_C_FEED_MM,
                b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                initial_strains=[
                    _make_strain(strain_type=1, count=60, plasmids=["ColE2"]),
                    _make_strain(
                        strain_type=2,
                        count=60,
                        plasmids=[],
                        receptor_expression=sens_receptors,
                    ),
                ],
                mix_positions_each_step=False,
                extra_keys={
                    "bacteriocin.sos_lysis_delay_mean_s": 3600.0,
                    "bacteriocin.sos_lysis_delay_cv": 0.5,
                    "bacteriocin.sos_growth_gate_exponent": 1.0,
                },
            )
            arms.append(
                WaveF1ArmSpec(
                    sub_wave="F1a_core",
                    benchmark_id="HETERO60",
                    arm_id=f"f1a_hetero60_{treatment}_s{seed}",
                    treatment=treatment,
                    seed=seed,
                    tier="tier1",
                    config=cfg,
                    metadata={
                        "b12_label": "1pM",
                        "b12_conc_mol_m3": B12_TITRATION_MOL_M3[0][1],
                        "dilution_per_h": 0.40,
                        "sos_lysis_delay_mean_s": 3600.0,
                        "calibration_role": "spatial_hetero_overlap",
                        "pending_wave_f0_lock": pending_lock,
                        "bio_dt_s": dt_s,
                        "n_replicates_arm": TIER1_N,
                    },
                )
            )

    _annotate_bio_dt_policy(arms, override_dt_s)
    _assert_sub_wave_ceiling("F1a_core", arms)
    return arms


def build_f1a_groupb_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build F1a_groupb (150 arms): TR-12 turnover gradient + low-Fe Group B bounds."""
    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms: list[WaveF1ArmSpec] = []

    # 1. TR-12 Robin turnover gradient (4 dilutions x 2 x 10 + 10 uncoupled D=0.60 = 90 arms)
    for d_per_h in TR12_DILUTION_RATES_PER_H:
        d_tag = _format_rate_tag(d_per_h)
        arm_dt_s = bio_dt_for_arm(d_per_h, override_dt_s)
        t_half_coupled = washout_coupled_protease_half_life_s(d_per_h)
        for treatment in ("cole2_producer", "kill_null"):
            sens_receptors = {"BtuB": 0.0} if treatment == "kill_null" else None
            for idx in range(TIER1_N):
                seed = SEED_BASE_TR12 + idx
                cfg = _build_track_d_vitro_config(
                    seed=seed,
                    bio_dt_s=arm_dt_s,
                    total_time_s=86400.0,
                    dilution_per_h=d_per_h,
                    carbon_boundary_mode="robin",
                    carbon_conc_mm=ROBIN_C_FEED_MM,
                    b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                    initial_strains=[
                        _make_strain(strain_type=1, count=60, plasmids=["ColE2"]),
                        _make_strain(
                            strain_type=2,
                            count=60,
                            plasmids=[],
                            receptor_expression=sens_receptors,
                        ),
                    ],
                    extra_keys={
                        "plasmid_overrides": {
                            "ColE2": {"protease_half_life": t_half_coupled}
                        }
                    },
                )
                arms.append(
                    WaveF1ArmSpec(
                        sub_wave="F1a_groupb",
                        benchmark_id="TR-12",
                        arm_id=f"f1a_tr12_D{d_tag}_{treatment}_coupled_s{seed}",
                        treatment=treatment,
                        seed=seed,
                        tier="tier1",
                        config=cfg,
                        metadata={
                            "dilution_per_h": d_per_h,
                            "transit_time_h": 1.0 / d_per_h,
                            "washout_coupled": True,
                            "protease_half_life_s": t_half_coupled,
                            "pending_wave_f0_lock": pending_lock,
                            "bio_dt_s": arm_dt_s,
                            "n_replicates_arm": TIER1_N,
                        },
                    )
                )

    # Uncoupled D = 0.60 h^-1 washout negative control (10 arms)
    uncoupled_dt_s = bio_dt_for_arm(0.60, override_dt_s)
    for idx in range(TIER1_N):
        seed = SEED_BASE_TR12 + idx
        cfg = _build_track_d_vitro_config(
            seed=seed,
            bio_dt_s=uncoupled_dt_s,
            total_time_s=86400.0,
            dilution_per_h=0.60,
            carbon_boundary_mode="robin",
            carbon_conc_mm=ROBIN_C_FEED_MM,
            b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
            initial_strains=[
                _make_strain(strain_type=1, count=60, plasmids=["ColE2"]),
                _make_strain(strain_type=2, count=60, plasmids=[]),
            ],
            extra_keys={
                "plasmid_overrides": {
                    "ColE2": {"protease_half_life": BASE_PROTEASE_HALF_LIFE_S}
                }
            },
        )
        arms.append(
            WaveF1ArmSpec(
                sub_wave="F1a_groupb",
                benchmark_id="TR-12",
                arm_id=f"f1a_tr12_D0p6_cole2_producer_uncoupled_s{seed}",
                treatment="cole2_producer_uncoupled",
                seed=seed,
                tier="tier1",
                config=cfg,
                metadata={
                    "dilution_per_h": 0.60,
                    "transit_time_h": 1.0 / 0.60,
                    "washout_coupled": False,
                    "protease_half_life_s": BASE_PROTEASE_HALF_LIFE_S,
                    "pending_wave_f0_lock": pending_lock,
                    "bio_dt_s": uncoupled_dt_s,
                    "n_replicates_arm": TIER1_N,
                },
            )
        )

    # 2. Low-Fe Group B sensitivity bounds (non-prophage; excludes WS2A-ColB-FepA as positive control)
    # 2a. ColIa on CirA (2 x 10 = 20 arms)
    groupb_dt_s = bio_dt_for_arm(0.40, override_dt_s)
    for treatment in ("colia_producer", "kill_null"):
        sens_receptors = {"CirA": 0.0} if treatment == "kill_null" else None
        for idx in range(TIER1_N):
            seed = SEED_BASE_GROUPB + idx
            cfg = _build_track_d_vitro_config(
                seed=seed,
                bio_dt_s=groupb_dt_s,
                total_time_s=86400.0,
                dilution_per_h=0.40,
                carbon_boundary_mode="robin",
                carbon_conc_mm=ROBIN_C_FEED_MM,
                b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                siderophore_enabled=True,
                initial_strains=[
                    _make_strain(strain_type=1, count=60, plasmids=["ColIa"]),
                    _make_strain(
                        strain_type=2,
                        count=60,
                        plasmids=[],
                        receptor_expression=sens_receptors,
                    ),
                ],
                extra_keys={
                    "iron.initial_conc": LOW_FE_CONC_MOL_M3,
                    "iron.boundary_conc": LOW_FE_CONC_MOL_M3,
                    "kd_colicinIa_cirA": COLIA_CIRA_KD_MOL_M3,
                    "kd_lin_enterobactin": LIN_ENTEROBACTIN_KD_MOL_M3,
                },
            )
            arms.append(
                WaveF1ArmSpec(
                    sub_wave="F1a_groupb",
                    benchmark_id="GROUPB-COLIA",
                    arm_id=f"f1a_groupb_colia_{treatment}_s{seed}",
                    treatment=treatment,
                    seed=seed,
                    tier="tier1",
                    config=cfg,
                    metadata={
                        "colicin_group": "B",
                        "toxin": "ColIa",
                        "receptor": "CirA",
                        "non_prophage_only": True,
                        "excluded_positive_controls": list(EXCLUDED_POSITIVE_CONTROLS),
                        "iron_conc_mol_m3": LOW_FE_CONC_MOL_M3,
                        "kd_colicinIa_cirA_mol_m3": COLIA_CIRA_KD_MOL_M3,
                        "pending_wave_f0_lock": pending_lock,
                        "bio_dt_s": groupb_dt_s,
                        "n_replicates_arm": TIER1_N,
                    },
                )
            )

    # 2b. ColB on FepA Payne 1997 sensitivity bounds (4 x 10 = 40 arms)
    colb_arms_spec: tuple[tuple[str, str], ...] = (
        ("nominal", "colb_producer"),
        ("nominal", "kill_null"),
        ("high_shield", "colb_producer"),
        ("low_shield", "colb_producer"),
    )
    for bound_label, treatment in colb_arms_spec:
        kd_colb, kd_feent = PAYNE_1997_COLB_KD_BOUNDS_MOL_M3[bound_label]
        sens_receptors = {"FepA": 0.0} if treatment == "kill_null" else None
        for idx in range(TIER1_N):
            seed = SEED_BASE_GROUPB + idx
            cfg = _build_track_d_vitro_config(
                seed=seed,
                bio_dt_s=groupb_dt_s,
                total_time_s=86400.0,
                dilution_per_h=0.40,
                carbon_boundary_mode="robin",
                carbon_conc_mm=ROBIN_C_FEED_MM,
                b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                siderophore_enabled=True,
                initial_strains=[
                    _make_strain(strain_type=1, count=60, plasmids=["ColB"]),
                    _make_strain(
                        strain_type=2,
                        count=60,
                        plasmids=[],
                        receptor_expression=sens_receptors,
                    ),
                ],
                extra_keys={
                    "iron.initial_conc": LOW_FE_CONC_MOL_M3,
                    "iron.boundary_conc": LOW_FE_CONC_MOL_M3,
                    "kd_colicinB_fepA": kd_colb,
                    "kd_enterobactin": kd_feent,
                },
            )
            arms.append(
                WaveF1ArmSpec(
                    sub_wave="F1a_groupb",
                    benchmark_id="GROUPB-COLB-SENSITIVITY",
                    arm_id=f"f1a_groupb_colb_{bound_label}_{treatment}_s{seed}",
                    treatment=treatment,
                    seed=seed,
                    tier="tier1",
                    config=cfg,
                    metadata={
                        "colicin_group": "B",
                        "toxin": "ColB",
                        "receptor": "FepA",
                        "sensitivity_bound": bound_label,
                        "kd_colicinB_fepA_mol_m3": kd_colb,
                        "kd_enterobactin_mol_m3": kd_feent,
                        "kd_reference_pmid": "9268330",
                        "non_prophage_only": True,
                        "excluded_positive_controls": list(EXCLUDED_POSITIVE_CONTROLS),
                        "iron_conc_mol_m3": LOW_FE_CONC_MOL_M3,
                        "pending_wave_f0_lock": pending_lock,
                        "bio_dt_s": groupb_dt_s,
                        "n_replicates_arm": TIER1_N,
                    },
                )
            )

    _annotate_bio_dt_policy(arms, override_dt_s)
    _assert_sub_wave_ceiling("F1a_groupb", arms)
    return arms


def _build_col04_founder_arms(
    *,
    dt_s: float,
    pending_lock: bool,
) -> list[WaveF1ArmSpec]:
    """Build COL-04 closed-batch founder schedule arms (40+40+20+20 = 120)."""
    arms: list[WaveF1ArmSpec] = []
    for frac_label, n_prod, n_sens, n_reps, tier in COL04_FOUNDER_SCHEDULE:
        for treatment in ("cole2_producer", "kill_null"):
            sens_receptors = dict(CLEAN_KILL_NULL_RECEPTORS) if treatment == "kill_null" else None
            for idx in range(n_reps):
                seed = SEED_BASE_COL04 + idx
                cfg = _build_track_d_vitro_config(
                    seed=seed,
                    bio_dt_s=dt_s,
                    total_time_s=86400.0,
                    dilution_per_h=0.0,
                    carbon_boundary_mode="flux",
                    carbon_conc_mm=BATCH_C0_MM,
                    b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                    initial_strains=[
                        _make_strain(
                            strain_type=1,
                            count=n_prod,
                            plasmids=["ColE2"],
                            receptor_expression=(
                                dict(CLEAN_KILL_NULL_RECEPTORS) if treatment == "kill_null" else None
                            ),
                        ),
                        _make_strain(
                            strain_type=2,
                            count=n_sens,
                            plasmids=[],
                            receptor_expression=sens_receptors,
                        ),
                    ],
                    extra_keys={"kill_rate_colicin": 0.0} if treatment == "kill_null" else None,
                )
                arms.append(
                    WaveF1ArmSpec(
                        sub_wave="F1b",
                        benchmark_id="COL-04",
                        arm_id=f"f1b_col04_{frac_label}_{treatment}_s{seed}",
                        treatment=treatment,
                        seed=seed,
                        tier=tier,
                        config=cfg,
                        metadata={
                            "founder_label": frac_label,
                            "initial_producer_count": n_prod,
                            "initial_sensitive_count": n_sens,
                            "initial_producer_fraction": n_prod / float(n_prod + n_sens),
                            "n_replicates_arm": n_reps,
                            "statistical_tier": tier,
                            "pending_wave_f0_lock": pending_lock,
                            "bio_dt_s": dt_s,
                        },
                    )
                )

    return arms


def build_f1b_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build F1b (150 arms): COL-04 closed-batch Tier-2 rare-founder, COL-05, COL-06."""
    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    dt_s = bio_dt_for_arm(0.0, override_dt_s)
    arms: list[WaveF1ArmSpec] = []

    arms.extend(_build_col04_founder_arms(dt_s=dt_s, pending_lock=pending_lock))

    # 2. COL-05 30-min exogenous ColE2 filtrate kill assay (Kuhn 2023; n=10)
    for idx in range(TIER1_N):
        seed = SEED_BASE_COL05 + idx
        cfg = _build_track_d_vitro_config(
            seed=seed,
            bio_dt_s=dt_s,
            total_time_s=1800.0,  # 30 min
            dilution_per_h=0.0,
            carbon_boundary_mode="flux",
            carbon_conc_mm=BATCH_C0_MM,
            b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
            initial_strains=[
                _make_strain(strain_type=1, count=1000, plasmids=[]),
            ],
            extra_keys={
                "bacteriocin.exogenous_conc.ColE2": 1.0e-6,  # 1.0 nM filtrate
                "bacteriocin.exogenous_decay_rate": 0.0,
            },
        )
        arms.append(
            WaveF1ArmSpec(
                sub_wave="F1b",
                benchmark_id="COL-05",
                arm_id=f"f1b_col05_exogenous_cole2_s{seed}",
                treatment="exogenous_cole2_filtrate",
                seed=seed,
                tier="tier1",
                config=cfg,
                metadata={
                    "exogenous_cole2_mol_m3": 1.0e-6,
                    "assay_duration_s": 1800.0,
                    "n_replicates_arm": TIER1_N,
                    "statistical_tier": "tier1",
                    "pending_wave_f0_lock": pending_lock,
                    "bio_dt_s": dt_s,
                },
            )
        )

    # 3. COL-06 2D lattice 3-strain C-S-R coexistence (Kerr 2002; static vs mixed, 2 x 10 = 20 arms)
    for treatment, mix_flag in (("static_2d", False), ("mixed_control", True)):
        for idx in range(TIER1_N):
            seed = SEED_BASE_COL06 + idx
            cfg = _build_track_d_vitro_config(
                seed=seed,
                bio_dt_s=dt_s,
                total_time_s=86400.0,
                dilution_per_h=0.0,
                carbon_boundary_mode="flux",
                carbon_conc_mm=BATCH_C0_MM,
                b12_conc_mol_m3=B12_TITRATION_MOL_M3[0][1],
                domain_z_m=DOMAIN_2D_Z_M,
                mix_positions_each_step=mix_flag,
                initial_strains=[
                    _make_strain(strain_type=1, count=300, plasmids=["ColE2"]),
                    _make_strain(strain_type=2, count=300, plasmids=[]),
                    _make_strain(
                        strain_type=3,
                        count=300,
                        plasmids=[],
                        receptor_expression={"BtuB": 0.0},
                        growth_rate_multiplier=0.96,
                    ),
                ],
            )
            arms.append(
                WaveF1ArmSpec(
                    sub_wave="F1b",
                    benchmark_id="COL-06",
                    arm_id=f"f1b_col06_{treatment}_s{seed}",
                    treatment=treatment,
                    seed=seed,
                    tier="tier1",
                    config=cfg,
                    metadata={
                        "spatial_regime": treatment,
                        "mix_positions_each_step": mix_flag,
                        "domain_z_m": DOMAIN_2D_Z_M,
                        "n_replicates_arm": TIER1_N,
                        "statistical_tier": "tier1",
                        "pending_wave_f0_lock": pending_lock,
                        "bio_dt_s": dt_s,
                    },
                )
            )

    _annotate_bio_dt_policy(arms, override_dt_s)
    _assert_sub_wave_ceiling("F1b", arms)
    return arms


def build_f1c_cal_btub_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build the dedicated 40-arm well-mixed F1c BtuB calibration sub-wave."""
    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    dt_s = bio_dt_for_arm(0.40, override_dt_s)
    arms: list[WaveF1ArmSpec] = []
    for b12_label, b12_conc in F1C_CAL_B12_TITRATION_MOL_M3:
        for idx in range(TIER1_N):
            seed = SEED_BASE_F1C_CAL_BTUB + idx
            cfg = _build_track_d_vitro_config(
                seed=seed,
                bio_dt_s=dt_s,
                total_time_s=86400.0,
                dilution_per_h=0.40,
                carbon_boundary_mode="robin",
                carbon_conc_mm=ROBIN_C_FEED_MM,
                b12_conc_mol_m3=b12_conc,
                initial_strains=[
                    _make_strain(strain_type=1, count=60, plasmids=["ColE2"]),
                    _make_strain(strain_type=2, count=60, plasmids=[]),
                ],
                mix_positions_each_step=True,
                extra_keys={
                    "bacteriocin.sos_lysis_delay_mean_s": 3600.0,
                    "bacteriocin.sos_lysis_delay_cv": 0.5,
                    "bacteriocin.sos_growth_gate_exponent": 1.0,
                },
            )
            arms.append(
                WaveF1ArmSpec(
                    sub_wave="F1c_cal_btub",
                    benchmark_id="F1C-CAL-BTUB",
                    arm_id=f"f1c_cal_btub_b12_{b12_label}_s{seed}",
                    treatment="cole2_producer",
                    seed=seed,
                    tier="tier1",
                    config=cfg,
                    metadata={
                        "b12_label": b12_label,
                        "b12_conc_mol_m3": b12_conc,
                        "dilution_per_h": 0.40,
                        "calibration_role": "btub_b12_titration",
                        "producer_type_id": 1,
                        "sensitive_type_id": 2,
                        "t_start_s": 0.0,
                        "t_end_s": 86400.0,
                        "mix_positions_each_step": True,
                        "paired_spatial_calibration_benchmark": "HETERO60",
                        "sos_lysis_delay_mean_s": 3600.0,
                        "pending_wave_f0_lock": pending_lock,
                        "bio_dt_s": dt_s,
                        "n_replicates_arm": TIER1_N,
                    },
                )
            )
    _annotate_bio_dt_policy(arms, override_dt_s)
    _assert_sub_wave_ceiling("F1c_cal_btub", arms)
    return arms


def _f1c_clean_null_arm(arm: WaveF1ArmSpec) -> WaveF1ArmSpec:
    metadata = dict(arm.metadata)
    metadata.update(
        {
            "clean_kill_null_method": "kill_rate_colicin_zero_btub_expression_preserved",
            "source_wave_f1_arm_id": arm.arm_id,
            "paired_cole2_producer_arm_id": arm.arm_id.replace("kill_null", "cole2_producer"),
        }
    )
    return cast(
        WaveF1ArmSpec,
        replace(
            arm,
            sub_wave="F1c_clean_kill_null",
            arm_id=arm.arm_id.replace("kill_null", "clean_kill_null").replace("f1a_", "f1c_").replace("f1b_", "f1c_"),
            metadata=metadata,
        ),
    )


def build_f1c_clean_kill_null_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build the bounded 100-arm clean kill-null closure sub-wave.

    The COL-01/COL-04 kill-null arms reuse their original seed/treatment axes but
    preserve BtuB=1.0 receptor expression and disable killing through the parsed
    top-level ``kill_rate_colicin=0.0`` assay control.
    """
    kwargs = {
        "bio_dt_s": bio_dt_s,
        "wave_f0_signed_bio_dt": wave_f0_signed_bio_dt,
    }
    col01 = [
        arm
        for arm in build_f1a_core_configs(**kwargs)
        if arm.benchmark_id == "COL-01" and arm.treatment == "kill_null"
    ]
    col04 = [
        arm
        for arm in build_f1b_configs(**kwargs)
        if arm.benchmark_id == "COL-04" and arm.treatment == "kill_null"
    ]
    arms = [_f1c_clean_null_arm(arm) for arm in col01 + col04]
    if len(col01) != 40 or len(col04) != 60 or len(arms) != 100:
        raise ValueError(f"F1c clean kill-null invariant broken: COL-01={len(col01)}, COL-04={len(col04)}")
    _assert_sub_wave_ceiling("F1c_clean_kill_null", arms)
    return arms


def _annotate_bio_dt_policy(
    arms: list[WaveF1ArmSpec],
    override_dt_s: float | None,
) -> None:
    policy = (
        "explicit_scalar_override"
        if override_dt_s is not None
        else SIGNED_WAVE_F0_BIO_DT_POLICY
    )
    for arm in arms:
        arm.metadata["bio_dt_policy"] = policy


def _assert_sub_wave_ceiling(sub_wave: str, arms: list[WaveF1ArmSpec]) -> None:
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} has {len(arms)} arms, exceeding fractional ceiling "
            f"{MAX_ARMS_PER_SUB_WAVE}"
        )


def _assign_sub_wave(arms: list[WaveF1ArmSpec], sub_wave: str) -> list[WaveF1ArmSpec]:
    assigned = [replace(arm, sub_wave=sub_wave) for arm in arms]
    _assert_sub_wave_ceiling(sub_wave, assigned)
    return assigned


def _split_f1a_core(arms: list[WaveF1ArmSpec], sub_wave: str) -> list[WaveF1ArmSpec]:
    """Split the unchanged 100 core arms into 40/40 COL-01 parts plus hetero60."""
    col01 = [arm for arm in arms if arm.benchmark_id == "COL-01"]
    hetero = [arm for arm in arms if arm.benchmark_id == "HETERO60"]
    if len(col01) != 80 or len(hetero) != 20:
        raise ValueError(f"F1a_core split invariant broken: COL-01={len(col01)}, HETERO60={len(hetero)}")
    parts = {
        "F1a_core_part1": col01[:40],
        "F1a_core_part2": col01[40:],
        "F1a_core_hetero": hetero,
    }
    return _assign_sub_wave(parts[sub_wave], sub_wave)


def _split_f1a_groupb(arms: list[WaveF1ArmSpec], sub_wave: str) -> list[WaveF1ArmSpec]:
    """Split unchanged group-B/TR-12 arms into coupled-TR-12 and remaining arms."""
    coupled_tr12 = [
        arm
        for arm in arms
        if arm.benchmark_id == "TR-12" and arm.metadata.get("washout_coupled") is True
    ]
    remainder = [arm for arm in arms if arm not in coupled_tr12]
    if len(coupled_tr12) != 80 or len(remainder) != 70:
        raise ValueError(
            f"F1a_groupb split invariant broken: coupled={len(coupled_tr12)}, remainder={len(remainder)}"
        )
    parts = {
        "F1a_groupb_part1": coupled_tr12,
        "F1a_groupb_part2": remainder,
    }
    return _assign_sub_wave(parts[sub_wave], sub_wave)


def build_wave_f1_sub_wave(
    sub_wave: str,
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> list[WaveF1ArmSpec]:
    """Build configs for one named bounded Wave F1 sub-wave."""
    kwargs = {
        "bio_dt_s": bio_dt_s,
        "wave_f0_signed_bio_dt": wave_f0_signed_bio_dt,
    }
    if sub_wave in {"F1a_core_part1", "F1a_core_part2", "F1a_core_hetero"}:
        return _split_f1a_core(build_f1a_core_configs(**kwargs), sub_wave)
    if sub_wave in {"F1a_groupb_part1", "F1a_groupb_part2"}:
        return _split_f1a_groupb(build_f1a_groupb_configs(**kwargs), sub_wave)
    if sub_wave == "F1b":
        return build_f1b_configs(**kwargs)
    if sub_wave == "F1c_cal_btub":
        return build_f1c_cal_btub_configs(**kwargs)
    if sub_wave == "F1c_clean_kill_null":
        return build_f1c_clean_kill_null_configs(**kwargs)
    raise ValueError(
        f"Unknown Wave F1 sub-wave {sub_wave!r}; expected one of {WAVE_F1_SUB_WAVES + WAVE_F1C_SUB_WAVES}"
    )


def build_all_wave_f1_configs(
    *,
    bio_dt_s: float | None = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> dict[str, list[WaveF1ArmSpec]]:
    """Build all bounded Wave F1 sub-waves."""
    return {
        name: build_wave_f1_sub_wave(
            name,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
        )
        for name in WAVE_F1_SUB_WAVES
    }
