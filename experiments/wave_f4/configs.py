"""Gated two-stage GPU vivo config generators for Cycle 8 Wave F4 (F4a + F4b).

Matches exact C++ JSON parser keys from ``src/io/config_json.cpp``,
``src/io/input_parser.cpp``, ``src/genome/plasmid.cpp``, and
``experiments/wave_f0/configs.py``.  Never modifies shipped C++ defaults,
never backfills the cancelled 4,012-arm Prophage Core v2 campaign, and caps
every GPU wave strictly at ``<= 160`` arms and ``<= 50`` GPU-h.
"""

from __future__ import annotations

import math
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
from campaign_numerics import validate_campaign_numerics
from prophage_biocontainment.design import build_factorial_config

from wave_f4 import (
    ALLOWED_BIO_DT_S,
    COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION,
    COMPARATOR_MIN_SURVIVAL_FRACTION,
    DEFAULT_BIO_DT_S,
    DEFAULT_MAX_CLIP_RATIO,
    DRY_RUN_COMPARATOR_TAG,
    EXCLUDED_POSITIVE_CONTROLS,
    LEGACY_FORBIDDEN_CONFIG_KEYS,
    MAX_GPU_ARMS_PER_WAVE,
    TIER1_LABEL,
    TIER2_LABEL,
    WAVE_F4B_SUB_WAVES,
)

CAMPAIGN_TAG = "Wave F4"
OXYGEN_PRESET_KEY = "oxygen.preset"
OXYGEN_PRESET_DTN = "tissue_robin_healthy_dtn"

VIVO_STAGE0_DOMAIN_XY_M = 2.0e-4  # 200 um
VIVO_STAGE0_DOMAIN_Z_M = 1.5e-4   # 150 um
VIVO_STAGE0_GRID_DX_M = 5.0e-6    # exact 40 x 40 x 30 grid
VIVO_HORIZON_S = 864000.0         # 10 days (day-5 checkpoint at 432,000 s)
VIVO_DAY5_CHECKPOINT_S = 432000.0
VIVO_SUMMARY_CADENCE_S = 3600.0   # hourly cumulative summary rows
VIVO_AGENTS_CADENCE_S = 86400.0   # daily agent snapshots

# C++ MucinChargeConfig defaults (src/genome/plasmid.h:18-23)
MUCIN_CHARGE_R_MIN = 1.2
MUCIN_CHARGE_AMPLITUDE = 60.0
MUCIN_CHARGE_DZ_HALF = 1.35
MUCIN_CHARGE_WIDTH = 1.0
MUCIN_CHARGE_PH = 7.0

# Effective free BtuB competitor B12 concentrations in mol/m^3 (= mM)
B12_CONC_MOL_M3: dict[str, float] = {
    "1pM": 1.0e-9,
    "3nM": 3.0e-6,
    "44p3nM": 4.43e-5,
    "1uM": 1.0e-3,
}

# ColE1 2x2 charge (pI) x burst decomposition grid (4 x 10 = 40 GPU arms)
COLE1_PI_GRID: tuple[float, ...] = (9.0, 6.5)
COLE1_BURST_GRID: tuple[float, ...] = (1.0e5, 5.0e4)

F4A_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20280401, 20280411))  # 10 seeds per F4a arm
F4B_DEFAULT_SEEDS: tuple[int, ...] = tuple(range(20280501, 20280521))  # n = 20 paired

COMMON_VIVO_STAGE0_DELTA: dict[str, Any] = {
    "domain_x": VIVO_STAGE0_DOMAIN_XY_M,
    "domain_y": VIVO_STAGE0_DOMAIN_XY_M,
    "domain_z": VIVO_STAGE0_DOMAIN_Z_M,
    "mucus_thickness": VIVO_STAGE0_DOMAIN_Z_M,
    "grid_dx": VIVO_STAGE0_GRID_DX_M,
    "total_time": VIVO_HORIZON_S,
    "output_interval": VIVO_SUMMARY_CADENCE_S,
    "gpu_enabled": True,
    OXYGEN_PRESET_KEY: OXYGEN_PRESET_DTN,
    "oxygen.luminal_robin_enabled": True,
    "oxygen.luminal_dtn_auto": True,
    "oxygen.robin_face_extrapolated": True,
    "closure.enforce_reaction_clip": True,
    "closure.reaction_clip_tolerance_fraction": 0.0,
    "closure.all_species_clip_to_flux_max": DEFAULT_MAX_CLIP_RATIO,
    "qssa.drift_envelope_policy": "auto",
    "qssa.fmm_near_cutoff": 2.0e-5,
    "siderophore.enabled": True,
}

# Expected DNase damage arm set (nuclease_only_immunity symmetry check)
DNASE_DAMAGE_TREATMENTS: frozenset[str] = frozenset({"cole2", "cole2_sublethal_dnase"})
NON_DNASE_OR_NULL_TREATMENTS: frozenset[str] = frozenset(
    {"null", "cole2_kill_null", "cole1", "matched_non_dnase_comparator"}
)


@dataclass(frozen=True)
class WaveF4ArmSpec:
    """Single Wave F4 GPU simulation arm configuration and provenance metadata."""

    stage: str
    sub_wave: str
    arm_id: str
    group_id: str
    treatment: str
    community: str
    producer_state: str
    b12_label: str
    seed: int
    tier: str
    config: dict[str, Any]
    metadata: dict[str, Any]


def retardation_from_pI(
    pI: float,
    *,
    r_min: float = MUCIN_CHARGE_R_MIN,
    amplitude: float = MUCIN_CHARGE_AMPLITUDE,
    dz_half: float = MUCIN_CHARGE_DZ_HALF,
    width: float = MUCIN_CHARGE_WIDTH,
    ph: float = MUCIN_CHARGE_PH,
) -> float:
    """Exact mirror of C++ ``retardation_from_pI`` (``src/genome/plasmid.cpp:30-35``)."""
    if not math.isfinite(pI):
        raise ValueError(f"pI must be finite, got {pI!r}")
    charge_exponent = (dz_half - (float(pI) - ph)) / width
    return float(r_min + amplitude / (1.0 + math.pow(10.0, charge_exponent)))


def format_cole1_candidate_id(pI: float, burst_size: float) -> str:
    """Canonical candidate identifier for one ColE1 (pI, burst_size) decomposition cell."""
    pi_tag = f"{float(pI):.1f}".replace(".", "p")
    burst_tag = f"{float(burst_size):.0e}".replace("+0", "").replace("+", "")
    return f"cole1_pI{pi_tag}_burst{burst_tag}"


def resolve_bio_dt(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
) -> tuple[float, bool]:
    """Validate ``bio_dt`` against allowed Stage-0 values and return ``(dt_s, pending_lock)``."""
    chosen = float(wave_f0_signed_bio_dt if wave_f0_signed_bio_dt is not None else bio_dt_s)
    if chosen not in ALLOWED_BIO_DT_S:
        raise ValueError(
            f"Wave F4 bio_dt_s must be in {ALLOWED_BIO_DT_S}, got {chosen!r}"
        )
    pending_lock = wave_f0_signed_bio_dt is None
    return chosen, pending_lock


def _find_forbidden_legacy_keys(obj: Any, prefix: str = "") -> list[str]:
    """Recursively scan a config mapping for forbidden legacy prophage/bacteriocin keys."""
    found: list[str] = []
    if not isinstance(obj, dict):
        return found
    for key, val in obj.items():
        full_key = f"{prefix}.{key}" if prefix else str(key)
        if key in LEGACY_FORBIDDEN_CONFIG_KEYS or full_key in LEGACY_FORBIDDEN_CONFIG_KEYS:
            found.append(full_key)
        if isinstance(val, dict):
            found.extend(_find_forbidden_legacy_keys(val, full_key))
    return found


def validate_wave_f4_config(
    cfg: dict[str, Any],
    *,
    context: str,
    expect_dnase_damage: bool | None = None,
) -> None:
    """Fail-closed validation of Stage-0 vivo GPU physics, numerics, and symmetry."""
    legacy_hits = _find_forbidden_legacy_keys(cfg)
    if legacy_hits:
        raise ValueError(
            f"{context}: forbidden legacy config key(s) present: {sorted(set(legacy_hits))}"
        )

    if cfg.get("gpu_enabled") is not True:
        raise ValueError(f"{context}: Wave F4 requires gpu_enabled=True, got {cfg.get('gpu_enabled')!r}")

    bio_dt = cfg.get("bio_dt")
    if not isinstance(bio_dt, (int, float)) or float(bio_dt) not in ALLOWED_BIO_DT_S:
        raise ValueError(f"{context}: bio_dt={bio_dt!r} not in {ALLOWED_BIO_DT_S}")

    if cfg.get(OXYGEN_PRESET_KEY) != OXYGEN_PRESET_DTN:
        raise ValueError(
            f"{context}: requires {OXYGEN_PRESET_KEY}={OXYGEN_PRESET_DTN!r}, "
            f"got {cfg.get(OXYGEN_PRESET_KEY)!r}"
        )

    clip_max = cfg.get("closure.all_species_clip_to_flux_max")
    if (
        not isinstance(clip_max, (int, float))
        or not math.isfinite(float(clip_max))
        or float(clip_max) <= 0.0
        or float(clip_max) > DEFAULT_MAX_CLIP_RATIO
    ):
        raise ValueError(
            f"{context}: closure.all_species_clip_to_flux_max must be in (0, {DEFAULT_MAX_CLIP_RATIO}], "
            f"got {clip_max!r}"
        )

    prophage = cfg.get("prophage")
    if not isinstance(prophage, dict) or prophage.get("enabled") is not True:
        raise ValueError(f"{context}: requires prophage.enabled=True")

    ros_scale = prophage.get("ros_hazard_scale")
    if (
        not isinstance(ros_scale, (int, float))
        or not math.isfinite(float(ros_scale))
        or float(ros_scale) < 0.0
    ):
        raise ValueError(
            f"{context}: requires finite non-negative prophage.ros_hazard_scale, got {ros_scale!r}"
        )

    nuc_weight = prophage.get("nuclease_damage_weight")
    if (
        not isinstance(nuc_weight, (int, float))
        or not math.isfinite(float(nuc_weight))
        or float(nuc_weight) < 0.0
    ):
        raise ValueError(
            f"{context}: requires finite non-negative prophage.nuclease_damage_weight, got {nuc_weight!r}"
        )

    if expect_dnase_damage is True and float(nuc_weight) <= 0.0:
        raise ValueError(
            f"{context}: DNase damage arm requires prophage.nuclease_damage_weight > 0, got {nuc_weight!r}"
        )
    if expect_dnase_damage is False and not math.isclose(float(nuc_weight), 0.0, abs_tol=1.0e-15):
        raise ValueError(
            f"{context}: non-DNase / kill-null arm violates nuclease_only_immunity symmetry "
            f"(prophage.nuclease_damage_weight={nuc_weight!r} != 0.0)"
        )

    if "receptor.btub_competitor_conc" in cfg:
        raise ValueError(
            f"{context}: legacy lowercase 'receptor.btub_competitor_conc' must be normalized "
            "to 'receptor.btuB_competitor_conc'"
        )
    btub = cfg.get("receptor.btuB_competitor_conc")
    b12_init = cfg.get("b12_initial_conc")
    if (
        not isinstance(btub, (int, float))
        or not isinstance(b12_init, (int, float))
        or not math.isclose(float(btub), float(b12_init), rel_tol=0.0, abs_tol=1.0e-18)
    ):
        raise ValueError(
            f"{context}: receptor.btuB_competitor_conc ({btub!r}) must match b12_initial_conc ({b12_init!r})"
        )

    # Validate plasmid_overrides keys strictly match C++ InputParser allowlist
    overrides = cfg.get("plasmid_overrides")
    if overrides is not None:
        if not isinstance(overrides, dict):
            raise ValueError(f"{context}: plasmid_overrides must be a dict")
        allowed_fields = {"retardation", "diff_coeff", "burst_size", "protease_half_life", "release_mode"}
        for plasmid_name, fields in overrides.items():
            if not isinstance(fields, dict):
                raise TypeError(f"{context}: plasmid_overrides[{plasmid_name!r}] must be a dict")
            unknown = sorted(set(fields.keys()) - allowed_fields)
            if unknown:
                raise ValueError(
                    f"{context}: plasmid_overrides[{plasmid_name!r}] has unsupported C++ field(s) {unknown}"
                )

    validate_locked_physics_pins(cfg, physical_regime="vivo")
    validate_campaign_numerics(cfg, context)


def _build_vivo_stage0_arm_config(
    *,
    seed: int,
    b12_label: str,
    community: str,
    producer_state: str,
    toxin_arm: str,
    bio_dt_s: float,
    cole1_pI: float | None = None,
    cole1_burst_size: float | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build one Stage-0 DtN GPU vivo_core arm config validated fail-closed."""
    if b12_label not in B12_CONC_MOL_M3:
        raise ValueError(f"Unsupported Wave F4 B12 label {b12_label!r}; expected one of {tuple(B12_CONC_MOL_M3)}")

    # build_factorial_config only accepts 1pM / 1uM; pass 1pM and overlay exact B12 level below.
    base_b12_label = b12_label if b12_label in ("1pM", "1uM") else "1pM"
    cfg, base_meta = build_factorial_config(
        community=community,
        physical_regime="vivo",
        b12_label=base_b12_label,
        producer_state=producer_state,
        toxin_arm=toxin_arm,
        seed=seed,
        operating_point_version="v2_locked",
    )

    cfg.update(deepcopy(COMMON_VIVO_STAGE0_DELTA))
    cfg["bio_dt"] = float(bio_dt_s)
    summary_steps = max(1, round(VIVO_SUMMARY_CADENCE_S / float(bio_dt_s)))
    agents_steps = max(1, round(VIVO_AGENTS_CADENCE_S / float(bio_dt_s)))
    cfg["hdf5"] = {
        "schedule": {
            "summary": summary_steps,
            "agents": agents_steps,
            "grid": 0,
            "lineage": 0,
            "genome": 0,
            "provenance": 0,
        }
    }

    # Exact Stage-0 prophage & BtuB competitor normalization
    cfg["prophage"]["enabled"] = True
    cfg["prophage"]["ros_hazard_scale"] = 1.0
    cfg["prophage.enabled"] = True

    b12_val = B12_CONC_MOL_M3[b12_label]
    cfg.pop("receptor.btub_competitor_conc", None)
    cfg["b12_initial_conc"] = b12_val
    cfg["receptor.btuB_competitor_conc"] = b12_val

    # Preserve healthy DtN oxygen scavenging for murine_monoxenic as locked in physics_pins.py
    apply_locked_physics_pins(cfg, physical_regime="vivo")

    # Apply ColE1 charge (via C++ retardation_from_pI) & burst overrides when requested
    extra_meta: dict[str, Any] = {
        "b12_label": b12_label,
        "b12_effective_free_mol_m3": b12_val,
        "bio_dt_s": float(bio_dt_s),
        "nuclease_only_immunity_enforced": True,
        "day5_checkpoint_s": VIVO_DAY5_CHECKPOINT_S,
        "horizon_s": VIVO_HORIZON_S,
    }
    if cole1_pI is not None or cole1_burst_size is not None:
        if toxin_arm != "cole1":
            raise ValueError("ColE1 pI/burst overrides apply only to toxin_arm='cole1'")
        eff_pI = 9.0 if cole1_pI is None else float(cole1_pI)
        eff_burst = 1.0e5 if cole1_burst_size is None else float(cole1_burst_size)
        eff_retardation = retardation_from_pI(eff_pI)
        cfg["plasmid_overrides"] = {
            "ColE1": {
                "retardation": eff_retardation,
                "burst_size": eff_burst,
            }
        }
        extra_meta.update(
            {
                "comparator_candidate_id": format_cole1_candidate_id(eff_pI, eff_burst),
                "cole1_pI": eff_pI,
                "cole1_retardation": eff_retardation,
                "cole1_burst_size": eff_burst,
            }
        )

    expect_dnase = toxin_arm in DNASE_DAMAGE_TREATMENTS
    validate_wave_f4_config(
        cfg,
        context=f"{CAMPAIGN_TAG} {community}/{producer_state}/{toxin_arm}/{b12_label}/s{seed}",
        expect_dnase_damage=expect_dnase,
    )
    merged_meta = {**base_meta, **extra_meta}
    return cfg, merged_meta


def build_f4a_configs(
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4A_DEFAULT_SEEDS,
) -> list[WaveF4ArmSpec]:
    """Build Stage F4a Tier-1 exploratory GPU screen (100 arms, n=10/arm, <= 160 cap).

    Composition:
    1. ColE1 charge/burst comparator decomposition (4 x 10 = 40 arms):
       ``pI in {9.0, 6.5}`` x ``burst in {1.0e5, 5.0e4}`` in ``human_commensal``
       ``vivo_core`` at ``1 pM`` B12.
    2. B12 shielding & phase-boundary screen (6 x 10 = 60 arms):
       - ``human_commensal`` ``cole2`` at ``{1pM, 3nM, 44p3nM, 1uM}`` (40 arms)
       - ``human_commensal`` ``cole2_kill_null`` at ``1pM`` (10 arms)
       - ``murine_monoxenic`` ``cole2`` at ``1pM`` low-competitor check (10 arms)
    """
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms: list[WaveF4ArmSpec] = []

    # 1. ColE1 2x2 charge/burst comparator decomposition (40 arms)
    for pI in COLE1_PI_GRID:
        for burst in COLE1_BURST_GRID:
            cand_id = format_cole1_candidate_id(pI, burst)
            for seed in seeds:
                cfg, meta = _build_vivo_stage0_arm_config(
                    seed=seed,
                    b12_label="1pM",
                    community="human_commensal",
                    producer_state="susceptible",
                    toxin_arm="cole1",
                    bio_dt_s=dt_s,
                    cole1_pI=pI,
                    cole1_burst_size=burst,
                )
                meta["screen_component"] = "cole1_comparator_decomposition"
                meta["statistical_tier"] = TIER1_LABEL
                meta["pending_wave_f0_lock"] = pending_lock
                arms.append(
                    WaveF4ArmSpec(
                        stage="F4a",
                        sub_wave="F4a",
                        arm_id=f"f4a_{cand_id}_1pM_s{seed}",
                        group_id=f"comparator:{cand_id}",
                        treatment="cole1",
                        community="human_commensal",
                        producer_state="susceptible",
                        b12_label="1pM",
                        seed=seed,
                        tier=TIER1_LABEL,
                        config=cfg,
                        metadata=meta,
                    )
                )

    # 2. B12 shielding & phase-boundary screen (60 arms)
    b12_screen_cells: tuple[tuple[str, str, str, str], ...] = (
        ("human_commensal", "cole2", "1pM", "b12_shielding_and_phase_boundary"),
        ("human_commensal", "cole2", "3nM", "b12_phase_boundary_intermediate"),
        ("human_commensal", "cole2", "44p3nM", "b12_phase_boundary_intermediate"),
        ("human_commensal", "cole2", "1uM", "b12_shielding_and_phase_boundary"),
        ("human_commensal", "cole2_kill_null", "1pM", "b12_carriage_matched_kill_null"),
        ("murine_monoxenic", "cole2", "1pM", "murine_monoxenic_low_competitor_check"),
    )
    for community, toxin_arm, b12_label, component in b12_screen_cells:
        comm_tag = "human" if community == "human_commensal" else "murine"
        for seed in seeds:
            cfg, meta = _build_vivo_stage0_arm_config(
                seed=seed,
                b12_label=b12_label,
                community=community,
                producer_state="susceptible",
                toxin_arm=toxin_arm,
                bio_dt_s=dt_s,
            )
            meta["screen_component"] = component
            meta["statistical_tier"] = TIER1_LABEL
            meta["pending_wave_f0_lock"] = pending_lock
            arms.append(
                WaveF4ArmSpec(
                    stage="F4a",
                    sub_wave="F4a",
                    arm_id=f"f4a_{comm_tag}_{toxin_arm}_{b12_label}_s{seed}",
                    group_id=f"phase_screen:{comm_tag}:{toxin_arm}:{b12_label}",
                    treatment=toxin_arm,
                    community=community,
                    producer_state="susceptible",
                    b12_label=b12_label,
                    seed=seed,
                    tier=TIER1_LABEL,
                    config=cfg,
                    metadata=meta,
                )
            )

    if len(arms) > MAX_GPU_ARMS_PER_WAVE:
        raise ValueError(
            f"Wave F4a generated {len(arms)} GPU arms, exceeding cap {MAX_GPU_ARMS_PER_WAVE}"
        )
    return arms


def make_dry_run_comparator_selection(
    *,
    pI: float = 6.5,
    burst_size: float = 5.0e4,
) -> dict[str, Any]:
    """Construct an explicit NOT_FOR_PRODUCTION comparator record for unit tests only."""
    cand_id = format_cole1_candidate_id(pI, burst_size)
    return {
        "schema_version": "wave_f4a_comparator_selection.v1",
        "status": "DRY_RUN_NOT_FOR_PRODUCTION",
        "production_tag": DRY_RUN_COMPARATOR_TAG,
        "comparator_gate_passed": True,
        "selected_comparator": {
            "candidate_id": cand_id,
            "plasmid": "ColE1",
            "cole1_pI": float(pI),
            "cole1_retardation": retardation_from_pI(pI),
            "cole1_burst_size": float(burst_size),
            "competitor_survival_fraction": 1.0,
            "day5_lysogen_retention_median": 0.50,
            "day5_lysogen_retention_pass_fraction": 1.0,
        },
        "selection_sha256": "dry_run_not_for_production",
    }


def validate_comparator_selection_record(
    selection: dict[str, Any],
    *,
    allow_dry_run: bool = False,
) -> dict[str, Any]:
    """Fail-closed validation of a signed F4a comparator selection record."""
    if not isinstance(selection, dict):
        raise TypeError("F4b requires a valid f4a_comparator_selection.json mapping")

    is_dry_run = selection.get("production_tag") == DRY_RUN_COMPARATOR_TAG or (
        selection.get("status") == "DRY_RUN_NOT_FOR_PRODUCTION"
    )
    if is_dry_run and not allow_dry_run:
        raise ValueError(
            f"Refusing {DRY_RUN_COMPARATOR_TAG} comparator selection for production Wave F4b generation"
        )

    if not is_dry_run and selection.get("status") != "PASSED_F4A_COMPARATOR_GATE":
        raise ValueError(
            f"F4a comparator selection did not pass gate: status={selection.get('status')!r}"
        )

    if selection.get("comparator_gate_passed") is not True:
        raise ValueError("F4a comparator selection has comparator_gate_passed != True")

    chosen = selection.get("selected_comparator")
    if not isinstance(chosen, dict):
        raise TypeError("F4a comparator selection is missing 'selected_comparator' object")

    cand_id = str(chosen.get("candidate_id", ""))
    if cand_id in EXCLUDED_POSITIVE_CONTROLS or "ColB" in cand_id:
        raise ValueError(f"Excluded positive control {cand_id!r} cannot be selected as F4b comparator")

    surv = chosen.get("competitor_survival_fraction")
    if (
        not isinstance(surv, (int, float))
        or not math.isfinite(float(surv))
        or float(surv) < COMPARATOR_MIN_SURVIVAL_FRACTION
    ):
        raise ValueError(
            f"Selected comparator competitor_survival_fraction={surv!r} "
            f"< {COMPARATOR_MIN_SURVIVAL_FRACTION:.2f} gate"
        )

    lys_med = chosen.get("day5_lysogen_retention_median")
    if (
        not isinstance(lys_med, (int, float))
        or not math.isfinite(float(lys_med))
        or float(lys_med) < COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION
    ):
        raise ValueError(
            f"Selected comparator day5_lysogen_retention_median={lys_med!r} "
            f"< {COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION:.2f} gate"
        )

    pI = float(chosen["cole1_pI"])
    burst = float(chosen["cole1_burst_size"])
    if not (math.isfinite(pI) and math.isfinite(burst) and burst > 0.0):
        raise ValueError(f"Invalid comparator physical parameters: pI={pI!r}, burst={burst!r}")

    return {
        "candidate_id": cand_id or format_cole1_candidate_id(pI, burst),
        "plasmid": str(chosen.get("plasmid", "ColE1")),
        "cole1_pI": pI,
        "cole1_retardation": retardation_from_pI(pI),
        "cole1_burst_size": burst,
        "competitor_survival_fraction": float(surv),
        "day5_lysogen_retention_median": float(lys_med),
        "is_dry_run": is_dry_run,
        "production_tag": DRY_RUN_COMPARATOR_TAG if is_dry_run else "PRODUCTION_SIGNED_F4A",
    }


def build_f4b_sub_wave_configs(
    sub_wave: str,
    *,
    comparator_selection: dict[str, Any],
    allow_dry_run_comparator: bool = False,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    seeds: tuple[int, ...] = F4B_DEFAULT_SEEDS,
) -> list[WaveF4ArmSpec]:
    """Build one bounded Stage F4b Tier-2 confirmatory sub-wave (140 GPU arms, n=20/arm paired).

    - ``F4b_primary`` (140 arms, ``susceptible`` producer):
      ``B12 in {1pM, 1uM}`` x ``{cole2, cole2_kill_null, matched_non_dnase_comparator}`` (120 arms)
      + ``1pM`` ``null`` plasmid-free reference (20 arms).
    - ``F4b_interaction`` (140 arms):
      ``inducible_lysogen`` producer x ``B12 in {1pM, 1uM}`` x
      ``{cole2, cole2_kill_null, matched_non_dnase_comparator}`` (120 arms)
      + ``susceptible`` producer x ``1pM`` ``cole2_sublethal_dnase`` (20 arms).
    """
    if sub_wave not in WAVE_F4B_SUB_WAVES:
        raise ValueError(f"Unknown Wave F4b sub_wave {sub_wave!r}; expected one of {WAVE_F4B_SUB_WAVES}")

    comp = validate_comparator_selection_record(
        comparator_selection,
        allow_dry_run=allow_dry_run_comparator,
    )
    dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )

    if sub_wave == "F4b_primary":
        cells: tuple[tuple[str, str, str], ...] = (
            ("susceptible", "null", "1pM"),
            ("susceptible", "cole2", "1pM"),
            ("susceptible", "cole2", "1uM"),
            ("susceptible", "cole2_kill_null", "1pM"),
            ("susceptible", "cole2_kill_null", "1uM"),
            ("susceptible", "matched_non_dnase_comparator", "1pM"),
            ("susceptible", "matched_non_dnase_comparator", "1uM"),
        )
    else:
        cells = (
            ("inducible_lysogen", "cole2", "1pM"),
            ("inducible_lysogen", "cole2", "1uM"),
            ("inducible_lysogen", "cole2_kill_null", "1pM"),
            ("inducible_lysogen", "cole2_kill_null", "1uM"),
            ("inducible_lysogen", "matched_non_dnase_comparator", "1pM"),
            ("inducible_lysogen", "matched_non_dnase_comparator", "1uM"),
            ("susceptible", "cole2_sublethal_dnase", "1pM"),
        )

    arms: list[WaveF4ArmSpec] = []
    for producer_state, treatment_label, b12_label in cells:
        engine_toxin_arm = "cole1" if treatment_label == "matched_non_dnase_comparator" else treatment_label
        cole1_pI = comp["cole1_pI"] if treatment_label == "matched_non_dnase_comparator" else None
        cole1_burst = comp["cole1_burst_size"] if treatment_label == "matched_non_dnase_comparator" else None
        p_tag = "susc" if producer_state == "susceptible" else "indlys"
        for seed in seeds:
            cfg, meta = _build_vivo_stage0_arm_config(
                seed=seed,
                b12_label=b12_label,
                community="human_commensal",
                producer_state=producer_state,
                toxin_arm=engine_toxin_arm,
                bio_dt_s=dt_s,
                cole1_pI=cole1_pI,
                cole1_burst_size=cole1_burst,
            )
            meta["statistical_tier"] = TIER2_LABEL
            meta["paired_seed"] = seed
            meta["treatment_label"] = treatment_label
            meta["pending_wave_f0_lock"] = pending_lock
            meta["comparator_production_tag"] = comp["production_tag"]
            if treatment_label == "matched_non_dnase_comparator":
                meta["matched_comparator_id"] = comp["candidate_id"]
            arms.append(
                WaveF4ArmSpec(
                    stage="F4b",
                    sub_wave=sub_wave,
                    arm_id=f"{sub_wave.lower()}_{p_tag}_{treatment_label}_{b12_label}_s{seed}",
                    group_id=f"{sub_wave}:{producer_state}:{treatment_label}:{b12_label}",
                    treatment=treatment_label,
                    community="human_commensal",
                    producer_state=producer_state,
                    b12_label=b12_label,
                    seed=seed,
                    tier=TIER2_LABEL,
                    config=cfg,
                    metadata=meta,
                )
            )

    if len(arms) > MAX_GPU_ARMS_PER_WAVE:
        raise ValueError(
            f"Wave {sub_wave} generated {len(arms)} GPU arms, exceeding cap {MAX_GPU_ARMS_PER_WAVE}"
        )
    return arms
