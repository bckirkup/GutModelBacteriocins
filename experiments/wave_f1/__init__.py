"""Cycle 7 Wave F1 Track D in vitro harness and T_unit_patch bootstrap refit."""

from __future__ import annotations

WAVE_F1_SUB_WAVES: tuple[str, ...] = (
    "F1a_core_part1",
    "F1a_core_part2",
    "F1a_core_hetero",
    "F1a_groupb_part1",
    "F1a_groupb_part2",
    "F1b",
)
WAVE_F1C_SUB_WAVES: tuple[str, ...] = (
    "F1c_cal_btub",
    "F1c_clean_kill_null",
)
MAX_ARMS_PER_SUB_WAVE: int = 150
MAX_CPU_HOURS_PER_SUB_WAVE: float = 40.0
SUB_WAVE_CPU_HOUR_CEILINGS: dict[str, float] = {
    "F1c_cal_btub": 45.0,
    "F1c_clean_kill_null": 60.0,
}


def cpu_hour_ceiling_for_sub_wave(sub_wave: str) -> float:
    """Return the bounded CPU-hour ceiling authorized for one sub-wave."""
    return float(SUB_WAVE_CPU_HOUR_CEILINGS.get(sub_wave, MAX_CPU_HOURS_PER_SUB_WAVE))
ALLOWED_BIO_DT_S: tuple[float, ...] = (60.0, 15.0, 5.0)
DEFAULT_BIO_DT_S: float | None = None

LOW_D_MAX_DILUTION_PER_H: float = 0.1
LOW_D_BIO_DT_S: float = 60.0
HIGH_D_BIO_DT_S: float = 15.0
SIGNED_WAVE_F0_BIO_DT_POLICY: str = "wave_f0_regime_stratified_lock.v1"
WAVE_F0_BIO_DT_LOCK: dict[str, object] = {
    "schema_version": "wave_f0_bio_dt_lock.v1",
    "selection_status": "locked_from_signed_27of27_wave_f0",
    "source_pr": 613,
    "low_D": {"criterion": "D <= 0.1 h^-1", "bio_dt_s": LOW_D_BIO_DT_S},
    "high_D": {"criterion": "D > 0.1 h^-1", "bio_dt_s": HIGH_D_BIO_DT_S},
}

BIOSAFETY_SCOPE_BOUNDARIES: dict[str, int | bool] = {
    "conjugation_modeled": 0,
    "transduction_modeled": False,
    "orthogonal_kill_switch_required": True,
}

EXCLUDED_POSITIVE_CONTROLS: tuple[str, ...] = ("WS2A-ColB-FepA",)
EXCLUDED_LITERATURE: dict[str, str] = {
    "WS2A-ColB-FepA": "EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL",
    "Mailhe 2018": "EXCLUDED_RETRACTED",
    "Pasqualini 2023": "EXCLUDED_UNREVIEWED_PREPRINT",
    "Shoemaker 2023": "EXCLUDED_UNREVIEWED_PREPRINT",
}

__all__ = [
    "ALLOWED_BIO_DT_S",
    "BIOSAFETY_SCOPE_BOUNDARIES",
    "DEFAULT_BIO_DT_S",
    "EXCLUDED_LITERATURE",
    "EXCLUDED_POSITIVE_CONTROLS",
    "HIGH_D_BIO_DT_S",
    "LOW_D_BIO_DT_S",
    "LOW_D_MAX_DILUTION_PER_H",
    "MAX_ARMS_PER_SUB_WAVE",
    "MAX_CPU_HOURS_PER_SUB_WAVE",
    "SIGNED_WAVE_F0_BIO_DT_POLICY",
    "SUB_WAVE_CPU_HOUR_CEILINGS",
    "WAVE_F0_BIO_DT_LOCK",
    "WAVE_F1C_SUB_WAVES",
    "WAVE_F1_SUB_WAVES",
    "cpu_hour_ceiling_for_sub_wave",
]
