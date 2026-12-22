"""Cycle 8 Wave F4 post-fix prophage and non-DNase comparator GPU harness."""

from __future__ import annotations

WAVE_F4_STAGES: tuple[str, ...] = ("F4a", "F4b")
WAVE_F4B_SUB_WAVES: tuple[str, ...] = ("F4b_primary", "F4b_interaction")
WAVE_F4_ALL_WAVES: tuple[str, ...] = ("F4a", "F4b_primary", "F4b_interaction")

MAX_GPU_ARMS_PER_WAVE: int = 160
MAX_GPU_HOURS_PER_WAVE: float = 50.0
ALLOWED_BIO_DT_S: tuple[float, ...] = (60.0, 15.0, 5.0)
DEFAULT_BIO_DT_S: float = 60.0

TIER1_LABEL: str = "EXPLORATORY_TIER1"
TIER2_LABEL: str = "CONFIRMATORY_TIER2"
DRY_RUN_COMPARATOR_TAG: str = "NOT_FOR_PRODUCTION"

COMPARATOR_MIN_SURVIVAL_FRACTION: float = 0.80
COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION: float = 0.10
SHIELDING_MIN_ATTENUATION: float = 0.95
POISSON_MIN_TWO_SIDED_P: float = 0.01
POISSON_MAX_ABS_Z: float = 3.0
DEFAULT_MAX_CLIP_RATIO: float = 1.0e-4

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

LEGACY_FORBIDDEN_CONFIG_KEYS: tuple[str, ...] = (
    "prophage.ros_damage_weight",
    "ros_damage_weight",
    "bacteriocin.sos_cross_induction_rate",
    "sos_cross_induction_rate",
)

STRATIFIED_PROPHAGE_ENDPOINTS: tuple[str, ...] = (
    "primary_prophage_induction",
    "lysogen_normalized_hazard",
    "secondary_lytic_kills",
    "lysogenic_conversions",
)

__all__ = [
    "ALLOWED_BIO_DT_S",
    "BIOSAFETY_SCOPE_BOUNDARIES",
    "COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION",
    "COMPARATOR_MIN_SURVIVAL_FRACTION",
    "DEFAULT_BIO_DT_S",
    "DEFAULT_MAX_CLIP_RATIO",
    "DRY_RUN_COMPARATOR_TAG",
    "EXCLUDED_LITERATURE",
    "EXCLUDED_POSITIVE_CONTROLS",
    "LEGACY_FORBIDDEN_CONFIG_KEYS",
    "MAX_GPU_ARMS_PER_WAVE",
    "MAX_GPU_HOURS_PER_WAVE",
    "POISSON_MAX_ABS_Z",
    "POISSON_MIN_TWO_SIDED_P",
    "SHIELDING_MIN_ATTENUATION",
    "STRATIFIED_PROPHAGE_ENDPOINTS",
    "TIER1_LABEL",
    "TIER2_LABEL",
    "WAVE_F4B_SUB_WAVES",
    "WAVE_F4_ALL_WAVES",
    "WAVE_F4_STAGES",
]
