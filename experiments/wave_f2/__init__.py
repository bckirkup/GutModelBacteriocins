"""Cycle 8 Wave F2 commensal-aware PatchTableV2, SPAT-08/09/03, and B4 v2 harness."""

from __future__ import annotations

WAVE_F2A_SUB_WAVES: tuple[str, ...] = (
    "F2a_knots_anoxic",
    "F2a_knots_healthy_dtn",
    "F2a_knots_antibiotic_dtn",
    "F2a_knots_inflamed_dtn",
    "F2a_knots_val_colicin",
)
WAVE_F2B_SUB_WAVE: str = "F2b_spat_microscopy"
WAVE_F2C_SUB_WAVE: str = "F2c_b4_v2_paired"
WAVE_F2_SUB_WAVES: tuple[str, ...] = (
    *WAVE_F2A_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)

MAX_ARMS_PER_SUB_WAVE: int = 150
ALLOWED_BIO_DT_S: tuple[float, ...] = (60.0, 15.0, 5.0)
DEFAULT_BIO_DT_S: float = 60.0

CANONICAL_OXYGEN_PRESET_HASH: str = "7bfe901346d98657"
STAGE0_DTN_OXYGEN_REGIMES: tuple[str, ...] = (
    "anoxic",
    "tissue_robin_healthy_dtn",
    "tissue_robin_antibiotic_dtn",
    "tissue_robin_inflamed_dtn",
)

POST_WAVE_F1_CALIBRATED_STATUS: str = "CALIBRATED_POST_WAVE_F1"
SCHEMA_V2_CALIBRATED_STATUS: str = "CALIBRATED_POST_TRACK_D"

MAX_CLIP_TO_FLUX_RATIO: float = 1.0e-4
MAX_KNOT_CI95_REL_HALF_WIDTH_PCT: float = 15.0
MAX_MIDPOINT_INTERP_REL_ERR_PCT: float = 15.0
CV_ADAPTIVE_ESCALATION_THRESHOLD: float = 0.21
MIN_SEEDS_PER_KNOT: int = 10
MIN_COUPLED_TAKEOVER_SEEDS: int = 10
TIER2_MIN_PAIRED_SEEDS: int = 20

BIOSAFETY_SCOPE_BOUNDARIES: dict[str, int | bool] = {
    "conjugation_modeled": 0,
    "transduction_modeled": False,
    "orthogonal_kill_switch_required": True,
}

OFF_SANDBOX_CZI_PSF_SCOPE: dict[str, object] = {
    "czi_psf_calibration_executed": False,
    "off_sandbox_czi_archive_gb": 54.81,
    "protocol_capped_targets": ["SPAT-DS-01", "SPAT-DS-02"],
    "optical_sectioning_model": "DUNCAN_2021_150UM_CONFIG_nominal_psf",
    "scope_note": (
        "Off-sandbox 54.81 GB raw .czi confocal PSF calibration is outside sandbox scope; "
        "SPAT-08/09/03 evaluate packed 30 B LeanAgentRecord and 18 B LeanLatticePatchRecord "
        "snapshots via nominal optical sectioning while SPAT-DS-01/02 remain protocol-capped."
    ),
}

__all__ = [
    "ALLOWED_BIO_DT_S",
    "BIOSAFETY_SCOPE_BOUNDARIES",
    "CANONICAL_OXYGEN_PRESET_HASH",
    "CV_ADAPTIVE_ESCALATION_THRESHOLD",
    "DEFAULT_BIO_DT_S",
    "MAX_ARMS_PER_SUB_WAVE",
    "MAX_CLIP_TO_FLUX_RATIO",
    "MAX_KNOT_CI95_REL_HALF_WIDTH_PCT",
    "MAX_MIDPOINT_INTERP_REL_ERR_PCT",
    "MIN_COUPLED_TAKEOVER_SEEDS",
    "MIN_SEEDS_PER_KNOT",
    "OFF_SANDBOX_CZI_PSF_SCOPE",
    "POST_WAVE_F1_CALIBRATED_STATUS",
    "SCHEMA_V2_CALIBRATED_STATUS",
    "STAGE0_DTN_OXYGEN_REGIMES",
    "TIER2_MIN_PAIRED_SEEDS",
    "WAVE_F2A_SUB_WAVES",
    "WAVE_F2B_SUB_WAVE",
    "WAVE_F2C_SUB_WAVE",
    "WAVE_F2_SUB_WAVES",
]
