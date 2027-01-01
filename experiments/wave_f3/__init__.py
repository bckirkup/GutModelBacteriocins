"""Cycle 8 Wave F3 integrated Layer-3 held-out validation, null baseline, sensitivity & F3d lysogen."""

from __future__ import annotations

WAVE_F3_CORE_SUB_WAVES: tuple[str, ...] = (
    "F3a_primary_heldout",
    "F3b_null_and_purge",
    "F3b_purge_controls",
    "F3c_global_sensitivity",
)
WAVE_F3D_SUB_WAVES: tuple[str, ...] = (
    "F3d_human_lysogen",
    "F3d_murine_lysogen",
)
WAVE_F3_SUB_WAVES: tuple[str, ...] = WAVE_F3_CORE_SUB_WAVES + WAVE_F3D_SUB_WAVES

MAX_ARMS_PER_SUB_WAVE: int = 150
DEFAULT_BIO_DT_S: float = 60.0
MAX_BIO_DT_S: float = 60.0
DEFAULT_ECOLOGICAL_MACRO_DT_S: float = 3600.0
DEFAULT_STOOL_WINDOW_S: float = 86400.0
MIN_LHS_DRAWS: int = 50
DEFAULT_LHS_DRAWS: int = 64

EXIT_GATE_TOTAL_TARGETS: int = 32
EXIT_GATE_MIN_SCORED_TARGETS: int = 16
EXIT_GATE_MIN_NULL_WINS: int = 4

F3D_PAIRED_SEEDS_PER_CELL: int = 20
F3D_HUMAN_ARMS: int = 140
F3D_MURINE_ARMS: int = 80
F3D_TOTAL_ARMS: int = F3D_HUMAN_ARMS + F3D_MURINE_ARMS
WAVE_F3_CORE_TOTAL_ARMS: int = 388
F3D_TOST_MARGIN_LOG10: float = 0.398
PAIRWISE_TRAJECTORY_UNIQUENESS_TOL: float = 1.0e-12
LEDGER_CONSERVATION_MAX_REL_ERR: float = 1.0e-12

BIOSAFETY_SCOPE_BOUNDARIES: dict[str, int | bool] = {
    "secondary_amplification_modeled_layer3": False,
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
    "BIOSAFETY_SCOPE_BOUNDARIES",
    "DEFAULT_BIO_DT_S",
    "DEFAULT_ECOLOGICAL_MACRO_DT_S",
    "DEFAULT_LHS_DRAWS",
    "DEFAULT_STOOL_WINDOW_S",
    "EXCLUDED_LITERATURE",
    "EXCLUDED_POSITIVE_CONTROLS",
    "EXIT_GATE_MIN_NULL_WINS",
    "EXIT_GATE_MIN_SCORED_TARGETS",
    "EXIT_GATE_TOTAL_TARGETS",
    "F3D_HUMAN_ARMS",
    "F3D_MURINE_ARMS",
    "F3D_PAIRED_SEEDS_PER_CELL",
    "F3D_TOST_MARGIN_LOG10",
    "F3D_TOTAL_ARMS",
    "LEDGER_CONSERVATION_MAX_REL_ERR",
    "MAX_ARMS_PER_SUB_WAVE",
    "MAX_BIO_DT_S",
    "MIN_LHS_DRAWS",
    "PAIRWISE_TRAJECTORY_UNIQUENESS_TOL",
    "WAVE_F3D_SUB_WAVES",
    "WAVE_F3_CORE_SUB_WAVES",
    "WAVE_F3_CORE_TOTAL_ARMS",
    "WAVE_F3_SUB_WAVES",
]
