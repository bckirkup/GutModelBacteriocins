"""Cycle 7 Wave F1 Track D in vitro harness and T_unit_patch bootstrap refit."""

from __future__ import annotations

WAVE_F1_SUB_WAVES: tuple[str, ...] = ("F1a_core", "F1a_groupb", "F1b")
MAX_ARMS_PER_SUB_WAVE: int = 150
ALLOWED_BIO_DT_S: tuple[float, ...] = (60.0, 15.0, 5.0)
DEFAULT_BIO_DT_S: float = 60.0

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
    "MAX_ARMS_PER_SUB_WAVE",
    "WAVE_F1_SUB_WAVES",
]
