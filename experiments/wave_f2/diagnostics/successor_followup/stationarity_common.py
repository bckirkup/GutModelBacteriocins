"""Shared stationarity-window calculations for successor follow-up diagnostics."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
from gut_ibm_tools.path_utils import (
    PathValidationError,
    validate_input_path_within,
    validate_path_syntax,
)
from scipy.stats import linregress
from scipy.stats import t as student_t

PATCH_AREA_MM2 = 0.09
PACKING_CEILING_PER_MM2 = 65000.0
SLOPE_BOUND_PER_H = 0.05
WINDOW_H = 6.0


def scalar(dataset: Any) -> float:
    return float(np.asarray(dataset).reshape(-1)[0])


def validate_artifact_input(root: str | Path, path: str | Path) -> Path:
    """Validate a collection-declared artifact path below an explicit root.

    Collectors may record either root-relative paths or cwd-relative paths that
    already include the root.  Try the recorded cwd-relative form first, then
    fall back to the root-relative form when no such validated file exists.
    """
    trusted_root = Path(root).resolve()
    declared = validate_path_syntax(path)
    if declared.is_absolute():
        return validate_input_path_within(trusted_root, declared)
    cwd_candidate = Path.cwd() / declared
    root_parts = trusted_root.parts
    if cwd_candidate.parts[:len(root_parts)] == root_parts:
        try:
            return validate_input_path_within(trusted_root, cwd_candidate)
        except PathValidationError as exc:
            if "input file not found" not in str(exc):
                raise
    return validate_input_path_within(trusted_root, declared)


def log_window_metrics(sel: np.ndarray, key: str) -> dict[str, float]:
    endpoint = math.log(sel[-1, 1] / sel[0, 1]) / (sel[-1, 0] - sel[0, 0])
    regression = linregress(sel[:, 0], np.log(sel[:, 1]))
    residual = np.log(sel[:, 1]) - (regression.intercept + regression.slope * sel[:, 0])
    return {
        f"endpoint_slope_{key}_per_h": float(endpoint),
        f"regression_slope_{key}_per_h": float(regression.slope),
        f"regression_slope_{key}_se": float(regression.stderr),
        f"logn_residual_rms_{key}": float(np.sqrt(np.mean(residual**2))),
    }


def ci95(values: list[float]) -> dict[str, Any]:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if not len(arr):
        return {"n": 0}
    sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    half = float(student_t.ppf(0.975, len(arr) - 1) * sd / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return {
        "n": len(arr), "mean": float(np.mean(arr)), "sd": sd,
        "min": float(np.min(arr)), "max": float(np.max(arr)),
        "ci95_half_width": half,
        "frac_abs_le_0p05": float(np.mean(np.abs(arr) <= SLOPE_BOUND_PER_H)),
        "frac_positive": float(np.mean(arr > 0.0)),
    }
