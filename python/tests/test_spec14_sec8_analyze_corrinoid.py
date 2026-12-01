"""Unit tests for experiments/spec14_sec8/analyze_corrinoid.py."""
from __future__ import annotations

import importlib.util
import math
import pathlib
import sys

import pytest


def _load_analyze_corrinoid_module():
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "spec14_sec8" / "analyze_corrinoid.py"
    sys.path.insert(0, str(script_path.parent))
    spec = importlib.util.spec_from_file_location(
        "spec14_sec8_analyze_corrinoid", script_path
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_wave_robust_uses_sample_times_after_filtering() -> None:
    analyze_corrinoid = _load_analyze_corrinoid_module()
    times_s = [0.0, 600.0, 1500.0, 2100.0, 3900.0, 4800.0, 6600.0,
               7200.0, 9000.0, 10800.0]
    true_slope_per_h = 0.2
    series = []
    for t_s in times_s:
        ratio = 10.0 ** (true_slope_per_h * t_s / 3600.0)
        series.append({"t_s": t_s, "n1": 1000.0 * ratio, "n2": 1000.0})
    series.insert(2, {"t_s": 900.0, "n1": 1.0, "n2": 1000.0})

    _, slope = analyze_corrinoid.wave_robust(series)

    assert slope == pytest.approx(true_slope_per_h, rel=1e-12, abs=1e-12)
    assert math.isfinite(slope)
