"""Unit tests for experiments/spec14_sec8/analyze_corrinoid.py."""
from __future__ import annotations

import importlib.util
import math
import pathlib
import sys
import types

import h5py
import numpy as np
import pytest


def _load_spec14_module(filename: str, module_name: str):
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "spec14_sec8" / filename
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _load_analyze_corrinoid_module():
    return _load_spec14_module(
        "analyze_corrinoid.py", "spec14_sec8_analyze_corrinoid"
    )


def _assert_wave_robust_uses_sample_times_after_filtering() -> None:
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


def _assert_agent_series_matches_agent_steps_to_summary_clock(tmp_path) -> None:
    analyze = _load_spec14_module("analyze.py", "spec14_sec8_analyze")
    output = tmp_path / "output.h5"
    with h5py.File(output, "w") as handle:
        for step, time_s in ((0, 0.0), (10, 603.0)):
            agents = handle.create_group(f"agents/step_{step:06d}")
            agents.create_dataset("type", data=np.array([1, 1, 2]))
            summary = handle.create_group(f"summary/step_{step:06d}")
            summary.create_dataset("time", data=time_s)

    with h5py.File(output, "r") as handle:
        series = analyze.agent_series(handle, {"bio_dt": 60.0})

    assert [point["t_s"] for point in series] == pytest.approx([0.0, 603.0])
    assert [point["n1"] for point in series] == [2, 2]
    assert [point["n2"] for point in series] == [1, 1]


def test_wave_robust_uses_sample_times_after_filtering() -> None:
    _assert_wave_robust_uses_sample_times_after_filtering()


def test_agent_series_matches_agent_steps_to_summary_clock(tmp_path) -> None:
    _assert_agent_series_matches_agent_steps_to_summary_clock(tmp_path)


def test_foreign_cached_analyze_module_does_not_collide(monkeypatch, tmp_path) -> None:
    foreign_analyze = types.ModuleType("analyze")
    monkeypatch.setitem(sys.modules, "analyze", foreign_analyze)
    modules_before = set(sys.modules)
    path_before = list(sys.path)

    _assert_wave_robust_uses_sample_times_after_filtering()
    _assert_agent_series_matches_agent_steps_to_summary_clock(tmp_path)

    assert sys.modules["analyze"] is foreign_analyze
    assert set(sys.modules) == modules_before
    assert sys.path == path_before
