"""Unit tests for experiments/spec14_sec8/analyze.py."""
from __future__ import annotations

import importlib.util
import pathlib
import sys


def _load_analyze_module():
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "spec14_sec8" / "analyze.py"
    sys.path.insert(0, str(script_path.parent))
    spec = importlib.util.spec_from_file_location("spec14_sec8_analyze", script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_closure_violations_are_not_pair_usable() -> None:
    analyze = _load_analyze_module()

    assert not analyze.pair_usable({"termination_cause": "closure_violation"})
    assert analyze.pair_usable({"termination_cause": "horizon_reached"})
    assert analyze.pair_usable({"termination_cause": "population_stop"})


def test_closure_violations_are_not_attribution_usable() -> None:
    analyze = _load_analyze_module()

    failed = {
        "termination_cause": "closure_violation",
        "kills_per_division": 0.0,
    }
    complete = {
        "termination_cause": "horizon_reached",
        "kills_per_division": 0.0,
    }
    missing = {
        "termination_cause": "horizon_reached",
        "kills_per_division": None,
    }
    assert not analyze.attribution_usable(failed)
    assert analyze.attribution_usable(complete)
    assert not analyze.attribution_usable(missing)
