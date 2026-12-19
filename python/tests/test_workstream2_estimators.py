"""Bounds and sensitivity checks for ADV-026 Workstream-2 estimator hygiene."""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

MODULE_PATH = Path(__file__).resolve().parents[2] / "experiments" / "spec14_sec8" / "analyze_workstream2_diagnostic.py"
SPEC = importlib.util.spec_from_file_location("analyze_workstream2_diagnostic", MODULE_PATH)
assert SPEC is not None
assert SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_bounded_score_is_finite_and_in_unit_interval_across_singular_growth_regimes() -> None:
    cases = [
        (0.0, 0.4, 0.4),
        (0.01, 0.4, 0.4),
        (0.01, 0.39, 0.4),
        (0.01, 0.0, 0.4),
        (0.01, -1.0, 0.4),
        (1.0, 1.0, 0.4),
    ]
    for kill, birth, dilution in cases:
        value = MODULE.bounded_kill_growth_score(kill, birth, dilution)
        assert math.isfinite(value)
        assert 0.0 <= value <= 1.0


def test_bounded_score_has_graded_monotonic_kill_and_growth_sensitivity() -> None:
    kills = [0.0, 0.01, 0.1, 1.0]
    by_kill = [MODULE.bounded_kill_growth_score(v, 0.8, 0.4) for v in kills]
    assert by_kill == sorted(by_kill)
    assert by_kill[-1] - by_kill[0] > 0.5

    births = [0.4, 0.8, 1.6, 3.2]
    by_birth = [MODULE.bounded_kill_growth_score(0.1, v, 0.4) for v in births]
    assert by_birth == sorted(by_birth, reverse=True)
    assert by_birth[0] - by_birth[-1] > 0.2


def test_rate_contrast_remains_finite_where_legacy_ratio_is_singular() -> None:
    assert (0.4 - 0.4) == 0.0
    value = MODULE.kill_minus_net_rate(0.01, 0.4, 0.4)
    assert math.isfinite(value)
    assert value > 0.0
    assert MODULE.kill_minus_net_rate(0.01, 0.8, 0.4) < 0.0
