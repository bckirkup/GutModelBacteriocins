"""Regression tests for the committed human-vivo runtime canary readout."""
from __future__ import annotations

import pytest
from test_prophage_design import _load_module


def _load_readout_module():
    return _load_module("summarize_human_vivo_runtime_canary.py", "human_vivo_runtime_canary_readout")


def test_committed_snapshot_gates_and_runtime_projection() -> None:
    readout = _load_readout_module()

    summary = readout.build_summary(readout.SNAPSHOT, readout.AWS_RECORD, readout.CORE_PRELAUNCH)

    assert summary["checks"]["all_gates_passed"] is True
    assert summary["checks"]["analysis_rows"] == 12
    runtime = summary["runtime"]
    assert runtime["batch_gpu_hours_per_arm"]["median"] == pytest.approx(0.3232447222222222)
    assert runtime["batch_gpu_hours_total"] == pytest.approx(3.7940272222222218)
    assert runtime["median_internal_seconds_per_arm"] == pytest.approx(830.6053231569999)
    comparison = summary["core_v2_runtime_comparison"]
    assert comparison["measured_over_prelaunch_central_ratio"] == pytest.approx(1.6506207127416326)
    assert comparison["measured_over_prelaunch_high_ratio"] == pytest.approx(1.0052808992646654)
    substitution = comparison["measured_substitution"]
    assert substitution["total_gpu_hours"] == pytest.approx(375.43375)
    assert substitution["cost_usd_at_spot_table"] == pytest.approx(157.682175)
    assert substitution["wall_days_at_two_concurrent_gpus"] == pytest.approx(7.821536458333334)
    assert summary["full_4200_arm_core_authorized"] is False
    assert summary["full_4200_arm_core_submitted"] is False
    assert summary["raw_hdf5_committed"] is False


def test_rendered_readout_states_bounded_scope() -> None:
    readout = _load_readout_module()
    summary = readout.build_summary(readout.SNAPSHOT, readout.AWS_RECORD, readout.CORE_PRELAUNCH)

    rendered = readout.render_markdown(summary)

    assert "does not authorize or launch the 4,200-arm Prophage Core v2" in rendered
    assert "measured human-vivo substitution | 375.434 | $157.68" in rendered
    assert "not a measurement of unsampled cells and not a bound" in rendered
    assert "| 1pM | cole2 | 2 | 0.301200 |" in rendered
