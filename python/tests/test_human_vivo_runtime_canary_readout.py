"""Regression tests for the committed human-vivo runtime canary readout."""
from __future__ import annotations

import csv
import json

import pytest
from test_prophage_design import _load_module

ARM = "human_commensal_vivo_1pM_inducible_lysogen_null_s20261211"


def _load_readout_module():
    return _load_module("summarize_human_vivo_runtime_canary.py", "human_vivo_runtime_canary_readout")


def _write_snapshot(tmp_path, rows, runtime_rows, download_rc) -> object:
    snapshot = tmp_path / "snapshot"
    analysis_dir = snapshot / "analysis"
    analysis_dir.mkdir(parents=True)
    fieldnames = list(rows[0])
    with (analysis_dir / "summary_by_arm.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (snapshot / "batch_runtime_rows.json").write_text(json.dumps({"rows": runtime_rows}))
    (snapshot / "checkpoint_storage_rows.json").write_text(json.dumps({"rows": []}))
    downloads = [{"arm": row["arm"], "download_rc": download_rc} for row in rows]
    (snapshot / "download_rows.json").write_text(json.dumps({"rows": downloads}))
    return snapshot


def _complete_analysis_row(analysis_status: str = "ok") -> dict[str, str]:
    return {
        "arm": ARM,
        "analysis_status": analysis_status,
        "b12_label": "1pM",
        "toxin_arm": "null",
        "community_context": "human_commensal",
        "physical_regime": "vivo",
        "operating_point_version": "v2_locked",
        "carbon_epithelial_transfer_coeff_m_per_s": "8.55102e-7",
        "termination_cause": "horizon_reached",
        "termination_time_s": "864000.0",
        "prophage_inductions": "42.0",
    }


def _runtime_row() -> dict[str, object]:
    return {
        "arm": ARM,
        "status": "SUCCEEDED",
        "gpu_wall_clock_s": 1000.0,
        "gpu_wall_clock_hours": 1000.0 / 3600.0,
    }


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
    assert comparison["measured_over_prelaunch_human_central_ratio"] == pytest.approx(0.9026999314121542)
    assert comparison["measured_over_prelaunch_human_high_ratio"] == pytest.approx(0.5322151616795169)
    assert comparison["measured_over_prelaunch_blended_central_ratio"] == pytest.approx(1.6506207127416326)
    assert comparison["measured_over_prelaunch_blended_high_ratio"] == pytest.approx(1.0052808992646654)
    substitution = comparison["measured_substitution"]
    assert substitution["prior_human_central_gpu_hours"] == pytest.approx(222.01367342995167)
    assert substitution["measured_substituted_human_gpu_hours"] == pytest.approx(200.41172777777777)
    assert substitution["total_gpu_hours"] == pytest.approx(274.8360543478261)
    assert substitution["cost_usd_at_spot_table"] == pytest.approx(115.43114282608697)
    assert substitution["wall_days_at_two_concurrent_gpus"] == pytest.approx(5.725751132246377)
    assert summary["full_4200_arm_core_authorized"] is False
    assert summary["full_4200_arm_core_submitted"] is False
    assert summary["raw_hdf5_committed"] is False


def test_rendered_readout_states_bounded_scope() -> None:
    readout = _load_readout_module()
    summary = readout.build_summary(readout.SNAPSHOT, readout.AWS_RECORD, readout.CORE_PRELAUNCH)

    rendered = readout.render_markdown(summary)

    assert "does not authorize or launch the 4,200-arm Prophage Core v2" in rendered
    assert "measured human-vivo substitution | 274.836 | $115.43" in rendered
    assert "not a measurement of unsampled cells and not a bound" in rendered
    assert "| 1pM | cole2 | 2 | 0.301200 |" in rendered


def test_missing_provenance_fails_sha_gate_without_aborting(tmp_path) -> None:
    readout = _load_readout_module()
    snapshot = _write_snapshot(tmp_path, [_complete_analysis_row()], [_runtime_row()], 0)

    summary = readout.build_summary(snapshot, readout.AWS_RECORD, readout.CORE_PRELAUNCH)
    json.dumps(summary, allow_nan=False)

    assert summary["checks"]["all_gates_passed"] is False
    assert summary["checks"]["all_analyses_ok"] is True
    assert summary["checks"]["all_batches_succeeded"] is True
    assert summary["checks"]["all_downloads_succeeded"] is True
    assert summary["checks"]["all_horizon_reached"] is True
    assert summary["checks"]["single_clean_execution_sha"] is False
    assert summary["runtime"]["batch_gpu_hours_per_arm"]["n"] == 1


def test_partial_batch_runtime_is_not_labeled_total(tmp_path) -> None:
    readout = _load_readout_module()
    second_arm = "human_commensal_vivo_1pM_inducible_lysogen_null_s20261212"
    rows = [_complete_analysis_row(), {**_complete_analysis_row(), "arm": second_arm}]

    snapshot = _write_snapshot(tmp_path, rows, [_runtime_row()], 0)
    summary = readout.build_summary(snapshot, readout.AWS_RECORD, readout.CORE_PRELAUNCH)
    rendered = readout.render_markdown(summary)

    assert summary["runtime"]["batch_runtime_measured_row_count"] == 1
    assert summary["runtime"]["batch_runtime_missing_row_count"] == 1
    assert summary["runtime"]["batch_gpu_hours_total_is_partial"] is True
    assert "Partial measured Batch total across 1/2 arms" in rendered
    assert "missing usable Batch timing rows: 1" in rendered


def test_missing_output_is_reported_without_aborting(tmp_path) -> None:
    readout = _load_readout_module()
    row = _complete_analysis_row("missing_output")
    snapshot = _write_snapshot(tmp_path, [row], [], 1)

    summary = readout.build_summary(snapshot, readout.AWS_RECORD, readout.CORE_PRELAUNCH)
    rendered = readout.render_markdown(summary)
    json.dumps(summary, allow_nan=False)

    assert summary["checks"]["all_gates_passed"] is False
    assert summary["checks"]["all_analyses_ok"] is False
    assert summary["checks"]["all_downloads_succeeded"] is False
    assert summary["checks"]["single_clean_execution_sha"] is False
    assert summary["runtime"]["batch_gpu_hours_per_arm"]["n"] == 0
    assert summary["runtime"]["batch_gpu_hours_total"] is None
    assert summary["runtime"]["batch_cost_usd_at_spot_table"] is None
    assert "unmeasured" in rendered
