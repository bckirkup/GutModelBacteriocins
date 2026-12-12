"""Unit tests for the Spec 14 prophage canary collector."""
from __future__ import annotations

import csv
import gzip
import json
import pathlib

import pytest
from test_prophage_design import _load_module


def _load_collect_module():
    return _load_module("collect_canary.py", "prophage_collect_canary")


def _write_series(path: pathlib.Path, rows: list[dict[str, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "time_s",
        "prophage_inductions",
        "prophage_bacterium_seconds",
        "prophage_inducible_bacterium_seconds",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_common_window_uses_shorter_paired_horizon(tmp_path) -> None:
    collect = _load_collect_module()
    _write_series(
        tmp_path / "left" / "summary.csv",
        [
            {"time_s": 60.0, "prophage_inductions": 1.0, "prophage_bacterium_seconds": 600.0, "prophage_inducible_bacterium_seconds": 300.0},
            {"time_s": 120.0, "prophage_inductions": 2.0, "prophage_bacterium_seconds": 1200.0, "prophage_inducible_bacterium_seconds": 600.0},
        ],
    )
    _write_series(
        tmp_path / "right" / "summary.csv",
        [
            {"time_s": 60.0, "prophage_inductions": 1.0, "prophage_bacterium_seconds": 600.0, "prophage_inducible_bacterium_seconds": 300.0},
            {"time_s": 120.0, "prophage_inductions": 2.0, "prophage_bacterium_seconds": 1200.0, "prophage_inducible_bacterium_seconds": 600.0},
            {"time_s": 180.0, "prophage_inductions": 8.0, "prophage_bacterium_seconds": 1800.0, "prophage_inducible_bacterium_seconds": 900.0},
        ],
    )
    rows = [
        {"arm": "left", "toxin_arm": "cole2", "seed": "1", "analysis_status": "ok"},
        {"arm": "right", "toxin_arm": "null", "seed": "1", "analysis_status": "ok"},
    ]

    contrasts = collect.paired_common_window_contrasts(rows, tmp_path)
    contrast = contrasts["unknown"]["cole2_minus_null"]

    assert contrast["paired_seed_count"] == 1
    assert contrast["common_window_time_s"]["median"] == pytest.approx(120.0)
    assert contrast["induction_delta"]["median"] == pytest.approx(0.0)
    assert contrast["inducible_rate_delta_per_bacterium_day"]["median"] == pytest.approx(0.0)


def test_common_window_reuses_longer_arm_only_through_shared_end(tmp_path) -> None:
    collect = _load_collect_module()
    metrics = collect.common_window_metrics(
        [
            {"time_s": "100", "prophage_inductions": "5", "prophage_bacterium_seconds": "1000", "prophage_inducible_bacterium_seconds": "500"},
            {"time_s": "200", "prophage_inductions": "10", "prophage_bacterium_seconds": "2000", "prophage_inducible_bacterium_seconds": "1000"},
        ],
        [
            {"time_s": "100", "prophage_inductions": "4", "prophage_bacterium_seconds": "1000", "prophage_inducible_bacterium_seconds": "500"},
        ],
    )

    assert metrics is not None
    assert metrics["time_s"] == pytest.approx(100.0)
    assert metrics["left_inductions"] == pytest.approx(5.0)
    assert metrics["right_inductions"] == pytest.approx(4.0)


def test_aws_record_rejects_wrong_output_prefix() -> None:
    collect = _load_collect_module()
    record = {
        "output_s3_prefix": "s3://bucket/other-run/outputs",
        "execution_source_sha": "abc123",
        "array_size": 60,
    }
    manifest = {"execution_source_sha": "abc123", "array_size": 60}

    with pytest.raises(ValueError, match="output_s3_prefix"):
        collect.validate_aws_record(record, "s3://bucket/this-run/outputs", manifest)


def test_aws_record_accepts_matching_identity() -> None:
    collect = _load_collect_module()
    record = {
        "output_s3_prefix": "s3://bucket/this-run/outputs",
        "execution_source_sha": "abc123",
        "array_size": 60,
    }
    manifest = {"execution_source_sha": "abc123", "array_size": 60}

    collect.validate_aws_record(record, "s3://bucket/this-run/outputs", manifest)


def test_aws_record_rejects_unaudited_binary_payload_override() -> None:
    collect = _load_collect_module()
    record = {
        "output_s3_prefix": "s3://bucket/this-run/outputs",
        "execution_source_sha": "abc123",
        "array_size": 60,
        "binary_payload_provenance": {"git_sha": "0f272082fbf5"},
    }
    manifest = {"execution_source_sha": "abc123", "array_size": 60}

    with pytest.raises(ValueError, match="binary_payload_provenance"):
        collect.validate_aws_record(record, "s3://bucket/this-run/outputs", manifest)


def test_identity_completeness_accepts_explicit_binary_payload_sha() -> None:
    collect = _load_collect_module()
    rows = [{"arm": "arm0", "analysis_status": "ok", "git_sha": "0f272082fbf5"}]
    manifest = {"execution_source_sha": "381b97d74a71", "arms": [{"arm": "arm0"}]}
    record = {
        "binary_payload_provenance": {
            "git_sha": "0f272082fbf5629a97b2b793165c82ab70039e4a",
        }
    }

    accepted = collect.identity_completeness(rows, manifest, record)
    rejected = collect.identity_completeness(rows, manifest)

    assert accepted["execution_sha_mismatch_count"] == 0
    assert accepted["binary_payload_git_sha"] == "0f272082fbf5629a97b2b793165c82ab70039e4a"
    assert rejected["execution_sha_mismatch_count"] == 1


def test_json_safe_converts_nonfinite_values_for_strict_json() -> None:
    collect = _load_collect_module()
    payload = {"nested": [{"missing": float("nan"), "ok": 1.0}]}

    encoded = collect.json.dumps(collect.json_safe(payload), allow_nan=False)

    assert collect.json.loads(encoded)["nested"][0]["missing"] is None
    assert collect.json.loads(encoded)["nested"][0]["ok"] == pytest.approx(1.0)


def test_termination_interpretation_is_dynamic() -> None:
    collect = _load_collect_module()
    all_guard = {
        "expected_arm_count": 2,
        "by_toxin_arm": {
            "null": {"termination_causes": {"dysbiosis_guard": 1}},
            "cole2": {"termination_causes": {"dysbiosis_guard": 1}},
        },
    }
    mixed = {
        "expected_arm_count": 2,
        "by_toxin_arm": {
            "null": {"termination_causes": {"dysbiosis_guard": 1}},
            "cole2": {"termination_causes": {"horizon_reached": 1}},
        },
    }

    assert "Every arm" in collect.termination_interpretation(all_guard)
    assert "heterogeneous or incomplete" in collect.termination_interpretation(mixed)
    assert "21600" not in collect.termination_interpretation(all_guard)

def test_summarize_rows_includes_output_size_distribution(tmp_path) -> None:
    collect = _load_collect_module()
    manifest = {
        "package": "pkg",
        "execution_source_sha": "abc",
        "array_size": 2,
        "paired_seed_count": 1,
        "arms": [],
    }
    download_rows = [
        {"download_rc": 0, "output_bytes": 100.0},
        {"download_rc": 0, "output_bytes": 300.0},
    ]

    summary = collect.summarize_rows([], download_rows, manifest, tmp_path)

    assert summary["output_bytes"]["median"] == pytest.approx(200.0)
    assert summary["output_bytes"]["maximum"] == pytest.approx(300.0)
    assert summary["full_factorial_authorized"] is False


def test_summarize_rows_includes_batch_status_and_runtime_distributions(tmp_path) -> None:
    collect = _load_collect_module()
    manifest = {
        "package": "pkg",
        "execution_source_sha": "abc",
        "array_size": 1,
        "paired_seed_count": 1,
        "arms": [],
    }
    runtime_rows = [
        {"status": "CANCELLED", "attempt_count": 0, "gpu_wall_clock_hours": 0.0},
        {"status": "SUCCEEDED", "attempt_count": 1, "gpu_wall_clock_hours": 0.5},
        {"status": "SUCCEEDED", "attempt_count": 2, "gpu_wall_clock_hours": 1.5},
    ]

    summary = collect.summarize_rows([], [], manifest, tmp_path, runtime_rows=runtime_rows)

    assert summary["batch_status_counts"] == {"CANCELLED": 1, "SUCCEEDED": 2}
    assert summary["batch_attempt_count"]["n"] == 3
    assert summary["batch_attempt_count"]["minimum"] == pytest.approx(0.0)
    assert summary["batch_attempt_count"]["maximum"] == pytest.approx(2.0)
    # Zero GPU-hours on the cancelled child is a real measurement, so the
    # zero-preserving median of [0.0, 0.5, 1.5] is 0.5, not 1.0.
    assert summary["batch_gpu_wall_clock_hours"]["median"] == pytest.approx(0.5)


def test_vivo_verification_ledger_title_is_explicit() -> None:
    collect = _load_collect_module()

    ledger = collect.render_ledger({
        "package": "spec14_prophage_biocontainment_vivo_verification",
        "canary_cells": [],
        "paired_contrasts_common_window": {},
        "campaign_sizing": {},
    })

    assert ledger.startswith("# Spec 14 prophage vivo verification ledger")


def test_core_factorial_projection_uses_settled_reference_runtime() -> None:
    collect = _load_collect_module()
    rows = [
        {
            "physical_regime": "vivo",
            "gpu_wall_clock_hours": "1.0",
            "termination_cause": "horizon_reached",
        }
    ]

    sizing = collect.campaign_sizing(rows, {"vitro": 0.5})

    core = sizing["prioritized_20_seed_core_factorial"]
    assert core["estimated_gpu_hours"] == pytest.approx(20 * 144 * 1.5)
    assert core["cell_count"] == collect.CORE_FACTORIAL_CELLS
    assert core["reduced_cell_subset"] is False
    assert core["estimated_cost_usd_at_g5_2xlarge_spot_table"] == pytest.approx(
        core["estimated_gpu_hours"] * collect.CANONICAL_SPOT_USD_PER_HOUR
    )
    assert sizing["projection_runtime_sources_by_regime"]["vitro"] == "settled_prior_canary_reference"
    assert sizing["projection_runtime_sources_by_regime"]["vivo"] == "measured_in_this_collection"


def test_reference_runtime_parser_rejects_malformed_values() -> None:
    collect = _load_collect_module()

    with pytest.raises(ValueError, match="vitro=HOURS"):
        collect.parse_reference_runtime_hours(["vitro"])
    with pytest.raises(ValueError, match="nonnegative finite"):
        collect.parse_reference_runtime_hours(["vitro=-1"])


def test_runtime_row_sums_attempts_and_estimates_cost() -> None:
    collect = _load_collect_module()
    job = {
        "jobId": "array:3",
        "status": "SUCCEEDED",
        "createdAt": 1000,
        "attempts": [
            {"startedAt": 2000, "stoppedAt": 3000},
            {"startedAt": 5000, "stoppedAt": 8000},
        ],
    }

    row = collect.runtime_row(job, 3, "arm")

    assert row["gpu_wall_clock_s"] == pytest.approx(4.0)
    assert row["attempt_count"] == 2
    assert row["queue_latency_s"] == pytest.approx(1.0)
    assert row["cost_usd_at_g5_2xlarge_spot_table"] == pytest.approx(
        4.0 / 3600.0 * collect.CANONICAL_SPOT_USD_PER_HOUR
    )

def test_sizing_lines_tolerate_missing_runtime_measurements() -> None:
    collect = _load_collect_module()
    summary = {
        "campaign_sizing": {
            "measured_canary_gpu_hours": 0.0,
            "measured_canary_cost_usd_at_g5_2xlarge_spot_table": 0.0,
            "median_gpu_hours_per_arm_by_regime": {"vitro": None, "vivo": None},
            "termination_causes_by_regime": {"vivo": {"dysbiosis_guard": 20}},
            "full_288_cell_10_seed_projection": {
                "estimated_gpu_hours": 0.0,
                "estimated_cost_usd_at_g5_2xlarge_spot_table": 0.0,
            },
            "prioritized_20_seed_core_factorial": {},
        }
    }

    lines = collect.sizing_lines(summary)

    assert any("vitro unmeasured h" in line for line in lines)
    assert any("censored by early termination" in line for line in lines)


def test_bounded_series_preserves_bounds_and_final_row() -> None:
    collect = _load_collect_module()
    rows = [{"step": str(index), "value": str(index * 2)} for index in range(1201)]

    bounded = collect.bounded_series_rows(rows, max_rows=100)

    assert 1 < len(bounded) <= 100
    assert bounded[0]["step"] == "0"
    assert bounded[-1]["step"] == "1200"
    steps = [int(row["step"]) for row in bounded]
    assert steps == sorted(steps)
    assert len(set(steps)) == len(steps)


def test_download_one_streams_gzip_to_output_h5(tmp_path) -> None:
    collect = _load_collect_module()
    payload = b"hdf5-like-payload" * 1000

    class FakeClient:
        def download_file(self, bucket, key, target):
            assert bucket == "bucket"
            assert key == "base/2/output.h5.gz"
            with gzip.open(target, "wb") as handle:
                handle.write(payload)

    arm_dir = tmp_path / "arm_a"
    arm_dir.mkdir()
    arm = {"arm": "arm_a", "array_index": 2}

    row = collect.download_one(FakeClient(), (), "bucket", "base", arm, arm_dir, 10)

    assert row["download_rc"] == 0
    assert row["output_bytes"] > 0
    assert not (arm_dir / "output.h5.gz").exists()
    assert (arm_dir / "output.h5").read_bytes() == payload


def test_checkpoint_inventory_and_regime_summary() -> None:
    collect = _load_collect_module()

    class FakePaginator:
        def __init__(self) -> None:
            self.calls = []

        def paginate(self, **kwargs):
            self.calls.append(kwargs)
            yield {"Contents": [{"Size": 10}, {"Size": 20}]}

    class FakeClient:
        def __init__(self) -> None:
            self.paginator = FakePaginator()

        def get_paginator(self, name):
            assert name == "list_objects_v2"
            return self.paginator

    client = FakeClient()
    arm = {"arm": "arm_a", "array_index": 3, "physical_regime": "vivo"}

    row = collect.checkpoint_inventory_one(client, (), "bucket", "base", arm, 10)
    summary = collect.checkpoint_storage_summary([row])

    assert row["object_count"] == 2
    assert row["bytes"] == 30
    assert row["inventory_rc"] == 0
    assert client.paginator.calls == [{"Bucket": "bucket", "Prefix": "base/3/"}]
    assert summary["object_count"] == 2
    assert summary["bytes"] == 30
    assert summary["by_regime"]["vivo"]["arm_count"] == 1
    assert summary["by_regime"]["vivo"]["bytes"] == 30


def test_lightweight_snapshot_excludes_raw_hdf5_and_bounds_timeseries(tmp_path, monkeypatch) -> None:
    collect = _load_collect_module()
    monkeypatch.chdir(tmp_path)
    run_root = tmp_path / "run"
    arm_dir = run_root / "arm_a"
    arm_dir.mkdir(parents=True)
    (arm_dir / "arm_metadata.json").write_text("{}\n")
    (arm_dir / "provenance.json").write_text("{}\n")
    (arm_dir / "output.h5").write_bytes(b"raw")
    (arm_dir / "output.h5.gz").write_bytes(b"raw.gz")
    _write_series(
        arm_dir / "summary.csv",
        [
            {
                "time_s": float(index) * 60.0,
                "prophage_inductions": float(index),
                "prophage_bacterium_seconds": float(index) * 10.0,
                "prophage_inducible_bacterium_seconds": float(index) * 5.0,
            }
            for index in range(1201)
        ],
    )
    analysis_dir = run_root / "analysis"
    analysis_dir.mkdir()
    (analysis_dir / "summary_by_arm.csv").write_text("arm\narm_a\n")
    (analysis_dir / "bounded_diagnostic_summary.json").write_text("{}\n")
    (run_root / "download_rows.json").write_text("{}\n")

    stats = collect.export_lightweight_snapshot(run_root, tmp_path / "snapshot")

    snapshot_arm = tmp_path / "snapshot" / "arm_a"
    assert stats["arm_count"] == 1
    assert stats["retained_summary_row_count"] <= collect.SNAPSHOT_MAX_ROWS_PER_ARM
    assert stats["retained_summary_row_count"] < stats["source_summary_row_count"]
    assert not (snapshot_arm / "output.h5").exists()
    assert not (snapshot_arm / "output.h5.gz").exists()
    assert (snapshot_arm / "arm_metadata.json").exists()
    assert (snapshot_arm / "provenance.json").exists()
    with (snapshot_arm / "summary.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows[-1]["time_s"] == str(1200 * 60.0)
    assert (tmp_path / "snapshot" / "snapshot_provenance.json").exists()


def test_snapshot_rejects_in_place_export(tmp_path, monkeypatch) -> None:
    collect = _load_collect_module()
    monkeypatch.chdir(tmp_path)
    run_root = tmp_path / "run"
    run_root.mkdir()

    with pytest.raises(ValueError, match="distinct from the run root"):
        collect.export_lightweight_snapshot(run_root, run_root)


def test_snapshot_omits_skipped_query_results(tmp_path, monkeypatch) -> None:
    collect = _load_collect_module()
    monkeypatch.chdir(tmp_path)
    run_root = tmp_path / "run"
    analysis_dir = run_root / "analysis"
    analysis_dir.mkdir(parents=True)
    for filename in collect.SNAPSHOT_TOP_LEVEL_FILES:
        (run_root / filename).write_text('{"rows": []}\n')
    snapshot_root = tmp_path / "snapshot"

    collect.export_lightweight_snapshot(run_root, snapshot_root)
    assert all((snapshot_root / filename).exists() for filename in collect.SNAPSHOT_TOP_LEVEL_FILES)

    collect.export_lightweight_snapshot(
        run_root,
        snapshot_root,
        top_level_files=(collect.SNAPSHOT_TOP_LEVEL_FILES[0],),
    )

    assert (snapshot_root / collect.SNAPSHOT_TOP_LEVEL_FILES[0]).exists()
    assert not (snapshot_root / collect.SNAPSHOT_TOP_LEVEL_FILES[1]).exists()
    assert not (snapshot_root / collect.SNAPSHOT_TOP_LEVEL_FILES[2]).exists()


def test_missing_raw_output_reuses_extracted_summary(tmp_path) -> None:
    analyze = _load_module("analyze.py", "prophage_analyze")
    arm_dir = tmp_path / "arm_a"
    arm_dir.mkdir()
    (arm_dir / "arm_metadata.json").write_text(json.dumps({
        "producer_state": "inducible_lysogen",
        "template_vbf_density": 0.0,
        "toxin_arm": "cole2",
    }))
    (arm_dir / "provenance.json").write_text(json.dumps({
        "git_sha": "abcdef1234567890",
        "termination_cause": "horizon_reached",
        "prophage_scope_conjugation": 0,
        "prophage_scope_transduction": "unmodeled",
    }))
    final = {
        "step": 2.0,
        "time_s": 120.0,
        "n_total": 10.0,
        "prophage_inductions": 2.0,
        "prophage_lytic_kills": 1.0,
        "prophage_lysogen_conversions": 1.0,
        "prophage_bacterium_seconds": 1000.0,
        "prophage_inducible_bacterium_seconds": 500.0,
        "prophage_rate_community_per_bacterium_day": 172.8,
        "prophage_rate_inducible_per_bacterium_day": 345.6,
        "virions_released": 3.0,
        "virions_adsorbed": 1.0,
        "virions_decayed": 1.0,
        "sos_nuclease_cross_induction_rate": 0.0,
        "prophage_scope_conjugation_summary": 0.0,
        "prophage_scope_transduction_summary": "unmodeled",
        "mortality_colicin": 4.0,
        "mortality_lysis": 1.0,
        "divisions": 8.0,
    }
    initial = {
        key: (0.0 if isinstance(value, (int, float)) else value)
        for key, value in final.items()
    }
    initial["step"] = 0.0
    initial["time_s"] = 0.0
    analyze.write_csv(arm_dir / "summary.csv", [initial, final])

    fresh_download_row, _ = analyze.analyze_arm(arm_dir)
    row, timeseries = analyze.analyze_arm(arm_dir, allow_extracted=True)

    assert fresh_download_row["analysis_status"] == "missing_output"
    assert row["analysis_status"] == "ok"
    assert row["git_sha"] == "abcdef123456"
    assert row["termination_cause"] == "horizon_reached"
    assert row["termination_time_s"] == pytest.approx(120.0)
    assert row["prophage_inductions"] == pytest.approx(2.0)
    assert row["false_zero_rate_violation"] is False
    assert timeseries[-1]["time_s"] == pytest.approx(120.0)


def test_censored_rows_distinguish_timeout_and_user_stop() -> None:
    collect = _load_collect_module()
    rows = [
        {"arm": "done", "analysis_status": "ok"},
        {"arm": "timeout", "analysis_status": "missing_output"},
        {"arm": "terminated", "analysis_status": "missing_output"},
        {"arm": "cancelled", "analysis_status": "missing_output"},
        {"arm": "succeeded_missing", "analysis_status": "missing_output"},
        {"arm": "failed_after", "analysis_status": "missing_output"},
    ]
    runtime_rows = [
        {"arm": "done", "gpu_wall_clock_s": 1.0, "gpu_wall_clock_hours": 1.0 / 3600.0, "attempt_count": 1, "status": "SUCCEEDED", "status_reason": "Essential container in task exited", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
        {"arm": "timeout", "gpu_wall_clock_s": 21600.0, "gpu_wall_clock_hours": 6.0, "attempt_count": 1, "status": "FAILED", "status_reason": "Job attempt duration exceeded timeout", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
        {"arm": "terminated", "gpu_wall_clock_s": 10.0, "gpu_wall_clock_hours": 10.0 / 3600.0, "attempt_count": 1, "status": "FAILED", "status_reason": "User-authorized bounded stop", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
        {"arm": "cancelled", "gpu_wall_clock_s": 0.0, "gpu_wall_clock_hours": 0.0, "attempt_count": 0, "status": "FAILED", "status_reason": "User-authorized bounded stop", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
        {"arm": "succeeded_missing", "gpu_wall_clock_s": 20.0, "gpu_wall_clock_hours": 20.0 / 3600.0, "attempt_count": 1, "status": "SUCCEEDED", "status_reason": "Essential container in task exited", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
        {"arm": "failed_after", "gpu_wall_clock_s": 20.0, "gpu_wall_clock_hours": 20.0 / 3600.0, "attempt_count": 1, "status": "FAILED", "status_reason": "Host EC2 instance terminated", "cost_usd_at_g5_2xlarge_spot_table": 0.0},
    ]

    collect.attach_runtime_metrics(rows, runtime_rows)

    classes = {row["arm"]: row["censor_class"] for row in rows}
    assert classes == {
        "done": "analyzed",
        "timeout": "batch_timeout_no_output",
        "terminated": "user_terminated_after_start_no_output",
        "cancelled": "user_cancelled_before_start_no_output",
        "succeeded_missing": "batch_completed_missing_output",
        "failed_after": "batch_failed_after_start_no_output",
    }


def test_float_value_preserves_measured_zeros() -> None:
    import math

    collect = _load_collect_module()

    assert collect.float_value({"x": 0.0}, "x") == 0.0
    assert collect.float_value({"x": 0}, "x") == 0.0
    assert collect.float_value({"x": "0"}, "x") == 0.0
    assert math.isnan(collect.float_value({"x": ""}, "x"))
    assert math.isnan(collect.float_value({"x": None}, "x"))
    assert math.isnan(collect.float_value({}, "x"))
    assert math.isnan(collect.float_value({"x": "abc"}, "x"))


def test_paired_deltas_include_zero_induction_arms() -> None:
    collect = _load_collect_module()
    rows = [
        {"arm": "treated", "toxin_arm": "cole2", "seed": "1", "analysis_status": "ok",
         "prophage_inductions": "0", "prophage_rate_inducible_per_bacterium_day": "0.0",
         "physical_regime": "vivo"},
        {"arm": "control", "toxin_arm": "null", "seed": "1", "analysis_status": "ok",
         "prophage_inductions": "50", "prophage_rate_inducible_per_bacterium_day": "0.01",
         "physical_regime": "vivo"},
    ]

    deltas, rate_deltas = collect.paired_deltas(
        collect.paired_row_index(rows), "vivo", "cole2", "null"
    )

    assert deltas == [-50.0]
    assert rate_deltas == [-0.01]
