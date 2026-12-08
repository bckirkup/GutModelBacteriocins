"""Unit tests for the Spec 14 prophage canary collector."""
from __future__ import annotations

import csv
import importlib.util
import pathlib
import sys

import pytest


def _load_collect_module():
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "prophage_biocontainment" / "collect_canary.py"
    sys.path.insert(0, str(script_path.parent))
    spec = importlib.util.spec_from_file_location("prophage_collect_canary", script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sibling_modules = ("design", "prepare")
    prior_modules = {name: sys.modules.get(name) for name in sibling_modules}
    for name in sibling_modules:
        sys.modules.pop(name, None)
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(script_path.parent))
        for name, prior in prior_modules.items():
            if prior is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = prior
    return module


def _write_series(path: pathlib.Path, rows: list[dict[str, float]]) -> None:
    path.parent.mkdir(parents=True)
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
            "full_288_cell_10_seed_projection": {
                "estimated_gpu_hours": 0.0,
                "estimated_cost_usd_at_g5_2xlarge_spot_table": 0.0,
            },
            "prioritized_20_seed_core_factorial": {},
        }
    }

    lines = collect.sizing_lines(summary)

    assert any("vitro unmeasured h" in line for line in lines)

