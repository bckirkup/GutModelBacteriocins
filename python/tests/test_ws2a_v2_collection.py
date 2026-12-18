"""Pure-metric regression tests for the WS2A v2 collector."""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import pathlib

import pytest


def _collector():
    script_path = pathlib.Path(__file__).resolve().parents[2] / "experiments" / "spec14_sec8" / "collect_workstream2a_v2.py"
    spec = importlib.util.spec_from_file_location("ws2a_v2_collection", script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _series_row(time_s: float, producer: float, sensitive: float, step: int) -> dict[str, float]:
    fraction = time_s / 7200.0
    return {
        "time_s": time_s,
        "step": step,
        "producer_count": producer,
        "sensitive_count": sensitive,
        "total_agents": producer + sensitive,
        "divisions": 100.0 * fraction,
        "divisions_type1": 60.0 * fraction,
        "divisions_type2": 40.0 * fraction,
        "mortality_colicin": 10.0 * fraction,
        "mortality_lysis": 5.0 * fraction,
        "sos_inductions": 0.0,
        "phage_inductions": 0.0,
        "prophage_inductions": 0.0,
        "prophage_lytic_kills": 0.0,
        "virions_released": 0.0,
        "outflow_dilution": 0.0,
        "mean_carbon": 0.005,
        "mean_iron": 0.0001,
        "mean_receptor_btub": 1.0,
        "mean_receptor_fepa": 2.0,
        "mean_receptor_cira": 2.0,
        "mean_mu_type1": 0.0001,
        "mean_mu_type2": 0.0001,
    }


def test_summarize_series_integrates_and_estimates_late_ratio_slope() -> None:
    collector = _collector()
    series = [
        _series_row(0.0, 100.0, 100.0, 0),
        _series_row(3600.0, 200.0, 100.0, 60),
        _series_row(7200.0, 400.0, 100.0, 120),
    ]
    meta = {
        "arm": "arm",
        "array_index": 0,
        "confirmation_block": "corrinoid_bridge_legacy",
        "effective_b12_label": "eff1pM",
        "effective_b12_mol_m3": 1e-9,
        "corrinoid_analog_kd_ratio": 4430.0,
        "iron_mode": "normal",
        "iron_conc_mol_m3": None,
        "treatment": "producer",
        "seed": 1,
        "sos_mode": "legacy",
        "matched_horizon_s": 7200.0,
    }
    provenance = {
        "termination_cause": "horizon_reached",
        "termination_time": 7200.0,
        "termination_step": 120,
        "termination_wall_seconds": 10.0,
        "completed_total_time": 1.0,
        "git_sha": "abc",
        "halt_density_cells_per_mL": 0.0,
    }

    row = collector.summarize_series(meta, series, provenance)

    assert row["status"] == "complete"
    assert row["producer_hours"] == pytest.approx(450.0)
    assert row["sensitive_hours"] == pytest.approx(200.0)
    assert row["kills_per_sensitive_hour"] == pytest.approx(0.05)
    assert row["lysis_per_producer_hour"] == pytest.approx(5.0 / 450.0)
    assert row["tail_median_log10_ratio"] == pytest.approx(0.3010299956639812)
    assert row["late_slope_dec_per_h"] == pytest.approx(0.3010299956639812)
    assert row["late_window_kills"] == pytest.approx(10.0)
    assert row["late_window_lyses"] == pytest.approx(5.0)


def test_time_series_gzip_is_deterministic_and_compact(tmp_path) -> None:
    collector = _collector()
    row = {**_series_row(300.0, 100.0, 100.123456789, 5), "arm": "arm"}
    first = tmp_path / "first.csv.gz"
    second = tmp_path / "second.csv.gz"

    collector.write_series_gzip(first, [row])
    collector.write_series_gzip(second, [row])

    assert first.read_bytes() == second.read_bytes()
    text = gzip.decompress(first.read_bytes()).decode()
    assert "100.12346" in text
    assert "100.123456789" not in text


def test_committed_snapshot_shape() -> None:
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    snapshot = repo_root / "experiments" / "spec14_sec8" / "workstream2a_v2_snapshot"
    with (snapshot / "per_arm_summary.csv").open(newline="") as handle:
        summary_rows = list(csv.DictReader(handle))
    with gzip.open(snapshot / "time_series.csv.gz", "rt", newline="") as handle:
        series_rows = sum(1 for _ in csv.DictReader(handle))

    assert len(summary_rows) == 280
    assert len({row["arm"] for row in summary_rows}) == 280
    assert series_rows == 280 * 289


def test_snapshot_provenance_hashes_match_committed_files() -> None:
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    snapshot = repo_root / "experiments" / "spec14_sec8" / "workstream2a_v2_snapshot"
    provenance = json.loads((snapshot / "snapshot_provenance.json").read_text())
    expectations = {
        "arm_metadata_csv_sha256": "arm_metadata.csv",
        "per_arm_summary_csv_sha256": "per_arm_summary.csv",
        "time_series_csv_gz_sha256": "time_series.csv.gz",
    }

    for key, filename in expectations.items():
        assert hashlib.sha256((snapshot / filename).read_bytes()).hexdigest() == provenance[key]


def test_failed_collection_gate_is_not_rendered_as_pass() -> None:
    collector = _collector()
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    readout = json.loads((repo_root / "experiments" / "spec14_sec8" / "WS2A_V2_COLLECTION_READOUT.json").read_text())
    readout["checks"]["all_gates_passed"] = False

    rendered = collector.render_readout(readout)

    assert "COLLECTION INCOMPLETE OR INVALID" in rendered
    assert "Completion/provenance gates pass" not in rendered


def test_empty_failed_collection_renders_failure() -> None:
    collector = _collector()
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    spec_dir = repo_root / "experiments" / "spec14_sec8"
    aws_record = json.loads((spec_dir / "WORKSTREAM2A_V2_AWS_RECORD.json").read_text())
    compact_manifest = json.loads((spec_dir / "WORKSTREAM2A_V2_PRELAUNCH_MANIFEST.json").read_text())

    readout = collector.build_readout([], [], [], [], aws_record, compact_manifest)
    rendered = collector.render_readout(readout)

    assert not readout["checks"]["all_gates_passed"]
    assert "COLLECTION INCOMPLETE OR INVALID" in rendered


def test_zero_event_gate_requires_finite_measurements() -> None:
    collector = _collector()

    assert collector.all_zero_events([{"phage_inductions": 0.0}], "phage_inductions")
    assert not collector.all_zero_events([{}], "phage_inductions")
    assert not collector.all_zero_events([{"phage_inductions": float("nan")}], "phage_inductions")


def test_skip_runtime_query_requires_preserved_rows(tmp_path) -> None:
    collector = _collector()
    rows = [{"array_index": 0, "job_id": "job:0"}, {"array_index": 1, "job_id": "job:1"}]
    collector.write_json(tmp_path / collector.BATCH_RUNTIME_FILENAME, {"rows": rows})

    assert len(collector.load_preserved_runtime_rows(tmp_path, 2, "job")) == 2
    with pytest.raises(RuntimeError, match="requires an existing complete"):
        collector.load_preserved_runtime_rows(tmp_path, 3, "job")
    with pytest.raises(RuntimeError, match="different array job"):
        collector.load_preserved_runtime_rows(tmp_path, 2, "other-job")
