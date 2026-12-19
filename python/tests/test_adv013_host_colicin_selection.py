"""Tests for the ADV-013 zero-C++ Layer-1 host-colicin campaign harness."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
EXPERIMENT = REPO / "experiments/adv013_host_colicin_selection"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def generator():
    return load_module("adv013_generator_test", EXPERIMENT / "generate_adv013_campaign.py")


@pytest.fixture(scope="module")
def analyzer():
    return load_module("adv013_analyzer_test", EXPERIMENT / "analyze_adv013_results.py")


@pytest.fixture(scope="module")
def submitter():
    return load_module("adv013_submitter_test", EXPERIMENT / "submit_cpu_spot.py")


@pytest.fixture(scope="module")
def collector():
    return load_module("adv013_collector_test", EXPERIMENT / "collect_adv013_results.py")


def test_campaign_shape_and_pairing(generator) -> None:
    cells = generator.generate_cells()
    assert len(cells) == 540
    counts = {}
    pairs = {}
    for cell in cells:
        counts[cell["block"]] = counts.get(cell["block"], 0) + 1
        key = (cell["block"], cell["frequency_label"], cell["corrinoid"], cell["seed"], cell["dilution_per_h"])
        pairs.setdefault(key, set()).add(cell["arm"])
    assert counts == {"col01": 120, "col04": 120, "tr12_turnover": 300}
    assert not any(cell["frequency_label"] == "freq0p5pct" for cell in cells)
    assert all(arms == {"cole2_producer", "cole2_kill_null", "shared_null"} for arms in pairs.values())
    assert len({cell["tag"] for cell in cells}) == len(cells)


def test_locked_physics_and_native_pulse_encoding(generator) -> None:
    cells = generator.generate_cells()
    rare = next(cell for cell in cells if cell["frequency_label"] == "rare_lt1pct")
    cfg = rare["config"]
    assert cfg["carbon.boundary_conc"] == pytest.approx(5.0e-3)
    assert cfg["metabolism.b12_growth_essential"] is False
    assert cfg["b12.initial_conc"] == pytest.approx(44.3e-6)
    assert cfg["metabolism.yield_carbon"] == pytest.approx(3.18)
    assert cfg["metabolism.acid_inhibition_enabled"] is False
    assert cfg["metabolism.plasmid_cost_per_locus"] == pytest.approx(0.003)
    assert cfg["culture.dilution_rate"] == pytest.approx(0.4 / 3600.0)
    assert cfg["immigration.enabled"] is True
    assert cfg["immigration.schedule"] == "pulse"
    assert cfg["immigration.count"] == 15
    assert cfg["immigration.step"] == 1439
    assert cfg["initial_strains"][0]["count"] == 0
    assert cfg["initial_strains"][1]["count"] == 3000
    assert cfg["hdf5"]["schedule"]["agents"] == 240
    assert cfg["hdf5"]["schedule"]["summary"] == 240
    assert cfg["qssa.drift_envelope_policy"] == "auto"
    assert cfg["closure.enforce_reaction_clip"] is True
    assert cfg["qssa.fmm_near_cutoff"] == pytest.approx(20.0e-6)
    assert "pI" not in json.dumps(cfg.get("plasmid_overrides", {}))


def test_tr12_turnover_values_and_balanced_initialization(generator) -> None:
    cells = generator.generate_cells()
    dilutions = sorted({cell["dilution_per_h"] for cell in cells if cell["block"] == "tr12_turnover"})
    assert dilutions == pytest.approx([0.0333, 0.0645, 0.1818, 0.4, 0.6])
    cell = next(cell for cell in cells if cell["block"] == "tr12_turnover")
    cfg = cell["config"]
    assert cfg["total_time"] == pytest.approx(86400.0)
    assert cfg["initial_strains"][0]["count"] == 500
    assert cfg["initial_strains"][1]["count"] == 500
    assert cfg["immigration.enabled"] is False


def test_compiled_colb_pi_lock_is_documented_not_overridden(generator) -> None:
    source = (REPO / "src/genome/plasmid.cpp").read_text(encoding="utf-8")
    assert ".pI              = 4.5" in source
    manifest = generator.manifest(generator.generate_cells())
    assert manifest["compiled_only_locks"]["colB_pI"] == pytest.approx(4.5)


def write_minimal_h5(path: Path) -> None:
    with h5py.File(path, "w") as h5:
        for step, producer, sensitive in ((0, 5, 5), (1440, 8, 4)):
            agents = h5.create_group(f"agents/step_{step:06d}")
            agents.create_dataset("type", data=np.array([1] * producer + [2] * sensitive, dtype=np.int32))
            summary = h5.create_group(f"summary/step_{step:06d}")
            summary.create_dataset("time", data=np.array([step * 60.0]))
            events = summary.create_group("events")
            for key, value in (
                ("cumulative_mortality_colicin", 7 if step else 0),
                ("cumulative_mortality_lysis", 2 if step else 0),
                ("cumulative_divisions", 20 if step else 0),
                ("cumulative_outflow_dilution", 3 if step else 0),
            ):
                events.create_dataset(key, data=np.array([value]))
        prov = h5.create_group("run_provenance")
        prov.create_dataset("termination_cause", data=np.bytes_("horizon_reached"))
        prov.create_dataset("termination_detail", data=np.bytes_(""))
        prov.create_dataset("termination_time", data=np.array([86400.0]))
        prov.create_dataset("git_sha", data=np.bytes_("0" * 40))


def test_analyzer_reads_native_hdf5_contract(analyzer, tmp_path: Path) -> None:
    h5_path = tmp_path / "0.h5"
    write_minimal_h5(h5_path)
    cell = {
        "index": 0,
        "tag": "synthetic",
        "block": "tr12_turnover",
        "frequency_label": "balanced_50pct",
        "corrinoid": "eff1pM",
        "seed": 20261201,
        "arm": "cole2_producer",
        "dilution_per_h": 0.4,
        "invasion_time_s": 0.0,
        "post_invasion_horizon_s": 86400.0,
        "invader_pulse_count": 0,
    }
    row = analyzer.read_cell(h5_path, cell)
    assert row["n_inv_0"] == 5
    assert row["n_res_0"] == 5
    assert row["f0"] == pytest.approx(0.5)
    assert row["producer_fraction_24h"] == pytest.approx(8 / 12)
    assert row["delta_log10_ps_24h"] == pytest.approx(np.log10(2.0))
    assert row["toxin_kill_deaths"] == pytest.approx(7.0)
    assert row["sos_lysis_deaths"] == pytest.approx(2.0)
    assert row["termination_cause"] == "horizon_reached"
    assert np.isfinite(row["relative_fitness_24h"])


def summary_row(block: str, frequency: str, arm: str, seed: int = 20261201) -> dict:
    return {
        "index": 0, "tag": "synthetic", "block": block, "frequency_label": frequency,
        "corrinoid": "eff1pM", "seed": seed, "arm": arm, "dilution_per_h": 0.4,
        "has_24h_census": 1, "has_end_census": 1,
        "producer_fraction_24h": 0.2, "producer_fraction_end": 0.3,
        "delta_log10_ps_24h": 0.1, "delta_log10_ps_end": 0.2,
        "relative_fitness_24h": 1.5, "toxin_kill_deaths": 2.0, "sos_lysis_deaths": 1.0,
        "established_gt_f0_end": 1, "established_gt_half_end": 0, "extinct_end": 0,
        "extinct_24h": 0, "termination_cause": "horizon_reached",
    }


def test_analyzer_deduplicates_frequency_slices_and_writes_summaries(analyzer, tmp_path: Path) -> None:
    rows = [
        summary_row("col01", "rare_lt1pct", "cole2_producer"),
        summary_row("col01", "balanced_50pct", "cole2_producer"),
        summary_row("tr12_turnover", "balanced_50pct_baseline0p4h", "cole2_producer"),
    ]
    analyzer.analyze(rows, tmp_path)
    col04_csv = (tmp_path / "col04_freq_per_arm_summary.csv").read_text(encoding="utf-8")
    assert "freq0p5pct" in col04_csv
    assert "freq50pct" in col04_csv
    assert "col01_rare_lt1pct_24h_dedup" in col04_csv
    summaries = json.loads((tmp_path / "adv013_block_summaries.json").read_text(encoding="utf-8"))
    assert summaries["private_carbon_rescue"] == "Out-of-Scope (Single-Carbon Engine Limit)"
    assert summaries["col04_ghazaryan_reference"]["relative_fitness_w"] == pytest.approx(1.94)


def test_full_submission_cost_gate_is_fail_closed(submitter, generator, tmp_path: Path) -> None:
    cells = generator.generate_cells()
    record = tmp_path / "canary.json"
    children = [
        {"status": "SUCCEEDED", "wall_seconds": 2000.0},
        *({"status": "SUCCEEDED", "wall_seconds": 2000.0} for _ in range(19)),
    ]
    record.write_text(json.dumps({"mode": "canary", "child_jobs": children}), encoding="utf-8")
    with pytest.raises(RuntimeError, match="hard CPU Spot cap refusal"):
        submitter.enforce_full_cost_gate(cells, record)
    for child in children:
        child["wall_seconds"] = 600.0
    record.write_text(json.dumps({"mode": "canary", "child_jobs": children}), encoding="utf-8")
    evidence = submitter.enforce_full_cost_gate(cells, record)
    assert evidence["equivalent_24h_cells"] == pytest.approx(960.0)
    assert evidence["projected_cost_usd_upper_bound"] < 15.0


def test_results_directory_validation_accepts_external_and_current_directory(collector, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    external = collector.prepare_results_directory(tmp_path / "results")
    assert external.is_dir()
    monkeypatch.chdir(tmp_path)
    current = collector.prepare_results_directory(Path("."))
    assert current == Path(".")
    assert current.is_dir()


def test_campaign_region_ignores_unrelated_default_region(
    collector, submitter, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.delenv("AWS_REGION", raising=False)
    monkeypatch.setenv("AWS_DEFAULT_REGION", "us-west-2")
    assert collector.campaign_region() == "us-east-1"
    assert submitter.campaign_region() == "us-east-1"
    monkeypatch.setenv("AWS_REGION", "eu-west-1")
    assert collector.campaign_region() == "eu-west-1"
    assert submitter.campaign_region() == "eu-west-1"


def test_collection_region_prefers_recorded_queue_arn(
    collector, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("AWS_REGION", "us-west-2")
    record = {
        "queue_evidence": {
            "queue": {
                "jobQueueArn": "arn:aws:batch:us-east-1:994254241749:job-queue/gutibm-cpu-spot",
            }
        }
    }
    assert collector.collection_region(record) == "us-east-1"
    assert collector.collection_region({}) == "us-west-2"


def test_collect_refuses_empty_child_lookup(
    collector, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    record_path = tmp_path / "record.json"
    original = {
        "parent_job_id": "parent-1",
        "array_size": 2,
        "child_jobs": [{"index": 0, "status": "SUCCEEDED"}],
        "queue_evidence": {
            "queue": {
                "jobQueueArn": "arn:aws:batch:us-east-1:994254241749:job-queue/gutibm-cpu-spot",
            }
        },
    }
    record_path.write_text(json.dumps(original), encoding="utf-8")
    seen_regions: list[str] = []

    def fake_clients(region: str | None = None):
        seen_regions.append(region or "")
        return object(), object(), object()

    monkeypatch.setattr(collector, "clients", fake_clients)
    monkeypatch.setattr(collector, "list_array_children", lambda batch, parent: [])
    with pytest.raises(RuntimeError, match="no child jobs found"):
        collector.collect(record_path, tmp_path / "results", wait=False)
    saved = json.loads(record_path.read_text(encoding="utf-8"))
    assert saved["child_jobs"] == original["child_jobs"]
    assert seen_regions == ["us-east-1"]


def test_no_raw_hdf5_is_committed_in_experiment() -> None:
    output = subprocess.check_output(
        ["git", "ls-files", "experiments/adv013_host_colicin_selection"], cwd=REPO, text=True
    )
    committed = [line for line in output.splitlines() if line.endswith((".h5", ".hdf5", ".h5.gz"))]
    assert committed == []
