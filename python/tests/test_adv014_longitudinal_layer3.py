"""Unit tests for ADV-014 longitudinal Layer-3 locked-physics scoring."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
import struct
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]


def _load(name: str, rel_path: str):
    path = REPO_ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def runner():
    return _load("adv014_runner", "experiments/adv014_longitudinal_layer3/run_longitudinal_layer3.py")


@pytest.fixture(scope="module")
def analyzer():
    return _load("adv014_analyzer", "experiments/adv014_longitudinal_layer3/analyze_longitudinal_layer3.py")


def test_archival_legacy_neumann_preset_fails_closed(runner, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="legacy Neumann"):
        runner.build_layer3_config(
            seed=123,
            total_time_s=86400.0,
            timeseries_file=tmp_path / "ts.h5",
            provenance_file=tmp_path / "prov.json",
            checkpoint_out=tmp_path / "state.h5",
        )


def test_runner_pins_locked_physics_and_avoids_qssa_keys(runner, tmp_path: Path, monkeypatch) -> None:
    # The archival builder must retain the historical legacy pin for provenance,
    # but new execution is now correctly fail-closed. Bypass only validation to
    # regression-test the archived schema shape rather than the launch path.
    monkeypatch.setattr(
        sys.modules["campaign_numerics"],
        "validate_campaign_numerics",
        lambda cfg, campaign: None,
    )
    cfg = runner.build_layer3_config(
        seed=123,
        total_time_s=86400.0,
        timeseries_file=tmp_path / "ts.h5",
        provenance_file=tmp_path / "prov.json",
        checkpoint_out=tmp_path / "state.h5",
    )
    validated = cfg
    assert validated["seed"] == 123
    assert validated["layer3"]["host_preset"] == "human_mri"
    assert float(validated["metabolism"]["yield_carbon"]) == pytest.approx(3.18)
    assert validated["metabolism"]["acid_inhibition_enabled"] is False
    assert float(validated["metabolism"]["acid_inhibition_Ki"]) == pytest.approx(2.0)
    assert float(validated["layer3"]["reattach_p0"]) == pytest.approx(5.0e-4)
    assert float(validated["layer2"]["bloom_factor"]) == pytest.approx(100.0)
    assert validated["layer2"]["live_oxygen_preset"] == "tissue_robin_healthy"
    assert validated["closure.enforce_reaction_clip"] is True
    assert [strain["type"] for strain in validated["initial_strains"]] == [1, 2, 3, 4]
    assert not any(key.startswith("qssa") for key in validated)

    changed = copy.deepcopy(cfg)
    changed["layer3"]["reattach_p0"] = 1.0e-3
    runner.pin_and_validate_campaign_numerics(changed, runner.CAMPAIGN)
    with pytest.raises(ValueError, match="locked physics"):
        runner.validate_locked_physics_explicit(changed, "changed")


def test_decode_exemplar_type_uses_v2_transfer_layout(runner) -> None:
    blob = bytearray(runner._AGENT_TRANSFER_MIN_BYTES)
    struct.pack_into("<i", blob, 0, runner._AGENT_TRANSFER_MAGIC)
    struct.pack_into("<i", blob, 4, 1)
    struct.pack_into("<i", blob, runner._AGENT_TRANSFER_TYPE_OFFSET, 3)
    assert runner.decode_exemplar_type(bytes(blob)) == 3

    bad = bytearray(blob)
    struct.pack_into("<i", bad, 0, -1)
    with pytest.raises(ValueError, match="unsupported Layer-3 exemplar transfer header"):
        runner.decode_exemplar_type(bytes(bad))


def test_adf_lag0_distinguishes_stationary_ar1_from_random_walk(analyzer) -> None:
    rng = np.random.default_rng(1234)
    noise = rng.normal(0.0, 0.15, 365)
    stationary = np.zeros(365)
    random_walk = np.zeros(365)
    for i in range(1, 365):
        stationary[i] = 0.72 * stationary[i - 1] + noise[i]
        random_walk[i] = random_walk[i - 1] + noise[i]
    stationary_result = analyzer.adf_lag0_test(stationary)
    random_walk_result = analyzer.adf_lag0_test(random_walk)
    assert stationary_result["stationary"] is True
    assert stationary_result["beta"] < 0.0
    assert random_walk_result["stationary"] is False


def test_binary_provenance_rejects_manifest_paths_outside_repo(analyzer) -> None:
    outside = analyzer.binary_provenance({"binary": {"binary": "/etc/passwd", "sha256": "synthetic"}})
    assert outside["binary"] == "/etc/passwd"
    assert outside["expected_source_sha_embedded"] is None

    inside_path = analyzer.REPO / "python" / "setup.py"
    digest = hashlib.sha256(inside_path.read_bytes()).hexdigest()
    inside = analyzer.binary_provenance({"binary": {"binary": str(inside_path), "sha256": digest}})
    assert inside["binary"] == "python/setup.py"
    assert inside["expected_source_sha_embedded"] is False

    mismatched = analyzer.binary_provenance({"binary": {"binary": str(inside_path), "sha256": "stale-digest"}})
    assert mismatched["expected_source_sha_embedded"] is None
    missing_digest = analyzer.binary_provenance({"binary": {"binary": str(inside_path)}})
    assert missing_digest["expected_source_sha_embedded"] is None
    historical = analyzer.binary_provenance({"binary": {"binary": "missing-binary", "sha256": "stale-digest", "expected_source_sha_embedded": True}})
    assert historical["expected_source_sha_embedded"] is True


def test_manifest_seed_filter_excludes_stale_seed_rows(analyzer) -> None:
    records = {11: [{"day": 1}], 12: [{"day": 1}], 13: [{"day": 1}]}
    filtered = analyzer.filter_records_to_manifest(records, {"seeds": [11, 12]})
    assert sorted(filtered) == [11, 12]
    with pytest.raises(ValueError, match="manifest seeds lack daily lineage rows"):
        analyzer.filter_records_to_manifest(records, {"seeds": [11, 14]})


def test_regional_difference_uses_all_region_pairs(analyzer) -> None:
    true_stack = np.asarray([[0.2], [0.1], [0.4]])
    assert analyzer.max_abs_pairwise_regional_difference(true_stack) == pytest.approx(0.3)


def test_ensemble_manifest_marks_completion_state(runner, tmp_path: Path) -> None:
    binary = tmp_path / "gut_ibm"
    binary.write_bytes(b"synthetic-binary")
    runner.write_ensemble_manifest(tmp_path, binary, [11], 365, [], run_complete=False)
    incomplete = json.loads((tmp_path / "ensemble_manifest.json").read_text(encoding="utf-8"))
    assert incomplete["run_complete"] is False
    runner.write_ensemble_manifest(tmp_path, binary, [11], 365, [{"seed": 11}], run_complete=True)
    complete = json.loads((tmp_path / "ensemble_manifest.json").read_text(encoding="utf-8"))
    assert complete["run_complete"] is True


def test_checkpoint_exact_closure_uses_exact_state(runner, tmp_path: Path) -> None:
    checkpoint_path = tmp_path / "state.h5"
    with h5py.File(checkpoint_path, "w") as checkpoint:
        ledger = checkpoint.create_group("ledger")
        for key in (
            "mucosal_births",
            "mucosal_deaths",
            "luminal_births",
            "mucosal_exit_upscale",
            "stool_exports",
            "luminal_deaths",
            "purged",
        ):
            ledger.create_dataset(key, data=0.0)
        ledger.create_dataset("initial_cells", data=100000000.0)
        for region in range(3):
            base = f"regions/{region}"
            checkpoint.create_dataset(f"{base}/segment/patches/colonist_counts", data=np.asarray([33333333], dtype=np.int64))
            checkpoint.create_dataset(f"{base}/segment/pool/cell_counts", data=np.asarray([], dtype=np.int64))
            checkpoint.create_dataset(f"{base}/lumen/counts", data=np.asarray([], dtype=np.float64))
    exact = runner.checkpoint_exact_closure(checkpoint_path)
    assert exact["stocks"] == pytest.approx(99999999.0)
    assert exact["expected_stocks"] == pytest.approx(100000000.0)
    assert exact["closure_error"] == pytest.approx(1.0e-8)


def test_censored_long07_series_counts_as_nonstationary_not_excluded(analyzer) -> None:
    series = np.full(365, 0.25)
    series[100] = 0.0
    result = analyzer.series_slm_diagnostics(series)
    assert result["included"] is True
    assert result["slm_stationary_proxy"] is False
    assert result["adf"] is None
    assert "censored zero" in result["reason"]


def _synthetic_row(day: int, seed: int) -> dict:
    regions = {}
    for region_idx, region in enumerate(("cecum", "transverse", "descending")):
        fractions = []
        for genotype in (1, 2, 3, 4):
            base = 0.25 + 0.025 * math.sin(day / 7.0 + genotype + 0.2 * seed)
            if region == "cecum" and genotype == 4:
                base = 0.004
            elif region == "transverse" and genotype == 4:
                base = 0.03 + 0.01 * math.sin(day / 9.0)
            fractions.append(max(base, 0.001))
        total = sum(fractions)
        entries = [
            {
                "lineage_id": 1000 * seed + genotype,
                "genotype": genotype,
                "count": 1.0e8 * frac / total,
            }
            for genotype, frac in zip((1, 2, 3, 4), fractions, strict=True)
        ]
        regions[region] = {
            "lineages": entries,
            "n_lineages": len(entries),
            "mean_count": float(np.mean([entry["count"] for entry in entries])),
            "total_count": float(sum(entry["count"] for entry in entries)),
            "n_lumen_cells": float(sum(entry["count"] for entry in entries)),
        }
    return {
        "day": day,
        "execution": {
            "wall_s": 0.1,
            "max_rss_kib": 1000.0,
            "steps_completed": 1440,
            "closure_error": 0.0,
            "ledger_closed": True,
            "expected_stocks": 1.0,
            "stocks": 1.0,
        },
        "checkpoint_ledger": {
            "initial_cells": 1.0,
            "mucosal_births": 0.0,
            "luminal_births": 0.0,
            "stool_exports": 0.0,
            "luminal_deaths": 0.0,
            "mucosal_deaths": 0.0,
            "mucosal_exit_upscale": 0.0,
            "purged": 0.0,
        },
        "regions": regions,
    }


def _write_synthetic_ensemble(root: Path, seeds=(11, 12), days: int = 365) -> Path:
    ensemble = root / "ensemble"
    for seed in seeds:
        seed_dir = ensemble / f"seed{seed}"
        seed_dir.mkdir(parents=True)
        rows = [_synthetic_row(day, seed) for day in range(1, days + 1)]
        (seed_dir / "daily_lineages.jsonl").write_text(
            "".join(json.dumps(row) + "\n" for row in rows),
            encoding="utf-8",
        )
        (seed_dir / "seed_summary.json").write_text(json.dumps({"seed": seed, "horizon_days": days}), encoding="utf-8")
    manifest = {
        "seeds": list(seeds),
        "horizon_days": days,
        "n_patches_per_region": 20,
        "patch_lateral_m": 60.0e-6,
        "patch_depth_m": 60.0e-6,
        "initial_patch_fraction": 0.2,
        "binary": {"sha256": "synthetic"},
        "run_complete": True,
    }
    (ensemble / "ensemble_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return ensemble


def test_analyze_rejects_incomplete_ensemble_manifest(analyzer, tmp_path: Path) -> None:
    ensemble = _write_synthetic_ensemble(tmp_path)
    manifest_path = ensemble / "ensemble_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["run_complete"] = False
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="ensemble manifest marks the run incomplete"):
        analyzer.analyze(ensemble, benchmark_path=None, output_dir=tmp_path / "artifacts")


def test_analyze_end_to_end_scope_limits_and_readout_tables(analyzer, tmp_path: Path) -> None:
    ensemble = _write_synthetic_ensemble(tmp_path)
    output_dir = tmp_path / "artifacts"
    payload = analyzer.analyze(ensemble, benchmark_path=None, output_dir=output_dir)
    results = payload["results"]
    assert set(results) == {"LONG-01", "LONG-02", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08"}
    assert results["LONG-02"]["verdict"] == "model_scope_limit"
    assert results["LONG-05"]["verdict"] == "model_scope_limit"
    assert results["LONG-08"]["numeric_comparison"] == "not_identifiable_structural_zero"
    assert results["LONG-01"]["measured_mean_genotypes_per_host"]["n"] == 2
    assert 0.0 <= results["LONG-07"]["measured_slm_stationary_fraction"]["mean"] <= 1.0
    assert results["LONG-07"]["measured_slm_stationary_fraction"]["ci95_lo"] >= 0.0
    assert results["LONG-07"]["measured_slm_stationary_fraction"]["ci95_hi"] <= 1.0
    assert "fraction_gamma_ks_p_gt_0p05_uncalibrated" in results["LONG-07"]["gamma_afd"]
    assert "uncalibrated" in results["LONG-07"]["method_limitations"][1]
    split = payload["forward_operator_evidence"]["long01"]["split"]
    assert split["strain_within_e_coli"]["n_observations"] == 6
    assert split["multi_species_gut"]["n_observations"] == 0
    assert payload["forward_operator_evidence"]["long01"]["leaf_scores"]

    csv_text = (output_dir / "LONGITUDINAL_LAYER3_SCORES.csv").read_text(encoding="utf-8")
    readout = (output_dir / "LONGITUDINAL_LAYER3_READOUT.md").read_text(encoding="utf-8")
    assert "LONG-01" in csv_text
    table_lines = [line for line in readout.splitlines() if line.startswith("|")]
    assert table_lines
    assert all("$" not in line for line in table_lines)
