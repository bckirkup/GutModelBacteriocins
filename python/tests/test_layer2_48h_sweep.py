"""Unit tests for B4 48 h Layer-2 sweep preparation, PR #531 truncation checks, and drift CIs."""

from __future__ import annotations

import importlib.util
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


def test_pr529_crypt_first_audit_slots_match_fixed_seed_vectors() -> None:
    prep = _load("l2_prepare_slots", "experiments/layer2_48h_sweep/prepare.py")
    expected = {
        20261221: [2, 3, 10, 11, 12, 16, 17, 19, 21, 25, 28, 30],
        20261222: [0, 1, 6, 7, 9, 13, 20, 29, 30, 33, 34, 39],
        20261235: [5, 16, 23, 26, 32, 36, 51, 52, 58, 65, 67, 68],
    }
    for seed, slots in expected.items():
        assert prep.choose_live_patch_indices(seed, 100) == slots
        patch_types = prep.predicted_layer2_patch_types(seed, 100)
        assert all(patch_types[int(slot)] == "crypt" for slot in slots)


def test_prepare_archival_legacy_neumann_preset_fails_closed(tmp_path: Path) -> None:
    prep = _load("l2_prepare_fail_closed", "experiments/layer2_48h_sweep/prepare.py")
    with pytest.raises(ValueError, match="legacy Neumann"):
        prep.generate_manifest(output_dir=tmp_path)


def test_prepare_pins_locked_physics_in_all_40_cells(tmp_path: Path, monkeypatch) -> None:
    prep = _load("l2_prepare", "experiments/layer2_48h_sweep/prepare.py")
    # The archival builder must retain the historical legacy pin for provenance,
    # but new execution is now correctly fail-closed. Bypass only validation to
    # regression-test the archived schema shape rather than the launch path.
    monkeypatch.setattr(
        sys.modules["campaign_numerics"],
        "validate_campaign_numerics",
        lambda cfg, campaign: None,
    )
    manifest = prep.generate_manifest(output_dir=tmp_path)
    assert manifest["n_seeds"] == 20
    assert manifest["n_cells"] == 40
    assert manifest["compute_policy"]["instance_type"] == "c6i.large"
    assert manifest["compute_policy"]["gpu_allowed"] is False

    for cell in manifest["cells"]:
        cfg = cell["config"]
        assert float(cfg["metabolism.yield_carbon"]) == pytest.approx(3.18)
        assert float(cfg["acid_inhibition_Ki"]) == pytest.approx(2.0)
        assert cfg["qssa.drift_envelope_policy"] == "auto"
        assert cfg["closure.enforce_reaction_clip"] is True
        assert float(cfg["qssa.fmm_near_cutoff"]) == pytest.approx(20.0e-6)
        assert float(cfg["layer2"]["bloom_factor"]) == pytest.approx(100.0)
        assert float(cfg["b12.initial_conc"]) == pytest.approx(1.0e-9)
        assert float(cfg["receptor.btub_competitor_conc"]) == pytest.approx(1.0e-9)
        assert cfg["metabolism.b12_growth_essential"] is False
        assert cfg["layer2"]["live_physics_mode"] == "inherit"
        assert cfg["layer2"]["live_oxygen_preset"] == "tissue_robin_healthy"
        assert float(cfg["layer2"]["patch_lateral_m"]) == pytest.approx(60.0e-6)
        assert float(cfg["layer2"]["initial_patch_fraction"]) == pytest.approx(1.0)
        assert float(cfg["layer2"]["agent_loss_fraction"]) == pytest.approx(0.2)
        assert float(cfg["layer2"]["invalid_patch_fraction_stop"]) == pytest.approx(1.0)
        slots = cfg["layer2"]["audit"]["patch_indices"]
        assert len(slots) == 12
        patch_types = prep.predicted_layer2_patch_types(int(cfg["seed"]), int(cfg["layer2"]["n_patches"]))
        assert all(patch_types[int(slot)] == "crypt" for slot in slots)
        strain_types = [s["type"] for s in cfg["initial_strains"]]
        assert strain_types == [1, 2]
        assert len(set(strain_types)) == len(strain_types)


def test_pr531_hdf5_spot_truncation_check_fails_closed(tmp_path: Path) -> None:
    az = _load("l2_analyze", "experiments/layer2_48h_sweep/analyze.py")

    clean_h5 = tmp_path / "clean.h5"
    with h5py.File(clean_h5, "w") as fh:
        fh.create_dataset("summary/step", data=np.array([0, 60, 2880]))
        fh.create_dataset("summary/time_s", data=np.array([0.0, 3600.0, 172800.0]))
    res_clean = az.check_hdf5_spot_truncation(clean_h5)
    assert res_clean["ok"] is True
    assert res_clean["status"] == "ok"

    trunc_h5 = tmp_path / "truncated_spot.h5"
    with h5py.File(trunc_h5, "w") as fh:
        fh.create_dataset("summary/step", data=np.array([1200, 1260, 2880]))
        fh.create_dataset("summary/time_s", data=np.array([72000.0, 75600.0, 172800.0]))
    res_trunc = az.check_hdf5_spot_truncation(trunc_h5)
    assert res_trunc["ok"] is False
    assert res_trunc["status"] == "truncated_restart_output"

    # Also support /summary/step_XXXXXX subgroup layout written by HDF5Writer.
    grp_h5 = tmp_path / "summary_groups.h5"
    with h5py.File(grp_h5, "w") as fh:
        for step, t_s in ((0, 0.0), (2880, 172800.0)):
            g = fh.create_group(f"summary/step_{step:06d}")
            g.attrs["time"] = t_s
    res_grp = az.check_hdf5_spot_truncation(grp_h5)
    assert res_grp["ok"] is True
    assert res_grp["status"] == "ok"


def test_paired_drift_ci_and_b4_gates() -> None:
    az = _load("l2_analyze_ci", "experiments/layer2_48h_sweep/analyze.py")
    rng = np.random.default_rng(77)
    records = []
    for i in range(20):
        null_d = float(rng.normal(0.0, 0.02))
        treat_d = null_d + 0.12 + float(rng.normal(0.0, 0.01))
        records.append(
            {
                "seed": 20261221 + i,
                "treatment_drift": treat_d,
                "null_drift": null_d,
                "treatment_bloom_halted_frac": 0.01,
                "null_bloom_halted_frac": 0.0,
                "null_segment_excluded": False,
                "truncation_ok": True,
            }
        )
    summary = az.compute_paired_drift_summary(records, n_bootstrap=500, rng_seed=77)
    assert summary["gates"]["bloom_halted_lt_5pct"] is True
    assert summary["gates"]["false_exclusion_pass"] is True
    assert summary["gates"]["treatment_delta_gt_2sd_null"] is True
    assert summary["gates"]["all_passed"] is True
    assert summary["paired_delta_ci95"][0] > 0.0

    # Fail-closed when fewer than 2 paired seeds are provided.
    with pytest.raises(ValueError, match="at least 2 paired seeds"):
        az.compute_paired_drift_summary(records[:1])

    # Fail-closed when any seed fails PR #531 truncation check.
    records[0]["truncation_ok"] = False
    with pytest.raises(ValueError, match="truncation"):
        az.compute_paired_drift_summary(records)


def test_submit_cpu_spot_hard_refuses_gpu_queues(tmp_path: Path) -> None:
    import json

    sub = _load("l2_submit", "experiments/layer2_48h_sweep/submit_cpu_spot.py")
    sub.validate_cpu_spot_queue_name("gutibm-cpu-spot")
    for bad in ("gutibm-gpu-campaign", "gutibm-gpu-practice", "g5-spot-queue"):
        with pytest.raises(ValueError, match="GPU"):
            sub.validate_cpu_spot_queue_name(bad)

    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(
        json.dumps({"cells": [{"tag": "producer_seed1"}, {"tag": "null_seed1"}]}),
        encoding="utf-8",
    )
    planned = sub.submit_manifest_jobs(
        manifest_path,
        queue_name="gutibm-cpu-spot",
        job_definition="gutibm-cpu-jobdef:3",
        s3_prefix="s3://gutibm-campaigns/b4_layer2_48h",
        dry_run=True,
    )
    assert len(planned) == 2
    assert planned[0]["job_name"] == "b4_layer2_producer_seed1"
    assert "--container-overrides" in planned[0]["command"]
    overrides = json.loads(
        planned[0]["command"][planned[0]["command"].index("--container-overrides") + 1]
    )
    env_map = {e["name"]: e["value"] for e in overrides["environment"]}
    assert env_map["INPUT_S3_URI"] == "s3://gutibm-campaigns/b4_layer2_48h/producer_seed1/input.json"
    assert env_map["OUTPUT_S3_URI"] == "s3://gutibm-campaigns/b4_layer2_48h/producer_seed1/output.h5.gz"


def test_batch_log_scan_requires_twelve_populated_live_slots() -> None:
    ab = _load("l2_analyze_batch", "experiments/layer2_48h_sweep/analyze_batch.py")
    banner = "GutIBM initialized:\n  Local agents: 20  Global agents: 20\n"
    metrics = ab.scan_run_log((banner * 12).encode())
    assert metrics["run_log_live_initial_slots_detected"] == 12
    assert metrics["run_log_live_initial_agents_min"] == 20
    assert ab.row_has_all_live_slots_initially_populated(metrics) is True
    sparse = ab.scan_run_log((banner * 11).encode())
    assert ab.row_has_all_live_slots_initially_populated(sparse) is False


def test_analyze_sweep_directory_end_to_end(tmp_path: Path) -> None:
    import json

    az = _load("l2_analyze_dir", "experiments/layer2_48h_sweep/analyze.py")
    manifest = {
        "cells": [
            {"seed": 101, "arm": "producer", "tag": "producer_seed101"},
            {"seed": 101, "arm": "null", "tag": "null_seed101"},
            {"seed": 102, "arm": "producer", "tag": "producer_seed102"},
            {"seed": 102, "arm": "null", "tag": "null_seed102"},
        ]
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    drifts = {
        "producer_seed101": (50, 72),
        "null_seed101": (50, 51),
        "producer_seed102": (50, 74),
        "null_seed102": (50, 49),
    }
    header = (
        "step,time_s,n_patches_crypt,n_patches_exposed_proximal,n_patches_exposed_distal,"
        "n_halted_crypt,n_halted_exposed_proximal,n_halted_exposed_distal,n_occupied_total\n"
    )
    for tag, (occ0, occ1) in drifts.items():
        cdir = tmp_path / tag
        cdir.mkdir()
        (cdir / "layer2_timeseries.csv").write_text(
            header
            + f"0,0.0,20,40,40,0,0,0,{occ0}\n"
            + f"2880,172800.0,20,40,40,0,1,0,{occ1}\n",
            encoding="utf-8",
        )
    summary = az.analyze_sweep_directory(tmp_path, manifest_path=manifest_path)
    assert summary["n_paired_seeds"] == 2
    assert summary["gates"]["all_passed"] is True

    # Missing simulator columns must fail closed instead of defaulting to zero.
    bad_dir = tmp_path / "bad_cell"
    bad_dir.mkdir()
    (bad_dir / "layer2_timeseries.csv").write_text("step,time_s\n0,0.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="missing required columns"):
        az._read_cell_metrics(bad_dir)
