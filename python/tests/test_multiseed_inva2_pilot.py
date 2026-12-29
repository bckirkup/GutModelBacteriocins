"""Unit tests for the multi-seed INV-A2 & high-supply CV diagnostic pilot."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCAL_VERIF_DIR = REPO_ROOT / "experiments" / "wave_f2" / "local_verification"
if str(LOCAL_VERIF_DIR) not in sys.path:
    sys.path.insert(0, str(LOCAL_VERIF_DIR))

import multiseed_inva2_pilot as pilot


def test_build_pilot_arms_counts_and_reuse_hashes() -> None:
    arms, reused = pilot.build_pilot_arms()
    assert len(reused) == 0
    matrix_arms = [a for a in arms if a.stage == "PILOT_INVA2_CV"]
    snap_arms = [a for a in arms if a.stage == "PILOT_DIAG_SNAPSHOT"]
    abl_arms = [a for a in arms if a.stage == "PILOT_DIAG_ABLATION"]
    assert len(matrix_arms) + len(reused) == 240
    assert len(snap_arms) == 8
    assert len(abl_arms) == 12
    assert len(arms) == 260

    b1 = [a for a in arms if a.batch_id == "P1_INVA2_HEALTHY"]
    b2 = [a for a in arms if a.batch_id == "P2_INVA2_INFLAMED_DIAG"]
    assert len(b1) == 120
    assert len(b2) == 140
    assert len(b1) <= 150
    assert len(b2) <= 150


def test_legacy_amended96_reuse_fails_closed_on_config_drift() -> None:
    with pytest.raises(ValueError, match="Config SHA-256 mismatch"):
        pilot.build_pilot_arms(allow_legacy_amended96_reuse=True)


def test_ablation_configs_apply_expected_keys() -> None:
    arms, _ = pilot.build_pilot_arms()
    by_mode = {}
    for a in arms:
        if a.stage == "PILOT_DIAG_ABLATION":
            by_mode.setdefault(a.metadata["ablation_mode"], []).append(a)
    assert set(by_mode.keys()) == {"no_crypt_refuge", "exposed_carbon", "zslab_above_crypt"}
    assert by_mode["no_crypt_refuge"][0].config["crypts_enabled"] is False
    assert by_mode["exposed_carbon"][0].config["carbon_z_gradient"] is False
    assert by_mode["exposed_carbon"][0].config["mucus_dualzone.lumen_top_carbon_robin"] is True
    assert by_mode["zslab_above_crypt"][0].config["initial_population.placement"] == "z_slab"
    assert by_mode["zslab_above_crypt"][0].config["initial_population.z_min"] == pytest.approx(12.0e-6)


def test_generate_and_validate_manifest_roundtrip(tmp_path: Path) -> None:
    manifest = pilot.generate_pilot_manifest(tmp_path)
    assert manifest["total_arms"] == 260
    res = pilot.validate_manifest_dir(tmp_path)
    assert res["validated_arms"] == 260
    assert res["reused_amended96_arms"] == 0


def test_grade_multiseed_inva2_detects_inversion() -> None:
    cell_seed_k = {}
    for stratum in pilot.PILOT_STRATA:
        for regime in pilot.PILOT_REGIMES:
            for supply in pilot.PILOT_SUPPLIES:
                base = 10000.0 if stratum == "Crypt" else 15000.0
                if stratum == "ExposedDistal" and regime == "tissue_robin_inflamed_dtn" and supply == 0.5:
                    base = 8000.0  # intentional inversion
                cell_seed_k[(stratum, regime, supply)] = {
                    s: base + i * 100.0 for i, s in enumerate(pilot.PILOT_SEEDS)
                }
    res = pilot.grade_multiseed_inva2(cell_seed_k)
    assert res["inv_a2_total_count"] == 16
    assert res["inv_a2_passed_count"] == 15
    assert res["inv_a2_all_pass"] is False


def test_summarize_agent_snapshots_reads_xyz_and_dir_z(tmp_path: Path) -> None:
    import h5py
    import numpy as np

    h5_path = tmp_path / "snap.h5"
    with h5py.File(h5_path, "w") as f:
        g = f.create_group("agents/step_005760")
        g.create_dataset("x", data=np.array([10e-6, 20e-6, 30e-6]))
        g.create_dataset("y", data=np.array([10e-6, 20e-6, 30e-6]))
        g.create_dataset("z", data=np.array([5e-6, 15e-6, 35e-6]))
        g.create_dataset("in_crypt", data=np.array([1, 0, 0], dtype=np.int32))
        g.create_dataset("mucosal_attached", data=np.array([0, 1, 0], dtype=np.int32))
        g.create_dataset("motility_dir_z", data=np.array([0.01362, -0.01362, 0.25]))

    snaps = pilot.summarize_agent_snapshots(h5_path)
    assert len(snaps) == 1
    s = snaps[0]
    assert s["n"] == 3
    assert s["n_in_crypt"] == 1
    assert s["n_attached"] == 1
    assert s["n_z_lt_10um"] == 1
    assert s["min_abs_dir_z"] == pytest.approx(0.01362)
    assert s["dominant_abs_dir_z"] == pytest.approx(0.01362)
    assert s["dominant_abs_dir_z_share"] == pytest.approx(2 / 3, rel=1e-3)
    assert s["unique_abs_dir_z_count"] == 2


def test_grade_multiseed_inva2_rejects_partial_launch() -> None:
    partial: dict[tuple[str, str, float], dict[int, float]] = {
        ("Crypt", "tissue_robin_healthy_dtn", 0.5): {pilot.PILOT_SEEDS[0]: 1000.0},
    }
    with pytest.raises(ValueError, match="Incomplete pilot cell"):
        pilot.grade_multiseed_inva2(partial)


def test_verify_reused_provenance_match_rejects_mixed_builds() -> None:
    launch = {"execution_sha": "aaaa1111", "candidate_image": "repo/img@sha256:1111"}
    same = {"execution_sha": "aaaa1111", "candidate_image": "repo/img@sha256:1111"}
    pilot.verify_reused_provenance_match(launch, same)

    diff_sha = {"execution_sha": "bbbb2222", "candidate_image": "repo/img@sha256:1111"}
    with pytest.raises(ValueError, match="mismatched execution_sha"):
        pilot.verify_reused_provenance_match(launch, diff_sha)

    diff_img = {"execution_sha": "aaaa1111", "candidate_image": "repo/img@sha256:2222"}
    with pytest.raises(ValueError, match="mismatched candidate_image"):
        pilot.verify_reused_provenance_match(launch, diff_img)
