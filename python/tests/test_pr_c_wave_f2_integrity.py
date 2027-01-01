"""PR-C Wave F2 forensic, bounded-CI, uniform-z, colicin-robustness, and coupled-takeover tests.

Covers:
  - ADV-047: fail-closed pairwise trajectory-uniqueness guards (min_{i<j} |x_i - x_j| > 1e-12)
             and cross-condition same-seed collision detection on synthetic & production readouts.
  - ADV-048: coupled_takeover.py area-upscaled whole-colon mucosal denominator and fail-closed
             non-collapse lower bound alongside the 0.05 supercritical takeover ceiling.
  - ADV-049: domain-bounded Wave F2b CIs (Wilson / logit-bootstrap for [0, 1] proportions;
             log / percentile bootstrap for positive ratios and depths; 0 OOB CIs) and the
             40-arm F2b_uniform_z_control manifest generator + prelaunch gate.
  - ADV-051: 90-arm F2a_colicin_robustness_90 manifest generator + prelaunch gate.
  - Doc hygiene: Wave F2 README reflects the RFC-amended end-of-step O2 closure gate.
"""

from __future__ import annotations

import hashlib
import json
import sys
import types
from pathlib import Path
from typing import Any

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT / "experiments"), str(REPO_ROOT / "python")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from wave_f2 import (
    POST_WAVE_F1_CALIBRATED_STATUS,
    SCHEMA_V2_CALIBRATED_STATUS,
    WAVE_F2_SUB_WAVES,
)
from wave_f2.build_f2b_arms_index import condition_and_seed as f2b_condition_and_seed
from wave_f2.configs import (
    F2A_COLICIN_ROBUSTNESS_GRID,
    F2B_UNIFORM_Z_CONDITIONS,
    F2B_UNIFORM_Z_DEFAULT_SEEDS,
    F2B_UNIFORM_Z_SLAB_FRACTION,
    WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    assert_strict_cpp_config_keys,
    build_f2a_colicin_robustness_90_configs,
    build_f2b_uniform_z_control_configs,
    load_post_wave_f1_t_unit_patch,
    load_ptv2_campaign_module,
)
from wave_f2.coupled_takeover import (
    FOCAL_MUCOSA_CELLS_FLOOR,
    MUCOSA_FRAC_CEILING,
    MUCOSA_FRAC_FLOOR,
    WHOLE_COLON_MUCOSA_UPSCALE_FACTOR,
    build_takeover_config,
    compute_mucosa_area_upscale_factor,
    evaluate_takeover_record,
    extract_takeover_metrics,
)
from wave_f2.coupled_takeover import main as coupled_takeover_main
from wave_f2.evaluators import (
    F2B_POSITIVE_METRICS,
    F2B_PROPORTION_METRICS,
    PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    _summarize_f2b_metric_bounded,
    audit_f2b_ci_bounds,
    check_pairwise_trajectory_uniqueness,
    evaluate_f2b_spat_microscopy,
    evaluate_f2c_b4_v2,
    recompute_f2b_bounded_cis,
    validate_f2_prelaunch,
)
from wave_f2.manifests import (
    dumps_strict_json,
    write_f2a_colicin_robustness_90_manifest,
    write_f2b_uniform_z_control_manifest,
    write_wave_f2_manifests,
)
from wave_f2.orchestrate import main as wave_f2_main
from wave_f2.patch_table_gate import validate_patch_table_v2_locked

from gut_ibm_tools.forward_ops.lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    write_layer2_lean_snapshot,
)

PROD_DIR = REPO_ROOT / "experiments" / "wave_f2" / "production_20261231"
DIAG_DIR = REPO_ROOT / "experiments" / "wave_f2" / "diagnostics"


def _write_post_wave_f1_artifact(tmp_path: Path, t_unit: float = 2.45e-9) -> Path:
    path = tmp_path / "t_unit_patch_post_wave_f1.json"
    payload = {
        "t_unit_patch_mol_m3": t_unit,
        "t_unit_recalibration_status": POST_WAVE_F1_CALIBRATED_STATUS,
        "gate_passed": True,
        "wave_f1_manifest_sha256": "a" * 64,
    }
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def _make_f2c_paired_records(seed_rng: int = 777) -> list[dict[str, Any]]:
    rng = np.random.default_rng(seed_rng)
    records: list[dict[str, Any]] = []
    for s_idx in range(20):
        seed = 20263001 + s_idx
        f_null = float(rng.uniform(0.45, 0.52))
        f_prod = f_null + float(rng.uniform(0.10, 0.18))
        for treatment, prefix, fc in (
            ("cole2_producer", "prod", f_prod),
            ("kill_null", "null", f_null),
        ):
            records.append(
                {
                    "arm_id": f"{prefix}_{seed}",
                    "seed": seed,
                    "treatment": treatment,
                    "final_producer_fraction": fc,
                    "termination_reason_code": 0,
                    "negative_o2_excursions": 0,
                    "all_species_clip_to_flux_max": 1.0e-5,
                }
            )
    return records


def _mock_execution_provenance(arm_id: str, index: int) -> dict[str, Any]:
    return {
        "batch_job_id": f"mock-batch-job-{index}",
        "batch_status": "SUCCEEDED",
        "input_sha256": hashlib.sha256(arm_id.encode("utf-8")).hexdigest(),
        "input_uri": f"s3://mock-inputs/{arm_id}.json",
        "completion_receipt_valid": True,
        "completion_receipt_schema": "gutibm_completion_receipt.v1",
    }


def _make_synthetic_snapshot(path: Path, *, seed: int) -> Path:
    rng = np.random.default_rng(seed)
    n_inner, n_outer = 10, 70
    n_tot = n_inner + n_outer
    agents = np.zeros(n_tot, dtype=AGENT_RECORD_DTYPE)
    agents["state_flags"] = np.uint8(1)
    agents["lineage_id"] = np.arange(1, n_tot + 1, dtype=np.uint32)
    agents["x_um"] = rng.uniform(0.0, 200.0, size=n_tot).astype(np.float32)
    agents["y_um"] = rng.uniform(0.0, 200.0, size=n_tot).astype(np.float32)
    z_coords = np.concatenate([rng.uniform(35.0, 49.0, n_inner), rng.uniform(51.0, 110.0, n_outer)])
    agents["z_um"] = z_coords.astype(np.float32)
    agents["mu_realized_per_s"] = np.float32(2.0e-4)
    agents["mass_fg"] = np.float32(300.0)

    nx = ny = 8
    patches = np.zeros(nx * ny, dtype=LATTICE_PATCH_DTYPE)
    for idx in range(nx * ny):
        iy, ix = divmod(idx, nx)
        patches[idx]["patch_id"] = np.uint16(idx)
        patches[idx]["ix"] = np.uint8(ix)
        patches[idx]["iy"] = np.uint8(iy)
        if ix < nx // 2 and iy < ny // 2:
            patches[idx]["n_outer_s"] = np.uint16(rng.integers(5, 12))
    return write_layer2_lean_snapshot(
        path, agents, patches, step_idx=24, time_s=86400.0, metadata={"grid_nx": nx, "grid_ny": ny}
    )


def _assert_cli_manifest_generated(
    tmp_path: Path,
    sub_wave: str,
    manifest_name: str,
    extra_args: list[str] | None = None,
) -> None:
    cli_dir = tmp_path / f"cli_{sub_wave}"
    argv = [
        "generate-manifests",
        "--output-dir",
        str(cli_dir),
        "--sub-waves",
        sub_wave,
        "--bio-dt-s",
        "60.0",
        "--skip-aws",
        *(extra_args or []),
    ]
    assert wave_f2_main(argv) == 0
    assert (cli_dir / manifest_name).is_file()


def _write_chain_csv(path: Path, step_totals: list[tuple[int, float, float]]) -> None:
    lines = ["step,region,lumen_cells,mucosa_inner_cells,mucosa_outer_cells"]
    for step, lum_total, muc_total in step_totals:
        lum_reg = lum_total / 3.0
        muc_in, muc_out = (muc_total / 3.0) * 0.1, (muc_total / 3.0) * 0.9
        lines.extend(f"{step},{reg},{lum_reg},{muc_in},{muc_out}" for reg in range(3))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# ADV-047: Pairwise trajectory uniqueness & forensic diagnostics
# ---------------------------------------------------------------------------


def test_replicate_tie_audit_preserves_isolated_f2c_multinomial_collision() -> None:
    values = {20263001 + idx: 0.15 + idx * 1.0e-4 for idx in range(20)}
    values[20263009] = 0.1733576499046535
    values[20263016] = 0.17335764990465347
    chk = check_pairwise_trajectory_uniqueness(values, label="synthetic_ulp")
    assert chk["passed"] is True
    assert chk["n_collisions"] == 1
    assert chk["min_pairwise_abs_diff"] <= PAIRWISE_TRAJECTORY_UNIQUENESS_TOL
    assert chk["largest_nonboundary_tie_cluster_fraction"] == pytest.approx(2 / 20)
    assert (chk["collisions"][0]["seed_a"], chk["collisions"][0]["seed_b"]) == (20263009, 20263016)

    records = _make_f2c_paired_records()
    clean_rep = evaluate_f2c_b4_v2(records, n_bootstrap=300)
    assert clean_rep["passed"] is True
    assert clean_rep["pairwise_uniqueness"]["passed"] is True

    collided = [dict(r) for r in records]
    p9 = next(r for r in collided if r["arm_id"] == "prod_20263009")
    p16 = next(r for r in collided if r["arm_id"] == "prod_20263016")
    p16["final_producer_fraction"] = p9["final_producer_fraction"] + 5.551115123125783e-17
    tied_rep = evaluate_f2c_b4_v2(collided, n_bootstrap=300)
    assert tied_rep["passed"] is True
    assert tied_rep["n_paired_seeds"] == 20
    assert tied_rep["pairwise_uniqueness"]["passed"] is True
    prod_chk = tied_rep["pairwise_uniqueness"]["checks"]["f_c_producer"]
    assert prod_chk["n_tie_pairs"] == 1
    assert prod_chk["tie_clusters"][0]["size"] == 2

    saturated = [dict(r) for r in records]
    collapsed_value = 0.617283945
    for seed in range(20263001, 20263007):
        row = next(r for r in saturated if r["arm_id"] == f"prod_{seed}")
        row["final_producer_fraction"] = collapsed_value
    collapsed_rep = evaluate_f2c_b4_v2(saturated, n_bootstrap=300)
    assert collapsed_rep["passed"] is False
    assert collapsed_rep["pairwise_uniqueness"]["passed"] is False
    assert any("structural duplicate" in f for f in collapsed_rep["failures"])

    prod_f2c = PROD_DIR / "f2c_r2_b4v2_readout.json"
    if prod_f2c.is_file():
        obs = json.loads(prod_f2c.read_text(encoding="utf-8"))["paired_observations"]
        prod_chk = check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r["f_c_producer"])) for r in obs],
            label="prod_f2c_producer",
        )
        assert prod_chk["passed"] is True
        assert prod_chk["n_collisions"] == 1
        assert (prod_chk["collisions"][0]["seed_a"], prod_chk["collisions"][0]["seed_b"]) == (
            20263009,
            20263016,
        )
        assert prod_chk["min_pairwise_abs_diff"] < 1.0e-16


def test_execution_independence_fails_closed_on_aliased_or_missing_provenance() -> None:
    records = _make_f2c_paired_records()
    missing_rep = evaluate_f2c_b4_v2(records, n_bootstrap=300, require_execution_provenance=True)
    assert missing_rep["passed"] is False
    assert missing_rep["execution_independence"]["status"] == "not_provided"
    assert any("execution provenance is required" in f for f in missing_rep["failures"])

    provenanced = [
        {**row, **_mock_execution_provenance(str(row["arm_id"]), idx)}
        for idx, row in enumerate(records)
    ]
    provenanced[1]["batch_job_id"] = provenanced[0]["batch_job_id"]
    provenanced[2]["input_sha256"] = provenanced[0]["input_sha256"]
    provenanced[3]["completion_receipt_valid"] = False
    bad_rep = evaluate_f2c_b4_v2(
        provenanced,
        n_bootstrap=300,
        require_execution_provenance=True,
    )
    assert bad_rep["passed"] is False
    assert bad_rep["execution_independence"]["passed"] is False
    joined = "\n".join(bad_rep["execution_independence"]["failures"])
    assert "duplicate Batch job id" in joined
    assert "duplicate effective input SHA-256" in joined
    assert "completion_receipt_valid is not true" in joined


def test_f2c_missing_replicates_return_failed_report_instead_of_raising() -> None:
    records = [
        row
        for row in _make_f2c_paired_records()
        if not (row["treatment"] == "kill_null" and row["seed"] == 20263001)
    ]
    report = evaluate_f2c_b4_v2(records, n_bootstrap=300)
    assert report["passed"] is False
    assert report["n_paired_seeds"] == 19
    assert report["pairwise_uniqueness"]["checks"]["delta_f_c"]["n_trajectories"] == 19
    assert any("unpaired seeds" in failure for failure in report["failures"])
    assert any("requires >= 20 paired seeds" in failure for failure in report["failures"])


def test_f2c_single_pair_cannot_pass_even_when_minimum_is_one() -> None:
    records = [
        row
        for row in _make_f2c_paired_records()
        if int(row["seed"]) == 20263001
    ]
    report = evaluate_f2c_b4_v2(records, min_paired_seeds=1, n_bootstrap=100)
    assert report["n_paired_seeds"] == 1
    assert report["passed"] is False
    assert report["pairwise_uniqueness"]["checks"]["delta_f_c"]["insufficient_replicates"] is True
    assert any("insufficient distinct-seed replicates" in failure for failure in report["failures"])


def test_f2b_cross_condition_ties_are_telemetry_until_saturated(tmp_path: Path) -> None:
    shared_snap = _make_synthetic_snapshot(tmp_path / "shared.npz", seed=9999)
    records: list[dict[str, Any]] = []
    for cond_id, offset in (("spat08_09_healthy_proximal", 100), ("spat08_09_healthy_distal", 200)):
        for s_idx in range(10):
            seed = 20262501 + s_idx
            snap = (
                shared_snap
                if s_idx == 0
                else _make_synthetic_snapshot(tmp_path / f"{cond_id}_{seed}.npz", seed=seed + offset)
            )
            records.append(
                {
                    "arm_id": f"{cond_id}_{seed}",
                    "condition_id": cond_id,
                    "seed": seed,
                    "snapshot_path": str(snap),
                    "termination_reason_code": 0,
                    "negative_o2_excursions": 0,
                    "all_species_clip_to_flux_max": 1.0e-5,
                }
            )
    rep = evaluate_f2b_spat_microscopy(
        records, require_all_targets=False, n_bootstrap=300, spat08_min_gt_ratio=0.1
    )
    assert rep["passed"] is True
    assert rep["pairwise_uniqueness"]["passed"] is True
    cross = rep["pairwise_uniqueness"]["cross_condition_same_seed"]
    assert cross["n_collisions"] == 1
    assert cross["tie_pair_fraction"] == pytest.approx(0.1)

    saturated_records: list[dict[str, Any]] = []
    saturated_snapshots = {
        seed: _make_synthetic_snapshot(tmp_path / f"saturated_{seed}.npz", seed=9000 + seed)
        for seed in range(20262501, 20262504)
    }
    for cond_id, offset in (("spat08_09_healthy_proximal", 300), ("spat08_09_healthy_distal", 400)):
        for s_idx in range(10):
            seed = 20262501 + s_idx
            snap = (
                saturated_snapshots[seed]
                if s_idx < 3
                else _make_synthetic_snapshot(tmp_path / f"sat_{cond_id}_{seed}.npz", seed=seed + offset)
            )
            saturated_records.append(
                {
                    "arm_id": f"sat_{cond_id}_{seed}",
                    "condition_id": cond_id,
                    "seed": seed,
                    "snapshot_path": str(snap),
                    "termination_reason_code": 0,
                    "negative_o2_excursions": 0,
                    "all_species_clip_to_flux_max": 1.0e-5,
                }
            )
    saturated_rep = evaluate_f2b_spat_microscopy(
        saturated_records, require_all_targets=False, n_bootstrap=300, spat08_min_gt_ratio=0.1
    )
    assert saturated_rep["passed"] is False
    saturated_cross = saturated_rep["pairwise_uniqueness"]["cross_condition_same_seed"]
    assert saturated_cross["tie_pair_fraction"] == pytest.approx(0.3)
    assert saturated_cross["structural_cross_condition_collapse"] is True
    assert any("saturated output collapse" in f for f in saturated_rep["failures"])


@pytest.mark.parametrize(
    ("filename", "expected_token"),
    [
        ("ADV047_SEED_COLLISION_AUDIT.md", "20263009"),
        ("ADV048_MUCOSAL_FLOOR_DIAGNOSIS.md", "4,166.67"),
    ],
)
def test_adv047_and_adv048_diagnostic_reports_present(filename: str, expected_token: str) -> None:
    report_path = DIAG_DIR / filename
    assert report_path.is_file()
    assert report_path.stat().st_size > 1000
    assert expected_token in report_path.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# ADV-049: Bounded F2b CIs (0 domain violations)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("samples", "expected_method"),
    [
        ([1.0] * 10, "wilson"),
        ([0.0] * 10, "wilson"),
        ([1.0, 1.0, 1.0, 1.0, 0.99, 1.0, 0.98, 1.0, 1.0, 0.97], "logit_bootstrap"),
        ([0.0, 0.0, 0.01, 0.0, 0.02, 0.0, 0.0, 0.03, 0.0, 0.0], "logit_bootstrap"),
    ],
)
def test_adv049_bounded_proportion_cis_stay_in_unit_interval(
    samples: list[float], expected_method: str
) -> None:
    arr = np.asarray(samples, dtype=np.float64)
    for mkey in sorted(F2B_PROPORTION_METRICS):
        res = _summarize_f2b_metric_bounded(arr, metric_key=mkey, n_bootstrap=400)
        assert res["ci_method"] == expected_method
        assert 0.0 <= res["ci95_low"] <= res["ci95_high"] <= 1.0


def test_adv049_bounded_positive_cis_never_negative() -> None:
    heavy = np.array([1.2, 2.5, 1.8, 3.1, 4.0, 1.5, 2.0, 3.3, 1.9, 1.0e9])
    zero_inf = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 5.0, 12.0, 30.0, 45.0])
    for mkey in sorted(F2B_POSITIVE_METRICS):
        res_pos = _summarize_f2b_metric_bounded(heavy, metric_key=mkey, n_bootstrap=400)
        assert res_pos["ci_method"] == "log_bootstrap"
        assert res_pos["ci95_low"] > 0.0
        assert res_pos["ci95_low"] <= res_pos["ci95_high"]

        res_zi = _summarize_f2b_metric_bounded(zero_inf, metric_key=mkey, n_bootstrap=400)
        assert res_zi["ci_method"] == "percentile_bootstrap"
        assert res_zi["ci95_low"] >= 0.0
        assert res_zi["ci95_low"] <= res_zi["ci95_high"]


@pytest.mark.parametrize(
    ("filename", "expected_legacy_oob", "expected_unique_pass", "expected_cross_collisions"),
    [
        ("f2b_r2_spat_readout.json", 6, True, 11),
        ("f2b_spat03_readout.json", 4, True, 0),
    ],
)
def test_adv049_offline_bounded_ci_recompute_on_production_f2b_readouts(
    filename: str,
    expected_legacy_oob: int,
    expected_unique_pass: bool,
    expected_cross_collisions: int,
) -> None:
    readout_path = PROD_DIR / filename
    if not readout_path.is_file():
        pytest.skip(f"{filename} absent in workspace")
    res = recompute_f2b_bounded_cis(readout_path, n_bootstrap=500)
    assert res["legacy_ci_audit"]["n_violations"] == expected_legacy_oob
    assert res["bounded_ci_audit"]["passed"] is True
    assert res["bounded_ci_audit"]["n_violations"] == 0
    assert res["pairwise_uniqueness"]["passed"] is expected_unique_pass
    assert res["pairwise_uniqueness"]["cross_condition_same_seed"]["n_collisions"] == (
        expected_cross_collisions
    )


def test_adv049_audit_f2b_ci_bounds_catches_oob_intervals() -> None:
    bad_summary = {
        "c1": {
            "n": 10,
            "metrics": {
                "spat09_frac_outside_inner_50um": {"ci95_low": 0.98, "ci95_high": 1.02},
                "spat08_optical_superficial_to_deep_ratio": {"ci95_low": -5.0, "ci95_high": 50.0},
            },
        }
    }
    bad_audit = audit_f2b_ci_bounds(bad_summary)
    assert bad_audit["passed"] is False
    assert bad_audit["n_violations"] == 2


# ---------------------------------------------------------------------------
# ADV-049 & ADV-051: 40-arm F2b_uniform_z_control & 90-arm F2a_colicin_robustness_90
# ---------------------------------------------------------------------------


def test_adv049_f2b_uniform_z_control_40_arm_manifest_and_prelaunch(tmp_path: Path) -> None:
    arms = build_f2b_uniform_z_control_configs(bio_dt_s=60.0)
    assert len(arms) == 40
    assert len(F2B_UNIFORM_Z_DEFAULT_SEEDS) == 20
    assert len(F2B_UNIFORM_Z_CONDITIONS) == 2

    cond_seeds: dict[str, set[int]] = {}
    for arm in arms:
        assert arm.sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE
        assert_strict_cpp_config_keys(arm.config, context=arm.arm_id)
        l2 = arm.config["layer2"]
        assert l2["live_immigration_z_slab_fraction"] == pytest.approx(F2B_UNIFORM_Z_SLAB_FRACTION)
        assert l2["mucus_thickness_m"] == pytest.approx(150.0e-6)
        assert l2["lean_snapshot_file"]
        assert l2["audit"]["patch_indices"]
        cond_seeds.setdefault(str(arm.metadata["condition_id"]), set()).add(arm.seed)

    assert set(cond_seeds) == {"healthy_distal_uniform_z", "inflamed_distal_uniform_z"}
    assert cond_seeds["healthy_distal_uniform_z"] == cond_seeds["inflamed_distal_uniform_z"]
    assert len(cond_seeds["healthy_distal_uniform_z"]) == 20

    out_dir = tmp_path / "f2b_uniform_z"
    index = write_f2b_uniform_z_control_manifest(out_dir, bio_dt_s=60.0, image=None, skip_aws=True)
    assert index["total_arms"] == 40
    m_path = out_dir / "manifest_f2b_uniform_z_control.json"
    assert m_path.is_file()
    manifest = json.loads(m_path.read_text(encoding="utf-8"))
    assert manifest["total_arms"] == 40
    assert manifest["uniform_z_inoculation_control"]["n_paired_seeds"] == 20
    assert manifest["uniform_z_inoculation_control"]["live_immigration_z_slab_fraction"] == 1.0

    pre = validate_f2_prelaunch(manifest, config_root=out_dir, require_config_root=True, skip_aws=True)
    assert pre["passed"] is True
    assert pre["arms_checked_on_disk"] == 40

    # Fail-closed if an arm drifts away from z_slab_fraction == 1.0
    first_cfg = out_dir / manifest["arms"][0]["relative_config_path"]
    tampered = json.loads(first_cfg.read_text(encoding="utf-8"))
    tampered["layer2"]["live_immigration_z_slab_fraction"] = 0.10
    first_cfg.write_text(json.dumps(tampered, indent=2), encoding="utf-8")
    manifest_copy = json.loads(json.dumps(manifest))
    manifest_copy["arms"][0].pop("config_sha256", None)
    with pytest.raises(ValueError, match="live_immigration_z_slab_fraction"):
        validate_f2_prelaunch(manifest_copy, config_root=out_dir, require_config_root=True, skip_aws=True)

    assert len(WAVE_F2_SUB_WAVES) == 7
    _assert_cli_manifest_generated(
        tmp_path, WAVE_F2B_UNIFORM_Z_SUB_WAVE, "manifest_f2b_uniform_z_control.json"
    )


def test_adv051_f2a_colicin_robustness_90_manifest_and_prelaunch(tmp_path: Path) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)
    t_inj = load_post_wave_f1_t_unit_patch(t_path)
    assert t_inj.source_status == POST_WAVE_F1_CALIBRATED_STATUS

    arms = build_f2a_colicin_robustness_90_configs(t_unit_injection=t_inj, bio_dt_s=60.0)
    assert len(arms) == 90
    assert len(F2A_COLICIN_ROBUSTNESS_GRID) == 2

    by_regime_supply: dict[tuple[str, float], set[str]] = {}
    for arm in arms:
        assert arm.sub_wave == WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE
        assert_strict_cpp_config_keys(arm.config, context=arm.arm_id)
        assert len(arm.config["initial_strains"]) >= 2
        assert arm.metadata["t_unit_patch_mol_m3"] == pytest.approx(2.45e-9)
        assert arm.metadata["t_unit_wave_f1_status"] == POST_WAVE_F1_CALIBRATED_STATUS
        key = (str(arm.metadata["oxygen_regime"]), float(arm.metadata["supply_mult"]))
        by_regime_supply.setdefault(key, set()).add(str(arm.metadata["stratum"]))

    strata = {"Crypt", "ExposedProximal", "ExposedDistal"}
    assert by_regime_supply == {
        ("tissue_robin_healthy_dtn", 0.25): strata,
        ("tissue_robin_healthy_dtn", 4.0): strata,
        ("tissue_robin_antibiotic_dtn", 1.0): strata,
    }

    out_dir = tmp_path / "f2a_colicin_90"
    index = write_f2a_colicin_robustness_90_manifest(
        out_dir, t_unit_injection=t_inj, bio_dt_s=60.0, image=None, skip_aws=True
    )
    assert index["total_arms"] == 90
    m_path = out_dir / "manifest_f2a_colicin_robustness_90.json"
    assert m_path.is_file()
    manifest = json.loads(m_path.read_text(encoding="utf-8"))
    assert manifest["total_arms"] == 90

    pre = validate_f2_prelaunch(manifest, config_root=out_dir, require_config_root=True, skip_aws=True)
    assert pre["passed"] is True
    assert pre["arms_checked_on_disk"] == 90

    bad_manifest = json.loads(json.dumps(manifest))
    bad_manifest.pop("t_unit_patch_provenance", None)
    with pytest.raises(ValueError, match="t_unit_patch_provenance"):
        validate_f2_prelaunch(bad_manifest, skip_aws=True)

    _assert_cli_manifest_generated(
        tmp_path,
        WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
        "manifest_f2a_colicin_robustness_90.json",
        extra_args=["--t-unit-patch-json", str(t_path)],
    )


# ---------------------------------------------------------------------------
# ADV-048: coupled_takeover.py area upscaling + non-collapse lower bound
# ---------------------------------------------------------------------------


def test_pr_c_coupled_takeover_config_binds_canonical_arm_id(tmp_path: Path) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)
    t_inj = load_post_wave_f1_t_unit_patch(t_path)

    cfg = build_takeover_config(seed=20264001, bio_dt_s=60.0, t_unit_injection=t_inj)

    assert cfg["_arm_id"] == "f2a_coupled_takeover_seed20264001"
    assert "arm_id" not in cfg


@pytest.mark.parametrize(
    ("name", "steps", "expect_takeover", "expect_collapse", "expect_pass"),
    [
        ("healthy", [(0, 1.0e8, 1200.0), (2, 9.0e7, 680.0), (10, 8.8e7, 700.0)], False, False, True),
        ("collapse", [(0, 1.0e8, 1200.0), (10, 8.8e7, 10.0)], False, True, False),
        ("takeover", [(0, 1.0e8, 1200.0), (10, 8.8e7, 2000.0)], True, False, False),
    ],
)
def test_adv048_coupled_takeover_gate_cases(
    tmp_path: Path,
    name: str,
    steps: list[tuple[int, float, float]],
    expect_takeover: bool,
    expect_collapse: bool,
    expect_pass: bool,
) -> None:
    expected_factor = (0.003 * 0.300) / (60.0 * 3.6e-9)
    assert compute_mucosa_area_upscale_factor() == pytest.approx(expected_factor)
    assert WHOLE_COLON_MUCOSA_UPSCALE_FACTOR == pytest.approx(4166.666666666667)

    csv_path = tmp_path / f"{name}.csv"
    _write_chain_csv(csv_path, steps)
    metrics = extract_takeover_metrics(csv_path)
    assert metrics["terminal_raw_focal_mucosa_cells"] == pytest.approx(steps[-1][2])
    assert metrics["terminal_mucosa_frac_of_1e8"] == pytest.approx(
        steps[-1][2] * expected_factor / 1.0e8
    )

    verdict = evaluate_takeover_record(metrics)
    assert verdict["supercritical_takeover"] is expect_takeover
    assert verdict["mucosal_collapse"] is expect_collapse
    assert verdict["passed"] is expect_pass
    if expect_collapse:
        assert metrics["terminal_mucosa_frac_of_1e8"] < MUCOSA_FRAC_FLOOR
        assert metrics["terminal_raw_focal_mucosa_cells"] < FOCAL_MUCOSA_CELLS_FLOOR
    if expect_takeover:
        assert metrics["mucosa_frac_of_1e8"] > MUCOSA_FRAC_CEILING


def test_adv048_production_takeover_records_reconcile_under_upscaling() -> None:
    prod_takeover = PROD_DIR / "takeover_gate_records.json"
    if not prod_takeover.is_file():
        pytest.skip("takeover_gate_records.json absent in workspace")
    legacy_rows = json.loads(prod_takeover.read_text(encoding="utf-8"))
    assert len(legacy_rows) == 10
    factor = compute_mucosa_area_upscale_factor()
    for row in legacy_rows:
        raw_cells = float(row["mucosa_frac_of_1e8"]) * 1.0e8
        upscaled_frac = raw_cells * factor / 1.0e8
        assert MUCOSA_FRAC_FLOOR <= upscaled_frac <= MUCOSA_FRAC_CEILING
        assert raw_cells >= FOCAL_MUCOSA_CELLS_FLOOR


# ---------------------------------------------------------------------------
# Doc hygiene: RFC-amended end-of-step O2 closure gate in Wave F2 README
# ---------------------------------------------------------------------------


def test_readme_o2_closure_gate_updated() -> None:
    readme = (REPO_ROOT / "experiments" / "wave_f2" / "README.md").read_text(encoding="utf-8")
    assert "`max_negative_o2_excursions == 0`" not in readme
    assert "max_terminal_o2_negative_cells == 0" in readme
    assert "F2b_uniform_z_control" in readme
    assert "F2a_colicin_robustness_90" in readme


# ---------------------------------------------------------------------------
# PR #670 review regressions & PR #666 digest-matching lock gate
# ---------------------------------------------------------------------------


def _make_locked_table_for_gate(git_sha: str = "f301ab4f") -> dict[str, Any]:
    mod = load_ptv2_campaign_module()
    return mod.build_synthetic_reference_table(
        git_sha=git_sha,
        t_unit_patch_mol_m3=2.45e-9,
        t_unit_recalibration_status=SCHEMA_V2_CALIBRATED_STATUS,
        ecr_archival_tag=f"campaign-cycle8-f2-{git_sha}-20261221",
    )


def _make_healthy_takeover_rows(
    n: int = 10,
    *,
    patch_table_sha256: str | None = None,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for idx in range(n):
        row: dict[str, Any] = {
            "seed": 20264101 + idx,
            "supercritical_takeover": False,
            "mucosal_collapse": False,
            "lumen_log10_cfu_ml": 6.4,
            "mucosa_frac_of_1e8": 0.015,
            "terminal_mucosa_frac_of_1e8": 0.015,
            "terminal_raw_focal_mucosa_cells": 360.0,
        }
        if patch_table_sha256 is not None:
            row["patch_table_sha256"] = patch_table_sha256
        rows.append(row)
    return rows


@pytest.mark.parametrize(
    ("mutator_name", "patch_fields", "expected_fragment"),
    [
        ("explicit_flag", {"mucosal_collapse": True}, "mucosal collapse"),
        ("below_frac_floor", {"terminal_mucosa_frac_of_1e8": 5.0e-4}, "mucosal collapse"),
        ("below_focal_floor", {"terminal_raw_focal_mucosa_cells": 40.0}, "mucosal collapse"),
        ("nonfinite_focal", {"terminal_raw_focal_mucosa_cells": float("nan")}, "mucosal collapse"),
        ("missing_terminal_frac", {"terminal_mucosa_frac_of_1e8": None}, "missing required terminal"),
        ("missing_terminal_focal", {"terminal_raw_focal_mucosa_cells": None}, "missing required terminal"),
    ],
)
def test_pr_c_patch_table_lock_rejects_mucosal_collapse_and_legacy_missing_floors(
    mutator_name: str,
    patch_fields: dict[str, Any],
    expected_fragment: str,
) -> None:
    clean = _make_locked_table_for_gate()
    rows = _make_healthy_takeover_rows(10)
    for key, val in patch_fields.items():
        if val is None:
            rows[0].pop(key, None)
        else:
            rows[0][key] = val

    report = validate_patch_table_v2_locked(
        clean,
        coupled_takeover_check=rows,
        require_coupled_takeover_check=True,
        raise_on_failure=False,
    )
    assert report["passed"] is False, f"{mutator_name} unexpectedly passed"
    assert any(expected_fragment in msg for msg in report["failures"])


def test_pr_c_coupled_takeover_collect_and_lock_enforce_patch_table_sha256(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    table_a = _make_locked_table_for_gate(git_sha="aaaa1111")
    table_b = _make_locked_table_for_gate(git_sha="bbbb2222")
    pt_a = tmp_path / "locked_a.json"
    pt_b = tmp_path / "locked_b.json"
    pt_a.write_text(dumps_strict_json(table_a), encoding="utf-8")
    pt_b.write_text(dumps_strict_json(table_b), encoding="utf-8")
    sha_a = hashlib.sha256(pt_a.read_bytes()).hexdigest()
    sha_b = hashlib.sha256(pt_b.read_bytes()).hexdigest()
    assert sha_a != sha_b

    # Stage 10 synthetic S3 artifacts and collect via coupled_takeover.py collect
    n_seeds = 10
    arm_ids = [f"f2_coupled_takeover_seed{20264201 + i}" for i in range(n_seeds)]
    seeds = [20264201 + i for i in range(n_seeds)]
    prefix = "s3://fake-out/cycle8/takeover/out"
    s3_objects: dict[tuple[str, str], str] = {}
    for idx, arm_id in enumerate(arm_ids):
        base_key = f"cycle8/takeover/out/{idx}/output"
        s3_objects[("fake-out", f"{base_key}.layer2_manifest.json")] = json.dumps({"attempt": 1})
        csv_tmp = tmp_path / f"src_{idx}.csv"
        _write_chain_csv(csv_tmp, [(0, 1.0e8, 1200.0), (10, 8.8e7, 650.0 + idx)])
        s3_objects[("fake-out", f"{base_key}.layer2/attempt_1/{arm_id}_ts.csv")] = (
            csv_tmp.read_text(encoding="utf-8")
        )

    class _FakeBatch:
        def list_jobs(self, **_kwargs: Any) -> dict[str, Any]:
            return {
                "jobSummaryList": [
                    {"jobId": f"parent-123:{i}", "status": "SUCCEEDED"} for i in range(n_seeds)
                ]
            }

        def describe_jobs(self, jobs: list[str]) -> dict[str, Any]:
            return {"jobs": [{"jobId": jid, "status": "SUCCEEDED"} for jid in jobs]}

    class _FakeS3:
        def head_object(self, Bucket: str, Key: str) -> dict[str, Any]:
            if (Bucket, Key) not in s3_objects:
                raise KeyError(Key)
            return {"ContentLength": len(s3_objects[(Bucket, Key)])}

        def download_file(self, Bucket: str, Key: str, Filename: str) -> None:
            Path(Filename).write_text(s3_objects[(Bucket, Key)], encoding="utf-8")

    fake_boto3 = types.ModuleType("boto3")
    fake_boto3.client = lambda service, **_kw: _FakeBatch() if service == "batch" else _FakeS3()
    monkeypatch.setitem(sys.modules, "boto3", fake_boto3)

    launch_record_path = tmp_path / "takeover_launch_record.json"
    launch_record_path.write_text(
        json.dumps(
            {
                "parent_job_id": "parent-123",
                "execution_sha": "aaaa1111",
                "output_prefix": prefix,
                "arm_ids": arm_ids,
                "seeds": seeds,
                "patch_table_v2": {"s3_uri": "s3://fake-in/locked_a.json", "sha256": sha_a},
            }
        ),
        encoding="utf-8",
    )
    ledger_path = tmp_path / "takeover_ledger.json"
    records_path = tmp_path / "takeover_records.json"
    rc = coupled_takeover_main(
        [
            "collect",
            "--record",
            str(launch_record_path),
            "--output-dir",
            str(tmp_path / "collected"),
            "--ledger",
            str(ledger_path),
            "--takeover-json",
            str(records_path),
        ]
    )
    assert rc == 0
    capsys.readouterr()

    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    collected_rows = json.loads(records_path.read_text(encoding="utf-8"))
    assert ledger["patch_table_sha256"] == sha_a
    assert ledger["overall_pass"] is True
    assert len(collected_rows) == n_seeds
    assert all(row["patch_table_sha256"] == sha_a for row in collected_rows)

    # Matching table passes lock gate for both per-seed records JSON and ledger JSON
    for candidate_path in (records_path, ledger_path):
        rc_ok = wave_f2_main(
            [
                "validate-patch-table",
                "--patch-table",
                str(pt_a),
                "--coupled-takeover-json",
                str(candidate_path),
                "--require-coupled-takeover",
            ]
        )
        assert rc_ok == 0
        rep_ok = json.loads(capsys.readouterr().out)
        assert rep_ok["passed"] is True
        assert rep_ok["coupled_takeover_gate"]["table_digest_matched"] is True
        assert rep_ok["coupled_takeover_gate"]["executed_patch_table_sha256"] == sha_a

    # Promoted table B must NOT inherit stale takeover validation from table A
    rc_stale = wave_f2_main(
        [
            "validate-patch-table",
            "--patch-table",
            str(pt_b),
            "--coupled-takeover-json",
            str(records_path),
            "--require-coupled-takeover",
        ]
    )
    assert rc_stale == 1
    rep_stale = json.loads(capsys.readouterr().out)
    assert rep_stale["passed"] is False
    assert rep_stale["coupled_takeover_gate"]["table_digest_matched"] is False
    assert any("does not match" in msg for msg in rep_stale["failures"])

    # Unstamped takeover JSON fails closed under --require-coupled-takeover
    unstamped_path = tmp_path / "takeover_unstamped.json"
    unstamped_path.write_text(dumps_strict_json(_make_healthy_takeover_rows(10)), encoding="utf-8")
    rc_missing = wave_f2_main(
        [
            "validate-patch-table",
            "--patch-table",
            str(pt_a),
            "--coupled-takeover-json",
            str(unstamped_path),
            "--require-coupled-takeover",
        ]
    )
    assert rc_missing == 1
    rep_missing = json.loads(capsys.readouterr().out)
    assert rep_missing["passed"] is False
    assert any("missing executed patch_table_sha256" in msg for msg in rep_missing["failures"])


def _make_uniform_z_snapshot(path: Path, *, seed: int, inflamed: bool) -> Path:
    rng = np.random.default_rng(seed)
    n_inner = 28 if inflamed else 6
    n_outer = 52 if inflamed else 74
    n_tot = n_inner + n_outer
    agents = np.zeros(n_tot, dtype=AGENT_RECORD_DTYPE)
    agents["state_flags"] = np.uint8(1)
    agents["lineage_id"] = np.arange(1, n_tot + 1, dtype=np.uint32)
    agents["x_um"] = rng.uniform(2.0, 198.0, size=n_tot).astype(np.float32)
    agents["y_um"] = rng.uniform(2.0, 198.0, size=n_tot).astype(np.float32)
    inner_lo = 15.0 if inflamed else 56.0
    z_coords = np.concatenate(
        [rng.uniform(inner_lo, 95.0, n_inner), rng.uniform(102.0, 148.0, n_outer)]
    )
    agents["z_um"] = z_coords.astype(np.float32)
    agents["mu_realized_per_s"] = np.float32(2.0e-4)
    agents["mass_fg"] = np.float32(300.0)

    nx = ny = 6
    patches = np.zeros(nx * ny, dtype=LATTICE_PATCH_DTYPE)
    for idx in range(nx * ny):
        iy, ix = divmod(idx, nx)
        patches[idx]["patch_id"] = np.uint16(idx)
        patches[idx]["ix"] = np.uint8(ix)
        patches[idx]["iy"] = np.uint8(iy)
        if ix < nx // 2:
            patches[idx]["n_outer_s"] = np.uint16(rng.integers(4, 14))
    return write_layer2_lean_snapshot(
        path, agents, patches, step_idx=24, time_s=86400.0, metadata={"grid_nx": nx, "grid_ny": ny}
    )


def test_pr_c_uniform_z_microscopy_end_to_end_and_bootstrap_propagation(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    manifest_dir = tmp_path / "uz_manifests"
    write_f2b_uniform_z_control_manifest(manifest_dir, bio_dt_s=60.0, image=None, skip_aws=True)
    manifest_path = manifest_dir / "manifest_f2b_uniform_z_control.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(manifest["arms"]) == 40

    arm_rows: list[dict[str, Any]] = []
    for entry in manifest["arms"]:
        arm_id = str(entry["arm_id"])
        parsed_cond, parsed_seed = f2b_condition_and_seed(arm_id, -1)
        assert parsed_cond == str(entry["metadata"]["condition_id"])
        assert parsed_seed == int(entry["seed"])
        is_inflamed = parsed_cond == "inflamed_distal_uniform_z"
        snap_path = _make_uniform_z_snapshot(
            tmp_path / f"{arm_id}.npz",
            seed=parsed_seed + (5000 if is_inflamed else 1000),
            inflamed=is_inflamed,
        )
        arm_rows.append(
            {
                "arm_id": arm_id,
                "condition_id": parsed_cond,
                "seed": parsed_seed,
                "snapshot_path": str(snap_path),
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 1.0e-5,
                **_mock_execution_provenance(arm_id, len(arm_rows)),
            }
        )

    index_path = tmp_path / "f2b_uniform_z_index.json"
    index_path.write_text(json.dumps({"arms": arm_rows}), encoding="utf-8")

    # End-to-end CLI evaluation with custom --n-bootstrap 350
    rc = wave_f2_main(
        [
            "evaluate",
            "--wave",
            "F2b",
            "--sub-wave",
            WAVE_F2B_UNIFORM_Z_SUB_WAVE,
            "--arms-index",
            str(index_path),
            "--manifest",
            str(manifest_path),
            "--n-bootstrap",
            "350",
        ]
    )
    assert rc == 0
    readout = json.loads(capsys.readouterr().out)
    assert readout["passed"] is True
    assert readout["sub_wave"] == WAVE_F2B_UNIFORM_Z_SUB_WAVE
    assert readout["n_arms"] == 40
    assert readout["n_paired_seeds"] == 20
    assert readout["n_bootstrap"] == 350
    assert readout["ci_bounds_audit"]["passed"] is True
    assert readout["pairwise_uniqueness"]["passed"] is True
    assert readout["target_gates"]["SPAT-08"]["passed"] is True
    assert readout["target_gates"]["SPAT-09"]["passed"] is True
    assert "SPAT-03" not in readout["target_gates"]
    assert "paired_healthy_vs_inflamed_log2fc" in readout["target_gates"]["SPAT-08"]
    assert "paired_healthy_vs_inflamed_exclusion" in readout["target_gates"]["SPAT-09"]

    # Confirm --n-bootstrap propagates rather than being silently ignored
    with pytest.raises(ValueError, match="n_bootstrap must be >= 200"):
        wave_f2_main(
            [
                "evaluate",
                "--wave",
                "F2b",
                "--sub-wave",
                WAVE_F2B_UNIFORM_Z_SUB_WAVE,
                "--arms-index",
                str(index_path),
                "--n-bootstrap",
                "100",
            ]
        )

    # Unpaired arm fails closed under uniform-z control evaluation
    unpaired_index = tmp_path / "f2b_uniform_z_unpaired.json"
    unpaired_index.write_text(json.dumps({"arms": arm_rows[:-1]}), encoding="utf-8")
    rc_unpaired = wave_f2_main(
        [
            "evaluate",
            "--wave",
            "F2b",
            "--sub-wave",
            WAVE_F2B_UNIFORM_Z_SUB_WAVE,
            "--arms-index",
            str(unpaired_index),
            "--n-bootstrap",
            "300",
        ]
    )
    assert rc_unpaired == 1
    rep_unpaired = json.loads(capsys.readouterr().out)
    assert rep_unpaired["passed"] is False
    assert any("unpaired seeds" in msg for msg in rep_unpaired["failures"])


def _write_synthetic_colicin_h5(path: Path) -> Path:
    h5py = pytest.importorskip("h5py")
    with h5py.File(path, "w") as handle:
        summary = handle.create_group("summary")
        for step_idx, hour in ((1440, 24.0), (5160, 86.0), (5520, 92.0), (5760, 96.0)):
            grp = summary.create_group(f"step_{step_idx:06d}")
            grp.create_dataset("time", data=float(hour * 3600.0))
            grp.create_dataset("n_by_type", data=np.array([0, 120, 120], dtype=np.int64))
            events = grp.create_group("events")
            frac = max(0.0, (hour - 24.0) / 68.0)
            events.create_dataset("cumulative_mortality_colicin", data=float(round(12.0 * frac)))
            events.create_dataset("cumulative_sos_inductions", data=float(round(6.0 * frac)))
    return path


def test_pr_c_colicin_robustness_90_extraction_preserves_block_tags(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    pytest.importorskip("h5py")
    from wave_f2 import extract_f2a_colicin_records as col_ext

    t_path = _write_post_wave_f1_artifact(tmp_path)
    t_inj = load_post_wave_f1_t_unit_patch(t_path)

    manifests_dir = tmp_path / "manifests"
    write_f2a_colicin_robustness_90_manifest(
        manifests_dir, t_unit_injection=t_inj, bio_dt_s=60.0, image=None, skip_aws=True
    )
    write_wave_f2_manifests(
        manifests_dir,
        sub_waves=("F2a_knots_val_colicin",),
        bio_dt_s=60.0,
        t_unit_injection=t_inj,
        image=None,
        skip_aws=True,
    )
    rob_manifest_path = manifests_dir / "manifest_f2a_colicin_robustness_90.json"
    cal_manifest_path = manifests_dir / "manifest_f2a_knots_val_colicin.json"
    rob_manifest = json.loads(rob_manifest_path.read_text(encoding="utf-8"))
    cal_manifest = json.loads(cal_manifest_path.read_text(encoding="utf-8"))

    rob_arm = rob_manifest["arms"][0]
    cal_arm = next(a for a in cal_manifest["arms"] if a["block"] == "colicin_kernel")
    val_arm = next(a for a in cal_manifest["arms"] if a["block"] != "colicin_kernel")

    h5_rob = _write_synthetic_colicin_h5(tmp_path / "rob.h5")
    h5_cal = _write_synthetic_colicin_h5(tmp_path / "cal.h5")

    monkeypatch.setattr(
        col_ext.cryptdiag,
        "extract_hdf5_metrics_with_crypt",
        lambda *_a, **_kw: {
            "termination_cause": "horizon_reached",
            "termination_time_h": 96.0,
            "negative_o2_excursions": 0,
            "oxygen_species_present": True,
            "oxygen_grid_present": True,
            "terminal_o2_negative_cells": 0,
            "o2_delivery_infeasible_cumulative": 0.0,
            "strict_zero_clip_violation": False,
            "species_table_present": True,
            "max_clip_to_flux_ratio": 1.0e-5,
            "cumulative_immigrations": 0,
            "halt_reason_code": 0,
        },
    )

    collection_path = tmp_path / "collection.json"
    collection_path.write_text(
        json.dumps(
            {
                "records": [
                    {
                        "sub_wave": WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
                        "index": rob_arm["index"],
                        "arm_id": rob_arm["arm_id"],
                        "batch_status": "SUCCEEDED",
                        "h5_path": str(h5_rob),
                    },
                    {
                        "sub_wave": "F2a_knots_val_colicin",
                        "index": cal_arm["index"],
                        "arm_id": cal_arm["arm_id"],
                        "batch_status": "SUCCEEDED",
                        "h5_path": str(h5_cal),
                    },
                    {
                        "sub_wave": "F2a_knots_val_colicin",
                        "index": val_arm["index"],
                        "arm_id": val_arm["arm_id"],
                        "batch_status": "FAILED",
                        "h5_path": "",
                    },
                ]
            }
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "extracted_colicin"
    ledger_path = tmp_path / "colicin_ledger.json"
    rc = col_ext.main(
        [
            "extract",
            "--collection",
            str(collection_path),
            "--manifest",
            str(rob_manifest_path),
            "--manifest",
            str(cal_manifest_path),
            "--config-root",
            str(manifests_dir),
            "--output-dir",
            str(out_dir),
            "--ledger",
            str(ledger_path),
        ]
    )
    assert rc == 0
    capsys.readouterr()

    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    assert ledger["n_written"] == 2
    assert ledger["n_failures"] == 0
    blocks_by_arm = {row["arm_id"]: row["block"] for row in ledger["rows"]}
    assert blocks_by_arm[rob_arm["arm_id"]] == "colicin_kernel_robustness"
    assert blocks_by_arm[cal_arm["arm_id"]] == "colicin_kernel"

    rob_rec = json.loads((out_dir / f"{rob_arm['arm_id']}.json").read_text(encoding="utf-8"))
    cal_rec = json.loads((out_dir / f"{cal_arm['arm_id']}.json").read_text(encoding="utf-8"))
    assert rob_rec["block"] == "colicin_kernel_robustness"
    assert cal_rec["block"] == "colicin_kernel"
    assert rob_rec["window_delta_colicin_kills"] == pytest.approx(12.0)
    assert rob_rec["kills_per_sos"] == pytest.approx(2.0)
    assert rob_rec["implied_t_unit_mol_m3"] > 0.0

