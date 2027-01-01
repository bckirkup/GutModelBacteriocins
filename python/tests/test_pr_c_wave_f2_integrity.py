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

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT / "experiments"), str(REPO_ROOT / "python")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from wave_f2 import POST_WAVE_F1_CALIBRATED_STATUS, WAVE_F2_SUB_WAVES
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
)
from wave_f2.coupled_takeover import (
    FOCAL_MUCOSA_CELLS_FLOOR,
    MUCOSA_FRAC_CEILING,
    MUCOSA_FRAC_FLOOR,
    WHOLE_COLON_MUCOSA_UPSCALE_FACTOR,
    compute_mucosa_area_upscale_factor,
    evaluate_takeover_record,
    extract_takeover_metrics,
)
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
    write_f2a_colicin_robustness_90_manifest,
    write_f2b_uniform_z_control_manifest,
)
from wave_f2.orchestrate import main as wave_f2_main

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


def test_adv047_pairwise_uniqueness_flags_ulp_collisions_and_production_f2c() -> None:
    values = {
        20263001: 0.1730000000000000,
        20263002: 0.1735000000000000,
        20263009: 0.1733576499046535,
        20263016: 0.17335764990465347,
    }
    chk = check_pairwise_trajectory_uniqueness(values, label="synthetic_ulp")
    assert chk["passed"] is False
    assert chk["n_collisions"] == 1
    assert chk["min_pairwise_abs_diff"] <= PAIRWISE_TRAJECTORY_UNIQUENESS_TOL
    assert (chk["collisions"][0]["seed_a"], chk["collisions"][0]["seed_b"]) == (20263009, 20263016)

    records = _make_f2c_paired_records()
    clean_rep = evaluate_f2c_b4_v2(records, n_bootstrap=300)
    assert clean_rep["passed"] is True
    assert clean_rep["pairwise_uniqueness"]["passed"] is True

    collided = [dict(r) for r in records]
    p9 = next(r for r in collided if r["arm_id"] == "prod_20263009")
    p16 = next(r for r in collided if r["arm_id"] == "prod_20263016")
    p16["final_producer_fraction"] = p9["final_producer_fraction"] + 5.551115123125783e-17
    bad_rep = evaluate_f2c_b4_v2(collided, n_bootstrap=300)
    assert bad_rep["passed"] is False
    assert bad_rep["pairwise_uniqueness"]["passed"] is False
    assert any("ADV-047" in f for f in bad_rep["failures"])

    prod_f2c = PROD_DIR / "f2c_r2_b4v2_readout.json"
    if prod_f2c.is_file():
        obs = json.loads(prod_f2c.read_text(encoding="utf-8"))["paired_observations"]
        prod_chk = check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r["f_c_producer"])) for r in obs],
            label="prod_f2c_producer",
        )
        assert prod_chk["passed"] is False
        assert prod_chk["n_collisions"] == 1
        assert (prod_chk["collisions"][0]["seed_a"], prod_chk["collisions"][0]["seed_b"]) == (
            20263009,
            20263016,
        )
        assert prod_chk["min_pairwise_abs_diff"] < 1.0e-16


def test_adv047_f2b_cross_condition_collision_fails_closed(tmp_path: Path) -> None:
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
    rep = evaluate_f2b_spat_microscopy(records, require_all_targets=False, n_bootstrap=300)
    assert rep["passed"] is False
    assert rep["pairwise_uniqueness"]["passed"] is False
    assert rep["pairwise_uniqueness"]["cross_condition_same_seed"]["n_collisions"] == 1
    assert any("ADV-047 cross-condition" in f for f in rep["failures"])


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
        ("f2b_r2_spat_readout.json", 6, False, 11),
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
