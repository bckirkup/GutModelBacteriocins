"""Unit and synthetic end-to-end tests for Cycle 8 Wave F3 Layer-3 suite.

Covers:
1. Pre-declared Train vs. Held-Out partition anti-circularity & rejection of
   per-benchmark cost/SOS/guild overrides (per_benchmark_cost_override_prohibited).
2. Matched 3-parameter demographic-null parity (identical host presets & seeds,
   colicin_enabled=False, guild_partition_alpha=0.0).
3. Bounded <=150-arm sub-wave ceilings (F3a: 91, F3b: 131, F3c: 146),
   bio_dt <= 60.0 s, campaign_numerics validation, and biosafety_scope_boundaries.
4. Provenance gating (--patch-table-v2, --t-unit-artifact CALIBRATED_POST_WAVE_F1,
   --dry-run-fixture NOT_FOR_PRODUCTION), ecr_guard archival/digest rejections,
   and quarantined constant blocking.
5. Strictly bounded [0, 1] proportion CIs (Wilson, Clopper-Pearson, logit-bootstrap).
6. Synthetic end-to-end evaluate_wave_f3_suite() through PR-C2 forward_ops
   including v4 /stool/ HDF5 checkpoints, dual LONG-07 Taylor's law, transparent
   COL-07 reporting, PurgeProtocol, paired demographic-null wins, and Cycle 8 exit gate.
7. Global sensitivity recovery: PRCC, Sobol (Saltelli/Jansen) on the analytical
   nonlinear Ishigami function, monotonic linear-log benchmark, VIF collinearity
   detection (ADV-036), and fail-closed NaN/constant guards.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from campaign_numerics import validate_campaign_numerics
from wave_f3 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    EXCLUDED_LITERATURE,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_BIO_DT_S,
    WAVE_F3_SUB_WAVES,
)
from wave_f3.configs import (
    BENCHMARK_PARTITION_SPECS,
    COL07_COHOUSING_N_HOSTS,
    COL07_COPROPHAGY_BOLUS_CELLS,
    COL07_COPROPHAGY_PELLET_HALFLIFE_H,
    COL07_COPROPHAGY_RATE_PER_DAY,
    COL07_INITIAL_HOST_STRAINS,
    DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    DEMOGRAPHIC_NULL_PARAMS,
    ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS,
    FROZEN_GLOBAL_MECHANISTIC_PARAMS,
    TRAIN_CALIBRATION_BENCHMARKS,
    assert_demographic_null_parity,
    assert_no_per_benchmark_overrides,
    build_f3a_primary_heldout_configs,
    build_f3b_null_and_purge_configs,
    build_f3c_global_sensitivity_configs,
)
from wave_f3.evaluators import (
    assert_ci_in_unit_interval,
    clopper_pearson_interval,
    compare_mechanistic_vs_demographic_null,
    evaluate_wave_f3_suite,
    logit_bootstrap_ci,
    validate_f3_prelaunch,
    wilson_score_interval,
)
from wave_f3.manifests import (
    assert_no_quarantined_constants,
    build_calibration_provenance,
    dumps_strict_json,
    load_prophage_artifact,
    verify_manifest_ecr_image,
    write_wave_f3_manifests,
)
from wave_f3.orchestrate import main as orchestrate_main
from wave_f3.sensitivity import (
    UncertaintyParamSpec,
    build_wave_f3_uncertainty_specs,
    compute_prcc,
    compute_sobol_jansen,
    compute_vif,
    generate_lhs_design,
    generate_sobol_saltelli_design,
    run_global_sensitivity_audit,
)

VALID_DIGEST = "sha256:" + "a" * 64
VALID_ARCHIVAL_IMAGE = f"123456789012.dkr.ecr.us-east-1.amazonaws.com/gutibm-sim@{VALID_DIGEST}"


class _MockEcrClient:
    """Minimal boto3 ECR mock for offline archival-image guard tests."""

    def __init__(self, tags: list[str], mutability: str = "IMMUTABLE") -> None:
        self._tags = tags
        self._mutability = mutability

    def describe_repositories(self, repositoryNames: list[str]) -> dict[str, Any]:
        return {
            "repositories": [
                {
                    "repositoryName": repositoryNames[0],
                    "imageTagMutability": self._mutability,
                }
            ]
        }

    def describe_images(self, repositoryName: str, imageIds: list[dict[str, str]], registryId: str | None = None) -> dict[str, Any]:
        return {
            "imageDetails": [
                {
                    "repositoryName": repositoryName,
                    "imageDigest": imageIds[0]["imageDigest"],
                    "imageTags": list(self._tags),
                }
            ]
        }


def _write_calibrated_provenance_fixtures(tmp_path: Path) -> tuple[Path, Path, Path]:
    patch_v2 = tmp_path / "patch_table_v2_cal.json"
    patch_v2.write_text(
        json.dumps(
            {
                "schema_version": "2.0.0",
                "format_version": 4,
                "contract_id": "INTERFACES_V2",
                "t_unit_recalibration_status": "CALIBRATED_POST_TRACK_D",
                "colicin_and_prophage_binding": {
                    "per_benchmark_cost_override_prohibited": True,
                },
                "validation_summary": {
                    "validation_passed": True,
                    "all_knots_n_ge_10": True,
                },
                "provenance": {
                    "wave_f0_signed_pass": True,
                    "ecr_archival_tag": "campaign-wavef3-test-f301ab4f-20261221",
                    "gutibm_git_sha": "5cef4d3617f26aee4b050fcdf96b39324a9a55b6",
                },
                "strata": [
                    {
                        "region": "cecum",
                        "knots": [
                            {
                                "k_micro_per_mm2": {"mean": 100.0, "sd": 15.0, "n": 10},
                                "mu_gross_per_s": {"mean": 2.0e-4, "sd": 3.0e-5, "n": 10},
                                "shed_rate_per_s": {"mean": 1.0e-5, "sd": 1.8e-6, "n": 10},
                            }
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    t_unit = tmp_path / "t_unit_wave_f1.json"
    t_unit.write_text(
        json.dumps(
            {
                "t_unit_recalibration_status": "CALIBRATED_POST_WAVE_F1",
                "gate_passed": True,
                "t_unit_patch_mol_m3": {
                    "median": 2.4e-8,
                    "ci95_low": 2.0e-8,
                    "ci95_high": 2.8e-8,
                },
                "spatial_hetero_overlap": {
                    "median": 0.34,
                    "ci95_low": 0.27,
                    "ci95_high": 0.41,
                },
            }
        ),
        encoding="utf-8",
    )
    prophage = tmp_path / "prophage_wave_f4.json"
    h_spont = 1.2e-7
    h_nuclease = 6.330470032686596e-8
    prophage.write_text(
        json.dumps(
            {
                "schema_version": "wave_f4b_prophage_hazard_handoff.v1",
                "status": "CALIBRATED_POST_WAVE_F4",
                "target_consumer": "layer3_track_c_sensitivity",
                "statistical_tier": "CONFIRMATORY_TIER2",
                "gate_failures": [],
                "poisson_reconciliation_gate": {"passed": True, "n_failures": 0},
                "biosafety_scope_boundaries": {
                    "transduction_modeled": False,
                    "conjugation_modeled": 0,
                    "orthogonal_kill_switch_required": True,
                },
                "prophage_inducible_hazard_per_s": {
                    "h_nuclease_1pM_per_s": h_nuclease,
                    "h_nuclease_1uM_per_s": 9.690061644411517e-14,
                    "h_spont_per_s": h_spont,
                    "h_ros_per_s": 0.0,
                    "h_total_1pM_per_s": h_spont + h_nuclease,
                    "h_total_1uM_per_s": h_spont + 9.690061644411517e-14,
                    "b12_shielding_attenuation": 0.9999984692982362,
                    "n_1pM": 20,
                    "n_1uM": 20,
                    "h_nuclease_1pM_bootstrap_ci95": {
                        "ci_low": 5.2319301467518174e-8,
                        "ci_high": 7.395045151069871e-8,
                        "estimate": h_nuclease,
                        "n": 20,
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    return patch_v2, t_unit, prophage


def _write_synthetic_v4_stool_h5(path: Path, counts: list[float]) -> None:
    arr = np.asarray(counts, dtype=np.float64)
    n = arr.size
    with h5py.File(path, "w") as f:
        f.create_dataset("format_version", data=np.int64(4))
        stool = f.create_group("stool")
        stool.create_dataset("n_lineages", data=np.int64(n))
        stool.create_dataset("lineage_ids", data=np.arange(1, n + 1, dtype=np.int64))
        stool.create_dataset("lineage_strain_ids", data=np.arange(n, dtype=np.int64))
        stool.create_dataset("window_counts", data=arr)
        stool.create_dataset("cum_counts", data=arr * 3.0)
        stool.create_dataset("window_start_s", data=np.float64(0.0))
        stool.create_dataset("window_end_s", data=np.float64(86400.0))
        stool.create_dataset("total_stool_exports", data=np.float64(float(np.sum(arr * 3.0))))


# ---------------------------------------------------------------------------
# 1. Partition anti-circularity, demographic-null parity & arm ceilings
# ---------------------------------------------------------------------------


def test_sub_waves_respect_150_arm_ceiling_and_campaign_numerics() -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    f3a = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)
    f3b = build_f3b_null_and_purge_configs(prov, bio_dt_s=60.0)
    f3c = build_f3c_global_sensitivity_configs(prov, bio_dt_s=60.0, n_lhs_draws=64)

    assert len(f3a) == 91
    assert len(f3b) == 131
    assert len(f3c) == 128 + DEFAULT_COHOUSING_SENSITIVITY_DRAWS == 146
    for arms in (f3a, f3b, f3c):
        assert len(arms) <= MAX_ARMS_PER_SUB_WAVE
        for arm in arms:
            assert "time" not in arm.config
            assert "live_patches" not in arm.config["layer3"]
            assert arm.config["bio_dt"] <= MAX_BIO_DT_S
            assert arm.config["total_time"] > 0.0
            validate_campaign_numerics(arm.config, campaign=f"wave_f3:{arm.sub_wave}")

    # Every F3c LHS parameter must map to an active C++ Layer-3 simulator field
    single_host_f3c = [a for a in f3c if a.metadata["regime"] != "col07_multihost_coupling"]
    coupling_f3c = [a for a in f3c if a.metadata["regime"] == "col07_multihost_coupling"]
    assert len(single_host_f3c) == 128
    assert len(coupling_f3c) == DEFAULT_COHOUSING_SENSITIVITY_DRAWS == 18
    for arm in single_host_f3c:
        assert arm.metadata["all_lhs_parameters_applied_to_simulator"] is True
        lhs_p = arm.metadata["lhs_parameters"]
        l3 = arm.config["layer3"]
        assert l3["cecum_patch_supply_scale"] == pytest.approx(lhs_p["patch_supply_scale"])
        assert l3["transverse_patch_supply_scale"] == pytest.approx(lhs_p["patch_supply_scale"])
        assert l3["descending_patch_supply_scale"] == pytest.approx(lhs_p["patch_supply_scale"])
        assert l3["eco_patch_shed_base_per_h"] == pytest.approx(lhs_p["eco_patch_shed_base_per_h"])
    for arm in coupling_f3c:
        assert arm.metadata["all_lhs_parameters_applied_to_simulator"] is True
        lhs_p = arm.metadata["lhs_parameters"]
        l3 = arm.config["layer3"]
        assert l3["cohousing_n_hosts"] == COL07_COHOUSING_N_HOSTS == 3
        assert l3["coprophagy_transfer_rate_per_day"] == pytest.approx(
            lhs_p["coprophagy_transfer_rate_per_day"]
        )
        assert l3["coprophagy_bolus_cells"] == pytest.approx(lhs_p["coprophagy_bolus_cells"])
        assert l3["coprophagy_pellet_halflife_h"] == pytest.approx(
            lhs_p["coprophagy_pellet_halflife_h"]
        )

    # Anti-circularity: frozen mechanistic vector identical across all Train + Held-Out arms
    assert_no_per_benchmark_overrides(f3a)
    assert_no_per_benchmark_overrides(f3b)

    # Matched demographic-null parity: 91 null arms match 91 F3a mechanistic arms 1:1
    null_arms = [a for a in f3b if a.model_variant == "demographic_null"]
    assert len(null_arms) == len(f3a)
    assert_demographic_null_parity(f3a, null_arms)
    for na in null_arms:
        l3 = na.config["layer3"]
        assert l3["colicin_enabled"] is False
        assert l3["guild_partition_alpha"] == DEMOGRAPHIC_NULL_PARAMS["guild_partition_alpha"]


@pytest.mark.parametrize(
    "override_key,bad_value",
    [
        ("plasmid_carriage_cost", 0.09),
        ("resistance_cost", 0.05),
        ("sos_basal_vivo_scale", 0.95),
        ("eco_env_sigma_guild", 1.25),
    ],
)
def test_per_benchmark_cost_override_rejected_fail_closed(
    override_key: str, bad_value: float
) -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    f3a = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)
    mutated = copy.deepcopy(f3a)
    mutated[5].config["layer3"][override_key] = bad_value
    with pytest.raises(ValueError):
        assert_no_per_benchmark_overrides(mutated)


def test_wave_ceilings_and_bio_dt_fail_closed() -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    with pytest.raises(ValueError, match="<= 60"):
        build_f3a_primary_heldout_configs(prov, bio_dt_s=120.0)
    with pytest.raises(ValueError):
        build_f3c_global_sensitivity_configs(prov, n_lhs_draws=49)
    with pytest.raises(ValueError):
        build_f3c_global_sensitivity_configs(prov, n_lhs_draws=76)  # 152 > 150


# ---------------------------------------------------------------------------
# 2. Provenance gating, ECR guard, biosafety scope & quarantine blocking
# ---------------------------------------------------------------------------


def test_dry_run_fixture_blocked_for_production_and_calibrated_clears_gate(
    tmp_path: Path,
) -> None:
    # Dry-run fixture tagged NOT_FOR_PRODUCTION must fail require_calibrated=True
    dry_dir = tmp_path / "dry"
    dry_prov = build_calibration_provenance(dry_run_fixture=True)
    index_dry = write_wave_f3_manifests(dry_dir, dry_prov, skip_aws=True)
    assert index_dry["ready_for_launch"] is False
    manifest_f3a = dry_dir / "manifest_f3a_primary_heldout.json"
    with pytest.raises(ValueError, match="ready_for_launch|NOT_FOR_PRODUCTION"):
        validate_f3_prelaunch(manifest_f3a, config_root=dry_dir, require_calibrated=True)

    # Offline validation with allow dry-run passes numerics, quarantine, biosafety
    ok_dry = validate_f3_prelaunch(
        manifest_f3a, config_root=dry_dir, require_calibrated=False, skip_aws=True
    )
    assert ok_dry["valid"] is True
    assert ok_dry["biosafety_scope_boundaries_verified"] is True

    # Calibrated provenance + immutable archival ECR clears ready_for_launch=True
    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    cal_prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=prophage,
        dry_run_fixture=False,
    )
    mock_ecr = _MockEcrClient(
        tags=["release-v2.2.0-9131015a", "campaign-wave-f3-f301ab4f-20261221"],
        mutability="IMMUTABLE",
    )
    cal_dir = tmp_path / "cal"
    index_cal = write_wave_f3_manifests(
        cal_dir,
        cal_prov,
        image=VALID_ARCHIVAL_IMAGE,
        ecr=mock_ecr,
        skip_aws=False,
    )
    assert index_cal["ready_for_launch"] is True
    for sw in WAVE_F3_SUB_WAVES:
        m_path = cal_dir / f"manifest_{sw.lower()}.json"
        m_data = json.loads(m_path.read_text(encoding="utf-8"))
        assert m_data["biosafety_scope_boundaries"] == dict(BIOSAFETY_SCOPE_BOUNDARIES)
        assert m_data["per_benchmark_cost_override_prohibited"] is True
        res = validate_f3_prelaunch(
            m_path,
            config_root=cal_dir,
            require_calibrated=True,
            skip_aws=False,
            ecr_client=mock_ecr,
        )
        assert res["valid"] is True
        assert res["ready_for_launch"] is True


def test_raw_hetero60_ratio_gt_one_is_provenance_not_unit_interval_input(tmp_path: Path) -> None:
    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    payload = json.loads(t_unit.read_text(encoding="utf-8"))
    payload["spatial_hetero_overlap"] = {
        "median": 1.393456305802311,
        "ci95_low": 1.0821814680112778,
        "ci95_high": 1.4727940820718168,
        "n_hetero60_arms": 10,
    }
    t_unit.write_text(json.dumps(payload), encoding="utf-8")

    prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=prophage,
        dry_run_fixture=False,
    )
    assert prov.t_unit_patch_mol_m3 == pytest.approx(2.4e-8)
    assert prov.spatial_hetero_overlap == pytest.approx(0.33)
    assert prov.spatial_hetero_ci95_low == pytest.approx(0.25)
    assert prov.spatial_hetero_ci95_high == pytest.approx(0.42)
    assert prov.raw_spatial_hetero_overlap_ratio == pytest.approx(1.393456305802311)
    assert prov.raw_spatial_hetero_ci95_low_ratio == pytest.approx(1.0821814680112778)
    assert prov.raw_spatial_hetero_ci95_high_ratio == pytest.approx(1.4727940820718168)

    out_dir = tmp_path / "hetero_ratio"
    index = write_wave_f3_manifests(
        out_dir,
        prov,
        sub_waves=("F3c_global_sensitivity",),
        skip_aws=True,
    )
    entry = index["sub_waves"]["F3c_global_sensitivity"]
    manifest = json.loads((out_dir / entry["manifest_file"]).read_text(encoding="utf-8"))
    provenance_block = manifest["calibration_provenance"]
    assert provenance_block["spatial_hetero_overlap"] == pytest.approx(0.33)
    assert provenance_block["raw_spatial_hetero_overlap_ratio"] == pytest.approx(1.393456305802311)
    first_cfg = json.loads((out_dir / manifest["arms"][0]["relative_config_path"]).read_text(encoding="utf-8"))
    assert 0.25 <= first_cfg["layer3"]["spatial_hetero_overlap"] <= 0.42


def test_ecr_guard_rejects_mutable_latest_and_unpinned_uris() -> None:
    with pytest.raises(ValueError):
        verify_manifest_ecr_image(
            "123456789012.dkr.ecr.us-east-1.amazonaws.com/gutibm-sim:latest",
            skip_aws=True,
        )
    bad_ecr = _MockEcrClient(tags=["latest"], mutability="MUTABLE")
    with pytest.raises(ValueError):
        verify_manifest_ecr_image(VALID_ARCHIVAL_IMAGE, ecr=bad_ecr, skip_aws=False)

    # Pre-Branch-C archival images (v2.1.3 or campaign-only) must NOT be Branch C compatible
    for legacy_tags in (
        ["release-v2.1.3-d02a3492"],
        ["campaign-wave-f3-f301ab4f-20261221"],
    ):
        legacy_ecr = _MockEcrClient(tags=legacy_tags, mutability="IMMUTABLE")
        info = verify_manifest_ecr_image(VALID_ARCHIVAL_IMAGE, ecr=legacy_ecr, skip_aws=False)
        assert info["verified"] is True
        assert info["branch_c_compatible"] is False
        with pytest.raises(ValueError, match=r"release-v2\.2\.0"):
            verify_manifest_ecr_image(
                VALID_ARCHIVAL_IMAGE, ecr=legacy_ecr, skip_aws=False, require_branch_c=True
            )

    # Branch C release tag (>= v2.2.0) passes both archival and Branch C compatibility checks
    v220_ecr = _MockEcrClient(tags=["release-v2.2.0-9131015a"], mutability="IMMUTABLE")
    info_v220 = verify_manifest_ecr_image(
        VALID_ARCHIVAL_IMAGE, ecr=v220_ecr, skip_aws=False, require_branch_c=True
    )
    assert info_v220["verified"] is True
    assert info_v220["branch_c_compatible"] is True
    assert info_v220["branch_c_release_tags"] == ["release-v2.2.0-9131015a"]


def test_quarantined_legacy_constants_fail_closed() -> None:
    # Construct quarantined literals dynamically so test source itself stays 0-hit clean
    bad_t = "3." + "139272" + "e-8"
    bad_p = "1." + "9" + "e-7"
    with pytest.raises(ValueError, match="(?i)quarantined"):
        assert_no_quarantined_constants(f'{{"t_unit": {bad_t}}}', context="unit_test")
    with pytest.raises(ValueError, match="(?i)quarantined"):
        assert_no_quarantined_constants(f'{{"prophage": {bad_p}}}', context="unit_test")


# ---------------------------------------------------------------------------
# 3. Bounded [0, 1] proportion CIs (zero Wald CIs outside [0, 1])
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("k,n", [(0, 10), (1, 10), (5, 10), (9, 10), (10, 10), (0, 18), (18, 18)])
def test_wilson_and_clopper_pearson_always_inside_unit_interval(k: int, n: int) -> None:
    w = wilson_score_interval(k, n)
    cp = clopper_pearson_interval(k, n)
    assert 0.0 <= w["ci_low"] <= w["estimate"] <= w["ci_high"] <= 1.0
    assert 0.0 <= cp["ci_low"] <= cp["estimate"] <= cp["ci_high"] <= 1.0


@pytest.mark.parametrize(
    "vals",
    [
        [0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 1.0, 1.0],
        [0.0, 0.01, 0.02, 0.0, 0.03, 0.01],
        [0.97, 0.99, 1.0, 0.98, 0.995],
        [0.2, 0.35, 0.5, 0.45, 0.3, 0.4],
    ],
)
def test_logit_bootstrap_always_inside_unit_interval(vals: list[float]) -> None:
    ci = logit_bootstrap_ci(vals, n_bootstrap=400, seed=42)
    assert 0.0 <= ci["ci_low"] <= ci["ci_high"] <= 1.0


def test_assert_ci_in_unit_interval_rejects_wald_overshoot() -> None:
    with pytest.raises(ValueError, match="boundary invariant"):
        assert_ci_in_unit_interval(-0.04, 0.24, label="bad_wald_low")
    with pytest.raises(ValueError, match="boundary invariant"):
        assert_ci_in_unit_interval(0.82, 1.06, label="bad_wald_high")


# ---------------------------------------------------------------------------
# 4. Synthetic end-to-end evaluate_wave_f3_suite() through PR-C2 forward_ops
# ---------------------------------------------------------------------------


def _build_synthetic_suite_inputs(tmp_path: Path) -> dict[str, Any]:
    # Create 1x2x2 synthetic format_version=4 /stool/ HDF5 checkpoints
    ckpt_grid = np.empty((1, 2, 2), dtype=object)
    for m_idx in range(2):
        for r_idx in range(2):
            p = tmp_path / f"stool_c0_m{m_idx}_r{r_idx}.h5"
            _write_synthetic_v4_stool_h5(p, [1.2e7, 4.5e6, 2.3e6])
            ckpt_grid[0, m_idx, r_idx] = str(p)

    # Synthetic LONG-07 multi-lineage abundance matrix (30 timepoints x 8 lineages)
    rng = np.random.default_rng(12345)
    means = np.geomspace(1e5, 5e8, 8)
    abundance = np.column_stack(
        [rng.lognormal(mean=np.log(m), sigma=0.65, size=30) for m in means]
    )

    # Synthetic KIN-COL-10 trajectory (220 days, stable C-S-R coexistence with C ~ 0.35, R/(R+S) ~ 0.80)
    t_days = np.linspace(0.0, 220.0, 45)
    c_cells = np.full_like(t_days, 3.5e7)
    r_cells = np.full_like(t_days, 5.2e7)
    s_cells = np.full_like(t_days, 1.3e7)

    # Synthetic KIN-COL-11 toxin decay (half-life = 90 min > 45 min)
    t_s = np.linspace(0.0, 14400.0, 12)
    half_life_s = 90.0 * 60.0
    toxin = 1.0e-7 * np.exp(-math.log(2.0) * t_s / half_life_s)

    # Synthetic HOST-ECO-01 porcine regional counts (3 regions x 4 hosts x 3 strains)
    porcine = np.array(
        [
            [[800, 100, 100], [780, 120, 100], [820, 90, 90], [790, 110, 100]],
            [[450, 400, 150], [430, 420, 150], [470, 380, 150], [440, 410, 150]],
            [[120, 180, 700], [100, 200, 700], [130, 170, 700], [110, 190, 700]],
        ],
        dtype=float,
    )

    execution_records = []
    for idx in range(388):
        arm_id = f"mock_f3_suite_arm_{idx:03d}"
        execution_records.append(
            {
                "arm_id": arm_id,
                "batch_job_id": f"mock-f3-suite-job-{idx:03d}",
                "batch_status": "SUCCEEDED",
                "input_sha256": hashlib.sha256(arm_id.encode("utf-8")).hexdigest(),
                "input_uri": f"s3://mock-inputs/{arm_id}.json",
                "completion_receipt_valid": True,
                "completion_receipt_schema": "gutibm_completion_receipt.v1",
            }
        )

    return {
        "execution_records": execution_records,
        "pillar2": {
            "MUC-16S-05": {
                "inner_cells": [1.0e5, 1.2e5],
                "outer_cells": [8.0e5, 9.0e5],
                "flora_inner": [1.0e9, 1.0e9],
                "flora_outer": [1.0e9, 1.0e9],
            },
            "MUC-QPCR-02": {"cells_per_ml": [2.0e6, 2.5e6]},
            "MUC-QPCR-03": {"cells_per_ml": [3.0e6, 3.4e6]},
            "MUC-16S-01": {
                "focal_cells_per_ml": [5.0e6, 6.0e6],
                "background_cells_per_ml": [1.0e9, 1.0e9],
            },
        },
        "pillar3": {
            "TR-12": {
                "host_transit_h": [1.8, 3.2, 6.5, 14.0, 28.0],
                "producer_frequencies": [0.05, 0.12, 0.31, 0.54, 0.72],
            },
            "HOST-ECO-01": {
                "regional_strain_counts": porcine.transpose(1, 0, 2).tolist(),
                "producer_indices": [0],
            },
        },
        "pillar4": {
            "LONG-07": {"abundance_matrix": abundance.tolist()},
            "LONG-01": {
                "checkpoint_paths": ckpt_grid.tolist(),
                "persistence_proportions": [0.35, 0.42, 0.51, 0.39, 0.46],
            },
            "LONG-02": {"persistence_proportions": [0.28, 0.31, 0.36, 0.25]},
            "LONG-08": {"checkpoint_paths": ckpt_grid.tolist(), "aggregate_by": "strain", "persistence_proportions": [0.40, 0.45, 0.52, 0.48]},
            "KIN-COL-09": {
                "sos_lysis_deaths": 4.2e4,
                "producer_cell_seconds": 3.0e10,
            },
            "KIN-COL-10": {
                "time_days": t_days.tolist(),
                "c_cells": c_cells.tolist(),
                "s_cells": s_cells.tolist(),
                "r_cells": r_cells.tolist(),
            },
            "KIN-COL-11": {
                "time_s": t_s.tolist(),
                "lumen_toxin_mol_m3": toxin.tolist(),
            },
            "COL-07": {
                "day84_c_fractions": [0.0, 0.02, 0.08, 0.12, 0.18, 0.01],
                "cohousing_coupled_verified": True,
                "n_hosts_per_cage": 3,
                "cage_csr_coexistence_flags": [0, 1, 1, 1, 1, 1],
                "coprophagy_events_per_cage": [14, 16, 15, 18, 17, 15],
            },
        },
        "purge": {
            "lumen_only": {"rebound_indicators": [1, 1, 1, 1, 1, 1, 1, 1, 0, 1]},
            "coordinated_mucosal_flush": {"rebound_indicators": [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]},
        },
        "additional_heldout_targets": {
            "SPAT-01": {"scored_valid": True},
            "MUC-01": {"scored_valid": True},
            "KIN-COL-05": {"scored_valid": True},
        },
        "paired_null_errors": {
            "MUC-16S-05": {
                "mechanistic_errors": [0.08, 0.09, 0.07, 0.10, 0.08, 0.09, 0.07, 0.08],
                "null_errors": [0.65, 0.72, 0.68, 0.71, 0.69, 0.64, 0.70, 0.67],
            },
            "TR-12": {
                "mechanistic_errors": [0.05, 0.06, 0.04, 0.05, 0.07, 0.05, 0.06, 0.05],
                "null_errors": [0.55, 0.58, 0.52, 0.60, 0.57, 0.54, 0.59, 0.56],
            },
            "HOST-ECO-01": {
                "mechanistic_errors": [0.11, 0.10, 0.12, 0.09, 0.11, 0.10, 0.12, 0.10],
                "null_errors": [0.80, 0.78, 0.85, 0.79, 0.82, 0.81, 0.77, 0.83],
            },
            "KIN-COL-10": {
                "mechanistic_errors": [0.04, 0.05, 0.03, 0.04, 0.05, 0.04, 0.03, 0.05],
                "null_errors": [0.48, 0.51, 0.45, 0.49, 0.52, 0.47, 0.50, 0.46],
            },
            "LONG-01": {
                "mechanistic_errors": [0.12, 0.11, 0.13, 0.10, 0.12, 0.11, 0.13, 0.12],
                "null_errors": [0.42, 0.44, 0.41, 0.45, 0.43, 0.40, 0.46, 0.42],
            },
        },
    }


def test_synthetic_end_to_end_evaluate_through_forward_ops(tmp_path: Path) -> None:
    suite_inputs = _build_synthetic_suite_inputs(tmp_path)
    prov = build_calibration_provenance(dry_run_fixture=True)
    f3a_arms = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)

    report = evaluate_wave_f3_suite(suite_inputs, arm_specs=f3a_arms, n_bootstrap=400, seed=77)
    assert report["proportion_ci_audit"]["all_within_unit_interval"] is True
    assert report["proportion_ci_audit"]["n_outside_unit_interval"] == 0
    assert report["proportion_ci_audit"]["n_intervals_audited"] >= 6

    # Train benchmark LONG-07 reported with dual Taylor law AND excluded from held-out tally
    assert report["pillar4_longitudinal_and_kin"]["LONG-07"]["dual_reporting_present"] is True
    assert "LONG-07" in report["exit_gate"]["train_diagnostic_ids_excluded_from_heldout"]
    assert "LONG-07" not in report["exit_gate"]["scored_valid_heldout_ids"]

    # Stool v4 HDF5 export ran cleanly on LONG-01
    assert report["pillar4_longitudinal_and_kin"]["LONG-01"]["stool_export"]["n_samples"] == 4

    # COL-07 is graduated to coupled 3-mouse co-housed cages and active in held-out exit gate
    col07 = report["pillar4_longitudinal_and_kin"]["COL-07"]
    assert col07["cohousing_coupling_implemented"] is True
    assert col07["eligible_for_exit_gate"] is True
    assert col07["scored_valid"] is True
    assert col07["source_depth"] == "Abstract-Only (Paywalled)"
    assert "COL-07" in report["exit_gate"]["scored_valid_heldout_ids"]

    # Cycle 8 exit gate satisfied: >= 16 held-out targets & >= 4 demographic-null wins
    assert report["exit_gate"]["scored_valid_heldout_count"] >= 16
    assert report["exit_gate"]["heldout_null_wins_count"] >= 4
    assert report["exit_gate"]["passed"] is True

    # Excluded negative control WS2A-ColB-FepA must fail closed if inserted
    bad_inputs = copy.deepcopy(suite_inputs)
    bad_inputs["pillar4"]["WS2A-ColB-FepA"] = {"scored_valid": True}
    with pytest.raises(ValueError, match="Excluded negative control"):
        evaluate_wave_f3_suite(bad_inputs, n_bootstrap=200)

    # Train, upstream-quarantined, and unknown IDs must fail closed in exit-gate inputs
    for forbidden_id, pattern in [
        ("LONG-07", "Train or upstream-quarantined"),
        ("WS2A-v2-BtuB-Titration", "Train or upstream-quarantined"),
        ("UNKNOWN-99", "ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS"),
    ]:
        bad_add = copy.deepcopy(suite_inputs)
        bad_add["additional_heldout_targets"][forbidden_id] = {"scored_valid": True}
        with pytest.raises(ValueError, match=pattern):
            evaluate_wave_f3_suite(bad_add, n_bootstrap=200)

        bad_null = copy.deepcopy(suite_inputs)
        bad_null["paired_null_errors"][forbidden_id] = {
            "mechanistic_errors": [0.1, 0.2],
            "null_errors": [0.5, 0.6],
        }
        with pytest.raises(ValueError, match=pattern):
            evaluate_wave_f3_suite(bad_null, n_bootstrap=200)


def test_paired_null_comparison_detects_win_and_non_win() -> None:
    win = compare_mechanistic_vs_demographic_null(
        [0.05, 0.06, 0.05, 0.07, 0.06, 0.05, 0.04, 0.06],
        [0.50, 0.55, 0.48, 0.52, 0.53, 0.49, 0.51, 0.54],
    )
    assert win["beats_demographic_null"] is True
    assert win["p_value"] < 0.05
    assert win["delta_bic"] <= -10.0

    tie = compare_mechanistic_vs_demographic_null(
        [0.40, 0.42, 0.39, 0.41, 0.40, 0.43],
        [0.39, 0.41, 0.40, 0.40, 0.41, 0.42],
    )
    assert tie["beats_demographic_null"] is False


# ---------------------------------------------------------------------------
# 5. Global sensitivity: PRCC, Sobol (Ishigami), VIF & fail-closed guards
# ---------------------------------------------------------------------------


def test_sobol_jansen_recovers_analytical_ishigami_indices() -> None:
    """Analytical Ishigami benchmark: f(x1,x2,x3) = sin(x1) + 7 sin^2(x2) + 0.1 x3^4 sin(x1).

    Exact analytical values (a=7, b=0.1):
      S1 = 0.3139, S2 = 0.4424, S3 = 0.0000
      ST1 = 0.5576, ST2 = 0.4424, ST3 = 0.2437
    """
    specs = [
        UncertaintyParamSpec(name="x1", distribution="uniform", low=-math.pi, high=math.pi, nominal=0.0, source="ishigami"),
        UncertaintyParamSpec(name="x2", distribution="uniform", low=-math.pi, high=math.pi, nominal=0.0, source="ishigami"),
        UncertaintyParamSpec(name="x3", distribution="uniform", low=-math.pi, high=math.pi, nominal=0.0, source="ishigami"),
    ]
    design = generate_sobol_saltelli_design(specs, n_base=4096, seed=20280315)

    def _ishigami(mat: np.ndarray) -> np.ndarray:
        x1, x2, x3 = mat[:, 0], mat[:, 1], mat[:, 2]
        return np.sin(x1) + 7.0 * (np.sin(x2) ** 2) + 0.1 * (x3**4) * np.sin(x1)

    y_a = _ishigami(design["A"])
    y_b = _ishigami(design["B"])
    y_ab = [_ishigami(mat) for mat in design["AB"]]

    res = compute_sobol_jansen(y_a, y_b, y_ab, ["x1", "x2", "x3"], n_bootstrap=200, seed=99)
    by_name = res["parameters"]

    assert abs(by_name["x1"]["S1"] - 0.3139) < 0.06
    assert abs(by_name["x2"]["S1"] - 0.4424) < 0.06
    assert abs(by_name["x3"]["S1"] - 0.0) < 0.06
    assert abs(by_name["x1"]["ST"] - 0.5576) < 0.06
    assert abs(by_name["x2"]["ST"] - 0.4424) < 0.06
    assert abs(by_name["x3"]["ST"] - 0.2437) < 0.06
    # Pure interaction captured: x3 has negligible main effect but substantial total effect
    assert by_name["x3"]["ST"] > 0.15


def test_prcc_and_vif_on_monotonic_linear_log_and_collinear_design() -> None:
    specs = [
        UncertaintyParamSpec(name="x1", distribution="uniform", low=0.5, high=5.0, nominal=2.0, source="test"),
        UncertaintyParamSpec(name="x2", distribution="log_uniform", low=1.0, high=20.0, nominal=5.0, source="test"),
        UncertaintyParamSpec(name="x3", distribution="uniform", low=0.0, high=1.0, nominal=0.5, source="test"),
    ]
    lhs = generate_lhs_design(specs, n_draws=120, seed=20280321)
    x = lhs["matrix"]
    y = 3.0 * x[:, 0] - 1.5 * np.log(x[:, 1]) + 0.01 * x[:, 2]

    audit = run_global_sensitivity_audit(
        x_lhs=x,
        y_lhs=y,
        param_names=["x1", "x2", "x3"],
        n_bootstrap=200,
        seed=101,
    )
    prcc_map = audit["prcc"]["parameters"]
    assert prcc_map["x1"]["prcc"] > 0.90
    assert prcc_map["x2"]["prcc"] < -0.75
    assert abs(prcc_map["x3"]["prcc"]) < 0.30
    assert audit["vif"]["max_vif"] < 2.0
    assert audit["vif"]["any_severe_collinearity"] is False

    # Inject near-collinear column x4 = x1 + tiny noise -> VIF must flag severe (>10)
    rng = np.random.default_rng(7)
    x_collinear = np.column_stack([x, x[:, 0] + rng.normal(0.0, 0.01, size=x.shape[0])])
    vif_bad = compute_vif(x_collinear, ["x1", "x2", "x3", "x4"])
    assert vif_bad["max_vif"] > 10.0
    assert vif_bad["any_severe_collinearity"] is True
    assert vif_bad["parameters"]["x1"]["severe_collinearity"] is True
    assert vif_bad["parameters"]["x4"]["severe_collinearity"] is True


def test_sensitivity_fails_closed_on_nan_and_constant_columns() -> None:
    x_nan = np.array([[1.0, 2.0], [math.nan, 3.0], [3.0, 4.0], [4.0, 5.0], [5.0, 6.0]])
    y_ok = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    with pytest.raises(ValueError):
        compute_prcc(x_nan, y_ok, ["a", "b"])
    with pytest.raises(ValueError):
        compute_vif(x_nan, ["a", "b"])

    x_const = np.array([[1.0, 2.0], [1.0, 3.0], [1.0, 4.0], [1.0, 5.0], [1.0, 6.0]])
    with pytest.raises(ValueError):
        compute_prcc(x_const, y_ok, ["const_col", "b"])
    with pytest.raises(ValueError):
        compute_vif(x_const, ["const_col", "b"])

    # Uncertainty specs propagate PatchTableV2 KnotStat SEs onto active Layer-3 simulator keys
    prov = build_calibration_provenance(dry_run_fixture=True)
    specs = build_wave_f3_uncertainty_specs(prov)
    names = {s.name for s in specs}
    assert len(specs) == 12
    assert {"patch_supply_scale", "eco_patch_shed_base_per_h", "t_unit_patch_mol_m3"}.issubset(
        names
    )


# ---------------------------------------------------------------------------
# 6. CLI orchestrate.py smoke test across all 4 subcommands
# ---------------------------------------------------------------------------


def test_strict_suite_provenance_requires_complete_core_execution_census(tmp_path: Path) -> None:
    suite_inputs = _build_synthetic_suite_inputs(tmp_path)
    suite_inputs["execution_records"] = suite_inputs["execution_records"][:1]
    with pytest.raises(ValueError, match="expected 388 execution record"):
        evaluate_wave_f3_suite(
            suite_inputs,
            n_bootstrap=100,
            require_execution_provenance=True,
        )


def test_orchestrate_cli_all_subcommands(tmp_path: Path) -> None:
    out_dir = tmp_path / "cli_manifests"
    rc_gen = orchestrate_main(
        [
            "generate-manifests",
            "--output-dir",
            str(out_dir),
            "--sub-waves",
            "F3a_primary_heldout",
            "--dry-run-fixture",
            "--skip-aws",
        ]
    )
    assert rc_gen == 0

    rc_val = orchestrate_main(
        [
            "validate-prelaunch",
            "--manifest",
            str(out_dir / "manifest_f3a_primary_heldout.json"),
            "--config-root",
            str(out_dir),
            "--allow-dry-run-fixture",
            "--skip-aws",
        ]
    )
    assert rc_val == 0

    suite_path = tmp_path / "suite_inputs.json"
    suite_path.write_text(
        json.dumps(_build_synthetic_suite_inputs(tmp_path)), encoding="utf-8"
    )
    eval_out = tmp_path / "eval_report.json"
    rc_ev = orchestrate_main(
        [
            "evaluate",
            "--suite-inputs",
            str(suite_path),
            "--output",
            str(eval_out),
            "--n-bootstrap",
            "200",
        ]
    )
    assert rc_ev == 0
    assert json.loads(eval_out.read_text(encoding="utf-8"))["exit_gate"]["passed"] is True

    # Sensitivity CLI
    rng = np.random.default_rng(55)
    x_lhs = rng.uniform(0.5, 5.0, size=(60, 3))
    y_lhs = 2.5 * x_lhs[:, 0] - 1.2 * x_lhs[:, 1] + 0.05 * x_lhs[:, 2]
    sens_in = tmp_path / "sens_in.json"
    sens_in.write_text(
        json.dumps(
            {
                "x_lhs": x_lhs.tolist(),
                "y_lhs": y_lhs.tolist(),
                "param_names": ["p1", "p2", "p3"],
            }
        ),
        encoding="utf-8",
    )
    sens_out = tmp_path / "sens_out.json"
    rc_sens = orchestrate_main(
        [
            "analyze-sensitivity",
            "--sensitivity-inputs",
            str(sens_in),
            "--output",
            str(sens_out),
            "--n-bootstrap",
            "200",
        ]
    )
    assert rc_sens == 0
    assert json.loads(sens_out.read_text(encoding="utf-8"))["vif"]["max_vif"] < 5.0

    # Verify excluded literature registry carries Mailhe 2018, Pasqualini 2023, Shoemaker 2023
    assert "Mailhe 2018" in EXCLUDED_LITERATURE
    assert "Pasqualini 2023" in EXCLUDED_LITERATURE
    assert "Shoemaker 2023" in EXCLUDED_LITERATURE
    assert "WS2A-ColB-FepA" in EXCLUDED_POSITIVE_CONTROLS
    assert "LONG-07" in TRAIN_CALIBRATION_BENCHMARKS
    assert BENCHMARK_PARTITION_SPECS["TR-12"]["partition"] == "held_out_frozen_validation"
    assert FROZEN_GLOBAL_MECHANISTIC_PARAMS["plasmid_carriage_cost"] > 0.0




def test_f4b_hazard_is_exact_scalar_and_f3c_log_uniform_sensitivity_dimension(tmp_path: Path) -> None:
    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=prophage,
        dry_run_fixture=False,
    )
    assert prov.prophage_inducible_hazard_per_s == pytest.approx(1.8330470032685602e-7)
    # Non-lysogenic F3c strips the vacuous prophage_inducible_hazard_per_s dead knob (ADV-050)
    non_lysogen_specs = build_wave_f3_uncertainty_specs(prov)
    assert all(s.name != "prophage_inducible_hazard_per_s" for s in non_lysogen_specs)
    # Explicit lysogenic sensitivity retains the log-uniform F4b bootstrap CI95 dimension
    lysogen_specs = build_wave_f3_uncertainty_specs(prov, include_lysogen_hazard=True)
    hazard_specs = [s for s in lysogen_specs if s.name == "prophage_inducible_hazard_per_s"]
    assert len(hazard_specs) == 1
    hazard_spec = hazard_specs[0]
    assert hazard_spec.distribution == "log_uniform"
    assert hazard_spec.low == pytest.approx(1.2e-7 + 5.2319301467518174e-8)
    assert hazard_spec.high == pytest.approx(1.2e-7 + 7.395045151069871e-8)

    arms = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)
    first = arms[0].config["layer3"]
    assert first["prophage_inducible_hazard_per_s"] == pytest.approx(1.8330470032685602e-7)
    assert first["prophage_recalibration_status"] == "CALIBRATED_POST_WAVE_F4"


def test_prelaunch_rejects_tampered_f4b_hazard_or_biosafety_propagation(tmp_path: Path) -> None:
    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=prophage,
        dry_run_fixture=False,
    )

    def build_and_tamper(label: str, mutate) -> Path:
        out_dir = tmp_path / label
        write_wave_f3_manifests(
            out_dir,
            prov,
            sub_waves=("F3a_primary_heldout",),
            skip_aws=True,
        )
        manifest_path = out_dir / "manifest_f3a_primary_heldout.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        arm = manifest["arms"][0]
        cfg_path = out_dir / arm["relative_config_path"]
        cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
        mutate(cfg)
        raw = json.dumps(cfg, indent=2, sort_keys=True) + "\n"
        cfg_path.write_text(raw, encoding="utf-8")
        arm["config_sha256"] = hashlib.sha256(raw.encode()).hexdigest()
        manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return manifest_path

    hazard_manifest = build_and_tamper(
        "bad_hazard",
        lambda cfg: cfg["layer3"].__setitem__(
            "prophage_inducible_hazard_per_s",
            float(cfg["layer3"]["prophage_inducible_hazard_per_s"]) + 1.0e-12,
        ),
    )
    with pytest.raises(ValueError, match="does not exactly propagate"):
        validate_f3_prelaunch(hazard_manifest, config_root=hazard_manifest.parent, require_calibrated=False, skip_aws=True)

    biosafety_manifest = build_and_tamper(
        "bad_biosafety",
        lambda cfg: cfg["_prophage_biosafety_scope_boundaries"].__setitem__(
            "orthogonal_kill_switch_required", False
        ),
    )
    with pytest.raises(ValueError, match="biosafety scope boundaries"):
        validate_f3_prelaunch(biosafety_manifest, config_root=biosafety_manifest.parent, require_calibrated=False, skip_aws=True)


# ---------------------------------------------------------------------------
# 7. PR Review Regression Tests (prophage gate, strict schema, live ECR,
#    prespecified paired test, degenerate Sobol bootstrap resamples)
# ---------------------------------------------------------------------------


def test_prophage_calibration_required_for_ready_for_launch(tmp_path: Path) -> None:
    patch_v2, t_unit, _prophage = _write_calibrated_provenance_fixtures(tmp_path)
    with pytest.raises(ValueError, match="prophage-artifact|locked wave_f4b"):
        build_calibration_provenance(
            patch_table_v2_path=patch_v2,
            t_unit_artifact_path=t_unit,
            prophage_artifact_path=None,
            dry_run_fixture=False,
        )


def test_f4b_prophage_handoff_acceptance_and_fail_closed_rejections(tmp_path: Path) -> None:
    _patch_v2, _t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    accepted = load_prophage_artifact(prophage)
    assert accepted["prophage_recalibration_status"] == "CALIBRATED_POST_WAVE_F4"
    assert accepted["prophage_inducible_hazard_per_s"] == pytest.approx(1.8330470032685602e-7)
    assert accepted["hazard_components"]["h_nuclease_1pM_per_s"] == pytest.approx(
        6.330470032686596e-8
    )
    assert accepted["biosafety_scope_boundaries"]["orthogonal_kill_switch_required"] is True

    payload = json.loads(prophage.read_text(encoding="utf-8"))
    payload["status"] = "REJECTED_GATE_FAILED"
    rejected = tmp_path / "prophage_rejected.json"
    rejected.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ValueError, match="CALIBRATED_POST_WAVE_F4"):
        load_prophage_artifact(rejected)

    quarantined = tmp_path / "prophage_quarantined.json"
    quarantined.write_text(
        json.dumps({"prophage_inducible_hazard_per_s": 1.9e-7}), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="quarantined"):
        load_prophage_artifact(quarantined)

    missing = json.loads(prophage.read_text(encoding="utf-8"))
    del missing["prophage_inducible_hazard_per_s"]["h_total_1pM_per_s"]
    missing_path = tmp_path / "prophage_missing_field.json"
    missing_path.write_text(json.dumps(missing), encoding="utf-8")
    with pytest.raises(ValueError, match="missing required fields"):
        load_prophage_artifact(missing_path)


def test_prelaunch_rejects_legacy_nested_time_and_live_patches(tmp_path: Path) -> None:
    import hashlib

    dry_dir = tmp_path / "schema_guard"
    prov = build_calibration_provenance(dry_run_fixture=True)
    write_wave_f3_manifests(dry_dir, prov, sub_waves=("F3a_primary_heldout",), skip_aws=True)
    m_path = dry_dir / "manifest_f3a_primary_heldout.json"
    m_data = json.loads(m_path.read_text(encoding="utf-8"))
    arm_cfg_path = dry_dir / m_data["arms"][0]["relative_config_path"]

    def _rewrite_arm_and_hash(payload: dict[str, Any]) -> None:
        raw = json.dumps(payload, indent=2, sort_keys=True) + "\n"
        arm_cfg_path.write_text(raw, encoding="utf-8")
        m_data["arms"][0]["config_sha256"] = hashlib.sha256(raw.encode("utf-8")).hexdigest()
        m_path.write_text(json.dumps(m_data, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Inject unsupported nested time object
    cfg = json.loads(arm_cfg_path.read_text(encoding="utf-8"))
    cfg_time = copy.deepcopy(cfg)
    cfg_time["time"] = {"bio_dt": 60.0, "total_time": 86400.0}
    _rewrite_arm_and_hash(cfg_time)
    with pytest.raises(ValueError, match="nested 'time'"):
        validate_f3_prelaunch(m_path, config_root=dry_dir, require_calibrated=False, skip_aws=True)

    # Inject unsupported layer3.live_patches key
    cfg_lp = copy.deepcopy(cfg)
    cfg_lp["layer3"]["live_patches"] = False
    _rewrite_arm_and_hash(cfg_lp)
    with pytest.raises(ValueError, match="live_patches"):
        validate_f3_prelaunch(m_path, config_root=dry_dir, require_calibrated=False, skip_aws=True)


def test_orchestrate_uses_live_ecr_client_when_skip_aws_omitted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import wave_f3.orchestrate as orch

    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    calls: list[str | None] = []
    mock_ecr = _MockEcrClient(
        tags=["release-v2.2.0-9131015a", "campaign-wave-f3-f301ab4f-20261221"],
        mutability="IMMUTABLE",
    )

    def _fake_live_client(image: str | None = None) -> Any:
        calls.append(image)
        return mock_ecr

    monkeypatch.setattr(orch, "_live_ecr_client", _fake_live_client)

    out_dir = tmp_path / "live_ecr_manifests"
    rc_gen = orchestrate_main(
        [
            "generate-manifests",
            "--output-dir",
            str(out_dir),
            "--sub-waves",
            "F3a_primary_heldout",
            "--patch-table-v2",
            str(patch_v2),
            "--t-unit-artifact",
            str(t_unit),
            "--prophage-artifact",
            str(prophage),
            "--t-unit-artifact-sha256",
            hashlib.sha256(t_unit.read_bytes()).hexdigest(),
            "--prophage-artifact-sha256",
            hashlib.sha256(prophage.read_bytes()).hexdigest(),
            "--image",
            VALID_ARCHIVAL_IMAGE,
        ]
    )
    assert rc_gen == 0

    rc_val = orchestrate_main(
        [
            "validate-prelaunch",
            "--manifest",
            str(out_dir / "manifest_f3a_primary_heldout.json"),
            "--config-root",
            str(out_dir),
        ]
    )
    assert rc_val == 0
    assert len(calls) == 2
    assert calls[0] == VALID_ARCHIVAL_IMAGE
    assert calls[1] == VALID_ARCHIVAL_IMAGE


def test_paired_null_prespecified_primary_test_semantics() -> None:
    mech = [0.05, 0.06, 0.05, 0.07, 0.06, 0.05, 0.04, 0.06]
    null = [0.50, 0.55, 0.48, 0.52, 0.53, 0.49, 0.51, 0.54]
    w_res = compare_mechanistic_vs_demographic_null(mech, null)
    assert w_res["primary_test"] == "wilcoxon"
    assert w_res["gate_p_value"] == pytest.approx(w_res["wilcoxon_p_value"])
    assert w_res["p_value"] == pytest.approx(w_res["gate_p_value"])

    t_res = compare_mechanistic_vs_demographic_null(mech, null, primary_test="paired_t")
    assert t_res["primary_test"] == "paired_t"
    assert t_res["gate_p_value"] == pytest.approx(t_res["paired_t_p_value"])

    b_res = compare_mechanistic_vs_demographic_null(mech, null, primary_test="bonferroni_min")
    assert b_res["primary_test"] == "bonferroni_min"
    assert b_res["gate_p_value"] == pytest.approx(
        min(1.0, 2.0 * min(b_res["wilcoxon_p_value"], b_res["paired_t_p_value"]))
    )

    with pytest.raises(ValueError, match="primary_test"):
        compare_mechanistic_vs_demographic_null(mech, null, primary_test="invalid")


def test_sobol_jansen_skips_degenerate_zero_variance_bootstrap_resamples() -> None:
    # Sparse binary endpoint: only 2 of 40 base rows equal 1.0 -> some bootstrap resamples
    # draw all zeros (zero variance) and must be skipped cleanly without aborting.
    n = 40
    ya = np.zeros(n, dtype=float)
    yb = np.zeros(n, dtype=float)
    ya[[0, 1]] = 1.0
    yb[[2, 3]] = 1.0
    yab = [ya.copy(), yb.copy()]

    res = compute_sobol_jansen(ya, yb, yab, ["p1", "p2"], n_bootstrap=200, seed=123)
    assert res["n_bootstrap_requested"] == 200
    assert res["n_bootstrap_skipped_degenerate"] > 0
    assert res["n_bootstrap_valid"] + res["n_bootstrap_skipped_degenerate"] == 200
    assert math.isfinite(res["parameters"]["p1"]["S1"])
    assert math.isfinite(res["parameters"]["p2"]["ST"])
# ---------------------------------------------------------------------------
# 8. COL-07 Multi-Host Co-Housing Cage Graduation Tests
# ---------------------------------------------------------------------------


def test_col07_graduated_to_six_coupled_cages_with_matched_nulls() -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    f3a = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)
    f3b = build_f3b_null_and_purge_configs(prov, bio_dt_s=60.0)

    col07_spec = BENCHMARK_PARTITION_SPECS["COL-07"]
    assert "COL-07" in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS
    assert col07_spec["cohousing_coupling_implemented"] is True
    assert col07_spec["excluded_from_heldout_pass_count"] is False
    assert col07_spec["partition"] == "held_out_frozen_validation"
    assert col07_spec["source_depth"] == "Abstract-Only (Paywalled)"

    mech_col07 = [a for a in f3a if a.benchmark_id == "COL-07"]
    null_col07 = [a for a in f3b if a.benchmark_id == "COL-07"]
    assert len(mech_col07) == 6
    assert len(null_col07) == 6

    expected_strains = [list(row) for row in COL07_INITIAL_HOST_STRAINS]
    for m_arm, n_arm in zip(mech_col07, null_col07, strict=True):
        assert m_arm.seed == n_arm.seed
        assert m_arm.host_preset == "murine_strep_spf"
        assert m_arm.partition == "held_out_frozen_validation"
        assert m_arm.metadata["cohousing_coupling_implemented"] is True
        assert m_arm.metadata["source_depth"] == "Abstract-Only (Paywalled)"

        m_l3 = m_arm.config["layer3"]
        n_l3 = n_arm.config["layer3"]
        assert m_l3["cohousing_n_hosts"] == COL07_COHOUSING_N_HOSTS == 3
        assert n_l3["cohousing_n_hosts"] == COL07_COHOUSING_N_HOSTS == 3
        assert m_l3["cohousing_initial_host_strains"] == expected_strains
        assert n_l3["cohousing_initial_host_strains"] == expected_strains
        assert m_l3["coprophagy_transfer_rate_per_day"] == pytest.approx(COL07_COPROPHAGY_RATE_PER_DAY)
        assert n_l3["coprophagy_transfer_rate_per_day"] == pytest.approx(COL07_COPROPHAGY_RATE_PER_DAY)
        assert m_l3["coprophagy_bolus_cells"] == pytest.approx(COL07_COPROPHAGY_BOLUS_CELLS)
        assert n_l3["coprophagy_bolus_cells"] == pytest.approx(COL07_COPROPHAGY_BOLUS_CELLS)
        assert m_l3["coprophagy_pellet_halflife_h"] == pytest.approx(
            COL07_COPROPHAGY_PELLET_HALFLIFE_H
        )
        assert n_l3["coprophagy_pellet_halflife_h"] == pytest.approx(
            COL07_COPROPHAGY_PELLET_HALFLIFE_H
        )
        assert m_l3["colicin_enabled"] is True
        assert n_l3["colicin_enabled"] is False
        assert m_l3["per_benchmark_cost_override_prohibited"] is True

    # Non-COL-07 single-host arms must omit cohousing_n_hosts for backward compatibility
    single_host_arms = [a for a in f3a if a.benchmark_id != "COL-07"]
    assert all("cohousing_n_hosts" not in a.config["layer3"] for a in single_host_arms)


def test_col07_evaluator_reads_cage_timeseries_csv_and_counts_null_wins(
    tmp_path: Path,
) -> None:
    header = (
        "step,time_s,day,n_hosts,host_id,host_seed,host_stocks,"
        "host_c_cells,host_s_cells,host_r_cells,"
        "host_c_frac,host_s_frac,host_r_frac,"
        "host_stool_gross_cum,host_coprophagy_ingested_cum,host_coprophagy_exported_cum,"
        "cage_stocks,cage_c_cells,cage_s_cells,cage_r_cells,"
        "cage_c_frac,cage_s_frac,cage_r_frac,cage_csr_coexistence,"
        "cage_coprophagy_ingested_cum,cage_coprophagy_exported_cum,"
        "cage_coprophagy_events_cum,cage_ledger_ok\n"
    )
    cage_paths: list[str] = []
    c_fracs = [0.22, 0.31, 0.18, 0.27, 0.09, 0.15]
    for idx, cf in enumerate(c_fracs):
        p = tmp_path / f"col07_c{idx:02d}_cage_timeseries.csv"
        row = (
            f"120960,7257600,84,3,2,{830600 + idx * 10 + 2},1e8,"
            f"2e7,3e7,5e7,0.2,0.3,0.5,5e8,1e7,1e7,"
            f"3e8,{cf * 3e8},1e8,{(1.0 - cf) * 2e8},"
            f"{cf},0.33,{max(0.0, 0.67 - cf)},1,3e7,3e7,{15 + idx},1\n"
        )
        p.write_text(header + row, encoding="utf-8")
        cage_paths.append(str(p))

    suite_inputs = _build_synthetic_suite_inputs(tmp_path)
    suite_inputs["pillar4"]["COL-07"] = {
        "cage_timeseries_paths": cage_paths,
    }
    suite_inputs["paired_null_errors"]["COL-07"] = {
        "mechanistic_errors": [0.06, 0.05, 0.07, 0.06, 0.08, 0.05],
        "null_errors": [0.45, 0.48, 0.42, 0.50, 0.46, 0.44],
    }

    report = evaluate_wave_f3_suite(suite_inputs, n_bootstrap=300, seed=101)
    col07 = report["pillar4_longitudinal_and_kin"]["COL-07"]
    assert col07["scored_valid"] is True
    assert col07["n_cohorts"] == 6
    assert col07["n_hosts_per_cage"] == 3
    assert col07["day84_c_persisted_count"] == 6
    assert col07["cage_csr_coexistence_count"] == 6
    assert col07["coprophagy_events_total"] == sum(15 + i for i in range(6))
    assert col07["source_depth"] == "Abstract-Only (Paywalled)"
    assert "COL-07" in report["exit_gate"]["scored_valid_heldout_ids"]
    assert "COL-07" in report["exit_gate"]["heldout_null_win_ids"]


def test_col07_review_guards_legacy_provenance_endpoint_day_and_1pct_lod(
    tmp_path: Path,
) -> None:
    # 1. Legacy fractions-only input without coupled provenance must NOT enter held-out tally
    legacy_inputs = _build_synthetic_suite_inputs(tmp_path)
    legacy_inputs["pillar4"]["COL-07"] = {
        "day84_c_fractions": [0.0, 0.02, 0.08, 0.12, 0.18, 0.01],
    }
    legacy_report = evaluate_wave_f3_suite(legacy_inputs, n_bootstrap=200, seed=103)
    col07_legacy = legacy_report["pillar4_longitudinal_and_kin"]["COL-07"]
    assert col07_legacy["cohousing_coupling_implemented"] is False
    assert col07_legacy["eligible_for_exit_gate"] is False
    assert col07_legacy["evaluation_status"] == "LEGACY_UNCOUPLED_FRACTIONS_DIAGNOSTIC_ONLY"
    assert "COL-07" not in legacy_report["exit_gate"]["scored_valid_heldout_ids"]
    # Declared 1% LOD default counts 5 of 6 entries >= 0.01 (including 0.02 and 0.01)
    assert col07_legacy["persistence_threshold"] == pytest.approx(0.01)
    assert col07_legacy["day84_c_persisted_count"] == 5

    # Legacy unverified COL-07 cannot claim held-out demographic-null wins
    legacy_inputs["paired_null_errors"]["COL-07"] = {
        "mechanistic_errors": [0.05, 0.06, 0.05, 0.07, 0.06, 0.05],
        "null_errors": [0.40, 0.42, 0.41, 0.45, 0.43, 0.44],
    }
    with pytest.raises(ValueError, match="coupled-cage provenance"):
        evaluate_wave_f3_suite(legacy_inputs, n_bootstrap=200, seed=104)

    header = (
        "step,time_s,day,n_hosts,host_id,host_seed,host_stocks,"
        "host_c_cells,host_s_cells,host_r_cells,"
        "host_c_frac,host_s_frac,host_r_frac,"
        "host_stool_gross_cum,host_coprophagy_ingested_cum,host_coprophagy_exported_cum,"
        "cage_stocks,cage_c_cells,cage_s_cells,cage_r_cells,"
        "cage_c_frac,cage_s_frac,cage_r_frac,cage_csr_coexistence,"
        "cage_coprophagy_ingested_cum,cage_coprophagy_exported_cum,"
        "cage_coprophagy_events_cum,cage_ledger_ok\n"
    )
    # 2. Early/truncated snapshot (< day 84) must be rejected fail-closed
    early_csv = tmp_path / "early_cage_timeseries.csv"
    early_csv.write_text(
        header
        + "145140,7257000,83.9930555,3,2,830602,1e8,2e7,3e7,5e7,0.2,0.3,0.5,"
        "5e8,1e7,1e7,3e8,6e6,1e8,1.94e8,0.02,0.33,0.65,1,3e7,3e7,15,1\n",
        encoding="utf-8",
    )
    bad_early = _build_synthetic_suite_inputs(tmp_path)
    bad_early["pillar4"]["COL-07"] = {"cage_timeseries_paths": [str(early_csv)]}
    with pytest.raises(ValueError, match="ended early"):
        evaluate_wave_f3_suite(bad_early, n_bootstrap=100, seed=105)

    # 3. Single-host n_hosts=1 CSV cannot pose as a coupled cage
    single_csv = tmp_path / "single_cage_timeseries.csv"
    single_csv.write_text(
        header
        + "120960,7257600,84,1,0,830600,1e8,2e7,3e7,5e7,0.2,0.3,0.5,"
        "5e8,0,0,1e8,2e7,3e7,5e7,0.2,0.3,0.5,1,0,0,0,1\n",
        encoding="utf-8",
    )
    bad_single = _build_synthetic_suite_inputs(tmp_path)
    bad_single["pillar4"]["COL-07"] = {"cage_timeseries_paths": [str(single_csv)]}
    with pytest.raises(ValueError, match="n_hosts >= 2"):
        evaluate_wave_f3_suite(bad_single, n_bootstrap=100, seed=106)

    # 4. Day-84 coupled cages at 2% C fraction pass default 1% LOD cutoff
    lod_csv = tmp_path / "lod_2pct_cage_timeseries.csv"
    lod_csv.write_text(
        header
        + "145152,7257600,84,3,2,830602,1e8,2e6,3e7,6.8e7,0.02,0.3,0.68,"
        "5e8,1e7,1e7,3e8,6e6,1e8,1.94e8,0.02,0.33,0.65,1,3e7,3e7,16,1\n",
        encoding="utf-8",
    )
    lod_inputs = _build_synthetic_suite_inputs(tmp_path)
    lod_inputs["pillar4"]["COL-07"] = {"cage_timeseries_paths": [str(lod_csv)]}
    lod_report = evaluate_wave_f3_suite(lod_inputs, n_bootstrap=100, seed=107)
    lod_col07 = lod_report["pillar4_longitudinal_and_kin"]["COL-07"]
    assert lod_col07["persistence_threshold"] == pytest.approx(0.01)
    assert lod_col07["day84_c_persisted_count"] == 1
    assert lod_col07["transparent_failure_disclosure"] is False
    assert lod_col07["eligible_for_exit_gate"] is True


def test_col07_evaluator_computes_cyclic_transitions_and_pairwise_jsd(
    tmp_path: Path,
) -> None:
    header = (
        "step,time_s,day,n_hosts,host_id,host_seed,host_stocks,"
        "host_c_cells,host_s_cells,host_r_cells,"
        "host_c_frac,host_s_frac,host_r_frac,"
        "host_stool_gross_cum,host_coprophagy_ingested_cum,host_coprophagy_exported_cum,"
        "cage_stocks,cage_c_cells,cage_s_cells,cage_r_cells,"
        "cage_c_frac,cage_s_frac,cage_r_frac,cage_csr_coexistence,"
        "cage_coprophagy_ingested_cum,cage_coprophagy_exported_cum,"
        "cage_coprophagy_events_cum,cage_ledger_ok\n"
    )

    def _row(
        step: int,
        day: float,
        host_id: int,
        h_csr: tuple[float, float, float],
        c_csr: tuple[float, float, float],
    ) -> str:
        hc, hs, hr = h_csr
        cc, cs, cr = c_csr
        return (
            f"{step},{day * 86400.0:.1f},{day:.4f},3,{host_id},{830600 + host_id},1e8,"
            f"{hc * 1e8:.1f},{hs * 1e8:.1f},{hr * 1e8:.1f},{hc:.6f},{hs:.6f},{hr:.6f},"
            f"5e8,1e7,1e7,3e8,{cc * 3e8:.1f},{cs * 3e8:.1f},{cr * 3e8:.1f},"
            f"{cc:.6f},{cs:.6f},{cr:.6f},1,3e7,3e7,18,1\n"
        )

    # Cage 0: cycles C -> R -> S -> C (3 cage transitions) with completely orthogonal
    # host distributions on days >= 7 -> analytical pairwise JSD = 1.0 bit exactly.
    cage0 = tmp_path / "cage_cyclic_ortho.csv"
    rows0 = [header]
    schedule0 = [
        (0, 0.0, (0.60, 0.20, 0.20), [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0)]),
        (14400, 10.0, (0.20, 0.20, 0.60), [(0.0, 0.0, 1.0), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0)]),
        (57600, 40.0, (0.20, 0.60, 0.20), [(0.0, 1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)]),
        (120960, 84.0, (0.55, 0.25, 0.20), [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0)]),
    ]
    for step, day, c_csr, h_list in schedule0:
        for hid, h_csr in enumerate(h_list):
            rows0.append(_row(step, day, hid, h_csr, c_csr))
    cage0.write_text("".join(rows0), encoding="utf-8")

    # Cage 1: zero rank transitions and identical homogeneous hosts on days >= 7 -> JSD = 0.0 bit.
    cage1 = tmp_path / "cage_homog_static.csv"
    rows1 = [header]
    for step, day in ((0, 0.0), (14400, 10.0), (120960, 84.0)):
        for hid in range(3):
            rows1.append(_row(step, day, hid, (0.30, 0.20, 0.50), (0.30, 0.20, 0.50)))
    cage1.write_text("".join(rows1), encoding="utf-8")

    suite_inputs = _build_synthetic_suite_inputs(tmp_path)
    suite_inputs["pillar4"]["COL-07"] = {
        "cage_timeseries_paths": [str(cage0), str(cage1)],
    }
    report = evaluate_wave_f3_suite(suite_inputs, n_bootstrap=200, seed=109)
    col07 = report["pillar4_longitudinal_and_kin"]["COL-07"]

    assert col07["cage_dom_transitions_per_cage"] == [3, 0]
    assert col07["cage_dom_transitions_mean"] == pytest.approx(1.5)
    assert col07["host_dom_transitions_sum_per_cage"] == [9, 0]
    assert col07["host_dom_transitions_sum_mean"] == pytest.approx(4.5)
    assert col07["mean_pairwise_jsd_7_84d_bits_per_cage"] == pytest.approx([1.0, 0.0], abs=1e-12)
    assert col07["mean_pairwise_jsd_7_84d_bits_mean"] == pytest.approx(0.5, abs=1e-12)


def test_f3c_coupling_sensitivity_and_prelaunch_pellet_halflife_guard(
    tmp_path: Path,
) -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    out_dir = tmp_path / "wave_f3_f3c"
    summary = write_wave_f3_manifests(
        out_dir,
        prov,
        sub_waves=("F3c_global_sensitivity",),
        bio_dt_s=60.0,
        skip_aws=True,
    )
    assert summary["sub_waves"]["F3c_global_sensitivity"]["total_arms"] == 146

    manifest_path = out_dir / "manifest_f3c_global_sensitivity.json"
    prelaunch = validate_f3_prelaunch(
        manifest_path,
        config_root=out_dir,
        require_calibrated=False,
        skip_aws=True,
    )
    assert prelaunch["valid"] is True
    assert prelaunch["total_arms"] == 146

    # Verify the 18 coupling draws stay strictly within declared log-uniform ranges
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    coupling_entries = [
        e for e in manifest["arms"] if e["metadata"].get("regime") == "col07_multihost_coupling"
    ]
    assert len(coupling_entries) == 18
    for entry in coupling_entries:
        cfg = json.loads((out_dir / entry["relative_config_path"]).read_text(encoding="utf-8"))
        l3 = cfg["layer3"]
        assert 0.05 <= l3["coprophagy_transfer_rate_per_day"] <= 1.0
        assert 1.0e6 <= l3["coprophagy_bolus_cells"] <= 3.0e7
        assert 4.0 <= l3["coprophagy_pellet_halflife_h"] <= 24.0

    # Mutating coprophagy_pellet_halflife_h to 0.0 must fail prelaunch validation
    target_entry = coupling_entries[0]
    cfg_path = out_dir / target_entry["relative_config_path"]
    bad_cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    bad_cfg["layer3"]["coprophagy_pellet_halflife_h"] = 0.0
    bad_raw = dumps_strict_json(bad_cfg)
    cfg_path.write_text(bad_raw, encoding="utf-8")
    target_entry["config_sha256"] = hashlib.sha256(bad_raw.encode("utf-8")).hexdigest()
    manifest_path.write_text(dumps_strict_json(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="coprophagy_pellet_halflife_h"):
        validate_f3_prelaunch(
            manifest_path,
            config_root=out_dir,
            require_calibrated=False,
            skip_aws=True,
        )


def test_branch_c_patch_table_v2_configs_t_unit_scale_and_mc_seed(
    tmp_path: Path,
) -> None:
    """Verify Branch C (v2.2.0) keys across F3a, F3b, F3c, F3d and ablation modes."""
    prov = build_calibration_provenance(dry_run_fixture=True)

    f3a_default = build_f3a_primary_heldout_configs(prov, bio_dt_s=60.0)
    f3b_default = build_f3b_null_and_purge_configs(prov, bio_dt_s=60.0)
    assert_no_per_benchmark_overrides(f3a_default)
    assert_demographic_null_parity(f3a_default, f3b_default)

    for arm in f3a_default:
        l3 = arm.config["layer3"]
        assert l3["use_patch_table_v2"] is True
        assert l3["patch_table_v2_stratum_supply_mode"] == "layer2_stratum_defaults"
        assert l3["patch_table_v2_mc_replicate_seed"] == 0
        assert math.isclose(float(l3["patch_table_v2_t_unit_scale"]), 1.0, rel_tol=1e-12)

    # Uniform-regional ablation threads cleanly through manifests and parity checks.
    f3a_uniform = build_f3a_primary_heldout_configs(
        prov,
        bio_dt_s=60.0,
        patch_table_v2_stratum_supply_mode="uniform_regional",
    )
    f3b_uniform = build_f3b_null_and_purge_configs(
        prov,
        bio_dt_s=60.0,
        patch_table_v2_stratum_supply_mode="uniform_regional",
    )
    assert_no_per_benchmark_overrides(f3a_uniform)
    assert_demographic_null_parity(f3a_uniform, f3b_uniform)
    assert all(
        a.config["layer3"]["patch_table_v2_stratum_supply_mode"] == "uniform_regional"
        for a in f3a_uniform
    )

    # Cross-mode mismatch between mechanistic and null must fail closed.
    with pytest.raises(ValueError, match="patch_table_v2_stratum_supply_mode"):
        assert_demographic_null_parity(f3a_default, f3b_uniform)

    # Invalid stratum supply mode must fail closed.
    with pytest.raises(ValueError, match="patch_table_v2_stratum_supply_mode"):
        build_f3a_primary_heldout_configs(
            prov,
            bio_dt_s=60.0,
            patch_table_v2_stratum_supply_mode="invalid_mode",
        )

    # F3c single-host LHS must emit proportional patch_table_v2_t_unit_scale
    # and deterministic non-zero MC replicate seeds shared across paired regimes.
    f3c_arms = build_f3c_global_sensitivity_configs(prov, bio_dt_s=60.0)
    single_host = [
        a for a in f3c_arms if a.metadata.get("sensitivity_subblock") == "single_host_mechanistic"
    ]
    assert len(single_host) > 0
    seeds_by_draw: dict[int, set[int]] = {}
    for arm in single_host:
        l3 = arm.config["layer3"]
        draw_idx = int(arm.metadata["lhs_draw_index"])
        mc_seed = int(l3["patch_table_v2_mc_replicate_seed"])
        assert mc_seed > 0
        seeds_by_draw.setdefault(draw_idx, set()).add(mc_seed)
        expected_scale = float(l3["t_unit_patch_mol_m3"]) / float(prov.t_unit_patch_mol_m3)
        assert math.isclose(
            float(l3["patch_table_v2_t_unit_scale"]),
            expected_scale,
            rel_tol=1e-12,
            abs_tol=1e-15,
        )
    assert all(len(s) == 1 for s in seeds_by_draw.values())
    assert len({next(iter(s)) for s in seeds_by_draw.values()}) == len(seeds_by_draw)

    # Prelaunch validator rejects bad patch_table_v2_t_unit_scale.
    out_dir = tmp_path / "wave_f3_branch_c"
    write_wave_f3_manifests(
        out_dir,
        prov,
        sub_waves=("F3a_primary_heldout",),
        bio_dt_s=60.0,
        skip_aws=True,
        patch_table_v2_stratum_supply_mode="uniform_regional",
    )
    manifest_path = out_dir / "manifest_f3a_primary_heldout.json"
    pre = validate_f3_prelaunch(
        manifest_path,
        config_root=out_dir,
        require_calibrated=False,
        skip_aws=True,
    )
    assert pre["valid"] is True
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["patch_table_v2_stratum_supply_mode"] == "uniform_regional"

    target_entry = manifest["arms"][0]
    cfg_path_arm = out_dir / target_entry["relative_config_path"]
    bad_cfg = json.loads(cfg_path_arm.read_text(encoding="utf-8"))
    bad_cfg["layer3"]["patch_table_v2_t_unit_scale"] = -0.5
    bad_raw = dumps_strict_json(bad_cfg)
    cfg_path_arm.write_text(bad_raw, encoding="utf-8")
    target_entry["config_sha256"] = hashlib.sha256(bad_raw.encode("utf-8")).hexdigest()
    manifest_path.write_text(dumps_strict_json(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="patch_table_v2_t_unit_scale"):
        validate_f3_prelaunch(
            manifest_path,
            config_root=out_dir,
            require_calibrated=False,
            skip_aws=True,
        )


def test_branch_c_pre_v220_archival_image_blocked_at_manifest_and_prelaunch(
    tmp_path: Path,
) -> None:
    """Devin #2: pre-Branch-C archival images cannot mark Branch C manifests launch-ready."""
    patch_v2, t_unit, prophage = _write_calibrated_provenance_fixtures(tmp_path)
    cal_prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=prophage,
        dry_run_fixture=False,
    )
    v213_ecr = _MockEcrClient(tags=["release-v2.1.3-d02a3492"], mutability="IMMUTABLE")
    out_dir = tmp_path / "v213_blocked"
    index = write_wave_f3_manifests(
        out_dir,
        cal_prov,
        sub_waves=("F3a_primary_heldout",),
        image=VALID_ARCHIVAL_IMAGE,
        ecr=v213_ecr,
        skip_aws=False,
    )
    assert index["ready_for_launch"] is False
    blockers = index["sub_waves"]["F3a_primary_heldout"]["launch_blockers"]
    assert any("release-v2.2.0" in b for b in blockers)

    m_path = out_dir / "manifest_f3a_primary_heldout.json"
    with pytest.raises(ValueError, match="ready_for_launch"):
        validate_f3_prelaunch(
            m_path,
            config_root=out_dir,
            require_calibrated=True,
            skip_aws=False,
            ecr_client=v213_ecr,
        )

    # Even if ready_for_launch is tampered to True, prelaunch still rejects pre-v2.2.0 ECR image
    raw = json.loads(m_path.read_text(encoding="utf-8"))
    raw["ready_for_launch"] = True
    m_path.write_text(json.dumps(raw, indent=2), encoding="utf-8")
    with pytest.raises(ValueError, match=r"release-v2\.2\.0"):
        validate_f3_prelaunch(
            m_path,
            config_root=out_dir,
            require_calibrated=True,
            skip_aws=False,
            ecr_client=v213_ecr,
        )


def test_legacy_pre_branch_c_manifests_pass_uniform_absence_and_reject_mixed() -> None:
    """Devin #3: legacy manifests omitting Branch C keys uniformly remain valid; mixed fails."""
    prov = build_calibration_provenance(dry_run_fixture=True)
    arms = build_f3a_primary_heldout_configs(prov)
    mech_arms = [a for a in arms if a.model_variant == "mechanistic_frozen"]
    assert len(mech_arms) >= 2

    # Uniformly strip the two optional Branch C keys -> legacy cohort passes
    for arm in mech_arms:
        arm.config["layer3"].pop("patch_table_v2_stratum_supply_mode", None)
        arm.config["layer3"].pop("patch_table_v2_t_unit_scale", None)
    assert_no_per_benchmark_overrides(mech_arms)

    # Mixed presence across cohort -> must fail closed
    mech_arms[1].config["layer3"]["patch_table_v2_t_unit_scale"] = 1.0
    with pytest.raises(ValueError, match="patch_table_v2_t_unit_scale"):
        assert_no_per_benchmark_overrides(mech_arms)
