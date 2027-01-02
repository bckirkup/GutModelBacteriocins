"""Comprehensive PR-D test suite: Wave F3a-F3c remediation & 220-arm Wave F3d Lysogen Campaign."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT / "experiments"), str(REPO_ROOT / "python")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from wave_f3 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    F3D_HUMAN_ARMS,
    F3D_MURINE_ARMS,
    F3D_PAIRED_SEEDS_PER_CELL,
    F3D_TOST_MARGIN_LOG10,
    F3D_TOTAL_ARMS,
    LEDGER_CONSERVATION_MAX_REL_ERR,
    MAX_ARMS_PER_SUB_WAVE,
    PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    WAVE_F3_CORE_SUB_WAVES,
    WAVE_F3_SUB_WAVES,
    WAVE_F3D_SUB_WAVES,
)
from wave_f3.configs import (
    F3B_COORDINATED_POST_PURGE_F_ECOLI,
    F3B_PURGE_N_REPLICATES,
    F3B_PURGE_SEED_BASE,
    F3D_ALL_CELL_IDS,
    F3D_HUMAN_CELL_ORDER,
    F3D_HUMAN_SEED_BASE,
    F3D_MURINE_CELL_ORDER,
    F3D_MURINE_SEED_BASE,
    LOCKED_F4A_EVALUATION_PATH,
    LOCKED_F4A_EVALUATION_SHA256,
    LOCKED_F4B_HANDOFF_PATH,
    LOCKED_F4B_HANDOFF_SHA256,
    _build_base_layer3_config,
    build_f3b_null_and_purge_configs,
    build_f3b_purge_controls_configs,
    build_f3c_global_sensitivity_configs,
    build_f3d_human_lysogen_configs,
    build_f3d_murine_lysogen_configs,
    resolve_f3d_cell_hazards,
)
from wave_f3.evaluators import (
    F3D_PRESPECIFIED_CONTRASTS,
    _paired_difference_and_tost,
    apply_finite_pick_binomial_lod,
    apply_one_cell_per_sliver_left_censoring,
    assert_pairwise_trajectory_uniqueness,
    evaluate_purge_protocol,
    evaluate_wave_f3_suite,
    evaluate_wave_f3d_lysogen,
    validate_f3_prelaunch,
)
from wave_f3.manifests import (
    _extract_patch_knot_rel_se,
    build_calibration_provenance,
    load_f4a_murine_artifact,
    load_patch_table_v2_provenance,
    load_prophage_artifact,
    write_wave_f3_manifests,
)
from wave_f3.orchestrate import main as orchestrate_main
from wave_f3.sensitivity import build_wave_f3_uncertainty_specs

VALID_ARCHIVAL_IMAGE = (
    "123456789012.dkr.ecr.us-east-1.amazonaws.com/gutibm-solver@"
    "sha256:1111111111111111111111111111111111111111111111111111111111111111"
)


class _MockEcrClient:
    def __init__(self, tags: list[str], mutability: str = "IMMUTABLE") -> None:
        self._tags = tags
        self._mutability = mutability

    def describe_repositories(self, repositoryNames: list[str], **kwargs: Any) -> dict[str, Any]:
        return {
            "repositories": [
                {
                    "repositoryName": repositoryNames[0],
                    "imageTagMutability": self._mutability,
                }
            ]
        }

    def describe_images(self, repositoryName: str, imageIds: list[dict[str, str]], **kwargs: Any) -> dict[str, Any]:
        return {
            "imageDetails": [
                {
                    "repositoryName": repositoryName,
                    "imageDigest": imageIds[0]["imageDigest"],
                    "imageTags": list(self._tags),
                }
            ]
        }


def _write_synthetic_patch_and_t_unit(tmp_path: Path) -> tuple[Path, Path]:
    patch_v2 = {
        "schema_version": "2.0.0",
        "format_version": 4,
        "contract_id": "INTERFACES_V2",
        "colicin_and_prophage_binding": {"per_benchmark_cost_override_prohibited": True},
        "validation_summary": {"validation_passed": True, "all_knots_n_ge_10": True},
        "provenance": {
            "wave_f0_signed_pass": True,
            "ecr_archival_tag": "campaign-wave-f2-abcdef12-20261221",
        },
        "strata": [
            {
                "stratum_id": "cecum",
                "knots": [
                    {
                        "k_micro_per_mm2": {"mean": 1.0e5, "sd": 1.8e4, "n": 10},
                        "mu_gross_per_s": {"mean": 2.0e-4, "sd": 3.0e-5, "n": 10},
                        "shed_rate_per_s": {"mean": 5.0e-5, "sd": 1.0e-5, "n": 10},
                    }
                ],
            }
        ],
    }
    t_unit = {
        "t_unit_recalibration_status": "CALIBRATED_POST_WAVE_F1",
        "gate_passed": True,
        "t_unit_patch_mol_m3": {"median": 2.4e-8, "ci95_low": 2.1e-8, "ci95_high": 2.8e-8},
        "spatial_hetero_overlap": {"median": 1.35, "ci95_low": 1.20, "ci95_high": 1.50},
    }
    p_path = tmp_path / "patch_table_v2.json"
    t_path = tmp_path / "t_unit_artifact.json"
    p_path.write_text(json.dumps(patch_v2, indent=2), encoding="utf-8")
    t_path.write_text(json.dumps(t_unit, indent=2), encoding="utf-8")
    return p_path, t_path


def _build_synthetic_f3d_inputs(
    *,
    n_seeds: int = F3D_PAIRED_SEEDS_PER_CELL,
    seed_offset: int = 0,
) -> dict[str, Any]:
    """Generate a deterministic, realistic synthetic 220-arm F3d evaluation payload."""
    rng = np.random.default_rng(20280501 + seed_offset)
    prov = build_calibration_provenance(dry_run_fixture=True)
    resolved = resolve_f3d_cell_hazards(prov)

    # True mean endpoint log10 lysogen CFU per cell (control ~ 8.0; tiny shielding shift ~ -0.05;
    # strong PRO-04 5x/11x and murine 1pM suppression; CI95 low/high tightly bracket D1 1pM).
    cell_mean_shift = {
        "D1_ctrl_0": 8.00,
        "D1_f4b_1uM_shielded": 7.90,
        "D1_f4b_1pM_unshielded": 7.82,
        "D3_pro04_5x": 7.10,
        "D3_pro04_11x": 5.80,
        "D4_f4b_ci95_low": 7.84,
        "D4_f4b_ci95_high": 7.80,
        "D2_ctrl_0": 8.20,
        "D2_f4a_murine_1uM_shielded": 6.45,
        "D2_f4a_murine_1pM_unshielded": 6.15,
        "D2_human_1pM_comparator": 8.02,
    }

    # Shared per-seed random host effect so paired contrasts have realistic pairing structure
    human_seed_fx = {F3D_HUMAN_SEED_BASE + i: float(rng.normal(0.0, 0.08)) for i in range(n_seeds)}
    murine_seed_fx = {F3D_MURINE_SEED_BASE + i: float(rng.normal(0.0, 0.08)) for i in range(n_seeds)}

    cells: dict[str, list[dict[str, Any]]] = {}
    for cell_id in F3D_ALL_CELL_IDS:
        spec = resolved[cell_id]
        hazard = float(spec["hazard_per_s"])
        is_human = cell_id in F3D_HUMAN_CELL_ORDER
        seed_base = F3D_HUMAN_SEED_BASE if is_human else F3D_MURINE_SEED_BASE
        seed_fx = human_seed_fx if is_human else murine_seed_fx
        base_mean = cell_mean_shift[cell_id]

        arm_rows: list[dict[str, Any]] = []
        for rep in range(n_seeds):
            seed = seed_base + rep
            noise = float(rng.normal(0.0, 0.03))
            endpoint = base_mean + seed_fx[seed] + noise
            # 6-point trajectory with distinct per-seed fluctuations
            traj = [
                round(8.0 + 0.1 * t * (endpoint - 8.0) + float(rng.normal(0.0, 0.015)), 8)
                for t in range(1, 7)
            ]
            lytic_deaths = 0.0 if abs(hazard) <= 1.0e-18 else float(round(1.0e10 * hazard * (1.0 + 0.05 * rep), 2))
            arm_id = f"f3d_{cell_id.lower()}_seed{seed}"
            arm_rows.append(
                {
                    "arm_id": arm_id,
                    "seed": seed,
                    "batch_job_id": f"mock-f3d-job-{cell_id}-{seed}",
                    "batch_status": "SUCCEEDED",
                    "input_sha256": hashlib.sha256(arm_id.encode("utf-8")).hexdigest(),
                    "input_uri": f"s3://mock-inputs/{arm_id}.json",
                    "completion_receipt_valid": True,
                    "completion_receipt_schema": "gutibm_completion_receipt.v1",
                    "hazard_per_s": hazard,
                    "is_lysogen": True,
                    "ledger_conservation_rel_err": 1.0e-14 * (1.0 + 0.1 * rep),
                    "prophage_deaths_routed_to_colicin_bursts": 0,
                    "prophage_lytic_deaths_cum": lytic_deaths,
                    "target_endpoint_log10": endpoint,
                    "trajectory": traj,
                    "sliver_cell_counts": [0.0, 0.4, 1.0, 12.5],
                    "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
                }
            )
        cells[cell_id] = arm_rows

    return {
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "cells": cells,
    }


# ---------------------------------------------------------------------------
# 1. Offline manifest generation, 220-arm chunking (<=150/array) & 368 vs 374
# ---------------------------------------------------------------------------


def test_offline_manifest_generation_608_arms_and_220_arm_f3d_chunking(tmp_path: Path) -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    out_dir = tmp_path / "manifests_dry"
    index = write_wave_f3_manifests(out_dir, prov, skip_aws=True)

    assert tuple(index["sub_waves"].keys()) == WAVE_F3_SUB_WAVES
    expected_counts = {
        "F3a_primary_heldout": 91,
        "F3b_null_and_purge": 131,
        "F3b_purge_controls": 20,
        "F3c_global_sensitivity": 146,
        "F3d_human_lysogen": F3D_HUMAN_ARMS,
        "F3d_murine_lysogen": F3D_MURINE_ARMS,
    }
    assert expected_counts["F3d_human_lysogen"] == 140
    assert expected_counts["F3d_murine_lysogen"] == 80
    assert F3D_TOTAL_ARMS == 220

    for sw, expected_n in expected_counts.items():
        actual_n = index["sub_waves"][sw]["total_arms"]
        assert actual_n == expected_n
        assert actual_n <= MAX_ARMS_PER_SUB_WAVE

    breakdown = index["arm_count_breakdown"]
    assert breakdown["pre_pr_d_core_f3a_f3c_arms"] == 368
    assert breakdown["core_f3a_f3c_arms"] == 388
    assert breakdown["f3d_lysogen_arms"] == 220
    assert breakdown["total_arms"] == 608
    assert index["total_arms"] == 608
    assert "368" in breakdown["arm_count_reconciliation_note"]
    assert "374" in breakdown["arm_count_reconciliation_note"]

    # Every manifest passes offline prelaunch verification
    for sw in WAVE_F3_SUB_WAVES:
        mpath = out_dir / f"manifest_{sw.lower()}.json"
        res = validate_f3_prelaunch(
            mpath, config_root=out_dir, require_calibrated=False, skip_aws=True
        )
        assert res["valid"] is True
        assert res["biosafety_scope_boundaries_verified"] is True


def test_locked_f4b_and_f4a_handoffs_populate_exact_f3d_hazards_and_pass_prelaunch(
    tmp_path: Path,
) -> None:
    f4b_path = REPO_ROOT / LOCKED_F4B_HANDOFF_PATH
    f4a_path = REPO_ROOT / LOCKED_F4A_EVALUATION_PATH
    assert f4b_path.exists(), f"Missing locked F4b handoff at {f4b_path}"
    assert f4a_path.exists(), f"Missing locked F4a artifact at {f4a_path}"

    f4b_loaded = load_prophage_artifact(f4b_path)
    assert f4b_loaded["sha256"] == LOCKED_F4B_HANDOFF_SHA256
    assert f4b_loaded["biosafety_scope_boundaries"] == dict(BIOSAFETY_SCOPE_BOUNDARIES)

    f4a_loaded = load_f4a_murine_artifact(f4a_path)
    assert f4a_loaded["sha256"] == LOCKED_F4A_EVALUATION_SHA256
    assert f4a_loaded["f4a_murine_h_1uM_per_s"] == pytest.approx(2.000e-6, rel=1.0e-3)
    assert f4a_loaded["f4a_murine_h_1pM_per_s"] == pytest.approx(2.166e-6, rel=1.0e-3)

    patch_v2, t_unit = _write_synthetic_patch_and_t_unit(tmp_path)
    prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=f4b_path,
        f4a_artifact_path=f4a_path,
        prophage_artifact_sha256=LOCKED_F4B_HANDOFF_SHA256,
        f4a_artifact_sha256=LOCKED_F4A_EVALUATION_SHA256,
        dry_run_fixture=False,
    )
    resolved = resolve_f3d_cell_hazards(prov)
    assert set(resolved.keys()) == set(F3D_ALL_CELL_IDS)
    assert resolved["D1_ctrl_0"]["hazard_per_s"] == pytest.approx(0.0, abs=1.0e-18)
    assert resolved["D1_f4b_1uM_shielded"]["hazard_per_s"] == pytest.approx(1.20000e-7, rel=1.0e-4)
    assert resolved["D1_f4b_1pM_unshielded"]["hazard_per_s"] == pytest.approx(1.83305e-7, rel=1.0e-4)
    assert resolved["D2_ctrl_0"]["hazard_per_s"] == pytest.approx(0.0, abs=1.0e-18)
    assert resolved["D2_f4a_murine_1uM_shielded"]["hazard_per_s"] == pytest.approx(2.000e-6, rel=1.0e-3)
    assert resolved["D2_f4a_murine_1pM_unshielded"]["hazard_per_s"] == pytest.approx(2.166e-6, rel=1.0e-3)
    assert resolved["D2_human_1pM_comparator"]["hazard_per_s"] == pytest.approx(1.83305e-7, rel=1.0e-4)
    assert resolved["D2_human_1pM_comparator"]["cross_host_scale_ratio_murine_vs_human_1pM"] == pytest.approx(
        11.82, rel=2.0e-2
    )
    assert resolved["D3_pro04_5x"]["hazard_per_s"] == pytest.approx(9.16524e-7, rel=1.0e-4)
    assert resolved["D3_pro04_11x"]["hazard_per_s"] == pytest.approx(2.01635e-6, rel=1.0e-4)
    assert resolved["D4_f4b_ci95_low"]["hazard_per_s"] == pytest.approx(1.72319e-7, rel=1.0e-4)
    assert resolved["D4_f4b_ci95_high"]["hazard_per_s"] == pytest.approx(1.93950e-7, rel=1.0e-4)

    mock_ecr = _MockEcrClient(
        tags=["release-v2.2.0-9131015a", "campaign-wave-f3d-deadbeef-20270101"],
        mutability="IMMUTABLE",
    )
    out_dir = tmp_path / "manifests_cal"
    index = write_wave_f3_manifests(
        out_dir,
        prov,
        image=VALID_ARCHIVAL_IMAGE,
        ecr=mock_ecr,
        skip_aws=False,
    )
    assert index["ready_for_launch"] is True
    assert index["biosafety_scope_boundaries"] == {
        "secondary_amplification_modeled_layer3": False,
        "conjugation_modeled": 0,
        "transduction_modeled": False,
        "orthogonal_kill_switch_required": True,
    }

    for sw in WAVE_F3_SUB_WAVES:
        mpath = out_dir / f"manifest_{sw.lower()}.json"
        res = validate_f3_prelaunch(
            mpath,
            config_root=out_dir,
            require_calibrated=True,
            skip_aws=False,
            ecr_client=mock_ecr,
        )
        assert res["valid"] is True

    # Verify all 220 F3d arm JSONs carry is_lysogen=True on strain_type==1, 4-key biosafety, and F4b/F4a SHAs
    human_arms = build_f3d_human_lysogen_configs(prov)
    murine_arms = build_f3d_murine_lysogen_configs(prov)
    assert len(human_arms) == 140
    assert len(murine_arms) == 80
    for arm in human_arms + murine_arms:
        strains = arm.config["initial_strains"]
        s1 = [s for s in strains if int(s["type"]) == 1]
        others = [s for s in strains if int(s["type"]) != 1]
        assert len(s1) == 1
        assert s1[0]["is_lysogen"] is True
        assert all(s["is_lysogen"] is False for s in others)
        assert arm.config["_prophage_biosafety_scope_boundaries"] == dict(BIOSAFETY_SCOPE_BOUNDARIES)
        hp = arm.config["_prophage_hazard_handoff_provenance"]
        assert hp["f4b_artifact_sha256"] == LOCKED_F4B_HANDOFF_SHA256
        assert hp["f4a_artifact_sha256"] == LOCKED_F4A_EVALUATION_SHA256
        assert hp["secondary_amplification_modeled_layer3"] is False

    # Verify paired seed alignment across all cells within human (D1/D3/D4) and murine (D2) blocks
    for block_arms, expected_cells, seed_base in (
        (human_arms, F3D_HUMAN_CELL_ORDER, F3D_HUMAN_SEED_BASE),
        (murine_arms, F3D_MURINE_CELL_ORDER, F3D_MURINE_SEED_BASE),
    ):
        expected_seeds = list(range(seed_base, seed_base + F3D_PAIRED_SEEDS_PER_CELL))
        by_cell: dict[str, list[int]] = {}
        for arm in block_arms:
            by_cell.setdefault(arm.metadata["f3d_cell_id"], []).append(arm.seed)
        assert set(by_cell.keys()) == set(expected_cells)
        for cid, seeds in by_cell.items():
            assert sorted(seeds) == expected_seeds, f"Cell {cid} paired seeds mismatch"


# ---------------------------------------------------------------------------
# 2. Zero dead prophage knobs in F3c (ADV-050)
# ---------------------------------------------------------------------------


def test_f3c_strips_vacuous_prophage_dead_knob_and_blocks_injection(tmp_path: Path) -> None:
    patch_v2, t_unit = _write_synthetic_patch_and_t_unit(tmp_path)
    f4b_path = REPO_ROOT / LOCKED_F4B_HANDOFF_PATH
    prov = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=f4b_path,
        dry_run_fixture=False,
    )

    specs_default = build_wave_f3_uncertainty_specs(prov)
    assert len(specs_default) == 12
    assert all(s.name != "prophage_inducible_hazard_per_s" for s in specs_default)

    f3c_arms = build_f3c_global_sensitivity_configs(prov)
    assert len(f3c_arms) == 146
    for arm in f3c_arms:
        strains = arm.config["initial_strains"]
        assert all(s["is_lysogen"] is False for s in strains)
        assert "prophage_inducible_hazard_per_s" not in (arm.metadata.get("lhs_parameters") or {})
        assert arm.config["layer3"]["prophage_inducible_hazard_per_s"] == pytest.approx(
            prov.prophage_inducible_hazard_per_s, rel=1.0e-12
        )

    # Direct injection of prophage_inducible_hazard_per_s on non-lysogenic arm fails closed
    with pytest.raises(ValueError, match="dead knob|non-lysogenic"):
        _build_base_layer3_config(
            arm_id="bad_f3c_dead_knob",
            host_preset="human_mri_v2",
            seed=999,
            total_days=30.0,
            provenance=prov,
            bio_dt_s=60.0,
            is_isogenic_csr=False,
            demographic_null=False,
            immigration_enabled=False,
            mutation_enabled=False,
            sensitivity_overrides={"prophage_inducible_hazard_per_s": 1.8e-7},
        )

    # Prelaunch validator also rejects tampered F3c manifest perturbing prophage hazard
    out_dir = tmp_path / "f3c_tamper"
    write_wave_f3_manifests(out_dir, prov, sub_waves=("F3c_global_sensitivity",), skip_aws=True)
    mpath = out_dir / "manifest_f3c_global_sensitivity.json"
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    manifest["arms"][0]["metadata"]["lhs_parameters"]["prophage_inducible_hazard_per_s"] = 1.85e-7
    mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    with pytest.raises(ValueError, match="dead knob"):
        validate_f3_prelaunch(mpath, config_root=out_dir, require_calibrated=False, skip_aws=True)


# ---------------------------------------------------------------------------
# 3. F3b mechanical-only purge negative control (n=20 paired seeds)
# ---------------------------------------------------------------------------


def test_f3b_mechanical_only_purge_control_paired_with_coordinated_flush(tmp_path: Path) -> None:
    prov = build_calibration_provenance(dry_run_fixture=True)
    f3b_arms = build_f3b_null_and_purge_configs(prov)
    ctrl_arms = build_f3b_purge_controls_configs(prov)

    coord_arms = [
        a for a in f3b_arms if a.metadata.get("purge_protocol") == "coordinated_mucosal_flush"
    ]
    lumen_arms = [a for a in f3b_arms if a.metadata.get("purge_protocol") == "lumen_only"]

    assert len(coord_arms) == F3B_PURGE_N_REPLICATES == 20
    assert len(lumen_arms) == F3B_PURGE_N_REPLICATES == 20
    assert len(ctrl_arms) == F3B_PURGE_N_REPLICATES == 20

    expected_seeds = list(range(F3B_PURGE_SEED_BASE, F3B_PURGE_SEED_BASE + 20))
    assert sorted(a.seed for a in coord_arms) == expected_seeds
    assert sorted(a.seed for a in ctrl_arms) == expected_seeds

    for arm in coord_arms:
        assert arm.config["layer3"]["purge"]["protocol"] == "coordinated_mucosal_flush"
        assert arm.config["layer3"]["purge"]["f_ecoli_post_purge"] == pytest.approx(
            F3B_COORDINATED_POST_PURGE_F_ECOLI
        )
    for arm in ctrl_arms:
        assert arm.model_variant == "purge_protocol_control"
        assert arm.config["layer3"]["purge"]["protocol"] == "coordinated_mucosal_flush"
        assert arm.config["layer3"]["purge"]["f_ecoli_post_purge"] == pytest.approx(-1.0, abs=1.0e-12)

    # Evaluator scores mechanical_only_purge_control and computes delta vs coordinated flush
    purge_eval = evaluate_purge_protocol(
        {
            "lumen_only": {"rebound_indicators": [1] * 18 + [0] * 2},
            "coordinated_mucosal_flush": {"rebound_indicators": [1] * 12 + [0] * 8},
            "mechanical_only_purge_control": {
                "rebound_indicators": [1] * 3 + [0] * 17,
                "sliver_cell_counts": [0.0, 0.25, 1.0, 50.0],
            },
        }
    )
    assert purge_eval["mechanical_only_purge_control"]["control_role"] == (
        "mechanical_only_purge_negative_control"
    )
    assert purge_eval["mechanical_only_purge_control"]["eligible_for_exit_gate"] is False
    assert purge_eval["mechanical_only_purge_control"]["one_cell_per_sliver_left_censoring"][
        "n_left_censored"
    ] == 1
    delta = purge_eval["coordinated_vs_mechanical_control"]
    assert delta["rebound_rate_delta_coord_minus_ctrl"] == pytest.approx(0.60 - 0.15)

    # Prelaunch validator fails closed unless mechanical control holds exact retention sentinel -1.0
    out_dir = tmp_path / "purge_ctrl_tamper"
    write_wave_f3_manifests(out_dir, prov, sub_waves=("F3b_purge_controls",), skip_aws=True)
    mpath = out_dir / "manifest_f3b_purge_controls.json"
    for invalid_f_post in (0.02, 0.0, -0.5):
        manifest = json.loads(mpath.read_text(encoding="utf-8"))
        arm0 = manifest["arms"][0]
        cfg_path = out_dir / arm0["relative_config_path"]
        cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
        cfg["layer3"]["purge"]["f_ecoli_post_purge"] = invalid_f_post
        raw = json.dumps(cfg, indent=2, sort_keys=True) + "\n"
        cfg_path.write_text(raw, encoding="utf-8")
        arm0["config_sha256"] = hashlib.sha256(raw.encode("utf-8")).hexdigest()
        mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        with pytest.raises(ValueError, match="f_ecoli_post_purge == -1.0"):
            validate_f3_prelaunch(mpath, config_root=out_dir, require_calibrated=False, skip_aws=True)


# ---------------------------------------------------------------------------
# 4. Pairwise trajectory uniqueness guard & 1%-LOD / 1-cell/sliver operators
# ---------------------------------------------------------------------------


def test_pairwise_output_ties_are_telemetry_until_duplicate_fraction_is_excessive() -> None:
    good = {
        101: [1.0, 2.0, 3.0],
        102: [1.0, 2.0 + 1.0e-9, 3.0],
        103: [1.0 + 5.0e-9, 2.0, 3.0],
    }
    audit = assert_pairwise_trajectory_uniqueness(good, tol=PAIRWISE_TRAJECTORY_UNIQUENESS_TOL)
    assert audit["passed"] is True
    assert audit["n_pairs"] == 3
    assert audit["min_pairwise_max_abs_diff"] > PAIRWISE_TRAJECTORY_UNIQUENESS_TOL

    isolated_tie = {2000 + idx: [float(idx), float(idx) + 0.5] for idx in range(20)}
    isolated_tie[2001] = list(isolated_tie[2000])
    isolated_audit = assert_pairwise_trajectory_uniqueness(
        isolated_tie,
        tol=PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    )
    assert isolated_audit["passed"] is True
    assert isolated_audit["n_tie_pairs"] == 1
    assert isolated_audit["tie_clusters"][0]["size"] == 2

    # A tie cluster involving two of only three replicates is a saturated duplicate
    # fraction and remains fail-closed structural collapse evidence.
    colliding = {
        101: [1.0, 2.0, 3.0],
        102: [1.0, 2.0 + 5.0e-13, 3.0],
        103: [1.5, 2.5, 3.5],
    }
    with pytest.raises(ValueError, match="structural duplicate-output collapse"):
        assert_pairwise_trajectory_uniqueness(colliding, tol=PAIRWISE_TRAJECTORY_UNIQUENESS_TOL)

    with pytest.raises(ValueError, match="structural duplicate-output collapse"):
        evaluate_wave_f3_suite({"seed_trajectories": {"LONG-01": colliding}})


def test_finite_pick_binomial_1pct_lod_and_one_cell_per_sliver_left_censoring() -> None:
    # Analytical binomial detection probability at p=0.01, n_picks=36 is 1 - 0.99**36 ~= 0.3036
    lod_res = apply_finite_pick_binomial_lod(
        [0.01, 0.01, 0.50, 0.002],
        n_picks=36,
        lod_fraction=0.01,
        seed=20280301,
    )
    assert lod_res["analytical_detection_prob"][0] == pytest.approx(1.0 - (0.99 ** 36), rel=1.0e-9)
    assert lod_res["analytical_detection_prob"][2] == pytest.approx(1.0 - (0.50 ** 36), rel=1.0e-9)
    assert 0.0 <= lod_res["observed_detection_wilson"]["ci_low"] <= lod_res["observed_detection_wilson"]["ci_high"] <= 1.0

    # 1-cell/sliver left-censoring distinguishes true 0, sub-threshold (0, 1), and detected >= 1
    sliver_res = apply_one_cell_per_sliver_left_censoring(
        [0.0, 0.15, 0.999, 1.0, 42.0],
        min_cells_per_sliver=1.0,
        sliver_volume_ml=0.05,
    )
    assert sliver_res["n_slivers"] == 5
    assert sliver_res["n_detected"] == 2
    assert sliver_res["n_left_censored"] == 2
    assert sliver_res["n_below_lod"] == 3
    assert sliver_res["observed_counts"] == [0.0, 0.0, 0.0, 1.0, 42.0]
    assert sliver_res["left_censored_mask"] == [False, True, True, False, False]
    assert sliver_res["concentration_lod_cells_per_ml"] == pytest.approx(20.0)

    # Wired into COL-07, LONG-01, and MUC-16S-05 inside evaluate_wave_f3_suite
    suite_report = evaluate_wave_f3_suite(
        {
            "seed_trajectories": {
                "COL-07": {1: [0.2, 0.3], 2: [0.25, 0.31]},
            },
            "pillar2": {
                "MUC-16S-05": {
                    "inner_cells": [1e4, 1.2e4],
                    "outer_cells": [5e5, 6e5],
                    "flora_inner": [1e7, 1e7],
                    "flora_outer": [1e8, 1e8],
                    "sliver_cell_counts": [0.0, 0.5, 2.0],
                }
            },
            "pillar4": {
                "LONG-01": {
                    "persistence_proportions": [0.005, 0.02, 0.15, 0.40],
                    "n_colony_picks": 100,
                    "lod_fraction": 0.01,
                    "sliver_cell_counts": [0.2, 1.5, 10.0],
                },
                "COL-07": {
                    "day84_c_fractions": [0.005, 0.01, 0.25, 0.40, 0.30, 0.18],
                    "n_colony_picks": 36,
                    "day84_csr_cell_counts": [[5, 500, 495], [100, 450, 450]],
                    "sliver_cell_counts": [0.0, 0.8, 1.0, 5.0],
                },
            },
        },
        n_bootstrap=200,
    )
    assert suite_report["trajectory_uniqueness_audit"]["COL-07"]["passed"] is True
    assert suite_report["pillar2_mucus"]["MUC-16S-05"]["one_cell_per_sliver_left_censoring"][
        "n_left_censored"
    ] == 1
    long01 = suite_report["pillar4_longitudinal_and_kin"]["LONG-01"]
    assert long01["finite_pick_binomial_lod"]["n_picks"] == 100
    assert long01["one_cell_per_sliver_left_censoring"]["n_left_censored"] == 1
    col07 = suite_report["pillar4_longitudinal_and_kin"]["COL-07"]
    assert col07["finite_pick_binomial_lod"]["n_picks"] == 36
    assert col07["pellet_multinomial_censoring"]["n_cages"] == 2
    assert col07["one_cell_per_sliver_left_censoring"]["n_left_censored"] == 1


# ---------------------------------------------------------------------------
# 5. Synthetic end-to-end Wave F3d evaluator assertions & CLI smoke test
# ---------------------------------------------------------------------------


def test_wave_f3d_evaluator_end_to_end_220_arms_and_holm_tost() -> None:
    payload = _build_synthetic_f3d_inputs(n_seeds=20)
    report = evaluate_wave_f3d_lysogen(
        payload,
        tost_margin_log10=F3D_TOST_MARGIN_LOG10,
        alpha=0.05,
        require_complete_design=True,
        expected_seeds_per_cell=20,
    )

    assert report["passed"] is True
    assert report["total_arms_evaluated"] == 220
    assert report["n_cells_evaluated"] == 11
    assert report["complete_220_arm_design"] is True
    assert report["biosafety_scope_boundaries"] == dict(BIOSAFETY_SCOPE_BOUNDARIES)
    inv = report["invariants"]
    assert inv["ledger_conservation_ok"] is True
    assert inv["max_ledger_conservation_rel_err"] <= LEDGER_CONSERVATION_MAX_REL_ERR
    assert inv["zero_prophage_deaths_routed_to_colicin_bursts_ok"] is True
    assert inv["prophage_deaths_routed_to_colicin_bursts_total"] == 0
    assert inv["lytic_deaths_nonzero_for_h_gt_0_and_zero_for_h_eq_0_ok"] is True
    assert inv["pairwise_trajectory_uniqueness_ok"] is True

    # All 15 prespecified paired contrasts evaluated with Holm-Bonferroni & TOST (+/-0.398 log10)
    contrasts = report["contrasts"]
    assert report["holm_bonferroni_family_size"] == len(F3D_PRESPECIFIED_CONTRASTS) == 15
    for cid, _, _, _ in F3D_PRESPECIFIED_CONTRASTS:
        c = contrasts[cid]
        assert c["n_pairs"] == 20
        assert c["tost_margin_log10"] == pytest.approx(0.398)
        assert 0.0 <= c["p_paired_t_holm"] <= 1.0
        assert 0.0 <= c["tost_p_holm"] <= 1.0
        assert c["p_paired_t_holm"] >= c["p_two_sided_paired_t"] - 1.0e-12
        assert c["tost_p_holm"] >= c["tost_p_value"] - 1.0e-12

    # Substantive directional/equivalence checks on synthetic ground truth:
    # - D4 CI95 bounds tightly bracket D1 1pM (equivalent within +/- 0.398 log10)
    assert contrasts["D4_ci95_low_vs_D1_1pM"]["equivalent_within_tost_holm"] is True
    assert contrasts["D4_ci95_high_vs_D1_1pM"]["equivalent_within_tost_holm"] is True
    assert contrasts["D4_ci95_high_vs_ci95_low"]["equivalent_within_tost_holm"] is True
    # - D1 1pM vs 1uM shielding shift (~ -0.08 log10) is well inside +/- 0.398 TOST margin
    assert contrasts["D1_1pM_vs_1uM_shielding"]["equivalent_within_tost_holm"] is True
    # - D3 PRO-04 11x bracket (~ -2.2 log10 vs ctrl) is strongly significant and non-equivalent
    assert contrasts["D3_pro04_11x_vs_ctrl_0"]["significant_difference_holm"] is True
    assert contrasts["D3_pro04_11x_vs_ctrl_0"]["equivalent_within_tost_holm"] is False
    # - D2 murine 1pM vs human 1pM comparator (~ -1.87 log10) quantifies cross-host scale gap
    assert contrasts["D2_murine_1pM_vs_human_1pM_scale_gap"]["significant_difference_holm"] is True
    assert contrasts["D2_murine_1pM_vs_human_1pM_scale_gap"]["equivalent_within_tost_holm"] is False


def test_wave_f3d_isolated_absorbing_or_discrete_trajectory_tie_is_telemetry() -> None:
    payload = _build_synthetic_f3d_inputs(n_seeds=20)
    cell = payload["cells"]["D2_ctrl_0"]
    cell[1]["trajectory"] = list(cell[0]["trajectory"])
    report = evaluate_wave_f3d_lysogen(payload)
    uniqueness = report["cell_summaries"]["D2_ctrl_0"]["trajectory_uniqueness"]
    assert report["passed"] is True
    assert uniqueness["passed"] is True
    assert uniqueness["n_tie_pairs"] == 1
    assert uniqueness["tie_clusters"][0]["size"] == 2


def test_wave_f3d_absorbing_zero_endpoint_ties_do_not_count_as_structural_collapse() -> None:
    payload = _build_synthetic_f3d_inputs(n_seeds=20)
    cell = payload["cells"]["D2_f4a_murine_1uM_shielded"]
    absorbing_trajectory = [8.0, 4.0, 1.0, 0.0, 0.0, 0.0]
    for idx in range(8):
        cell[idx]["trajectory"] = list(absorbing_trajectory)
        cell[idx]["target_endpoint_log10"] = 0.0
    report = evaluate_wave_f3d_lysogen(payload)
    uniqueness = report["cell_summaries"]["D2_f4a_murine_1uM_shielded"]["trajectory_uniqueness"]
    assert report["passed"] is True
    assert uniqueness["passed"] is True
    assert uniqueness["n_tie_pairs"] == 28
    assert uniqueness["tie_clusters"][0]["size"] == 8
    assert uniqueness["tie_clusters"][0]["absorbing_boundary_tie_cluster"] is True
    assert uniqueness["structural_duplicate_fraction_exceeded"] is False


def _collapse_first_six_d2_control_trajectories(payload: dict[str, Any]) -> None:
    reference = list(payload["cells"]["D2_ctrl_0"][0]["trajectory"])
    for idx in range(1, 6):
        payload["cells"]["D2_ctrl_0"][idx]["trajectory"] = list(reference)


@pytest.mark.parametrize(
    "mutation_name,mutator,match_regex",
    [
        (
            "ledger_conservation_exceeds_1e-12",
            lambda p: p["cells"]["D1_f4b_1pM_unshielded"][0].__setitem__(
                "ledger_conservation_rel_err", 2.0e-12
            ),
            "ChainLedger conservation",
        ),
        (
            "nonzero_colicin_burst_routing",
            lambda p: p["cells"]["D1_f4b_1pM_unshielded"][0].__setitem__(
                "prophage_deaths_routed_to_colicin_bursts", 1
            ),
            "colicin bursts must be 0",
        ),
        (
            "zero_lytic_deaths_for_positive_hazard",
            lambda p: p["cells"]["D1_f4b_1pM_unshielded"][0].__setitem__(
                "prophage_lytic_deaths_cum", 0.0
            ),
            "prophage_lytic_deaths_cum > 0",
        ),
        (
            "nonzero_lytic_deaths_for_zero_hazard",
            lambda p: p["cells"]["D1_ctrl_0"][0].__setitem__("prophage_lytic_deaths_cum", 5.0),
            "prophage_lytic_deaths_cum == 0",
        ),
        (
            "is_lysogen_false",
            lambda p: p["cells"]["D2_f4a_murine_1pM_unshielded"][0].__setitem__("is_lysogen", False),
            "is_lysogen=True",
        ),
        (
            "saturated_seed_trajectory_collapse",
            _collapse_first_six_d2_control_trajectories,
            "structural duplicate-output collapse",
        ),
        (
            "biosafety_secondary_amp_true",
            lambda p: p["biosafety_scope_boundaries"].__setitem__(
                "secondary_amplification_modeled_layer3", True
            ),
            "biosafety_scope_boundaries",
        ),
        (
            "mismatched_paired_seeds",
            lambda p: p["cells"]["D1_f4b_1uM_shielded"][0].__setitem__("seed", 999999),
            "paired seed mismatch",
        ),
    ],
)
def test_wave_f3d_evaluator_fail_closed_invariants(
    mutation_name: str,
    mutator: Any,
    match_regex: str,
) -> None:
    payload = _build_synthetic_f3d_inputs(n_seeds=20)
    mutator(payload)
    with pytest.raises(ValueError, match=match_regex):
        evaluate_wave_f3d_lysogen(payload, require_complete_design=True, expected_seeds_per_cell=20)


def test_orchestrate_cli_generate_and_evaluate_f3d_smoke(tmp_path: Path) -> None:
    out_dir = tmp_path / "cli_manifests"
    rc_gen = orchestrate_main(
        [
            "generate-manifests",
            "--output-dir",
            str(out_dir),
            "--dry-run-fixture",
            "--skip-aws",
        ]
    )
    assert rc_gen == 0
    idx = json.loads((out_dir / "wave_f3_index.json").read_text(encoding="utf-8"))
    assert idx["total_arms"] == 608
    assert set(WAVE_F3D_SUB_WAVES).issubset(idx["sub_waves"].keys())
    assert set(WAVE_F3_CORE_SUB_WAVES).issubset(idx["sub_waves"].keys())

    f3d_in = tmp_path / "f3d_inputs.json"
    f3d_out = tmp_path / "f3d_eval.json"
    f3d_in.write_text(json.dumps(_build_synthetic_f3d_inputs(n_seeds=20)), encoding="utf-8")
    rc_eval = orchestrate_main(
        [
            "evaluate-f3d",
            "--f3d-inputs",
            str(f3d_in),
            "--output",
            str(f3d_out),
            "--require-complete-design",
            "--expected-seeds-per-cell",
            "20",
        ]
    )
    assert rc_eval == 0
    eval_report = json.loads(f3d_out.read_text(encoding="utf-8"))
    assert eval_report["passed"] is True
    assert eval_report["total_arms_evaluated"] == 220


# ---------------------------------------------------------------------------
# 6. Regression & unit tests for PR #668 review findings
# ---------------------------------------------------------------------------


def test_wave_f3d_complete_design_fails_on_22_records_and_conflicting_replicates(
    tmp_path: Path,
) -> None:
    payload_22 = _build_synthetic_f3d_inputs(n_seeds=2)
    report_22 = evaluate_wave_f3d_lysogen(payload_22, require_complete_design=True)
    assert report_22["total_arms_evaluated"] == 22
    assert report_22["n_cells_evaluated"] == 11
    assert report_22["complete_220_arm_design"] is False
    assert report_22["passed"] is False
    assert report_22["invariants"]["exact_11_cell_roster_ok"] is True
    assert report_22["invariants"]["exact_prescribed_20_seed_sets_ok"] is False

    f3d_22_in = tmp_path / "f3d_22_inputs.json"
    f3d_22_out = tmp_path / "f3d_22_eval.json"
    f3d_22_in.write_text(json.dumps(payload_22), encoding="utf-8")
    rc_22 = orchestrate_main(
        [
            "evaluate-f3d",
            "--f3d-inputs",
            str(f3d_22_in),
            "--output",
            str(f3d_22_out),
            "--require-complete-design",
        ]
    )
    assert rc_22 != 0
    saved_22 = json.loads(f3d_22_out.read_text(encoding="utf-8"))
    assert saved_22["passed"] is False
    assert saved_22["complete_220_arm_design"] is False

    # Conflicting replicate expectation in complete mode fails closed in API and CLI
    with pytest.raises(ValueError, match="conflicts"):
        evaluate_wave_f3d_lysogen(
            payload_22,
            require_complete_design=True,
            expected_seeds_per_cell=2,
        )
    with pytest.raises(ValueError, match="conflicts"):
        orchestrate_main(
            [
                "evaluate-f3d",
                "--f3d-inputs",
                str(f3d_22_in),
                "--require-complete-design",
                "--expected-replicates-per-cell",
                "2",
            ]
        )

    # Non-prescribed 20-seed set (shifted seeds) fails complete-design verification
    payload_shifted = _build_synthetic_f3d_inputs(n_seeds=20)
    for records in payload_shifted["cells"].values():
        for rec in records:
            rec["seed"] = int(rec["seed"]) + 10000
    report_shifted = evaluate_wave_f3d_lysogen(payload_shifted, require_complete_design=True)
    assert report_shifted["total_arms_evaluated"] == 220
    assert report_shifted["complete_220_arm_design"] is False
    assert report_shifted["passed"] is False

    # Extra unexpected cell beyond the 11-cell roster fails complete-design verification
    payload_extra = _build_synthetic_f3d_inputs(n_seeds=20)
    extra_rows: list[dict[str, Any]] = []
    for idx, source in enumerate(payload_extra["cells"]["D1_ctrl_0"][:2]):
        row = dict(source)
        row["arm_id"] = f"f3d_d9_extra_seed{idx}"
        row["batch_job_id"] = f"mock-f3d-job-D9-{idx}"
        row["input_sha256"] = hashlib.sha256(row["arm_id"].encode("utf-8")).hexdigest()
        row["input_uri"] = f"s3://mock-inputs/{row['arm_id']}.json"
        extra_rows.append(row)
    payload_extra["cells"]["D9_unexpected_extra_cell"] = extra_rows
    report_extra = evaluate_wave_f3d_lysogen(payload_extra, require_complete_design=True)
    assert report_extra["complete_220_arm_design"] is False
    assert report_extra["passed"] is False
    assert report_extra["invariants"]["exact_11_cell_roster_ok"] is False


def test_paired_difference_and_tost_wilcoxon_constant_nonzero_and_zero() -> None:
    res_const = _paired_difference_and_tost(
        {1: 2.0, 2: 3.0},
        {1: 1.0, 2: 2.0},
        label="const_nonzero",
    )
    assert res_const["se_diff_log10"] == pytest.approx(0.0, abs=1.0e-15)
    assert res_const["p_two_sided_wilcoxon"] == pytest.approx(0.5, abs=1.0e-12)

    res_zero = _paired_difference_and_tost(
        {1: 2.0, 2: 3.0},
        {1: 2.0, 2: 3.0},
        label="all_zero",
    )
    assert res_zero["p_two_sided_wilcoxon"] == pytest.approx(1.0, abs=1.0e-12)
    assert res_zero["p_two_sided_paired_t"] == pytest.approx(1.0, abs=1.0e-12)


def test_build_calibration_provenance_validates_default_f4a_and_f4b_sha256_pins(
    tmp_path: Path,
) -> None:
    patch_v2, t_unit = _write_synthetic_patch_and_t_unit(tmp_path)
    f4b_path = REPO_ROOT / LOCKED_F4B_HANDOFF_PATH

    # Default F4a source (f4a_artifact_path=None) must still validate caller-supplied F4a SHA-256 pin
    with pytest.raises(ValueError, match="F4a artifact SHA-256"):
        build_calibration_provenance(
            patch_table_v2_path=patch_v2,
            t_unit_artifact_path=t_unit,
            prophage_artifact_path=f4b_path,
            prophage_artifact_sha256=LOCKED_F4B_HANDOFF_SHA256,
            f4a_artifact_sha256="f" * 64,
            dry_run_fixture=False,
        )

    # Matching default F4a pin + f4b_artifact_sha256 alias succeeds
    prov_ok = build_calibration_provenance(
        patch_table_v2_path=patch_v2,
        t_unit_artifact_path=t_unit,
        prophage_artifact_path=f4b_path,
        f4b_artifact_sha256=LOCKED_F4B_HANDOFF_SHA256,
        f4a_artifact_sha256=LOCKED_F4A_EVALUATION_SHA256,
        dry_run_fixture=False,
    )
    assert prov_ok.f4a_artifact_sha256 == LOCKED_F4A_EVALUATION_SHA256
    assert prov_ok.prophage_artifact_sha256 == LOCKED_F4B_HANDOFF_SHA256

    # Mismatched f4b_artifact_sha256 pin fails closed
    with pytest.raises(ValueError, match="Prophage/F4b artifact SHA-256"):
        build_calibration_provenance(
            patch_table_v2_path=patch_v2,
            t_unit_artifact_path=t_unit,
            prophage_artifact_path=f4b_path,
            f4b_artifact_sha256="e" * 64,
            dry_run_fixture=False,
        )

    # Dry-run fixture mode also rejects mismatched F4a / F4b pins instead of ignoring them
    with pytest.raises(ValueError, match="F4a artifact SHA-256"):
        build_calibration_provenance(
            dry_run_fixture=True,
            f4a_artifact_sha256="a" * 64,
        )
    with pytest.raises(ValueError, match="Prophage/F4b artifact SHA-256"):
        build_calibration_provenance(
            dry_run_fixture=True,
            f4b_artifact_sha256="b" * 64,
        )


def test_wave_f3d_missing_biosafety_scope_boundaries_marked_unverified(tmp_path: Path) -> None:
    payload = _build_synthetic_f3d_inputs(n_seeds=20)
    payload.pop("biosafety_scope_boundaries", None)
    for records in payload["cells"].values():
        for rec in records:
            rec.pop("biosafety_scope_boundaries", None)

    report = evaluate_wave_f3d_lysogen(payload, require_complete_design=True)
    assert report["complete_220_arm_design"] is True
    assert report["biosafety_scope_boundaries"] is None
    assert report["invariants"]["biosafety_scope_boundaries_ok"] is False
    assert report["invariants"]["biosafety_scope_boundaries_status"] == "unverified_missing"
    assert report["passed"] is False

    f3d_in = tmp_path / "f3d_no_biosafety.json"
    f3d_in.write_text(json.dumps(payload), encoding="utf-8")
    rc = orchestrate_main(
        [
            "evaluate-f3d",
            "--f3d-inputs",
            str(f3d_in),
            "--require-complete-design",
        ]
    )
    assert rc != 0

    # Partial arm-level coverage (only 1 arm out of 220) remains unverified
    payload["cells"]["D1_ctrl_0"][0]["biosafety_scope_boundaries"] = dict(
        BIOSAFETY_SCOPE_BOUNDARIES
    )
    report_partial = evaluate_wave_f3d_lysogen(payload, require_complete_design=True)
    assert report_partial["invariants"]["biosafety_scope_boundaries_ok"] is False
    assert report_partial["passed"] is False


def test_load_promoted_locked_patch_table_accepts_emergent_zero_shed_rate() -> None:
    """Promoted PatchTableV2 under WashoutTrapMode::EMERGENT has 0.0 +/- 0.0 shed_rate_per_s."""
    locked_path = REPO_ROOT / "data" / "patch_table_v2_locked.json"
    provenance = load_patch_table_v2_provenance(locked_path)
    assert provenance["format_version"] == 4
    assert provenance["validation_passed"] is True
    assert provenance["selftest_table"] is False
    rel_se = provenance["knot_rel_se"]
    assert math.isclose(rel_se["shed_rate_per_s"], 0.0, abs_tol=1e-18)
    assert rel_se["k_micro_per_mm2"] > 0.0
    assert rel_se["mu_gross_per_s"] > 0.0


def test_extract_patch_knot_rel_se_rejects_malformed_zero_stats() -> None:
    """Zero mean is accepted only for shed_rate_per_s when sd is also 0.0."""
    base_knot = {
        "k_micro_per_mm2": {"mean": 100.0, "sd": 5.0, "n": 10},
        "mu_gross_per_s": {"mean": 1.0e-4, "sd": 5.0e-6, "n": 10},
        "shed_rate_per_s": {"mean": 0.0, "sd": 0.0, "n": 10},
    }
    rel_se = _extract_patch_knot_rel_se({"strata": [{"knots": [base_knot]}]})
    assert math.isclose(rel_se["shed_rate_per_s"], 0.0, abs_tol=1e-18)

    bad_shed_sd = {
        **base_knot,
        "shed_rate_per_s": {"mean": 0.0, "sd": 1.0e-5, "n": 10},
    }
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [bad_shed_sd]}]})

    bad_shed_neg = {
        **base_knot,
        "shed_rate_per_s": {"mean": -1.0e-5, "sd": 0.0, "n": 10},
    }
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [bad_shed_neg]}]})

    bad_k_zero = {
        **base_knot,
        "k_micro_per_mm2": {"mean": 0.0, "sd": 0.0, "n": 10},
    }
    with pytest.raises(ValueError, match="k_micro_per_mm2"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [bad_k_zero]}]})

    bad_nan_sd = {
        **base_knot,
        "k_micro_per_mm2": {"mean": 100.0, "sd": float("nan"), "n": 10},
    }
    with pytest.raises(ValueError, match="k_micro_per_mm2"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [bad_nan_sd]}]})

    # Positive near-zero shedding rate must compute real relative SE, not zero
    tiny_pos_shed = {
        **base_knot,
        "shed_rate_per_s": {"mean": 1.0e-19, "sd": 1.0e-19, "n": 10},
    }
    rel_se_tiny = _extract_patch_knot_rel_se({"strata": [{"knots": [tiny_pos_shed]}]})
    assert math.isclose(rel_se_tiny["shed_rate_per_s"], 1.0 / math.sqrt(10.0), rel_tol=1e-12)

    # Tiny negative mean and tiny positive SD at exact zero mean must both be rejected
    tiny_neg_shed = {
        **base_knot,
        "shed_rate_per_s": {"mean": -1.0e-19, "sd": 0.0, "n": 10},
    }
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [tiny_neg_shed]}]})

    tiny_pos_sd_zero_mean = {
        **base_knot,
        "shed_rate_per_s": {"mean": 0.0, "sd": 1.0e-19, "n": 10},
    }
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [tiny_pos_sd_zero_mean]}]})

    # Missing mean or missing sd keys must be rejected explicitly
    missing_mean = {**base_knot, "shed_rate_per_s": {"sd": 0.0, "n": 10}}
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [missing_mean]}]})

    missing_sd = {**base_knot, "shed_rate_per_s": {"mean": 0.0, "n": 10}}
    with pytest.raises(ValueError, match="shed_rate_per_s"):
        _extract_patch_knot_rel_se({"strata": [{"knots": [missing_sd]}]})
