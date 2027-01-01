"""Unit and CLI tests for the Cycle 8 Wave F2 harness (experiments/wave_f2/)."""

from __future__ import annotations

import builtins
import copy
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from wave_f2 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    CANONICAL_OXYGEN_PRESET_HASH,
    MAX_ARMS_PER_SUB_WAVE,
    POST_WAVE_F1_CALIBRATED_STATUS,
    SCHEMA_V2_CALIBRATED_STATUS,
    WAVE_F2_SUB_WAVES,
    WAVE_F2A_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)
from wave_f2.configs import (
    assert_strict_cpp_config_keys,
    build_f2a_adaptive_escalation_batches,
    build_wave_f2_sub_wave,
    load_post_wave_f1_t_unit_patch,
    load_ptv2_campaign_module,
)
from wave_f2.evaluators import (
    evaluate_f2a_patch_table,
    evaluate_f2b_spat_microscopy,
    evaluate_f2c_b4_v2,
    validate_f2_prelaunch,
)
from wave_f2.manifests import (
    assert_no_quarantined_constants,
    build_sub_wave_manifest,
    dumps_strict_json,
    write_adaptive_escalation_manifests,
    write_wave_f2_manifests,
)
from wave_f2.orchestrate import main as wave_f2_main
from wave_f2.patch_table_gate import (
    assemble_and_validate_patch_table_v2,
    validate_patch_table_v2_locked,
)

from gut_ibm_tools.forward_ops.lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    PATCH_TYPE_EXPOSED_DISTAL,
    PATCH_TYPE_EXPOSED_PROXIMAL,
    STRATUM_INNER,
    STRATUM_OUTER,
    write_layer2_lean_snapshot,
)

CANONICAL_IMAGE = (
    "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
    "@sha256:" + "a" * 64
)


class _FakeECRClient:
    """Minimal mock AWS ECR client for archival-tag guard tests."""

    def __init__(self, tags: list[str]) -> None:
        self._tags = list(tags)

    def describe_images(
        self,
        *,
        repositoryName: str,
        imageIds: list[dict[str, str]],
        **_kwargs: Any,
    ) -> dict[str, Any]:
        return {
            "imageDetails": [
                {
                    "repositoryName": repositoryName,
                    "imageDigest": imageIds[0]["imageDigest"],
                    "imageTags": list(self._tags),
                }
            ]
        }


def _write_post_wave_f1_artifact(
    tmp_path: Path,
    *,
    value: float = 2.45e-9,
    status: str = POST_WAVE_F1_CALIBRATED_STATUS,
    gate_passed: bool = True,
    nested: bool = True,
) -> Path:
    path = tmp_path / "t_unit_patch_post_wave_f1.json"
    t_val: Any = (
        {"median": value, "ci95_low": value * 0.85, "ci95_high": value * 1.15, "ci95_ratio": 1.35}
        if nested
        else value
    )
    payload = {
        "schema_version": "wave_f1_t_unit_patch_refit.v1",
        "t_unit_recalibration_status": status,
        "gate_passed": gate_passed,
        "t_unit_patch_mol_m3": t_val,
        "btub_log_rmse": 0.08,
    }
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def _calibration_summary_fields() -> dict[str, object]:
    return {
        "termination_cause": "horizon_reached",
        "termination_time_h": 96.0,
        "gate_window_h": [86.0, 92.0],
        "species_table_present": True,
        "oxygen_species_present": True,
        "oxygen_grid_present": True,
        "terminal_o2_negative_cells": 0,
        "o2_delivery_infeasible_cumulative": 0.0,
        "strict_zero_clip_violation": False,
        "motility_swim_speed_m_per_s": 0.776e-6,
        "motility_surface_sensing_enabled": False,
    }


def _make_clean_locked_table() -> dict[str, Any]:
    mod = load_ptv2_campaign_module()
    return mod.build_synthetic_reference_table(
        git_sha="f301ab4f",
        t_unit_patch_mol_m3=2.45e-9,
        t_unit_recalibration_status=SCHEMA_V2_CALIBRATED_STATUS,
        ecr_archival_tag="campaign-cycle8-f2-f301ab4f-20261221",
    )


def _make_coupled_takeover_records(
    n: int = 10,
    *,
    takeover_seed: int | None = None,
    patch_table_sha256: str | None = None,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for idx in range(n):
        seed = 20264001 + idx
        is_bad = takeover_seed is not None and seed == takeover_seed
        row: dict[str, Any] = {
            "seed": seed,
            "supercritical_takeover": is_bad,
            "mucosal_collapse": False,
            "lumen_log10_cfu_ml": 8.1 if is_bad else 6.2,
            "mucosa_frac_of_1e8": 0.08 if is_bad else 0.012,
            "terminal_mucosa_frac_of_1e8": 0.08 if is_bad else 0.012,
            "terminal_raw_focal_mucosa_cells": 1920.0 if is_bad else 288.0,
        }
        if patch_table_sha256 is not None:
            row["patch_table_sha256"] = patch_table_sha256
        rows.append(row)
    return rows


def _make_synthetic_lean_snapshot(
    path: Path,
    *,
    seed: int,
    n_inner: int,
    n_outer: int,
    inner_z_min: float,
    inner_z_max: float,
    lattice_nx: int,
    lattice_ny: int,
    clustered: bool,
) -> Path:
    rng = np.random.default_rng(seed)
    total = n_inner + n_outer
    agents = np.zeros(total, dtype=AGENT_RECORD_DTYPE)
    for i in range(total):
        is_outer = i >= n_inner
        agents[i]["patch_id"] = i % (lattice_nx * lattice_ny)
        agents[i]["patch_type"] = PATCH_TYPE_EXPOSED_DISTAL if inner_z_min >= 50.0 else PATCH_TYPE_EXPOSED_PROXIMAL
        agents[i]["stratum_id"] = STRATUM_OUTER if is_outer else STRATUM_INNER
        agents[i]["strain_id"] = 1
        agents[i]["state_flags"] = 0
        agents[i]["lineage_id"] = i + 1
        agents[i]["x_um"] = float(rng.uniform(2.0, 58.0))
        agents[i]["y_um"] = float(rng.uniform(2.0, 58.0))
        agents[i]["z_um"] = (
            float(rng.uniform(102.0, 148.0))
            if is_outer
            else float(rng.uniform(inner_z_min, inner_z_max))
        )
        agents[i]["mu_realized_per_s"] = 3.5e-4 if is_outer else 1.5e-4
        agents[i]["mass_fg"] = 300.0

    lattice = np.zeros(lattice_nx * lattice_ny, dtype=LATTICE_PATCH_DTYPE)
    idx = 0
    for ix in range(lattice_nx):
        for iy in range(lattice_ny):
            lattice[idx]["patch_id"] = idx
            lattice[idx]["ix"] = ix
            lattice[idx]["iy"] = iy
            lattice[idx]["patch_type"] = PATCH_TYPE_EXPOSED_PROXIMAL
            if clustered:
                occupied = ix < (lattice_nx // 2)
            else:
                occupied = ((ix + iy) % 2) == 0
            lattice[idx]["n_outer_c"] = 12 if occupied else 0
            idx += 1

    return write_layer2_lean_snapshot(
        path,
        agents,
        lattice,
        step_idx=24,
        time_s=86400.0,
        metadata={"grid_nx": lattice_nx, "grid_ny": lattice_ny},
    )


def test_bounded_sub_waves_partition_and_arm_counts(tmp_path: Path) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)
    injection = load_post_wave_f1_t_unit_patch(t_path)

    expected_counts = {
        "F2a_knots_anoxic": 150,
        "F2a_knots_healthy_dtn": 150,
        "F2a_knots_antibiotic_dtn": 150,
        "F2a_knots_inflamed_dtn": 150,
        "F2a_knots_val_colicin": 130,
        "F2b_spat_microscopy": 60,
        "F2c_b4_v2_paired": 40,
    }
    assert set(WAVE_F2_SUB_WAVES) == set(expected_counts)

    total = 0
    for sub_wave, expected in expected_counts.items():
        arms = build_wave_f2_sub_wave(sub_wave, t_unit_injection=injection)
        assert len(arms) == expected
        assert len(arms) <= MAX_ARMS_PER_SUB_WAVE
        total += len(arms)
    assert total == 830

    # F2a Layer-1 calibration outputs must contain the terminal oxygen grid
    # evidence required by the amended closure reducer, without carrying the
    # default agent/lineage/genome output trail through a 96 h campaign.
    f2a_healthy = build_wave_f2_sub_wave("F2a_knots_healthy_dtn", t_unit_injection=injection)
    for arm in f2a_healthy:
        assert arm.config["hdf5.schedule.summary"] == 60
        assert arm.config["hdf5.schedule.grid"] == 5760
        assert arm.config["hdf5.schedule.grid_species"] == ["oxygen"]
        assert arm.config["hdf5.schedule.agents"] == 0
        assert arm.config["hdf5.schedule.lineage"] == 0
        assert arm.config["hdf5.schedule.genome"] == 0
        assert arm.config["hdf5.schedule.provenance"] == 0

    # Verify F2a_knots_val_colicin contains 40 held-out midpoints + 90 colicin arms
    mod = load_ptv2_campaign_module()
    val_col_arms = build_wave_f2_sub_wave("F2a_knots_val_colicin", t_unit_injection=injection)
    val_arms = [a for a in val_col_arms if a.block == mod.BLOCK_VALIDATION]
    col_arms = [a for a in val_col_arms if a.block == mod.BLOCK_COLICIN]
    assert len(val_arms) == 40
    assert len(col_arms) == 90
    assert {round(a.metadata["supply_mult"], 2) for a in val_arms} == {0.35, 0.71, 1.41, 2.83}
    assert all(
        a.config["_wave_f2_metadata"]["t_unit_patch_mol_m3"] == pytest.approx(2.45e-9)
        for a in col_arms
    )

    # Colicin-kernel arms carry the full SPD010_SURF0 successor contract,
    # identical to the demographic arms: the kernel joins the same Schema v2
    # world as the knots it sits beside (user-approved physics-fork resolution).
    for arm in col_arms:
        assert arm.config["mucosal_adhesion.enabled"] is True
        assert arm.config["motility.enabled"] is True
        assert arm.config["motility.swim_speed"] == pytest.approx(0.776e-6)
        assert arm.config["space_limited_growth.enabled"] is True
        assert arm.config["space_limited_growth.arrest_areal_fraction"] == pytest.approx(0.045)
        assert arm.config["_wave_f2_metadata"]["c_site"] > 0.0
        assert arm.config["_wave_f2_metadata"]["theta_arrest"] == pytest.approx(0.045)

    # Verify F2c paired structure: 20 producer + 20 clean kill_null arms.
    # The pure-tabulated kill-null ablates only the reduced Layer-2 colicin
    # kernel while leaving both initial strain definitions unchanged.
    f2c_arms = build_wave_f2_sub_wave(WAVE_F2C_SUB_WAVE, t_unit_injection=injection)
    prods = [a for a in f2c_arms if a.treatment == "cole2_producer"]
    nulls = [a for a in f2c_arms if a.treatment == "kill_null"]
    assert len(prods) == 20
    assert len(nulls) == 20
    assert {a.seed for a in prods} == {a.seed for a in nulls}
    assert all(
        a.config["initial_strains"] == prods[0].config["initial_strains"]
        for a in f2c_arms
    )
    forbidden_dead_keys = {
        "qssa.drift_envelope_policy",
        "qssa.fmm_near_cutoff",
        "b12.initial_conc",
        "receptor.btuB_competitor_conc",
        "receptor.btub_competitor_conc",
        "oxygen.preset",
        "kill_rate_colicin",
    }
    for arm in f2c_arms:
        assert forbidden_dead_keys.isdisjoint(arm.config)
        assert not any(k.startswith("metabolism.") for k in arm.config)
        assert "audit" not in arm.config["layer2"]
    for arm in nulls:
        assert "receptors" not in arm.config["initial_strains"][1]
        assert arm.config["layer2"]["colicin_enabled"] is False
        assert arm.metadata["clean_kill_null_method"] == (
            "layer2_colicin_disabled_btub_expression_preserved_pure_tabulated"
        )
        assert (
            arm.config["_wave_f2_layer2_spec"]["microcolony_coupling_mode"]
            == "sparse_microcolony_occupancy"
        )
        assert arm.config["layer2"]["t_unit_patch_mol_m3"] == pytest.approx(2.45e-9)
    assert all(arm.config["layer2"]["colicin_enabled"] is True for arm in prods)


def test_t_unit_patch_post_wave_f1_strict_injection(tmp_path: Path) -> None:
    # Compact scalar artifact also accepted when CALIBRATED_POST_WAVE_F1 + gate_passed=True
    scalar_path = _write_post_wave_f1_artifact(tmp_path, value=1.8e-9, nested=False)
    inj = load_post_wave_f1_t_unit_patch(scalar_path)
    assert inj.value_mol_m3 == pytest.approx(1.8e-9)
    assert inj.source_status == POST_WAVE_F1_CALIBRATED_STATUS
    assert inj.schema_v2_status == SCHEMA_V2_CALIBRATED_STATUS

    # Reject missing injection for colicin & B4 v2 sub-waves
    with pytest.raises(ValueError, match="post-Wave-F1"):
        build_wave_f2_sub_wave("F2a_knots_val_colicin", t_unit_injection=None)
    with pytest.raises(ValueError, match="post-Wave-F1"):
        build_wave_f2_sub_wave(WAVE_F2C_SUB_WAVE, t_unit_injection=None)

    # Reject uncalibrated status or failed gate
    bad_status = _write_post_wave_f1_artifact(tmp_path, status="PENDING_POST_TRACK_D_RECALIBRATION")
    with pytest.raises(ValueError, match="CALIBRATED_POST_WAVE_F1"):
        load_post_wave_f1_t_unit_patch(bad_status)

    bad_gate = _write_post_wave_f1_artifact(tmp_path, gate_passed=False)
    with pytest.raises(ValueError, match="gate_passed"):
        load_post_wave_f1_t_unit_patch(bad_gate)


def test_t_unit_patch_schema_status_injection_form(tmp_path: Path) -> None:
    # Locked-table injection form: carries the Schema v2 status directly, with
    # the Wave-F1 lineage disclosed in the separate provenance key.
    schema_form = tmp_path / "t_unit_schema_form.json"
    schema_form.write_text(
        json.dumps(
            {
                "schema": "wave_f2_t_unit_injection_v1",
                "t_unit_patch_mol_m3": 1.437e-8,
                "t_unit_recalibration_status": SCHEMA_V2_CALIBRATED_STATUS,
                "t_unit_wave_f1_source_status": POST_WAVE_F1_CALIBRATED_STATUS,
            }
        )
    )
    inj = load_post_wave_f1_t_unit_patch(schema_form)
    assert inj.value_mol_m3 == pytest.approx(1.437e-8)
    assert inj.schema_v2_status == SCHEMA_V2_CALIBRATED_STATUS
    # Manifest prelaunch validation keys on the Wave-F1 lineage status.
    assert inj.source_status == POST_WAVE_F1_CALIBRATED_STATUS

    # Schema status without the disclosed Wave-F1 lineage is rejected fail-closed.
    no_lineage = tmp_path / "t_unit_no_lineage.json"
    no_lineage.write_text(
        json.dumps(
            {
                "t_unit_patch_mol_m3": 1.437e-8,
                "t_unit_recalibration_status": SCHEMA_V2_CALIBRATED_STATUS,
            }
        )
    )
    with pytest.raises(ValueError, match="t_unit_wave_f1_source_status"):
        load_post_wave_f1_t_unit_patch(no_lineage)


def test_adaptive_escalation_cv_threshold_and_150_arm_chunking(tmp_path: Path) -> None:
    # Below threshold -> 0 batches
    assert build_f2a_adaptive_escalation_batches(
        {("Crypt", "anoxic", 1.0): 0.21}
    ) == {}

    # 0.21 < CV <= 0.24 -> +4 seeds; CV > 0.24 -> +5 seeds
    batches = build_f2a_adaptive_escalation_batches(
        {
            ("Crypt", "anoxic", 0.25): 0.22,
            ("ExposedProximal", "tissue_robin_healthy_dtn", 1.0): 0.28,
        }
    )
    assert list(batches.keys()) == ["F2a_escalation_batch_01"]
    arms = batches["F2a_escalation_batch_01"]
    assert len(arms) == 9
    crypt_seeds = [a.seed for a in arms if a.metadata["stratum"] == "Crypt"]
    exp_seeds = [a.seed for a in arms if a.metadata["stratum"] == "ExposedProximal"]
    assert len(crypt_seeds) == 4
    assert len(exp_seeds) == 5

    # 40 knots x 5 seeds = 200 arms -> cleanly chunked into 150 + 50
    mod = load_ptv2_campaign_module()
    many_cvs: dict[tuple[str, str, float], float] = {}
    for stratum in mod.GEOMETRY_STRATA:
        for o2 in mod.OXYGEN_REGIMES:
            for sm in mod.SUPPLY_MULTS:
                if len(many_cvs) < 40:
                    many_cvs[(stratum, o2, sm)] = 0.27
    out_dir = tmp_path / "esc_out"
    summary = write_adaptive_escalation_manifests(
        out_dir,
        knot_cv_map=many_cvs,
        bio_dt_s=15.0,
        skip_aws=True,
    )
    assert summary["total_escalation_arms"] == 200
    assert summary["n_triggered_knots"] == 40
    assert summary["sub_waves"]["F2a_escalation_batch_01"]["total_arms"] == 150
    assert summary["sub_waves"]["F2a_escalation_batch_02"]["total_arms"] == 50

    for sub_name, info in summary["sub_waves"].items():
        manifest = json.loads((out_dir / info["manifest_file"]).read_text(encoding="utf-8"))
        res = validate_f2_prelaunch(manifest, config_root=out_dir, skip_aws=True)
        assert res["passed"] is True
        assert res["sub_wave"] == sub_name
        assert res["bio_dt_s"] == pytest.approx(15.0)
        assert res["pending_wave_f0_lock"] is True


def test_manifests_and_prelaunch_guardrails(tmp_path: Path) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)
    inj = load_post_wave_f1_t_unit_patch(t_path)
    out_dir = tmp_path / "manifests"
    ecr_ok = _FakeECRClient(["campaign-cycle8-f2-f301ab4f-20261221"])

    summary = write_wave_f2_manifests(
        out_dir,
        sub_waves=("F2a_knots_anoxic", WAVE_F2B_SUB_WAVE, WAVE_F2C_SUB_WAVE),
        wave_f0_signed_bio_dt=15.0,
        t_unit_injection=inj,
        image=CANONICAL_IMAGE,
        ecr=ecr_ok,
        skip_aws=False,
        upstream_git_sha="f301ab4f",
    )
    assert summary["pending_wave_f0_lock"] is False
    assert summary["biosafety_scope_boundaries"] == BIOSAFETY_SCOPE_BOUNDARIES
    assert summary["oxygen_preset_hash"] == CANONICAL_OXYGEN_PRESET_HASH

    # Validate each written manifest with live mock ECR and require_signed_bio_dt
    for sub_name, info in summary["sub_waves"].items():
        m_path = out_dir / info["manifest_file"]
        manifest = json.loads(m_path.read_text(encoding="utf-8"))
        assert manifest["biosafety_scope_boundaries"] == BIOSAFETY_SCOPE_BOUNDARIES
        res = validate_f2_prelaunch(
            manifest,
            config_root=out_dir,
            require_config_root=True,
            ecr=ecr_ok,
            skip_aws=False,
            allow_pending_wave_f0_lock=False,
        )
        assert res["passed"] is True
        assert res["ecr_verified"] is True
        assert res["arms_checked_on_disk"] == manifest["total_arms"]
        if sub_name == WAVE_F2B_SUB_WAVE:
            assert manifest["off_sandbox_czi_psf_scope"]["off_sandbox_czi_archive_gb"] == pytest.approx(54.81)

    # Mutable ECR tag rejected fail-closed
    f2c_manifest = json.loads((out_dir / "manifest_f2c_b4_v2_paired.json").read_text(encoding="utf-8"))
    with pytest.raises(ValueError, match="archival"):
        validate_f2_prelaunch(
            f2c_manifest,
            config_root=out_dir,
            ecr=_FakeECRClient(["latest"]),
            skip_aws=False,
        )

    # Missing biosafety_scope_boundaries rejected
    bad_bio = copy.deepcopy(f2c_manifest)
    bad_bio["biosafety_scope_boundaries"]["transduction_modeled"] = True
    with pytest.raises(ValueError, match="biosafety_scope_boundaries"):
        validate_f2_prelaunch(bad_bio, skip_aws=True)

    # Wrong oxygen_preset_hash rejected
    bad_hash = copy.deepcopy(f2c_manifest)
    bad_hash["oxygen_preset_hash"] = "0000000000000000"
    with pytest.raises(ValueError, match="oxygen_preset_hash"):
        validate_f2_prelaunch(bad_hash, skip_aws=True)

    # > 150 arms rejected
    too_many = copy.deepcopy(f2c_manifest)
    too_many["arms"] = [copy.deepcopy(f2c_manifest["arms"][0]) for _ in range(151)]
    too_many["total_arms"] = 151
    with pytest.raises(ValueError, match="150"):
        validate_f2_prelaunch(too_many, skip_aws=True)

    # Mixed Layer-1 production enablement rejected fail-closed for F2a/F2b.
    for sub_name in ("F2a_knots_anoxic", WAVE_F2B_SUB_WAVE):
        prod_manifest = json.loads(
            (out_dir / summary["sub_waves"][sub_name]["manifest_file"]).read_text(encoding="utf-8")
        )
        arm0 = copy.deepcopy(prod_manifest["arms"][0])
        cfg_file = out_dir / arm0["relative_config_path"]
        orig_text = cfg_file.read_text(encoding="utf-8")
        try:
            tampered = json.loads(orig_text)
            tampered["mucosal_retention.enabled"] = True
            tampered["mucosal_retention.inward_velocity_m_per_s"] = 3.0e-8
            tampered["mucosal_retention.depth_m"] = 30.0e-6
            cfg_file.write_text(dumps_strict_json(tampered), encoding="utf-8")
            m_copy = copy.deepcopy(prod_manifest)
            m_copy["arms"][0]["config_sha256"] = ""
            # Production F2a and F2b arms both ship mucosal_adhesion enabled as
            # part of the locked SPD010_SURF0 successor physics, so injecting
            # deprecated mucosal_retention trips the mutual-exclusion guard in
            # either sub-wave.
            pairing_error = "mutually exclusive"
            with pytest.raises(ValueError, match=pairing_error):
                validate_f2_prelaunch(m_copy, config_root=out_dir, skip_aws=True)

            nested_mixed = json.loads(orig_text)
            nested_mixed["mucosal_retention"] = {
                "enabled": True,
                "inward_velocity_m_per_s": 3.0e-8,
                "depth_m": 30.0e-6,
            }
            cfg_file.write_text(dumps_strict_json(nested_mixed), encoding="utf-8")
            with pytest.raises(ValueError, match=pairing_error):
                validate_f2_prelaunch(m_copy, config_root=out_dir, skip_aws=True)

            paired = json.loads(orig_text)
            for key in list(paired):
                if key == "mucosal_adhesion" or key.startswith("mucosal_adhesion."):
                    paired.pop(key)
            paired.update({
                "mucosal_retention.enabled": True,
                "mucosal_retention.inward_velocity_m_per_s": 3.0e-8,
                "mucosal_retention.depth_m": 30.0e-6,
                "space_limited_growth.enabled": True,
                "space_limited_growth.probe_radius_m": 3.0e-6,
                "space_limited_growth.arrest_volume_fraction": 0.25,
            })
            cfg_file.write_text(dumps_strict_json(paired), encoding="utf-8")
            paired_result = validate_f2_prelaunch(
                m_copy, config_root=out_dir, skip_aws=True
            )
            assert paired_result["passed"] is True
        finally:
            cfg_file.write_text(orig_text, encoding="utf-8")

    # Legacy Neumann oxygen preset in an arm JSON rejected fail-closed
    for legacy_preset in (
        "tissue_robin_healthy_legacy_neumann",
        "tissue_robin_healthy",
        "tissue_robin_healthy_150um",
        "tissue_robin_inflamed",
    ):
        arm0 = copy.deepcopy(f2c_manifest["arms"][0])
        cfg_file = out_dir / arm0["relative_config_path"]
        orig_text = cfg_file.read_text(encoding="utf-8")
        try:
            tampered = json.loads(orig_text)
            tampered["oxygen.preset"] = legacy_preset
            tampered_text = dumps_strict_json(tampered)
            cfg_file.write_text(tampered_text, encoding="utf-8")
            m_copy = copy.deepcopy(f2c_manifest)
            m_copy["arms"][0]["config_sha256"] = ""
            with pytest.raises(ValueError):
                validate_f2_prelaunch(m_copy, config_root=out_dir, skip_aws=True)
        finally:
            cfg_file.write_text(orig_text, encoding="utf-8")


def test_patch_table_v2_gate_pass_and_fail_closed_rejections(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clean = _make_clean_locked_table()
    coupled_ok = _make_coupled_takeover_records(10)

    # Pass with full Draft202012Validator + 10-seed coupled takeover check
    report = validate_patch_table_v2_locked(
        clean,
        coupled_takeover_check=coupled_ok,
        require_coupled_takeover_check=True,
    )
    assert report["passed"] is True
    assert report["oxygen_preset_hash"] == CANONICAL_OXYGEN_PRESET_HASH
    assert report["inv_a2_outer_ge_inner_pass"] is True
    assert report["coupled_takeover_gate"]["n_supercritical_takeovers"] == 0

    # Verify builtin structural fallback works when jsonschema is unavailable
    real_import = builtins.__import__

    def _block_jsonschema(name: str, *args: Any, **kwargs: Any) -> Any:
        if name == "jsonschema":
            raise ImportError("simulated CI without jsonschema")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_jsonschema)
    fallback_rep = validate_patch_table_v2_locked(
        clean,
        coupled_takeover_check=coupled_ok,
        require_coupled_takeover_check=True,
    )
    assert fallback_rep["passed"] is True
    assert fallback_rep["validator"] == "builtin_structural"
    monkeypatch.undo()

    # Rejection 1: knot n < 10
    bad_n = copy.deepcopy(clean)
    bad_n["strata"][0]["knots"][0]["n_seeds"] = 9
    bad_n["strata"][0]["knots"][0]["k_micro_per_mm2"]["n"] = 9
    with pytest.raises(ValueError, match="n_seeds|\\.n="):
        validate_patch_table_v2_locked(bad_n)

    # Rejection 2: CI95 > 15% and CV > 0.21 triggers adaptive escalation
    bad_ci = copy.deepcopy(clean)
    k_stat = bad_ci["strata"][0]["knots"][0]["k_micro_per_mm2"]
    k_stat["sd"] = k_stat["mean"] * 0.25
    k_stat["cv"] = 0.25
    k_stat["ci95_rel_half_width_pct"] = 17.88
    rep_ci = validate_patch_table_v2_locked(bad_ci, raise_on_failure=False)
    assert rep_ci["passed"] is False
    assert rep_ci["adaptive_escalation_needed"] is True
    assert rep_ci["adaptive_escalation_n_jobs"] == 5
    assert len(rep_ci["ci95_violations"]) >= 1

    # Rejection 3: held-out midpoint interpolation error > 15%
    bad_mid = copy.deepcopy(clean)
    bad_mid["validation_knots"][0]["observed_k_micro_per_mm2"]["mean"] *= 1.40
    bad_mid["validation_knots"][0]["k_rel_err_pct"] = 28.5
    with pytest.raises(ValueError, match="midpoint"):
        validate_patch_table_v2_locked(bad_mid)

    # Rejection 4: INV-A2 violation (ExposedProximal < Crypt)
    bad_inv = copy.deepcopy(clean)
    for block in bad_inv["strata"]:
        if block["stratum"] == "ExposedProximal" and block["oxygen_regime"] == "anoxic":
            block["knots"][0]["k_micro_per_mm2"]["mean"] = 1.0
    with pytest.raises(ValueError, match="INV-A2"):
        validate_patch_table_v2_locked(bad_inv)

    # Rejection 5: wrong oxygen_preset_hash
    bad_o2 = copy.deepcopy(clean)
    bad_o2["provenance"]["oxygen_preset_hash"] = "deadbeefcafebabe"
    with pytest.raises(ValueError, match="oxygen_preset_hash"):
        validate_patch_table_v2_locked(bad_o2)

    # Nonzero internal negative-delivery excursions are diagnostics, not a hard gate.
    diagnostic_neg = copy.deepcopy(clean)
    diagnostic_neg["provenance"]["max_negative_o2_excursions"] = 1
    diagnostic_rep = validate_patch_table_v2_locked(diagnostic_neg)
    assert diagnostic_rep["passed"] is True
    assert diagnostic_rep["max_negative_o2_excursions"] == 1

    # Terminal post-step negative oxygen remains fail-closed.
    bad_terminal_o2 = copy.deepcopy(clean)
    bad_terminal_o2["provenance"]["max_terminal_o2_negative_cells"] = 1
    with pytest.raises(ValueError, match="max_terminal_o2_negative_cells"):
        validate_patch_table_v2_locked(bad_terminal_o2)

    # Delivery-infeasible oxygen remains fail-closed.
    bad_delivery = copy.deepcopy(clean)
    bad_delivery["provenance"]["max_delivery_infeasible_steps"] = 1
    with pytest.raises(ValueError, match="max_delivery_infeasible_steps"):
        validate_patch_table_v2_locked(bad_delivery)

    # Strict-zero reaction clipping remains fail-closed.
    bad_strict_zero = copy.deepcopy(clean)
    bad_strict_zero["provenance"]["strict_zero_reaction_clip_violations"] = 1
    with pytest.raises(ValueError, match="strict_zero_reaction_clip_violations"):
        validate_patch_table_v2_locked(bad_strict_zero)

    # Rejection 7: clip ratio > 1e-4
    bad_clip = copy.deepcopy(clean)
    bad_clip["provenance"]["max_all_species_clip_to_flux_ratio"] = 2.0e-4
    with pytest.raises(ValueError, match="clip_to_flux"):
        validate_patch_table_v2_locked(bad_clip)

    # Rejection 8: mutable ECR archival tag
    bad_tag = copy.deepcopy(clean)
    bad_tag["provenance"]["ecr_archival_tag"] = "latest"
    with pytest.raises(ValueError, match="ecr_archival_tag"):
        validate_patch_table_v2_locked(bad_tag)

    # Rejection 9: wave_f0_signed_pass == False
    bad_f0 = copy.deepcopy(clean)
    bad_f0["provenance"]["wave_f0_signed_pass"] = False
    with pytest.raises(ValueError, match="wave_f0_signed_pass"):
        validate_patch_table_v2_locked(bad_f0)

    # Rejection 10: supercritical takeover detected in coupled 10-seed check
    bad_takeover = _make_coupled_takeover_records(10, takeover_seed=20264003)
    with pytest.raises(ValueError, match="supercritical"):
        validate_patch_table_v2_locked(
            clean,
            coupled_takeover_check=bad_takeover,
            require_coupled_takeover_check=True,
        )


def test_assemble_patch_table_v2_from_raw_seed_results(tmp_path: Path) -> None:
    mod = load_ptv2_campaign_module()
    results_dir = tmp_path / "ptv2_results"
    results_dir.mkdir()

    # Populate all 60 calibration knots + 4 held-out midpoints with n = 10 clean seeds each
    idx = 0
    for stratum_name, geom in mod.GEOMETRY_STRATA.items():
        for o2_name in mod.OXYGEN_REGIMES:
            for sm in mod.SUPPLY_MULTS:
                k_m, mu_m, shed_m, b_m = mod._synthetic_knot_means(stratum_name, o2_name, sm)
                for s_idx in range(10):
                    scale = 1.0 + 0.01 * (s_idx - 4.5)
                    rec = {
                        **_calibration_summary_fields(),
                        "block": mod.BLOCK_DEMOGRAPHIC,
                        "stratum": stratum_name,
                        "oxygen_regime": o2_name,
                        "supply_mult": sm,
                        "seed": 20262001 + s_idx,
                        "bio_dt_s": 60.0,
                        "negative_o2_excursions": 0,
                        "max_reaction_clip_ratio": 1.5e-5,
                        "k_micro_per_mm2": k_m * scale,
                        "k_micro_cells": k_m * geom["patch_area_mm2"] * scale,
                        "mu_gross_per_s": mu_m * scale,
                        "shed_rate_per_s": shed_m * scale,
                        "b_peak_cells": b_m * scale,
                    }
                    (results_dir / f"demo_{idx:04d}.json").write_text(json.dumps(rec), encoding="utf-8")
                    idx += 1

    for sm in mod.VALIDATION_SUPPLY_MULTS:
        k_m, mu_m, shed_m, b_m = mod._synthetic_knot_means(
            mod.STRATUM_EXPOSED_PROXIMAL, mod.O2_HEALTHY, sm
        )
        for s_idx in range(10):
            scale = 1.0 + 0.01 * (s_idx - 4.5)
            rec = {
                **_calibration_summary_fields(),
                "block": mod.BLOCK_VALIDATION,
                "stratum": mod.STRATUM_EXPOSED_PROXIMAL,
                "oxygen_regime": mod.O2_HEALTHY,
                "supply_mult": sm,
                "seed": 20262101 + s_idx,
                "bio_dt_s": 60.0,
                "negative_o2_excursions": 0,
                "max_reaction_clip_ratio": 1.2e-5,
                "k_micro_per_mm2": k_m * scale,
                "mu_gross_per_s": mu_m * scale,
                "shed_rate_per_s": shed_m * scale,
                "b_peak_cells": b_m * scale,
            }
            (results_dir / f"val_{idx:04d}.json").write_text(json.dumps(rec), encoding="utf-8")
            idx += 1

    t_unit_path = _write_post_wave_f1_artifact(tmp_path, value=2.45e-9)
    f0_signoff = tmp_path / "wave_f0_signoff.json"
    f0_signoff.write_text(
        json.dumps(
            {
                "wave_f0_signed_pass": True,
                "bio_dt_s": 60.0,
                "signed_by": "researcher",
                "git_sha": "f301ab4f",
            }
        ),
        encoding="utf-8",
    )
    out_locked = tmp_path / "patch_table_v2_locked.json"

    table, gate_report = assemble_and_validate_patch_table_v2(
        results_dir,
        t_unit_patch_json=t_unit_path,
        wave_f0_signoff=f0_signoff,
        git_sha="f301ab4f",
        ecr_archival_tag="campaign-cycle8-f2-f301ab4f-20261221",
        coupled_takeover_check=_make_coupled_takeover_records(10),
        require_coupled_takeover_check=True,
        output_path=out_locked,
    )
    assert gate_report["passed"] is True
    assert out_locked.is_file()
    assert table["colicin_and_prophage_binding"]["t_unit_patch_mol_m3"] == pytest.approx(2.45e-9)
    assert table["colicin_and_prophage_binding"]["t_unit_recalibration_status"] == SCHEMA_V2_CALIBRATED_STATUS


def test_evaluate_f2b_spat08_spat09_spat03_through_lean_snapshot(tmp_path: Path) -> None:
    assert AGENT_RECORD_DTYPE.itemsize == 30
    assert LATTICE_PATCH_DTYPE.itemsize == 18

    records: list[dict[str, Any]] = []
    # 4 conditions x 10 seeds each
    specs = [
        ("spat08_09_healthy_proximal", 15, 65, 25.0, 95.0, 6, 6, True),
        ("spat08_09_healthy_distal", 5, 75, 62.0, 95.0, 6, 6, True),
        ("spat03_lattice_local_seeded", 15, 65, 30.0, 95.0, 10, 10, True),
        ("spat03_lattice_well_mixed_null", 15, 65, 30.0, 95.0, 10, 10, False),
    ]
    for cond_id, n_in, n_out, zmin, zmax, nx, ny, clustered in specs:
        for s_idx in range(10):
            seed = 20262501 + s_idx
            snap_path = _make_synthetic_lean_snapshot(
                tmp_path / f"{cond_id}_s{seed}.npz",
                seed=seed + hash(cond_id) % 1000,
                n_inner=n_in,
                n_outer=n_out,
                inner_z_min=zmin,
                inner_z_max=zmax,
                lattice_nx=nx,
                lattice_ny=ny,
                clustered=clustered,
            )
            records.append(
                {
                    "arm_id": f"f2b_{cond_id}_seed{seed}",
                    "condition_id": cond_id,
                    "seed": seed,
                    "snapshot_path": str(snap_path),
                    "termination_reason_code": 0,
                    "negative_o2_excursions": 0,
                    "all_species_clip_to_flux_max": 1.0e-5,
                }
            )

    report = evaluate_f2b_spat_microscopy(records)
    assert report["passed"] is True
    assert report["lean_snapshot_record_bytes"] == {
        "agent_record_bytes": 30,
        "lattice_patch_record_bytes": 18,
    }
    assert report["target_gates"]["SPAT-08"]["passed"] is True
    assert report["target_gates"]["SPAT-09"]["passed"] is True
    assert report["target_gates"]["SPAT-03"]["passed"] is True
    assert report["target_gates"]["SPAT-03"]["mean_seeded_morans_i"] > report["target_gates"]["SPAT-03"]["mean_well_mixed_null_morans_i"]
    assert "SPAT-08_outer_enrichment" in report["holm_adjusted_pvalues"]
    assert report["off_sandbox_czi_psf_scope"]["czi_psf_calibration_executed"] is False

    # Conservation failure fails closed
    bad_records = copy.deepcopy(records)
    bad_records[0]["all_species_clip_to_flux_max"] = 2.0e-4
    bad_rep = evaluate_f2b_spat_microscopy(bad_records)
    assert bad_rep["passed"] is False


def test_evaluate_f2c_b4_v2_tier2_paired_delta_fc() -> None:
    rng = np.random.default_rng(20263001)
    records: list[dict[str, Any]] = []
    for s_idx in range(20):
        seed = 20263001 + s_idx
        f_null = float(rng.uniform(0.45, 0.52))
        f_prod = min(0.95, f_null + float(rng.uniform(0.14, 0.22)))
        records.append(
            {
                "arm_id": f"f2c_b4v2_cole2_producer_seed{seed}",
                "seed": seed,
                "treatment": "cole2_producer",
                "final_producer_fraction": f_prod,
                "final_sensitive_cells": 220,
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 2.0e-5,
            }
        )
        records.append(
            {
                "arm_id": f"f2c_b4v2_kill_null_seed{seed}",
                "seed": seed,
                "treatment": "kill_null",
                "final_producer_fraction": f_null,
                "final_sensitive_cells": 640,
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 2.0e-5,
            }
        )

    rep = evaluate_f2c_b4_v2(records, n_bootstrap=500, tost_margin=0.05)
    assert rep["passed"] is True
    assert rep["n_paired_seeds"] == 20
    dfc = rep["delta_f_c"]
    assert dfc["mean"] > 0.12
    assert dfc["student_t"]["ci95_low"] > 0.0
    assert dfc["bootstrap_mean"]["ci95_low"] > 0.0
    assert dfc["tost"]["equivalent"] is False
    assert rep["holm_adjusted_pvalues"]["delta_f_c_student_t"] < 0.01
    assert rep["positive_advantage_wilson_ci"]["proportion"] == pytest.approx(1.0)
    assert 0.0 <= rep["positive_advantage_wilson_ci"]["ci_low"] <= 1.0

    # Null equivalence case: TOST confirms equivalence within [-0.05, +0.05]
    null_records: list[dict[str, Any]] = []
    for s_idx in range(20):
        seed = 20263001 + s_idx
        base = 0.50 + 0.005 * ((s_idx % 3) - 1) + 1.0e-4 * (s_idx - 9.5)
        delta = 0.002 * ((-1) ** s_idx) + 5.0e-5 * (s_idx - 9.5)
        null_records.append(
            {
                "arm_id": f"prod_{seed}",
                "seed": seed,
                "treatment": "cole2_producer",
                "final_producer_fraction": base + delta,
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 1.0e-5,
            }
        )
        null_records.append(
            {
                "arm_id": f"null_{seed}",
                "seed": seed,
                "treatment": "kill_null",
                "final_producer_fraction": base,
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 1.0e-5,
            }
        )
    null_rep = evaluate_f2c_b4_v2(null_records, n_bootstrap=500, tost_margin=0.05)
    assert null_rep["passed"] is True
    assert null_rep["delta_f_c"]["tost"]["equivalent"] is True

    # Underpowered (< 20 pairs) fails closed
    short_rep = evaluate_f2c_b4_v2(records[:-2], n_bootstrap=500)
    assert short_rep["passed"] is False


def test_cli_subcommands_end_to_end(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)

    # 1. dry-run across all 7 base sub-waves
    rc = wave_f2_main(["dry-run", "--bio-dt-s", "60.0", "--t-unit-patch-json", str(t_path)])
    assert rc == 0
    dry_out = json.loads(capsys.readouterr().out)
    assert dry_out["total_arms"] == 830
    assert all(v["total_arms"] <= 150 for v in dry_out["sub_waves"].values())

    # 2. generate-manifests + validate-prelaunch
    m_dir = tmp_path / "cli_manifests"
    rc = wave_f2_main(
        [
            "generate-manifests",
            "--output-dir",
            str(m_dir),
            "--sub-waves",
            WAVE_F2A_SUB_WAVES[0],
            WAVE_F2C_SUB_WAVE,
            "--bio-dt-s",
            "60.0",
            "--t-unit-patch-json",
            str(t_path),
            "--skip-aws",
        ]
    )
    assert rc == 0
    capsys.readouterr()

    rc = wave_f2_main(
        [
            "validate-prelaunch",
            "--manifest",
            str(m_dir / "manifest_f2c_b4_v2_paired.json"),
            "--config-root",
            str(m_dir),
            "--skip-aws",
        ]
    )
    assert rc == 0
    pre_out = json.loads(capsys.readouterr().out)
    assert pre_out["passed"] is True

    # 3. plan-adaptive-escalation
    cv_json = tmp_path / "cvs.json"
    cv_json.write_text(
        json.dumps([{"stratum": "Crypt", "oxygen_regime": "anoxic", "supply_mult": 1.0, "cv": 0.26}]),
        encoding="utf-8",
    )
    esc_dir = tmp_path / "cli_esc"
    rc = wave_f2_main(
        [
            "plan-adaptive-escalation",
            "--output-dir",
            str(esc_dir),
            "--knot-cv-json",
            str(cv_json),
            "--skip-aws",
        ]
    )
    assert rc == 0
    esc_out = json.loads(capsys.readouterr().out)
    assert esc_out["total_escalation_arms"] == 5

    # 4. validate-patch-table + evaluate --wave F2a
    pt_path = tmp_path / "locked.json"
    pt_path.write_text(dumps_strict_json(_make_clean_locked_table()), encoding="utf-8")
    pt_sha256 = hashlib.sha256(pt_path.read_bytes()).hexdigest()
    coupled_path = tmp_path / "coupled.json"
    coupled_path.write_text(
        dumps_strict_json(_make_coupled_takeover_records(10, patch_table_sha256=pt_sha256)),
        encoding="utf-8",
    )

    rc = wave_f2_main(
        [
            "validate-patch-table",
            "--patch-table",
            str(pt_path),
            "--coupled-takeover-json",
            str(coupled_path),
            "--require-coupled-takeover",
        ]
    )
    assert rc == 0
    pt_out = json.loads(capsys.readouterr().out)
    assert pt_out["passed"] is True
    assert pt_out["coupled_takeover_gate"]["table_digest_matched"] is True

    rc = wave_f2_main(["evaluate", "--wave", "F2a", "--patch-table", str(pt_path)])
    assert rc == 0
    f2a_out = json.loads(capsys.readouterr().out)
    assert f2a_out["passed"] is True

    # Quarantine assertion self-check
    assert_no_quarantined_constants(pt_path.read_text(encoding="utf-8"), context="locked_table")
    _ = evaluate_f2a_patch_table(patch_table=pt_path)
    f2b_manifest, f2b_arms = build_sub_wave_manifest(WAVE_F2B_SUB_WAVE, skip_aws=True)
    assert f2b_manifest["cpp_lean_snapshot_writer_wiring_required"] is False
    for arm in f2b_arms:
        l2 = arm.config["layer2"]
        assert l2["lean_snapshot_file"] == f"out/{arm.arm_id}_lean_snapshot.h5"
        assert l2["lean_snapshot_interval_steps"] == 60
        assert l2["lean_snapshot_patch_spacing_um"] == pytest.approx(60.0)
        assert len(l2["audit"]["patch_indices"]) == 4
        assert l2["audit"]["halt_on_exceed"] is False
        assert arm.config["_wave_f2_layer2_spec"]["cpp_lean_snapshot_writer_wiring_required"] is False


def test_strict_cpp_config_keys_across_all_sub_waves(tmp_path: Path) -> None:
    t_path = _write_post_wave_f1_artifact(tmp_path)
    inj = load_post_wave_f1_t_unit_patch(t_path)

    for sub_wave in WAVE_F2_SUB_WAVES:
        arms = build_wave_f2_sub_wave(sub_wave, t_unit_injection=inj)
        for arm in arms:
            assert_strict_cpp_config_keys(arm.config, context=arm.arm_id)
            assert "_oxygen_preset_hash" in arm.config
            assert "oxygen_preset_hash" not in arm.config

    # Injecting an unknown root key or layer2 subkey must fail closed
    bad_root = copy.deepcopy(build_wave_f2_sub_wave(WAVE_F2B_SUB_WAVE)[0].config)
    bad_root["unexpected_root_meta"] = True
    with pytest.raises(ValueError, match="unsupported C\\+\\+ ConfigJson root key"):
        assert_strict_cpp_config_keys(bad_root, context="bad_root")

    good_l2 = copy.deepcopy(build_wave_f2_sub_wave(WAVE_F2B_SUB_WAVE, bio_dt_s=15.0)[0].config)
    assert good_l2["layer2"]["lean_snapshot_interval_steps"] == 240
    good_l2["layer2"]["lean_snapshot_z_barrier_um"] = 100.0
    good_l2["layer2"]["lean_snapshot_n_z_bins"] = 38
    good_l2["layer2"]["lean_snapshot_compression_level"] = 6
    assert_strict_cpp_config_keys(good_l2, context="good_l2_lean_snapshot")

    bad_l2 = copy.deepcopy(build_wave_f2_sub_wave(WAVE_F2B_SUB_WAVE)[0].config)
    bad_l2["layer2"]["lean_snapshot_schema"] = {"agent_record_bytes": 30}
    with pytest.raises(ValueError, match="unsupported C\\+\\+ layer2"):
        assert_strict_cpp_config_keys(bad_l2, context="bad_l2")

    bad_audit = copy.deepcopy(build_wave_f2_sub_wave(WAVE_F2B_SUB_WAVE)[0].config)
    bad_audit["layer2"]["audit"]["unknown_audit_key"] = True
    with pytest.raises(ValueError, match=r"unsupported C\+\+ layer2\.audit"):
        assert_strict_cpp_config_keys(bad_audit, context="bad_audit")


def test_wave_f2_generate_to_validate_prelaunch_with_space_in_output_dir(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    out_dir = tmp_path / "Wave F2"
    rc = wave_f2_main(
        [
            "generate-manifests",
            "--output-dir",
            str(out_dir),
            "--sub-waves",
            WAVE_F2B_SUB_WAVE,
            "--skip-aws",
        ]
    )
    assert rc == 0
    _ = capsys.readouterr()
    manifest_path = out_dir / f"manifest_{WAVE_F2B_SUB_WAVE.lower()}.json"
    assert manifest_path.is_file()
    rc = wave_f2_main(
        [
            "validate-prelaunch",
            "--manifest",
            str(manifest_path),
            "--skip-aws",
        ]
    )
    assert rc == 0
    validated = json.loads(capsys.readouterr().out)
    assert validated["passed"] is True
    assert validated["arms_checked_on_disk"] == 60


def test_evaluate_f2b_fails_closed_on_incomplete_targets(tmp_path: Path) -> None:
    # Only 10 antibiotic-distal arms (missing SPAT-08 healthy, SPAT-09 healthy_distal, SPAT-03)
    partial_records: list[dict[str, Any]] = []
    for s_idx in range(10):
        seed = 20262501 + s_idx
        snap = _make_synthetic_lean_snapshot(
            tmp_path / f"abx_s{seed}.npz",
            seed=seed,
            n_inner=5,
            n_outer=75,
            inner_z_min=62.0,
            inner_z_max=95.0,
            lattice_nx=6,
            lattice_ny=6,
            clustered=True,
        )
        partial_records.append(
            {
                "arm_id": f"f2b_spat08_09_antibiotic_distal_seed{seed}",
                "condition_id": "spat08_09_antibiotic_distal",
                "seed": seed,
                "snapshot_path": str(snap),
                "termination_reason_code": 0,
                "negative_o2_excursions": 0,
                "all_species_clip_to_flux_max": 1.0e-5,
            }
        )

    rep = evaluate_f2b_spat_microscopy(partial_records)
    assert rep["passed"] is False
    assert rep["target_gates"]["SPAT-08"]["evaluated"] is False
    assert rep["target_gates"]["SPAT-09"]["evaluated"] is False
    assert rep["target_gates"]["SPAT-03"]["evaluated"] is False
    assert any("SPAT-08 not evaluated" in f for f in rep["failures"])
    assert any("SPAT-09 not evaluated" in f for f in rep["failures"])
    assert any("SPAT-03 not evaluated" in f for f in rep["failures"])


def test_assemble_patch_table_v2_propagates_non_default_bio_dt_and_rejects_mixed(
    tmp_path: Path,
) -> None:
    mod = load_ptv2_campaign_module()
    results_dir = tmp_path / "ptv2_15s"
    results_dir.mkdir()

    idx = 0
    for stratum_name, geom in mod.GEOMETRY_STRATA.items():
        for o2_name in mod.OXYGEN_REGIMES:
            for sm in mod.SUPPLY_MULTS:
                k_m, mu_m, shed_m, b_m = mod._synthetic_knot_means(stratum_name, o2_name, sm)
                for s_idx in range(10):
                    scale = 1.0 + 0.01 * (s_idx - 4.5)
                    rec = {
                        **_calibration_summary_fields(),
                        "block": mod.BLOCK_DEMOGRAPHIC,
                        "stratum": stratum_name,
                        "oxygen_regime": o2_name,
                        "supply_mult": sm,
                        "seed": 20262001 + s_idx,
                        "bio_dt_s": 15.0,
                        "negative_o2_excursions": 0,
                        "max_reaction_clip_ratio": 1.5e-5,
                        "k_micro_per_mm2": k_m * scale,
                        "k_micro_cells": k_m * geom["patch_area_mm2"] * scale,
                        "mu_gross_per_s": mu_m * scale,
                        "shed_rate_per_s": shed_m * scale,
                        "b_peak_cells": b_m * scale,
                    }
                    (results_dir / f"demo_{idx:04d}.json").write_text(
                        json.dumps(rec), encoding="utf-8"
                    )
                    idx += 1

    for sm in mod.VALIDATION_SUPPLY_MULTS:
        k_m, mu_m, shed_m, b_m = mod._synthetic_knot_means(
            mod.STRATUM_EXPOSED_PROXIMAL, mod.O2_HEALTHY, sm
        )
        for s_idx in range(10):
            scale = 1.0 + 0.01 * (s_idx - 4.5)
            rec = {
                **_calibration_summary_fields(),
                "block": mod.BLOCK_VALIDATION,
                "stratum": mod.STRATUM_EXPOSED_PROXIMAL,
                "oxygen_regime": mod.O2_HEALTHY,
                "supply_mult": sm,
                "seed": 20262101 + s_idx,
                "bio_dt_s": 15.0,
                "negative_o2_excursions": 0,
                "max_reaction_clip_ratio": 1.2e-5,
                "k_micro_per_mm2": k_m * scale,
                "mu_gross_per_s": mu_m * scale,
                "shed_rate_per_s": shed_m * scale,
                "b_peak_cells": b_m * scale,
            }
            (results_dir / f"val_{idx:04d}.json").write_text(json.dumps(rec), encoding="utf-8")
            idx += 1

    t_unit_path = _write_post_wave_f1_artifact(tmp_path, value=2.45e-9)
    f0_signoff = tmp_path / "wave_f0_signoff_15s.json"
    f0_signoff.write_text(
        json.dumps(
            {
                "wave_f0_signed_pass": True,
                "bio_dt_s": 15.0,
                "signed_by": "researcher",
                "git_sha": "f301ab4f",
            }
        ),
        encoding="utf-8",
    )
    table, report = assemble_and_validate_patch_table_v2(
        results_dir,
        t_unit_patch_json=t_unit_path,
        wave_f0_signoff=f0_signoff,
        git_sha="f301ab4f",
        ecr_archival_tag="campaign-cycle8-f2-f301ab4f-20261221",
        coupled_takeover_check=_make_coupled_takeover_records(10),
        require_coupled_takeover_check=True,
    )
    assert report["passed"] is True
    assert table["provenance"]["bio_dt_s"] == pytest.approx(15.0)
    assert report["bio_dt_s"] == pytest.approx(15.0)

    # Mixed bio_dt_s across seed files must fail closed
    first_file = results_dir / "demo_0000.json"
    tampered = json.loads(first_file.read_text(encoding="utf-8"))
    tampered["bio_dt_s"] = 60.0
    first_file.write_text(json.dumps(tampered), encoding="utf-8")
    with pytest.raises(ValueError, match="Mixed bio_dt_s"):
        assemble_and_validate_patch_table_v2(
            results_dir,
            t_unit_patch_json=t_unit_path,
            wave_f0_signoff=f0_signoff,
            git_sha="f301ab4f",
            ecr_archival_tag="campaign-cycle8-f2-f301ab4f-20261221",
            coupled_takeover_check=_make_coupled_takeover_records(10),
            require_coupled_takeover_check=True,
        )


def test_followup_adaptive_escalation_requires_completed_seeds_and_avoids_duplicates(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # Follow-up escalation n=14 without completed_seeds must fail closed
    bad_cv_json = tmp_path / "followup_no_seeds.json"
    bad_cv_json.write_text(
        json.dumps(
            [{"stratum": "Crypt", "oxygen_regime": "anoxic", "supply_mult": 1.0, "cv": 0.27, "n": 14}]
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="completed_seeds"):
        wave_f2_main(
            [
                "plan-adaptive-escalation",
                "--output-dir",
                str(tmp_path / "esc_bad"),
                "--knot-cv-json",
                str(bad_cv_json),
                "--skip-aws",
            ]
        )

    # Supplying completed_seeds 20262001..20262014 must emit only unused seed 20262015
    good_cv_json = tmp_path / "followup_with_seeds.json"
    completed = list(range(20262001, 20262015))
    good_cv_json.write_text(
        json.dumps(
            [
                {
                    "stratum": "Crypt",
                    "oxygen_regime": "anoxic",
                    "supply_mult": 1.0,
                    "cv": 0.27,
                    "n": 14,
                    "completed_seeds": completed,
                }
            ]
        ),
        encoding="utf-8",
    )
    esc_out = tmp_path / "esc_followup"
    rc = wave_f2_main(
        [
            "plan-adaptive-escalation",
            "--output-dir",
            str(esc_out),
            "--knot-cv-json",
            str(good_cv_json),
            "--skip-aws",
        ]
    )
    assert rc == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["total_escalation_arms"] == 1
    manifest = json.loads(
        (esc_out / "manifest_f2a_escalation_batch_01.json").read_text(encoding="utf-8")
    )
    emitted_seeds = [a["seed"] for a in manifest["arms"]]
    assert emitted_seeds == [20262015]
    assert set(emitted_seeds).isdisjoint(set(completed))


def test_successor_physics_schema_pairing_and_f2c_dead_keys() -> None:
    from wave_f2.configs import (
        F2C_DEAD_LAYER1_CONFIG_KEYS,
        STRICT_CPP_ALLOWED_ROOT_KEYS,
        validate_f2c_pure_tabulated_config,
        validate_layer1_mechanism_pairing,
        validate_successor_physics_config,
    )

    for key in (
        "mucosal_adhesion",
        "mucosal_adhesion.enabled",
        "mucosal_adhesion.site_density_per_m3",
        "mucosal_adhesion.k_on_per_s",
        "mucosal_adhesion.k_off_per_s",
        "mucosal_adhesion.binding_zone_mode",
        "mucosal_adhesion.binding_zone_depth_m",
        "space_limited_growth.mode",
        "space_limited_growth.arrest_areal_fraction",
        "space_limited_growth.slab_height_m",
    ):
        assert key in STRICT_CPP_ALLOWED_ROOT_KEYS
        assert key in F2C_DEAD_LAYER1_CONFIG_KEYS

    valid_successor = {
        "mucosal_adhesion.enabled": True,
        "mucosal_adhesion.site_density_per_m3": 1.35e13,
        "mucosal_adhesion.k_on_per_s": 6.0 / 3600.0,
        "mucosal_adhesion.k_off_per_s": 0.10 / 3600.0,
        "mucosal_adhesion.binding_zone_mode": "inner_mucus",
        "mucosal_adhesion.binding_zone_depth_m": 0.0,
        "space_limited_growth.enabled": True,
        "space_limited_growth.mode": "projected_2d",
        "space_limited_growth.probe_radius_m": 8.0e-6,
        "space_limited_growth.arrest_areal_fraction": 0.045,
        "space_limited_growth.slab_height_m": 0.0,
    }
    assert_strict_cpp_config_keys(valid_successor, context="valid_successor")
    validate_layer1_mechanism_pairing(valid_successor, context="valid_successor")
    validate_successor_physics_config(valid_successor, context="valid_successor")

    # Mutual exclusion: mucosal_retention + mucosal_adhesion both enabled must fail
    both_enabled = copy.deepcopy(valid_successor)
    both_enabled["mucosal_retention.enabled"] = True
    with pytest.raises(ValueError, match="mutually exclusive"):
        validate_layer1_mechanism_pairing(both_enabled, context="both_enabled")

    # Unpaired mucosal_adhesion without space_limited_growth must fail
    unpaired = {
        "mucosal_adhesion.enabled": True,
        "space_limited_growth.enabled": False,
    }
    with pytest.raises(ValueError, match="paired"):
        validate_layer1_mechanism_pairing(unpaired, context="unpaired")

    # Successor validator must reject volume_3d mode
    wrong_mode = copy.deepcopy(valid_successor)
    wrong_mode["space_limited_growth.mode"] = "volume_3d"
    with pytest.raises(ValueError, match="projected_2d"):
        validate_successor_physics_config(wrong_mode, context="wrong_mode")

    # Pure-tabulated F2c validator must reject explicit-false mucosal_adhesion keys
    f2c_dead = {
        "closure.enforce_reaction_clip": True,
        "layer2": {
            "enabled": True,
            "mode": "tabulated",
            "live_patch_count": 0,
        },
        "mucosal_adhesion.enabled": False,
        "space_limited_growth.mode": "projected_2d",
    }
    with pytest.raises(ValueError, match="mucosal_adhesion"):
        validate_f2c_pure_tabulated_config(f2c_dead, context="f2c_dead")


def test_legacy_l1_l3_mechanisms_replace_successor_pair() -> None:
    local_ver_dir = str(EXPERIMENTS_DIR / "wave_f2" / "local_verification")
    if local_ver_dir not in sys.path:
        sys.path.insert(0, local_ver_dir)

    import run_l1_l3_verification as l1l3

    cfg = l1l3.apply_mechanisms(
        l1l3.base_config("Crypt", "tissue_robin_healthy_dtn", 1.0, 20262001),
        u_ret=3.0e-8,
        phi_arrest=0.25,
    )
    assert cfg["mucosal_retention.enabled"] is True
    assert cfg["space_limited_growth.arrest_volume_fraction"] == pytest.approx(0.25)
    assert not any(
        key == "mucosal_adhesion" or key.startswith("mucosal_adhesion.")
        for key in cfg
    )
    assert "space_limited_growth.mode" not in cfg
    assert "space_limited_growth.arrest_areal_fraction" not in cfg
    assert "space_limited_growth.slab_height_m" not in cfg


def test_successor_248_arm_verification_manifest_and_l0_config(tmp_path: Path) -> None:
    local_ver_dir = str(EXPERIMENTS_DIR / "wave_f2" / "local_verification")
    if local_ver_dir not in sys.path:
        sys.path.insert(0, local_ver_dir)

    import run_l0_enabled_restart as l0_restart
    import run_successor_verification as rsv

    # L0 enabled-restart defaults to successor physics and preserves legacy option
    l0_succ = l0_restart.enabled_config("successor")
    assert l0_succ["mucosal_adhesion.enabled"] is True
    assert l0_succ["space_limited_growth.mode"] == "projected_2d"
    assert "mucosal_retention.enabled" not in l0_succ

    l0_leg = l0_restart.enabled_config("legacy")
    assert l0_leg["mucosal_retention.enabled"] is True
    assert "mucosal_adhesion.enabled" not in l0_leg

    # Full 248-arm verification campaign construction & AWS batch partitioning
    arms = rsv.build_all_successor_arms(output_dir=tmp_path)
    assert len(arms) == 248
    by_stage: dict[str, int] = {}
    by_batch: dict[str, int] = {}
    for arm in arms:
        by_stage[arm.stage] = by_stage.get(arm.stage, 0) + 1
        by_batch[arm.batch_id] = by_batch.get(arm.batch_id, 0) + 1

    assert by_stage == {"L1": 72, "L2": 64, "L2a": 64, "L3": 40, "L4": 8}
    assert by_batch == {"B1_L1_grid": 72, "B2_L2_L2a": 128, "B3_L3_L4": 48}
    assert all(count <= MAX_ARMS_PER_SUB_WAVE for count in by_batch.values())

    # L1 s=4.0/anoxic arms must schedule t=24h carbon grid diagnostic
    l1_s4_anoxic = [
        a
        for a in arms
        if a.stage == "L1"
        and a.metadata["regime"] == "anoxic"
        and a.metadata["supply_mult"] == pytest.approx(4.0)
    ]
    assert len(l1_s4_anoxic) == 18  # 9 pairs x 2 strata
    for arm in l1_s4_anoxic:
        assert arm.config["hdf5.schedule.grid"] == 1440
        assert "carbon" in arm.config["hdf5.schedule.grid_species"]

    # L3 dual-stratum canary uses paired seeds 20262101..20262120 across both strata
    l3_exposed = sorted(
        a.metadata["seed"] for a in arms if a.stage == "L3" and a.metadata["stratum"] == "ExposedDistal"
    )
    l3_crypt = sorted(
        a.metadata["seed"] for a in arms if a.stage == "L3" and a.metadata["stratum"] == "Crypt"
    )
    expected_l3_seeds = list(range(20262101, 20262121))
    assert l3_exposed == expected_l3_seeds
    assert l3_crypt == expected_l3_seeds

    # No deprecated PR #636 keys on active successor L1-L3 or F2b arms
    for arm in arms:
        if arm.kind in ("layer1", "f2b"):
            assert "mucosal_retention.enabled" not in arm.config
            assert "space_limited_growth.arrest_volume_fraction" not in arm.config
            assert arm.config["mucosal_adhesion.enabled"] is True
            assert arm.config["space_limited_growth.mode"] == "projected_2d"
            assert arm.config["mucosal_adhesion.binding_zone_mode"] == "inner_mucus"

    # F2c dead-key rejection arm targets all three Layer-1 key families
    reject_arm = next(a for a in arms if a.kind == "f2c_dead_key_rejection")
    assert reject_arm.metadata["expect_returncode"] == 2
    assert set(reject_arm.metadata["required_stderr_tokens"]) == {
        "mucosal_adhesion",
        "mucosal_retention",
        "space_limited_growth",
    }

    # Manifest writer emits summary + 3 batch JSONs cleanly
    summary = rsv.generate_aws_batch_manifest(tmp_path)
    assert summary["total_arms"] == 248
    assert summary["stage_counts"] == {"L1": 72, "L2": 64, "L2a": 64, "L3": 40, "L4": 8}
    assert (tmp_path / "manifest.json").exists()
    for batch_id in ("B1_L1_grid", "B2_L2_L2a", "B3_L3_L4"):
        batch_path = tmp_path / f"manifest_{batch_id}.json"
        assert batch_path.exists()
        payload = json.loads(batch_path.read_text(encoding="utf-8"))
        assert payload["arm_count"] == by_batch[batch_id]


def test_successor_campaign_gates_per_cell_plateau_and_inv_a2(tmp_path: Path) -> None:
    local_ver_dir = str(EXPERIMENTS_DIR / "wave_f2" / "local_verification")
    if local_ver_dir not in sys.path:
        sys.path.insert(0, local_ver_dir)

    import run_successor_verification as rsv

    # L1-only generation does not require a reference PatchTableV2
    l1_only = rsv.build_all_successor_arms(stage_filter="L1")
    assert len(l1_only) == 72

    # Packaged synthetic PatchTableV2 exists on disk after manifest generation
    rsv.generate_aws_batch_manifest(tmp_path, stage_filter="L4")
    ref_table = tmp_path / "reference_patch_table_v2.json"
    assert ref_table.exists()

    # Per-cell RFC §6.3 gate rejects 18-cell population and non-horizon runs
    good_metrics = {
        "termination_cause": "horizon_reached",
        "final_n": 100,
        "k_micro_cells": 95.0,
        "terminal_window_log_slope_per_h": 0.01,
        "k_micro_per_mm2": 15000.0,
        "finite_nonnegative_rates": True,
        "negative_o2_excursions": 0,
        "max_clip_to_flux_ratio": 0.0,
        "cumulative_immigrations": 0,
    }
    assert rsv.evaluate_layer1_arm(good_metrics)["pass"] is True

    low_pop = dict(good_metrics, final_n=18, k_micro_cells=18.0, k_micro_per_mm2=200.0)
    low_gate = rsv.evaluate_layer1_arm(low_pop)
    assert low_gate["pass"] is False
    assert "final_population_below_20" in low_gate["failure_reasons"]
    assert "terminal_window_mean_below_20" in low_gate["failure_reasons"]

    bad_o2 = dict(good_metrics, negative_o2_excursions=1)
    assert rsv.evaluate_layer1_arm(bad_o2)["pass"] is False

    # Campaign plateau gate: 3 adjacent passing pairs pass L1 even if other 6 pairs fail
    passing_pairs = {
        (1.00e13, 0.045),
        (1.35e13, 0.045),
        (1.70e13, 0.045),
    }
    l1_rows = []
    for arm in l1_only:
        meta = arm.metadata
        pair = (meta["c_site"], meta["theta_arrest"])
        is_ok = pair in passing_pairs
        k_val = (12000.0 if meta["stratum"] == "ExposedDistal" else 8000.0) if is_ok else 100.0
        l1_rows.append(
            {
                "arm_id": arm.arm_id,
                "stage": "L1",
                "pass": is_ok,
                "metadata": meta,
                "metrics": {
                    "k_micro_per_mm2": k_val,
                    "terminal_window_log_slope_per_h": 0.01,
                },
            }
        )
    verdict = rsv.evaluate_successor_campaign(l1_rows)
    assert verdict["overall_pass"] is True
    assert verdict["stages"]["L1"]["passing_pair_count"] == 3
    assert verdict["stages"]["L1"]["selected_pair"]["c_site"] == pytest.approx(1.35e13)
    assert verdict["stages"]["L1"]["selected_pair"]["theta_arrest"] == pytest.approx(0.045)

    # Reversing INV-A2 (Crypt > ExposedDistal) on central pair must drop it below plateau threshold
    for r in l1_rows:
        m = r["metadata"]
        if (m["c_site"], m["theta_arrest"]) == (1.35e13, 0.045):
            r["metrics"]["k_micro_per_mm2"] = 20000.0 if m["stratum"] == "Crypt" else 5000.0
    bad_verdict = rsv.evaluate_successor_campaign(l1_rows)
    assert bad_verdict["overall_pass"] is False
    assert bad_verdict["stages"]["L1"]["passing_pair_count"] == 2


def _import_successor_spot_tools() -> tuple[Any, Any]:
    local_ver_dir = str(EXPERIMENTS_DIR / "wave_f2" / "local_verification")
    if local_ver_dir not in sys.path:
        sys.path.insert(0, local_ver_dir)
    import collect_successor_spot as coll
    import submit_successor_spot as sub

    return sub, coll


def test_successor_submitter_arm_classification_and_render() -> None:
    sub, _coll = _import_successor_spot_tools()

    # Nested and flat use_patch_table_v2 spellings both classify as tabulated
    assert sub.arm_is_tabulated({"layer2": {"use_patch_table_v2": True}}) is True
    assert sub.arm_is_tabulated({"layer2.use_patch_table_v2": True}) is True
    assert sub.arm_is_tabulated({"layer2": {"use_patch_table_v2": False}}) is False
    assert sub.arm_is_tabulated({"layer2": {"enabled": True}}) is False
    assert sub.arm_is_tabulated({}) is False

    # render_input forces gpu_enabled=False deterministically
    payload, sha = sub.render_input({"seed": 1, "gpu_enabled": True})
    assert json.loads(payload)["gpu_enabled"] is False
    payload2, sha2 = sub.render_input({"gpu_enabled": True, "seed": 1})
    assert payload == payload2 and sha == sha2
    payload3, _sha3 = sub.render_input({"seed": 1})
    assert json.loads(payload3)["gpu_enabled"] is False


def test_successor_submitter_image_validation_fail_closed() -> None:
    sub, _coll = _import_successor_spot_tools()

    class FakeEcr:
        def __init__(self, tags: list[str]) -> None:
            self._tags = tags

        def describe_images(self, repositoryName: str, imageIds: list[dict[str, str]]) -> dict[str, Any]:
            return {"imageDetails": [{"imageDigest": imageIds[0]["imageDigest"], "imageTags": self._tags}]}

    repo = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
    good_digest = "sha256:" + "ab" * 32
    sha = "19568a0d" + "cd" * 16

    # Non-canonical image strings rejected before any AWS lookup
    for bad in ("gutibm:latest", f"{repo}:candidate-wave-f2-successor-x", "sha256:zz"):
        with pytest.raises((ValueError, RuntimeError)):
            sub.validate_candidate_image(FakeEcr([]), bad, execution_sha=sha)

    # The immutable archival digest is rejected even when tagged as a candidate
    archival = sub.ARCHIVAL_DIGEST
    with pytest.raises(ValueError, match="archival"):
        sub.validate_candidate_image(
            FakeEcr(["candidate-wave-f2-successor-19568a0d-wrapper"]),
            f"{repo}@{archival}",
            execution_sha=sha,
        )

    # A digest without the candidate tag prefix is rejected
    with pytest.raises(ValueError, match="candidate-wave-f2-successor"):
        sub.validate_candidate_image(
            FakeEcr(["release-v2.0.0-5cef4d36"]), f"{repo}@{good_digest}", execution_sha=sha
        )

    # A candidate tag for another revision is rejected even with the right prefix
    with pytest.raises(ValueError, match="execution revision"):
        sub.validate_candidate_image(
            FakeEcr(["candidate-wave-f2-successor-deadbeef-wrapper"]),
            f"{repo}@{good_digest}",
            execution_sha=sha,
        )

    # A properly tagged candidate digest validates and records tags
    out = sub.validate_candidate_image(
        FakeEcr(["candidate-wave-f2-successor-19568a0d-wrapper"]), f"{repo}@{good_digest}",
        execution_sha=sha,
    )
    assert out["digest"] == good_digest
    assert out["tags"] == ["candidate-wave-f2-successor-19568a0d-wrapper"]

    # The unprefixed base-image tag for the same revision also validates
    out = sub.validate_candidate_image(
        FakeEcr(["candidate-wave-f2-successor-19568a0d"]), f"{repo}@{good_digest}",
        execution_sha=sha,
    )
    assert out["digest"] == good_digest


def test_spd010_submitter_prerequisite_gates(tmp_path: Path) -> None:
    sub, _coll = _import_successor_spot_tools()
    sha = "ab" * 20

    def write_json(path: Path, payload: dict[str, Any]) -> Path:
        path.write_text(json.dumps(payload), encoding="utf-8")
        return path

    l0 = write_json(tmp_path / "l0.json", {
        "schema": "wave_f2_spd010_l0_v1",
        "execution_sha": sha,
        "overall_pass": True,
        "rows": [{"pass": True}],
    })
    canary = write_json(tmp_path / "canary.json", {
        "schema": "wave_f2_spd010_successor_collection_v1",
        "execution_sha": sha,
        "overall_pass": True,
        "stage_evaluation": {"canary": {"pass": True, "passed": 20}},
    })
    scan = write_json(tmp_path / "scan.json", {
        "schema": "wave_f2_spd010_successor_collection_v1",
        "execution_sha": sha,
        "overall_pass": True,
        "stage_evaluation": {
            "L1": {"selected_pair": {"c_site": 1.7e13, "theta_arrest": 0.045}},
            "horizon": {"selected_evaluation_horizon_h": 60.0},
        },
    })

    def manifest(stage: str, horizon: float = 60.0) -> dict[str, Any]:
        spec: dict[str, Any] = {"stage": stage}
        if stage == "L2_L3_L4_spd010_confirmation":
            spec.update({
                "selected_coefficients": {
                    "mucosal_adhesion.site_density_per_m3": 1.7e13,
                    "space_limited_growth.arrest_areal_fraction": 0.045,
                },
                "evaluation_horizon_h": horizon,
            })
        return {"schema": sub.SPD010_SCHEMA_VERSION, "spd010_spec": spec}

    with pytest.raises(ValueError, match="--l0-ledger"):
        sub.validate_spd010_prerequisites(
            [manifest("operational_canary")], execution_sha=sha,
            l0_ledger=None, canary_ledger=None, l1_ledger=None,
        )

    out = sub.validate_spd010_prerequisites(
        [manifest("operational_canary")], execution_sha=sha,
        l0_ledger=l0, canary_ledger=None, l1_ledger=None,
    )
    assert out is not None and out["l0_rows"] == 1

    with pytest.raises(ValueError, match="--canary-ledger"):
        sub.validate_spd010_prerequisites(
            [manifest("L1_plateau_horizon_scan")], execution_sha=sha,
            l0_ledger=l0, canary_ledger=None, l1_ledger=None,
        )
    out = sub.validate_spd010_prerequisites(
        [manifest("L1_plateau_horizon_scan")], execution_sha=sha,
        l0_ledger=l0, canary_ledger=canary, l1_ledger=None,
    )
    assert out is not None and out["canary_passed"] == 20

    with pytest.raises(ValueError, match="stationary horizon"):
        sub.validate_spd010_prerequisites(
            [manifest("L2_L3_L4_spd010_confirmation", horizon=72.0)], execution_sha=sha,
            l0_ledger=l0, canary_ledger=None, l1_ledger=scan,
        )
    out = sub.validate_spd010_prerequisites(
        [manifest("L2_L3_L4_spd010_confirmation", horizon=60.0)], execution_sha=sha,
        l0_ledger=l0, canary_ledger=None, l1_ledger=scan,
    )
    assert out is not None
    assert out["l1_selected_evaluation_horizon_h"] == pytest.approx(60.0)


def test_successor_collector_helpers() -> None:
    _sub, coll = _import_successor_spot_tools()

    # job_exit_code prefers the container exit code, then the final attempt
    assert coll.job_exit_code({"container": {"exitCode": 2}}) == 2
    assert coll.job_exit_code({"attempts": [{"container": {"exitCode": 143}}]}) == 143
    assert coll.job_exit_code({"container": {}}) is None

    # wrapper_stem matches the layer2 wrapper artifact contract
    stem = coll.wrapper_stem("s3://bucket/root/outputs", 7)
    assert stem == "s3://bucket/root/outputs/7/output"
    assert stem.endswith("/7/output")
def test_successor_submitter_fail_fast_tabulated_without_table(tmp_path: Path) -> None:
    sub, _coll = _import_successor_spot_tools()

    # A batch whose only arm is tabulated (layer2.use_patch_table_v2=true) must abort
    # before any AWS client work when the table arguments are missing.
    import hashlib as _hl
    cfg_text = json.dumps({"layer2": {"use_patch_table_v2": True}, "bio_dt": 60})
    cfg_dir = tmp_path / "cfg"
    cfg_dir.mkdir()
    (cfg_dir / "arm0.json").write_text(cfg_text, encoding="utf-8")
    cfg_sha = _hl.sha256(cfg_text.encode()).hexdigest()
    manifest = {
        "schema": "wave_f2_successor_verification_v1",
        "batch_id": "BX",
        "arm_count": 1,
        "arms": [{
            "arm_id": "a0",
            "batch_id": "BX",
            "kind": "f2c_smoke",
            "stage": "L4",
            "config_sha256": cfg_sha,
            "relative_config_path": "arm0.json",
            "metadata": {},
        }],
    }
    mpath = tmp_path / "manifest_BX.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    record = tmp_path / "record.json"
    args = [
        "--batch-manifest", str(mpath),
        "--config-root", str(cfg_dir),
        "--job-definition", "jd:1",
        "--candidate-image", "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:" + "ab" * 32,
        "--execution-sha", "ab" * 20,
        "--record", str(record),
        "--dry-run",
    ]
    with pytest.raises(ValueError, match="tabulated"):
        sub.main(args)
    assert not record.exists()


def test_successor_collector_hash_mismatch_yields_failing_row() -> None:
    _sub, coll = _import_successor_spot_tools()
    arm = {
        "arm_id": "a0",
        "stage": "L4",
        "kind": "f2c_smoke",
        "metadata": {"x": 1},
        "config_sha256": "11" * 32,
    }
    row = coll.attribution_refusal_row(
        arm, batch_id="BX", env_class="tabulated", index=3, parent="jobparent",
        manifest_hash="11" * 32, recorded_hash="22" * 32,
    )
    # A substituted manifest must count against the gates: the row exists, fails,
    # and keeps its stage/kind attribution so stage evaluation cannot lose it.
    assert row["pass"] is False
    assert row["stage"] == "L4" and row["kind"] == "f2c_smoke"
    assert row["array_index"] == 3 and row["job_id"] == "jobparent:3"
    assert any("config hash mismatch" in f for f in row["failures"])
    assert ("11" * 32) in row["failures"][0] and ("22" * 32) in row["failures"][0]


def _import_amended_successor() -> Any:
    local_ver_dir = str(EXPERIMENTS_DIR / "wave_f2" / "local_verification")
    if local_ver_dir not in sys.path:
        sys.path.insert(0, local_ver_dir)
    import amended_successor_verification as amended

    return amended


def test_amended_successor_confirmation_manifest_pre_registration(tmp_path: Path) -> None:
    amended = _import_amended_successor()

    arms = amended.build_all_amended_arms(output_dir=tmp_path)
    assert len(arms) == 211
    by_batch: dict[str, int] = {}
    by_stage: dict[str, int] = {}
    for arm in arms:
        by_batch[arm.batch_id] = by_batch.get(arm.batch_id, 0) + 1
        by_stage[arm.stage] = by_stage.get(arm.stage, 0) + 1
    assert by_batch == {
        "A96_B1_L2_REPLICATE": 110,
        "A96_B2_L2_REPLICATE_FIXED": 53,
        "A96_B3_L3_L4": 48,
    }
    assert by_stage == {"L2": 163, "L3": 40, "L4": 8}
    assert all(count <= MAX_ARMS_PER_SUB_WAVE for count in by_batch.values())

    crypt_replicate = [
        a for a in arms
        if a.stage == "L2"
        and a.metadata["stratum"] == "Crypt"
        and a.metadata["evaluation_tier"] == "replicate_ensemble"
    ]
    assert len(crypt_replicate) == 80
    assert {a.metadata["seed"] for a in crypt_replicate} == set(amended.REPLICATE_SEEDS)
    marginal = [
        a for a in arms
        if a.stage == "L2"
        and a.metadata["stratum"] == "ExposedDistal"
        and a.metadata["regime"] == "tissue_robin_inflamed_dtn"
        and a.metadata["supply_mult"] == pytest.approx(1.0)
    ]
    assert len(marginal) == len(amended.REPLICATE_SEEDS)

    layer1 = next(a for a in arms if a.kind == "layer1")
    assert layer1.config["total_time"] == pytest.approx(96.0 * 3600.0)
    assert layer1.config["hdf5.schedule.grid"] == 5760
    assert layer1.config["hdf5.schedule.grid_species"] == ["oxygen"]
    assert "mucosal_retention.enabled" not in layer1.config

    f2b = next(a for a in arms if a.kind == "f2b")
    assert f2b.config["total_time"] == pytest.approx(96.0 * 3600.0)

    manifest = amended.generate_aws_batch_manifest(tmp_path / "generated")
    assert manifest["schema"] == amended.AMENDED_SCHEMA_VERSION
    assert manifest["amendment"]["evaluation_horizon_h"] == pytest.approx(92.0)
    assert manifest["amendment"]["terminal_window_h"] == [86.0, 92.0]
    for batch_id, count in by_batch.items():
        payload = json.loads((tmp_path / "generated" / f"manifest_{batch_id}.json").read_text(encoding="utf-8"))
        assert payload["arm_count"] == count


def test_amended_o2_gate_ignores_internal_events_but_enforces_closure() -> None:
    amended = _import_amended_successor()
    metrics = {
        "termination_cause": "horizon_reached",
        "final_n": 100,
        "k_micro_cells": 95.0,
        "k_micro_per_mm2": 15000.0,
        "finite_nonnegative_rates": True,
        "negative_o2_excursions": 75,
        "max_clip_to_flux_ratio": 0.0,
        "strict_zero_clip_violation": False,
        "cumulative_immigrations": 0,
        "halt_reason_code": 0,
        "o2_delivery_infeasible_cumulative": 0.0,
        "species_table_present": True,
        "oxygen_grid_present": True,
        "terminal_o2_negative_cells": 0,
        "terminal_window_regression_slope_per_h": 0.01,
    }
    assert amended.evaluate_amended_layer1_arm(metrics, include_slope=True)["pass"] is True

    infeasible = dict(metrics, o2_delivery_infeasible_cumulative=1.0)
    gate = amended.evaluate_amended_layer1_arm(infeasible, include_slope=True)
    assert gate["pass"] is False
    assert "o2_delivery_infeasible" in gate["failure_reasons"]

    negative_grid = dict(metrics, terminal_o2_negative_cells=1)
    gate = amended.evaluate_amended_layer1_arm(negative_grid, include_slope=True)
    assert gate["pass"] is False
    assert "terminal_o2_not_positive" in gate["failure_reasons"]

    clipped = dict(metrics, strict_zero_clip_violation=True)
    gate = amended.evaluate_amended_layer1_arm(clipped, include_slope=True)
    assert gate["pass"] is False
    assert "strict_zero_reaction_clip" in gate["failure_reasons"]

    nan_count = dict(metrics, o2_delivery_infeasible_cumulative=float("nan"))
    gate = amended.evaluate_amended_layer1_arm(nan_count, include_slope=True)
    assert gate["pass"] is False
    assert "o2_delivery_infeasible" in gate["failure_reasons"]

    oxygen_free = dict(
        metrics,
        oxygen_species_present=False,
        species_table_present=True,
        o2_delivery_infeasible_cumulative=None,
        oxygen_grid_present=False,
        terminal_o2_negative_cells=None,
    )
    gate = amended.evaluate_amended_layer1_arm(
        oxygen_free, include_slope=True, require_oxygen=False
    )
    assert gate["pass"] is True

    missing_table = dict(oxygen_free, species_table_present=False)
    gate = amended.evaluate_amended_layer1_arm(
        missing_table, include_slope=True, require_oxygen=False
    )
    assert gate["pass"] is False
    assert "species_closure_table_missing" in gate["failure_reasons"]


def test_amended_ensemble_slope_and_paired_inv_a2_statistics() -> None:
    amended = _import_amended_successor()

    def row(seed: int, slope: float, k: float, stratum: str = "Crypt") -> dict[str, Any]:
        return {
            "stage": "L3",
            "pass": True,
            "metadata": {"stratum": stratum, "seed": seed},
            "metrics": {
                "terminal_window_regression_slope_per_h": slope,
                "k_micro_per_mm2": k,
            },
        }

    passing = [row(seed, 0.01, 100.0) for seed in range(10)]
    ensemble = amended.evaluate_ensemble_slopes(passing)
    assert ensemble["pass"] is True
    assert ensemble["slope_mean_ci95"]["mean"] == pytest.approx(0.01)

    wide = [row(seed, 0.01 + (0.08 if seed % 2 else -0.08), 100.0) for seed in range(10)]
    assert amended.evaluate_ensemble_slopes(wide)["pass"] is False
    too_few = passing[:9]
    assert amended.evaluate_ensemble_slopes(too_few)["pass"] is False

    l3_rows = []
    for seed in amended.L3_SEEDS:
        crypt_k = 100.0 + (seed - amended.L3_SEEDS[0])
        exposed_k = crypt_k + 20.0 + (5.0 if seed % 2 else -5.0)
        l3_rows.append(row(seed, 0.01, crypt_k, "Crypt"))
        l3_rows.append(row(seed, 0.01, exposed_k, "ExposedDistal"))
    verdict = amended.evaluate_l3_amended(l3_rows)
    assert verdict["pass"] is True
    assert verdict["paired_inv_a2"]["margin_mean_ci95"]["lower"] > 0.0
    assert verdict["paired_inv_a2"]["per_seed_positive"] == 20

    inverted = []
    for seed in amended.L3_SEEDS:
        inverted.append(row(seed, 0.01, 200.0, "Crypt"))
        inverted.append(row(seed, 0.01, 100.0, "ExposedDistal"))
    bad = amended.evaluate_l3_amended(inverted)
    assert bad["pass"] is False
    assert len(bad["paired_inv_a2"]["realization_level_inversion_seeds"]) == 20


def test_amended_campaign_requires_complete_l2_l3_l4_evidence() -> None:
    amended = _import_amended_successor()
    l3_rows = []
    for seed in amended.L3_SEEDS:
        for stratum, k in (("Crypt", 100.0), ("ExposedDistal", 120.0)):
            l3_rows.append({
                "stage": "L3",
                "pass": True,
                "metadata": {"stratum": stratum, "seed": seed},
                "metrics": {
                    "terminal_window_regression_slope_per_h": 0.01,
                    "k_micro_per_mm2": k,
                },
            })
    l3_only = amended.evaluate_amended_campaign(l3_rows)
    assert l3_only["stages"]["L3"]["pass"] is True
    assert l3_only["complete_evidence"] is False
    assert l3_only["overall_pass"] is False


def test_f2a_demographic_luminal_robin_pairs_with_disabled_carbon_z_gradient() -> None:
    """Regression: the binary rejects lumen_top_carbon_robin combined with the
    parser-default carbon z-gradient fail-closed. Every generated arm carrying
    the luminal Robin boundary must explicitly disable the z-gradient (the
    verified verification-campaign contract), and Exposed-stratum arms must
    actually carry the pair so this cannot pass vacuously."""
    from wave_f2.configs import build_f2a_sub_wave_configs

    n_robin = 0
    n_arms = 0
    for sub_wave in (
        "F2a_knots_anoxic",
        "F2a_knots_healthy_dtn",
        "F2a_knots_inflamed_dtn",
        "F2a_knots_antibiotic_dtn",
    ):
        for arm in build_f2a_sub_wave_configs(sub_wave, wave_f0_signed_bio_dt=60.0):
            n_arms += 1
            cfg = arm.config
            if cfg.get("mucus_dualzone.lumen_top_carbon_robin") is True:
                n_robin += 1
                assert cfg.get("carbon_z_gradient") is False, (
                    f"{arm.arm_id}: luminal Robin boundary without carbon_z_gradient=False "
                    "(binary rejects the combination fail-closed)"
                )
                assert "mucus_dualzone.lumen_top_carbon_conc_mol_m3" in cfg
    # 3 strata x 4 regimes x 5 knots x 10 seeds; Exposed strata are 2/3 of arms
    assert n_arms == 600
    assert n_robin == 400
