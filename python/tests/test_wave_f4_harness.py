"""Unit and end-to-end tests for Cycle 8 Wave F4 post-fix prophage & comparator GPU harness."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from experiments.wave_f4 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION,
    COMPARATOR_MIN_SURVIVAL_FRACTION,
    DRY_RUN_COMPARATOR_TAG,
    MAX_GPU_ARMS_PER_WAVE,
    MAX_GPU_HOURS_PER_WAVE,
    STRATIFIED_PROPHAGE_ENDPOINTS,
    TIER1_LABEL,
    TIER2_LABEL,
    WAVE_F4B_SUB_WAVES,
)
from experiments.wave_f4.configs import (
    build_f4a_configs,
    build_f4b_sub_wave_configs,
    format_cole1_candidate_id,
    make_dry_run_comparator_selection,
    retardation_from_pI,
    validate_comparator_selection_record,
    validate_wave_f4_config,
)
from experiments.wave_f4.evaluators import (
    _build_poisson_reconciliation_gate,
    assert_stratified_prophage_summary,
    evaluate_f4a,
    evaluate_f4b,
    inspect_wave_f4_arm_hdf5,
    validate_f4_prelaunch,
)
from experiments.wave_f4.manifests import (
    assert_no_quarantined_constants,
    build_f4a_manifest,
    build_f4b_manifest,
    dumps_strict_json,
    write_f4a_manifest,
    write_f4b_manifests,
)
from experiments.wave_f4.orchestrate import main as orchestrate_main
from experiments.wave_f4.power_and_tost import (
    bootstrap_ci,
    bootstrap_ratio_ci,
    exact_poisson_telemetry_check,
    exact_poisson_two_sided_pvalue,
    holm_bonferroni_adjust,
    paired_effect_size_dz,
    paired_mde_dz,
    tost_equivalence,
    two_by_two_paired_interaction,
    wilson_ci,
)
from experiments.wave_f4.stage_f4b_canaries import (
    build_canary_manifest,
    select_canary_arms,
)
from experiments.wave_f4.verify_f4b_startup_smoke import (
    TARGET_CELLS,
    nonstatistical_evaluator_failures,
    prepare_input,
    select_representative_arms,
    smoke_one,
)

MOCK_ARCHIVAL_DIGEST = "sha256:" + "a" * 64
MOCK_ARCHIVAL_IMAGE = (
    f"123456789012.dkr.ecr.us-east-1.amazonaws.com/gut-ibm@{MOCK_ARCHIVAL_DIGEST}"
)


class _MockEcrClient:
    """Fake boto3 ECR client for offline archival image verification tests."""

    def __init__(self, tags: list[str] | None = None) -> None:
        self._tags = tags if tags is not None else ["campaign-wave-f4-f301ab4f-20260415"]

    def describe_images(
        self,
        *,
        registryId: str | None = None,
        repositoryName: str,
        imageIds: list[dict[str, str]],
    ) -> dict[str, Any]:
        del registryId
        return {
            "imageDetails": [
                {
                    "repositoryName": repositoryName,
                    "imageDigest": imageIds[0]["imageDigest"],
                    "imageTags": list(self._tags),
                }
            ]
        }


def _write_synthetic_wave_f4_h5(
    path: Path,
    *,
    competitors_init: int = 80,
    competitors_day5: int = 40,
    competitors_final: int = 35,
    lysogens_init: int = 100,
    lysogens_day5: int = 50,
    lysogens_final: int = 45,
    inducible_seconds: float = 1.0e8,
    spont_exp: float = 1.0,
    nuc_exp: float = 8.0,
    ros_exp: float = 0.80131,
    exo_exp: float = 0.0,
    pro_obs: float = 10.0,
    lytic_kills: float = 25.0,
    lysogen_conv: float = 4.0,
    virions_rel: float = 500.0,
    sos_sec: float = 2.0e8,
    sos_exp: float = 50.0,
    sos_obs: float = 50.0,
    o2_clip: float = 0.0,
    glucose_clip: float = 1.0e-9,
    glucose_scale: float = 1.0e-3,
    termination_code: int = 0,
    include_agents_layer: bool = True,
    include_summary_n_lysogens: bool = False,
) -> Path:
    """Create a schema-valid synthetic Stage-0 Wave F4 HDF5 file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    pro_exp_tot = spont_exp + nuc_exp + ros_exp + exo_exp
    species_names = np.array([b"O2", b"Glucose", b"Virions"])
    with h5py.File(path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(termination_code))

        summary = handle.create_group("summary")
        agents = handle.create_group("agents") if include_agents_layer else None
        steps_spec = [
            ("step_000000", 0.0, competitors_init, lysogens_init, False),
            ("step_007200", 432000.0, competitors_day5, lysogens_day5, False),
            ("step_014400", 864000.0, competitors_final, lysogens_final, True),
        ]
        for step_name, t_s, comp_n, lys_n, is_last in steps_spec:
            grp = summary.create_group(step_name)
            grp.attrs["time"] = t_s
            grp.create_dataset("n_by_type", data=np.array([50, 50, comp_n, 0], dtype=np.int32))
            if include_summary_n_lysogens:
                grp.create_dataset("n_lysogens", data=np.int32(lys_n))
            if agents is not None:
                # Mirror src/io/hdf5_writer.cpp /agents/<step> layout, including 5 dead
                # lysogens (PhenoState::DEAD == 3) that must be excluded from live counts.
                n_dead_lys = 5
                n_non_lys = 10
                total_a = lys_n + n_dead_lys + n_non_lys
                ag = agents.create_group(step_name)
                states = np.zeros(total_a, dtype=np.uint8)
                states[lys_n : lys_n + n_dead_lys] = 3  # PhenoState::DEAD
                has_ind = np.zeros(total_a, dtype=np.uint8)
                has_ind[: lys_n + n_dead_lys] = 1
                has_imm = np.zeros(total_a, dtype=np.uint8)
                has_imm[: lys_n + n_dead_lys] = 1
                ag.create_dataset("state", data=states)
                ag.create_dataset("has_inducible_prophage", data=has_ind)
                ag.create_dataset("has_prophage_immunity", data=has_imm)

            ev = grp.create_group("events")
            scale = 1.0 if is_last else 0.0
            ev.create_dataset("cumulative_prophage_inducible_bacterium_seconds", data=inducible_seconds * scale)
            ev.create_dataset("cumulative_prophage_spontaneous_expected_events", data=spont_exp * scale)
            ev.create_dataset("cumulative_prophage_nuclease_expected_events", data=nuc_exp * scale)
            ev.create_dataset("cumulative_prophage_ros_expected_events", data=ros_exp * scale)
            ev.create_dataset("cumulative_prophage_exogenous_expected_events", data=exo_exp * scale)
            ev.create_dataset("prophage_expected_events_total", data=pro_exp_tot * scale)
            ev.create_dataset("cumulative_prophage_expected_events_total", data=pro_exp_tot * scale)
            ev.create_dataset("cumulative_prophage_inductions", data=pro_obs * scale)
            ev.create_dataset("cumulative_prophage_lytic_kills", data=lytic_kills * scale)
            ev.create_dataset("cumulative_prophage_lysogen_conversions", data=lysogen_conv * scale)
            ev.create_dataset("cumulative_virions_released", data=virions_rel * scale)
            ev.create_dataset("cumulative_sos_eligible_bacterium_seconds", data=sos_sec * scale)
            ev.create_dataset("sos_expected_events_total", data=sos_exp * scale)
            ev.create_dataset("cumulative_sos_expected_events_total", data=sos_exp * scale)
            ev.create_dataset("cumulative_sos_inductions", data=sos_obs * scale)

            if is_last:
                flux = grp.create_group("nutrient_flux")
                flux.create_dataset("species_names", data=species_names)
                flux.create_dataset("reaction_clip_cumulative", data=np.array([o2_clip, glucose_clip, 0.0]))
                flux.create_dataset("boundary_cumulative", data=np.array([1.0e-3, glucose_scale, 0.0]))
                flux.create_dataset("gradient_source_cumulative", data=np.array([0.0, 0.0, 0.0]))
                flux.create_dataset("agent_uptake_cumulative", data=np.array([5.0e-4, glucose_scale, 0.0]))
                flux.create_dataset("negative_o2_excursion_count", data=np.int64(0))
    return path


def _make_signed_passing_selection(
    *,
    pI: float = 6.5,
    burst_size: float = 5.0e4,
    survival: float = 0.90,
    retention: float = 0.45,
) -> dict[str, Any]:
    """Return a signed passing F4a comparator selection record for F4b tests."""
    return {
        "schema_version": "wave_f4a_comparator_selection.v1",
        "status": "PASSED_F4A_COMPARATOR_GATE",
        "production_tag": "PRODUCTION_SIGNED_F4A",
        "comparator_gate_passed": True,
        "selected_comparator": {
            "candidate_id": format_cole1_candidate_id(pI, burst_size),
            "plasmid": "ColE1",
            "cole1_pI": pI,
            "cole1_retardation": retardation_from_pI(pI),
            "cole1_burst_size": burst_size,
            "competitor_survival_fraction": survival,
            "day5_lysogen_retention_median": retention,
            "day5_lysogen_retention_pass_fraction": 0.90,
            "passes_comparator_gate": True,
        },
        "gate_thresholds": {
            "min_competitor_survival_fraction": COMPARATOR_MIN_SURVIVAL_FRACTION,
            "min_day5_lysogen_retention_fraction": COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION,
        },
    }


# ---------------------------------------------------------------------------
# 1. Stage F4a & F4b config generation, GPU arm/hour caps, and Stage-0 pins
# ---------------------------------------------------------------------------


def test_f4a_configs_structure_arm_count_and_stage0_pins() -> None:
    arms = build_f4a_configs(bio_dt_s=60.0)
    assert len(arms) == 100
    assert len(arms) <= MAX_GPU_ARMS_PER_WAVE

    cole1_arms = [a for a in arms if a.treatment == "cole1"]
    b12_arms = [a for a in arms if a.treatment != "cole1"]
    assert len(cole1_arms) == 40
    assert len(b12_arms) == 60

    # Verify exact 2x2 ColE1 pI x burst mapping onto C++ plasmid_overrides
    cand_ids = sorted({a.metadata["comparator_candidate_id"] for a in cole1_arms})
    assert len(cand_ids) == 4
    expected_ret = {
        9.0: retardation_from_pI(9.0),
        6.5: retardation_from_pI(6.5),
    }
    assert math.isclose(expected_ret[9.0], 50.224730051998456, rel_tol=1e-12)
    assert math.isclose(expected_ret[6.5], 2.0357177004872127, rel_tol=1e-12)

    for arm in cole1_arms:
        overrides = arm.config["plasmid_overrides"]["ColE1"]
        assert "pI" not in overrides
        pI = arm.metadata["cole1_pI"]
        assert math.isclose(overrides["retardation"], expected_ret[pI], rel_tol=1e-12)
        assert overrides["burst_size"] == arm.metadata["cole1_burst_size"]

    # Verify Stage-0 DtN O2, clip cap, gpu_enabled, bio_dt, ros_hazard_scale, no legacy keys
    for arm in arms:
        cfg = arm.config
        assert cfg["gpu_enabled"] is True
        assert cfg["bio_dt"] == 60.0
        assert cfg["oxygen.preset"] == "tissue_robin_healthy_dtn"
        assert cfg["closure.all_species_clip_to_flux_max"] <= 1.0e-4
        assert "ros_hazard_scale" in cfg["prophage"]
        assert "ros_damage_weight" not in cfg["prophage"]
        assert "sos_cross_induction_rate" not in cfg.get("bacteriocin", {})
        validate_wave_f4_config(cfg, context=arm.arm_id, expect_dnase_damage=(arm.treatment == "cole2"))


def test_f4a_manifest_caps_tier_label_and_biosafety_boundaries(tmp_path: Path) -> None:
    manifest, arms = build_f4a_manifest(
        bio_dt_s=60.0,
        image=MOCK_ARCHIVAL_IMAGE,
        ecr=_MockEcrClient(),
    )
    assert len(arms) == 100
    assert manifest["statistical_tier"] == TIER1_LABEL
    assert manifest["barred_from_manuscript_null_or_interaction_claims"] is True
    assert manifest["total_arms"] == 100
    assert manifest["total_arms"] <= MAX_GPU_ARMS_PER_WAVE
    assert manifest["compute"]["estimated_gpu_hours"] <= MAX_GPU_HOURS_PER_WAVE
    assert manifest["biosafety_scope_boundaries"] == BIOSAFETY_SCOPE_BOUNDARIES
    assert manifest["bio_dt_s"] == 60.0
    assert manifest["pending_wave_f0_lock"] is True

    # Write & validate round-trip
    out = write_f4a_manifest(
        tmp_path,
        bio_dt_s=60.0,
        image=MOCK_ARCHIVAL_IMAGE,
        ecr=_MockEcrClient(),
    )
    loaded = json.loads((tmp_path / out["manifest_file"]).read_text(encoding="utf-8"))
    verdict = validate_f4_prelaunch(
        loaded,
        config_root=tmp_path,
        ecr=_MockEcrClient(),
        allow_pending_wave_f0_lock=True,
    )
    assert verdict["passed"] is True
    assert verdict["total_arms"] == 100

    # Reject pending_wave_f0_lock=True when signed lock is required
    mock_ecr = _MockEcrClient()
    with pytest.raises(ValueError, match="pending_wave_f0_lock"):
        validate_f4_prelaunch(
            loaded,
            config_root=tmp_path,
            ecr=mock_ecr,
            allow_pending_wave_f0_lock=False,
        )


def test_f4b_fail_closed_comparator_gate_and_dry_run_tagging(tmp_path: Path) -> None:
    # 1. Missing comparator selection raises
    with pytest.raises((TypeError, ValueError)):
        build_f4b_sub_wave_configs("F4b_primary", comparator_selection=None)

    # 2. Low survival (< 80%) raises
    bad_surv = _make_signed_passing_selection(survival=0.70, retention=0.50)
    with pytest.raises(ValueError, match="survival"):
        validate_comparator_selection_record(bad_surv)

    # 3. Low day-5 lysogen retention (< 10%) raises
    bad_ret = _make_signed_passing_selection(survival=0.90, retention=0.05)
    with pytest.raises(ValueError, match="lysogen"):
        validate_comparator_selection_record(bad_ret)

    # 4. Dry-run comparator rejected unless allow_dry_run=True
    dry = make_dry_run_comparator_selection(pI=6.5, burst_size=5.0e4)
    assert dry["production_tag"] == DRY_RUN_COMPARATOR_TAG
    with pytest.raises(ValueError, match="NOT_FOR_PRODUCTION"):
        validate_comparator_selection_record(dry, allow_dry_run=False)

    # 5. Dry-run F4b manifest is tagged NOT_FOR_PRODUCTION and fails production prelaunch
    dry_manifest, _ = build_f4b_manifest(
        "F4b_primary",
        comparator_selection=dry,
        allow_dry_run_comparator=True,
        bio_dt_s=60.0,
        image=MOCK_ARCHIVAL_IMAGE,
        ecr=_MockEcrClient(),
    )
    assert dry_manifest["production_tag"] == DRY_RUN_COMPARATOR_TAG
    mock_ecr = _MockEcrClient()
    with pytest.raises(ValueError, match="NOT_FOR_PRODUCTION"):
        validate_f4_prelaunch(
            dry_manifest,
            require_config_root=False,
            ecr=mock_ecr,
            allow_dry_run_comparator=False,
        )

    # 6. Signed passing selection builds both F4b_primary and F4b_interaction <= 160 arms and <= 50 GPU-h
    good_sel = _make_signed_passing_selection(pI=6.5, burst_size=5.0e4)
    written = write_f4b_manifests(
        tmp_path,
        comparator_selection=good_sel,
        sub_waves=WAVE_F4B_SUB_WAVES,
        wave_f0_signed_bio_dt=60.0,
        image=MOCK_ARCHIVAL_IMAGE,
        ecr=_MockEcrClient(),
    )
    for sw in WAVE_F4B_SUB_WAVES:
        mpath = tmp_path / written["sub_waves"][sw]["manifest_file"]
        m = json.loads(mpath.read_text(encoding="utf-8"))
        assert m["statistical_tier"] == TIER2_LABEL
        assert m["total_arms"] == 140
        assert m["total_arms"] <= MAX_GPU_ARMS_PER_WAVE
        assert m["compute"]["estimated_gpu_hours"] <= MAX_GPU_HOURS_PER_WAVE
        assert m["biosafety_scope_boundaries"] == BIOSAFETY_SCOPE_BOUNDARIES
        assert m["pending_wave_f0_lock"] is False
        res = validate_f4_prelaunch(
            m,
            config_root=tmp_path,
            ecr=_MockEcrClient(),
            allow_pending_wave_f0_lock=False,
        )
        assert res["passed"] is True


# ---------------------------------------------------------------------------
# 2. Prelaunch fail-closed rejection tests (caps, legacy keys, ECR, biosafety)
# ---------------------------------------------------------------------------


def test_prelaunch_rejects_cap_legacy_ecr_biosafety_and_quarantine() -> None:
    base, _ = build_f4a_manifest(
        wave_f0_signed_bio_dt=60.0,
        image=MOCK_ARCHIVAL_IMAGE,
        ecr=_MockEcrClient(),
    )

    # Over 160 arms
    over_arms = copy.deepcopy(base)
    over_arms["arms"] = over_arms["arms"] + over_arms["arms"][:61]
    over_arms["total_arms"] = len(over_arms["arms"])
    with pytest.raises(ValueError, match="160"):
        validate_f4_prelaunch(over_arms, require_config_root=False, skip_aws=True)

    # Over 50 GPU-h
    over_gpu = copy.deepcopy(base)
    over_gpu["compute"]["estimated_gpu_hours"] = 55.0
    with pytest.raises(ValueError, match="GPU-h"):
        validate_f4_prelaunch(over_gpu, require_config_root=False, skip_aws=True)

    # Mutable ECR tag
    with pytest.raises(ValueError, match="archival"):
        validate_f4_prelaunch(
            base,
            require_config_root=False,
            ecr=_MockEcrClient(tags=["latest"]),
        )

    # Missing / mutated biosafety_scope_boundaries
    bad_bio = copy.deepcopy(base)
    bad_bio["biosafety_scope_boundaries"] = {"conjugation_modeled": 0}
    with pytest.raises(ValueError, match="biosafety_scope_boundaries"):
        validate_f4_prelaunch(bad_bio, require_config_root=False, skip_aws=True)

    # Excluded positive control WS2A-ColB-FepA
    bad_ctrl = copy.deepcopy(base)
    bad_ctrl["arms"][0]["treatment"] = "WS2A-ColB-FepA"
    with pytest.raises(ValueError, match="Excluded positive control"):
        validate_f4_prelaunch(bad_ctrl, require_config_root=False, skip_aws=True)

    # Legacy config keys & immunity symmetry rejected by validate_wave_f4_config
    arm0_cfg = copy.deepcopy(build_f4a_configs(bio_dt_s=60.0)[0].config)
    bad_ros = copy.deepcopy(arm0_cfg)
    bad_ros["prophage"]["ros_damage_weight"] = 0.5
    with pytest.raises(ValueError, match="ros_damage_weight"):
        validate_wave_f4_config(bad_ros, context="bad_ros")

    bad_sos = copy.deepcopy(arm0_cfg)
    bad_sos.setdefault("bacteriocin", {})["sos_cross_induction_rate"] = 1.0e-4
    with pytest.raises(ValueError, match="sos_cross_induction_rate"):
        validate_wave_f4_config(bad_sos, context="bad_sos")

    bad_o2 = copy.deepcopy(arm0_cfg)
    bad_o2["oxygen.preset"] = "neumann_legacy"
    with pytest.raises(ValueError, match="tissue_robin_healthy_dtn"):
        validate_wave_f4_config(bad_o2, context="bad_o2")

    bad_imm = copy.deepcopy(arm0_cfg)
    bad_imm["prophage"]["nuclease_damage_weight"] = 1.0
    with pytest.raises(ValueError, match="nuclease_only_immunity"):
        validate_wave_f4_config(bad_imm, context="bad_imm", expect_dnase_damage=False)

    # Quarantined constant guard (constructed dynamically to keep source clean)
    q1 = "3." + "139272e-08"
    q2 = "1." + "9e-07"
    with pytest.raises(ValueError, match="quarantined"):
        assert_no_quarantined_constants(f'{{"k": {q1}}}', context="test_q1")
    with pytest.raises(ValueError, match="quarantined"):
        assert_no_quarantined_constants(f'{{"k": {q2}}}', context="test_q2")

    # Strict JSON forbids NaN
    strict_text = dumps_strict_json({"a": math.nan, "b": 1.5})
    assert "NaN" not in strict_text
    assert json.loads(strict_text)["a"] is None


# ---------------------------------------------------------------------------
# 3. Exact Poisson telemetry & Tier-2 statistics (Holm, MDE, TOST, 2x2)
# ---------------------------------------------------------------------------


def test_exact_poisson_matches_wave_f0_diagnosis_and_rejects_miscalibration() -> None:
    # Exact F0-6 reference cases from wave_f0_early_failure_diagnosis.md
    cases = [
        (13, 9.80131, 0.3332, True),
        (2, 2.26907, 1.0000, True),
        (51, 51.84058, 1.0000, True),
        (89, 74.76117, 0.1049, True),
    ]
    for obs, exp, ref_p, should_pass in cases:
        p = exact_poisson_two_sided_pvalue(obs, exp)
        assert abs(p - ref_p) < 1e-3, f"obs={obs}, exp={exp}: got p={p}, expected {ref_p}"
        chk = exact_poisson_telemetry_check(obs, exp, channel="prophage")
        assert chk["passed"] is should_pass

    # Systematic 3x miscalibration -> FAIL
    bad = exact_poisson_telemetry_check(30, 9.80131, channel="prophage")
    assert bad["passed"] is False
    assert bad["p_value"] < 0.01
    assert abs(bad["z_score"]) > 3.0

    # Zero expected with non-zero observed -> FAIL
    bad_zero = exact_poisson_telemetry_check(1, 0.0, channel="prophage")
    assert bad_zero["passed"] is False


def test_holm_mde_tost_and_paired_2x2_math() -> None:
    # Holm-Bonferroni reference values
    adj = holm_bonferroni_adjust([0.005, 0.02, 0.03, 0.20])
    assert pytest.approx(adj, abs=1e-9) == [0.02, 0.06, 0.06, 0.20]

    # Paired MDE d_z at n=20 (alpha=0.05 two-sided, power=0.80)
    mde_unadj = paired_mde_dz(20, alpha=0.05, power=0.80, n_comparisons=1)
    mde_holm4 = paired_mde_dz(20, alpha=0.05, power=0.80, n_comparisons=4)
    assert 0.64 < mde_unadj < 0.68
    assert 0.78 < mde_holm4 < 0.85

    # Paired effect size d_z and Wilson/bootstrap CIs
    deltas = np.array([2.1, 1.9, 2.3, 1.8, 2.0, 2.2, 1.7, 2.4, 2.0, 1.9] * 2)
    eff = paired_effect_size_dz(deltas, n_boot=500, seed=7)
    assert eff["n_pairs"] == 20
    assert eff["d_z"] > 5.0
    assert eff["p_value_paired_t"] < 1e-6
    assert eff["analytical_ci95"]["ci_low"] < eff["mean_diff"] < eff["analytical_ci95"]["ci_high"]
    assert wilson_ci(9, 10)["ci_low"] > 0.5
    bci = bootstrap_ci(deltas, n_boot=400, seed=11)
    assert bci["ci_low"] < float(np.mean(deltas)) < bci["ci_high"]

    # TOST equivalence: equivalent vs non-equivalent
    rng = np.random.default_rng(123)
    small_noise = rng.normal(loc=0.0, scale=0.15, size=20)
    eq = tost_equivalence(small_noise, delta_low=-0.5, delta_high=0.5)
    assert eq["equivalent"] is True
    assert eq["p_tost"] < 0.05

    large_shift = rng.normal(loc=1.2, scale=0.2, size=20)
    neq = tost_equivalence(large_shift, delta_low=-0.5, delta_high=0.5)
    assert neq["equivalent"] is False

    # 2x2 paired interaction: pure additive -> TOST equivalent; strong interaction -> detected
    base = np.linspace(1.0, 2.0, 20)
    add_res = two_by_two_paired_interaction(
        base,
        base + 3.0,
        base + 5.0,
        base + 8.0 + rng.normal(0.0, 0.05, 20),
        tost_bounds=(-0.5, 0.5),
        n_boot=400,
        seed=5,
    )
    assert add_res["tost_equivalence"]["equivalent"] is True

    int_res = two_by_two_paired_interaction(
        base,
        base + 3.0,
        base + 5.0,
        base + 14.0 + rng.normal(0.0, 0.2, 20),
        tost_bounds=(-0.5, 0.5),
        n_boot=400,
        seed=5,
    )
    assert abs(int_res["mean_diff"] - 6.0) < 0.5
    assert int_res["p_value_paired_t"] < 1e-6
    assert int_res["tost_equivalence"]["equivalent"] is False


# ---------------------------------------------------------------------------
# 4. Stratified 4-endpoint evaluators (F4a + F4b) & anti-conflation guardrail
# ---------------------------------------------------------------------------


def test_assert_stratified_prophage_summary_rejects_unstratified_claims() -> None:
    bad_summary = {
        "cole2_suppresses_phage": True,
        "stratified_endpoints": {
            "primary_prophage_induction": {},
            "lysogen_normalized_hazard": {"h_nuclease": 1e-8, "h_spont": 1e-9, "h_ros": 1e-10},
            "secondary_lytic_kills": {},
            "lysogenic_conversions": {},
        },
    }
    with pytest.raises(ValueError, match="(?i)unstratified"):
        assert_stratified_prophage_summary(bad_summary)

    unflagged = {
        "stratified_endpoints": {
            "primary_prophage_induction": {},
            "secondary_lytic_kills": {},
        }
    }
    with pytest.raises(ValueError, match="reservoir_depletion_stratified"):
        assert_stratified_prophage_summary(unflagged)

    missing_endpoint = {
        "reservoir_depletion_stratified": True,
        "unstratified_suppression_claim_barred": True,
        "stratified_endpoints": {
            "primary_prophage_induction": {},
            "secondary_lytic_kills": {},
        },
    }
    with pytest.raises(ValueError, match="omits required stratified prophage endpoint"):
        assert_stratified_prophage_summary(missing_endpoint)


def test_evaluate_f4a_selects_comparator_and_checks_shielding(tmp_path: Path) -> None:
    records: list[dict[str, Any]] = []
    # ColE1 candidate 1 (pI=9.0, burst=1e5): extinct -> fails comparator gate
    c_fail = format_cole1_candidate_id(9.0, 1.0e5)
    for i in range(5):
        h5 = _write_synthetic_wave_f4_h5(
            tmp_path / f"fail_{i}.h5",
            competitors_day5=0,
            competitors_final=0,
            lysogens_day5=2,
            nuc_exp=0.0,
            spont_exp=2.0,
            ros_exp=0.5,
            pro_obs=3.0,
        )
        records.append(
            {
                "arm_id": f"f4a_cole1_fail_{i}",
                "seed": 20280401 + i,
                "treatment": "cole1",
                "b12_label": "1pM",
                "community": "human_commensal",
                "producer_state": "susceptible",
                "comparator_candidate_id": c_fail,
                "cole1_pI": 9.0,
                "cole1_burst_size": 1.0e5,
                "h5_path": str(h5),
            }
        )

    # ColE1 candidate 2 (pI=6.5, burst=5e4): 100% survival & 55% day-5 lysogen retention -> PASS
    c_pass = format_cole1_candidate_id(6.5, 5.0e4)
    for i in range(5):
        h5 = _write_synthetic_wave_f4_h5(
            tmp_path / f"pass_{i}.h5",
            competitors_day5=45,
            competitors_final=40,
            lysogens_day5=55,
            nuc_exp=0.0,
            spont_exp=2.0,
            ros_exp=0.5,
            pro_obs=2.0,
        )
        records.append(
            {
                "arm_id": f"f4a_cole1_pass_{i}",
                "seed": 20280401 + i,
                "treatment": "cole1",
                "b12_label": "1pM",
                "community": "human_commensal",
                "producer_state": "susceptible",
                "comparator_candidate_id": c_pass,
                "cole1_pI": 6.5,
                "cole1_burst_size": 5.0e4,
                "h5_path": str(h5),
            }
        )

    # ColE2 1pM (high nuclease induction) vs 1uM (>= 95% B12 shielding attenuation)
    for i in range(5):
        h5_1pm = _write_synthetic_wave_f4_h5(
            tmp_path / f"cole2_1pm_{i}.h5",
            nuc_exp=40.0,
            spont_exp=1.0,
            ros_exp=0.5,
            pro_obs=42.0,
            lytic_kills=120.0,
            lysogen_conv=8.0,
        )
        records.append(
            {
                "arm_id": f"f4a_cole2_1pm_{i}",
                "seed": 20280401 + i,
                "treatment": "cole2",
                "b12_label": "1pM",
                "community": "human_commensal",
                "producer_state": "susceptible",
                "h5_path": str(h5_1pm),
            }
        )
        h5_1um = _write_synthetic_wave_f4_h5(
            tmp_path / f"cole2_1um_{i}.h5",
            nuc_exp=0.5,
            spont_exp=1.0,
            ros_exp=0.5,
            pro_obs=2.0,
            lytic_kills=4.0,
            lysogen_conv=1.0,
        )
        records.append(
            {
                "arm_id": f"f4a_cole2_1um_{i}",
                "seed": 20280401 + i,
                "treatment": "cole2",
                "b12_label": "1uM",
                "community": "human_commensal",
                "producer_state": "susceptible",
                "h5_path": str(h5_1um),
            }
        )

    # Default expected_arm_ids (full 100-arm F4a wave) fails closed on partial input
    # AND must not sign comparator_gate_passed=True or emit an F4b-unlocking artifact.
    inc_sel_path = tmp_path / "incomplete_f4a_selection.json"
    incomplete = evaluate_f4a(records, output_selection_path=inc_sel_path, n_bootstrap=200)
    assert incomplete["passed"] is False
    assert incomplete["completeness"]["wave_complete"] is False
    assert incomplete["comparator_selection"]["comparator_gate_passed"] is False
    assert incomplete["comparator_selection"]["status"] == "FAILED_F4A_COMPARATOR_GATE"
    assert inc_sel_path.exists()
    with pytest.raises(ValueError, match="did not pass"):
        validate_comparator_selection_record(json.loads(inc_sel_path.read_text(encoding="utf-8")))

    sel_path = tmp_path / "f4a_comparator_selection.json"
    expected_ids = [r["arm_id"] for r in records]
    report = evaluate_f4a(
        records,
        expected_arm_ids=expected_ids,
        output_selection_path=sel_path,
        n_bootstrap=300,
    )
    assert report["statistical_tier"] == TIER1_LABEL
    assert report["passed"] is True
    assert report["comparator_selection"]["comparator_gate_passed"] is True
    assert report["comparator_selection"]["selected_comparator"]["candidate_id"] == c_pass
    assert report["b12_shielding_check"]["passed"] is True
    assert report["b12_shielding_check"]["pooled_attenuation"] >= 0.95
    assert sel_path.exists()

    # Verify the signed selection unlocks F4b generation
    signed = json.loads(sel_path.read_text(encoding="utf-8"))
    f4b_arms = build_f4b_sub_wave_configs("F4b_primary", comparator_selection=signed)
    assert len(f4b_arms) == 140

    # When only the extinct candidate is evaluated, F4a fails closed & refuses to unlock F4b
    fail_only = [r for r in records if r.get("comparator_candidate_id") != c_pass]
    fail_rep = evaluate_f4a(
        fail_only,
        expected_arm_ids=[r["arm_id"] for r in fail_only],
        n_bootstrap=200,
    )
    assert fail_rep["passed"] is False
    assert fail_rep["comparator_selection"]["comparator_gate_passed"] is False
    with pytest.raises(ValueError, match="did not pass"):
        validate_comparator_selection_record(fail_rep["comparator_selection"])


def test_evaluate_f4b_stratified_endpoints_interactions_and_handoff(tmp_path: Path) -> None:
    rng = np.random.default_rng(42)
    records: list[dict[str, Any]] = []
    seeds = list(range(20280501, 20280521))  # 20 paired Tier-2 confirmatory seeds

    cell_params = {
        ("susceptible", "cole2", "1pM"): (36.0, 1.0, 0.5, 90.0, 6.0),
        ("susceptible", "cole2", "1uM"): (0.6, 1.0, 0.5, 4.0, 1.0),
        ("susceptible", "cole2_kill_null", "1pM"): (0.1, 1.0, 0.5, 3.0, 1.0),
        ("susceptible", "cole2_kill_null", "1uM"): (0.1, 1.0, 0.5, 3.0, 1.0),
        ("susceptible", "matched_non_dnase_comparator", "1pM"): (0.0, 1.0, 0.5, 3.0, 1.0),
        ("susceptible", "matched_non_dnase_comparator", "1uM"): (0.0, 1.0, 0.5, 3.0, 1.0),
        ("susceptible", "null", "1pM"): (0.0, 1.0, 0.5, 3.0, 1.0),
    }
    for (p_state, trt, b12), (nuc, spont, ros, kills, conv) in cell_params.items():
        for s in seeds:
            jitter = float(rng.normal(0.0, 0.05))
            nuc_s = max(0.0, nuc * (1.0 + jitter))
            tot_exp = nuc_s + spont + ros
            pro_obs = float(round(tot_exp))
            h5 = _write_synthetic_wave_f4_h5(
                tmp_path / f"{p_state}_{trt}_{b12}_{s}.h5",
                nuc_exp=nuc_s,
                spont_exp=spont,
                ros_exp=ros,
                pro_obs=pro_obs,
                lytic_kills=kills,
                lysogen_conv=conv,
            )
            records.append(
                {
                    "arm_id": f"f4b_{p_state}_{trt}_{b12}_{s}",
                    "seed": s,
                    "producer_state": p_state,
                    "treatment": trt,
                    "b12_label": b12,
                    "community": "human_commensal",
                    "h5_path": str(h5),
                }
            )

    # Omitting authoritative expected_arm_ids must fail closed (cannot mark complete or pass handoff)
    no_exp_handoff = tmp_path / "no_expected_handoff.json"
    no_exp_rep = evaluate_f4b(
        records,
        output_hazard_handoff_path=no_exp_handoff,
        n_bootstrap=200,
    )
    assert no_exp_rep["passed"] is False
    assert no_exp_rep["completeness"]["wave_complete"] is False
    assert json.loads(no_exp_handoff.read_text(encoding="utf-8"))["status"] == "REJECTED_GATE_FAILED"

    expected_f4b_ids = [r["arm_id"] for r in records]
    handoff_path = tmp_path / "calibrated_prophage_hazard.json"
    report = evaluate_f4b(
        records,
        expected_arm_ids=expected_f4b_ids,
        output_hazard_handoff_path=handoff_path,
        n_bootstrap=300,
        upstream_git_sha="f301ab4f",
        ecr_image=MOCK_ARCHIVAL_IMAGE,
    )
    assert report["statistical_tier"] == TIER2_LABEL
    assert report["passed"] is True
    assert_stratified_prophage_summary(report)
    for ep in STRATIFIED_PROPHAGE_ENDPOINTS:
        assert ep in report["stratified_endpoints"]

    # Check Holm-adjusted p-values, TOST, MDE, & 2x2 interaction verdicts exist
    assert report["pairwise_contrasts"]
    assert report["two_by_two_interactions"]
    first_ep = next(iter(report["pairwise_contrasts"].values()))
    first_c = next(iter(first_ep.values()))
    assert "holm_p_value_paired_t" in first_c
    assert "holm_p_value_wilcoxon" in first_c
    assert "tost_equivalence" in first_c
    assert "mde_dz_unadjusted" in first_c

    # Layer-3 Track C calibrated hazard handoff artifact
    handoff = json.loads(handoff_path.read_text(encoding="utf-8"))
    assert handoff["status"] == "CALIBRATED_POST_WAVE_F4"
    assert handoff["prophage_inducible_hazard_per_s"]["h_total_1pM_per_s"] > 0.0
    assert handoff["prophage_inducible_hazard_per_s"]["n_1pM"] == 20
    ci_pool = handoff["prophage_inducible_hazard_per_s"]["h_nuclease_1pM_bootstrap_ci95"]
    assert ci_pool["method"] == "bootstrap_pooled_ratio"
    assert math.isclose(
        ci_pool["estimate"],
        handoff["prophage_inducible_hazard_per_s"]["h_nuclease_1pM_per_s"],
        rel_tol=1e-12,
    )

    # Conservation failure fails closed in inspect_wave_f4_arm_hdf5 and rejects Layer-3 handoff
    bad_h5 = _write_synthetic_wave_f4_h5(
        tmp_path / "bad_clip.h5",
        glucose_clip=5.0e-5,
        glucose_scale=1.0e-3,  # clip/scale = 5e-2 > 1e-4
    )
    insp = inspect_wave_f4_arm_hdf5(bad_h5)
    assert insp["conservation_ok"] is False
    assert insp["failures"]

    bad_records = copy.deepcopy(records)
    bad_records[0]["h5_path"] = str(bad_h5)
    bad_handoff_path = tmp_path / "rejected_handoff.json"
    bad_rep = evaluate_f4b(
        bad_records,
        expected_arm_ids=expected_f4b_ids,
        output_hazard_handoff_path=bad_handoff_path,
        n_bootstrap=200,
    )
    assert bad_rep["passed"] is False
    bad_handoff = json.loads(bad_handoff_path.read_text(encoding="utf-8"))
    assert bad_handoff["status"] != "CALIBRATED_POST_WAVE_F4"


# ---------------------------------------------------------------------------
# 5. End-to-end CLI subcommands (orchestrate.py)
# ---------------------------------------------------------------------------


def test_orchestrate_cli_end_to_end(tmp_path: Path) -> None:
    f4a_dir = tmp_path / "f4a"
    rc = orchestrate_main(
        [
            "generate-f4a",
            "--output-dir",
            str(f4a_dir),
            "--bio-dt-s",
            "60",
            "--image",
            MOCK_ARCHIVAL_IMAGE,
            "--skip-aws",
        ]
    )
    assert rc == 0
    f4a_manifest = f4a_dir / "manifest_f4a.json"
    assert f4a_manifest.exists()

    rc_val = orchestrate_main(
        [
            "validate-prelaunch",
            "--manifest",
            str(f4a_manifest),
            "--config-root",
            str(f4a_dir),
            "--skip-aws",
        ]
    )
    assert rc_val == 0

    # generate-f4b without comparator fails closed (non-zero exit or ValueError)
    f4b_fail_dir = tmp_path / "f4b_fail"
    with pytest.raises((SystemExit, ValueError)):
        orchestrate_main(
            [
                "generate-f4b",
                "--output-dir",
                str(f4b_fail_dir),
                "--skip-aws",
            ]
        )

    # generate-f4b with --dry-run-comparator succeeds and validates only with --allow-dry-run-comparator
    f4b_dry_dir = tmp_path / "f4b_dry"
    rc_dry = orchestrate_main(
        [
            "generate-f4b",
            "--output-dir",
            str(f4b_dry_dir),
            "--dry-run-comparator",
            "--sub-waves",
            "F4b_primary",
            "--image",
            MOCK_ARCHIVAL_IMAGE,
            "--skip-aws",
        ]
    )
    assert rc_dry == 0
    dry_m = f4b_dry_dir / "manifest_f4b_primary.json"
    assert dry_m.exists()
    assert (
        orchestrate_main(
            [
                "validate-prelaunch",
                "--manifest",
                str(dry_m),
                "--config-root",
                str(f4b_dry_dir),
                "--skip-aws",
                "--allow-dry-run-comparator",
            ]
        )
        == 0
    )

    # evaluate-f4a & evaluate-f4b CLI smoke
    h5_a = _write_synthetic_wave_f4_h5(
        tmp_path / "cli_a.h5",
        competitors_day5=45,
        competitors_final=40,
        lysogens_day5=55,
        nuc_exp=0.0,
        spont_exp=2.0,
        ros_exp=0.5,
        pro_obs=2.0,
    )
    h5_1pm = _write_synthetic_wave_f4_h5(
        tmp_path / "cli_1pm.h5",
        nuc_exp=40.0,
        spont_exp=1.0,
        ros_exp=0.5,
        pro_obs=41.0,
    )
    h5_1um = _write_synthetic_wave_f4_h5(
        tmp_path / "cli_1um.h5",
        nuc_exp=0.5,
        spont_exp=1.0,
        ros_exp=0.5,
        pro_obs=2.0,
    )
    idx_a = tmp_path / "f4a_index.json"
    idx_a.write_text(
        json.dumps(
            [
                {
                    "arm_id": "a1",
                    "seed": 20280401,
                    "treatment": "cole1",
                    "b12_label": "1pM",
                    "community": "human_commensal",
                    "producer_state": "susceptible",
                    "comparator_candidate_id": format_cole1_candidate_id(6.5, 5.0e4),
                    "cole1_pI": 6.5,
                    "cole1_burst_size": 5.0e4,
                    "h5_path": str(h5_a),
                },
                {
                    "arm_id": "a2",
                    "seed": 20280401,
                    "treatment": "cole2",
                    "b12_label": "1pM",
                    "community": "human_commensal",
                    "producer_state": "susceptible",
                    "h5_path": str(h5_1pm),
                },
                {
                    "arm_id": "a3",
                    "seed": 20280401,
                    "treatment": "cole2",
                    "b12_label": "1uM",
                    "community": "human_commensal",
                    "producer_state": "susceptible",
                    "h5_path": str(h5_1um),
                },
            ]
        ),
        encoding="utf-8",
    )
    mini_m = tmp_path / "mini_f4a_manifest.json"
    mini_m.write_text(
        json.dumps({"arms": [{"arm_id": "a1"}, {"arm_id": "a2"}, {"arm_id": "a3"}]}),
        encoding="utf-8",
    )
    out_a = tmp_path / "f4a_eval.json"
    sel_a = tmp_path / "f4a_sel.json"
    assert (
        orchestrate_main(
            [
                "evaluate-f4a",
                "--arms-index",
                str(idx_a),
                "--manifest",
                str(mini_m),
                "--output",
                str(out_a),
                "--selection-output",
                str(sel_a),
                "--n-bootstrap",
                "200",
            ]
        )
        == 0
    )
    assert out_a.exists()
    assert sel_a.exists()

    # Verify evaluate-f4b CLI runs cleanly on paired records
    idx_b = tmp_path / "f4b_index.json"
    f4b_rows = []
    for s in (20280501, 20280502, 20280503):
        f4b_rows.append(
            {
                "arm_id": f"b_c2_1pm_{s}",
                "seed": s,
                "producer_state": "susceptible",
                "treatment": "cole2",
                "b12_label": "1pM",
                "community": "human_commensal",
                "h5_path": str(h5_1pm),
            }
        )
        f4b_rows.append(
            {
                "arm_id": f"b_kn_1pm_{s}",
                "seed": s,
                "producer_state": "susceptible",
                "treatment": "cole2_kill_null",
                "b12_label": "1pM",
                "community": "human_commensal",
                "h5_path": str(h5_1um),
            }
        )
    idx_b.write_text(json.dumps(f4b_rows), encoding="utf-8")
    mini_mb = tmp_path / "mini_f4b_manifest.json"
    mini_mb.write_text(
        json.dumps({"arms": [{"arm_id": r["arm_id"]} for r in f4b_rows]}),
        encoding="utf-8",
    )
    out_b = tmp_path / "f4b_eval.json"
    handoff_b = tmp_path / "f4b_handoff.json"
    assert (
        orchestrate_main(
            [
                "evaluate-f4b",
                "--arms-index",
                str(idx_b),
                "--manifest",
                str(mini_mb),
                "--output",
                str(out_b),
                "--hazard-handoff-output",
                str(handoff_b),
                "--n-bootstrap",
                "200",
            ]
        )
        == 0
    )
    assert out_b.exists()
    assert handoff_b.exists()


def test_quarantine_grep_zero_hits() -> None:
    pat = r"3\.139272e-?0?8|1\.9e-?0?7"
    proc = subprocess.run(
        ["grep", "-rnE", pat, "src/", "scripts/", "experiments/wave_f4/"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 1, f"Quarantined literal hit(s):\n{proc.stdout}"


def _poisson_gate_row(
    arm_id: str,
    *,
    pro_obs: float,
    pro_exp: float,
    sos_obs: float = 0.0,
    sos_exp: float = 0.0,
    pro_integrated: float | None = None,
) -> dict[str, Any]:
    pro_check = exact_poisson_telemetry_check(
        pro_obs,
        pro_exp,
        channel="prophage",
        integrated_hazard_expected=pro_exp if pro_integrated is None else pro_integrated,
    )
    sos_check = exact_poisson_telemetry_check(
        sos_obs,
        sos_exp,
        channel="sos",
        integrated_hazard_expected=sos_exp,
    )
    return {
        "arm_id": arm_id,
        "producer_state": "susceptible",
        "treatment": "cole2",
        "b12_label": "1pM",
        "prophage_observed": pro_obs,
        "prophage_expected_total": pro_exp,
        "sos_observed": sos_obs,
        "sos_expected_total": sos_exp,
        "poisson_prophage": pro_check,
        "poisson_sos": sos_check,
    }


def test_amended_poisson_gate_separates_calibration_from_fwer_outliers() -> None:
    rows = [
        _poisson_gate_row(f"arm_{idx}", pro_obs=19.0 if idx == 0 else 10.0, pro_exp=10.0)
        for idx in range(20)
    ]
    cell_rows = {("susceptible", "cole2", "1pM"): rows}
    gate = _build_poisson_reconciliation_gate(rows, cell_rows)

    assert gate["passed"] is True
    assert gate["failures"] == []
    assert len(gate["diagnostic_warnings"]) == 1
    assert gate["diagnostic_warnings"][0]["arm_id"] == "arm_0"
    assert gate["grand_total"]["prophage"]["passed"] is True
    assert gate["cell_goodness_of_fit"]["susceptible:cole2:1pM"]["prophage"]["passed"] is True
    per_arm = gate["outlier_detection"]["per_arm"]
    assert per_arm["n_active_tests"] == 20
    assert per_arm["n_fwer_rejected"] == 0
    assert per_arm["min_holm_adjusted_p_value"] > 0.01

    extreme_rows = copy.deepcopy(rows)
    extreme_rows[0] = _poisson_gate_row("arm_0", pro_obs=23.0, pro_exp=10.0)
    extreme_cells = {("susceptible", "cole2", "1pM"): extreme_rows}
    extreme_gate = _build_poisson_reconciliation_gate(extreme_rows, extreme_cells)
    assert extreme_gate["passed"] is False
    assert extreme_gate["outlier_detection"]["per_arm"]["n_fwer_rejected"] == 1
    assert any("survives Holm FWER" in failure for failure in extreme_gate["failures"])
    assert not any("grand-total" in failure for failure in extreme_gate["failures"])
    assert not any("cell chi-square" in failure for failure in extreme_gate["failures"])

    integral_rows = copy.deepcopy(rows)
    integral_rows[0] = _poisson_gate_row("arm_0", pro_obs=10.0, pro_exp=10.0, pro_integrated=10.1)
    integral_cells = {("susceptible", "cole2", "1pM"): integral_rows}
    integral_gate = _build_poisson_reconciliation_gate(integral_rows, integral_cells)
    assert integral_gate["passed"] is False
    assert any("exact integral consistency" in failure for failure in integral_gate["failures"])


def test_amended_poisson_gate_cell_calibration_and_pooled_family() -> None:
    all_rows: list[dict[str, Any]] = []
    cell_rows: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for cell_idx in range(10):
        key = ("susceptible", "cole2", f"cell{cell_idx}")
        observations = (17.0, 16.0) if cell_idx == 0 else (10.0, 10.0)
        rows = []
        for rep_idx, observed in enumerate(observations):
            row = _poisson_gate_row(
                f"cell{cell_idx}_rep{rep_idx}",
                pro_obs=observed,
                pro_exp=10.0,
            )
            row["b12_label"] = f"cell{cell_idx}"
            rows.append(row)
        cell_rows[key] = rows
        all_rows.extend(rows)

    gate = _build_poisson_reconciliation_gate(all_rows, cell_rows)
    assert gate["passed"] is True
    pooled = gate["outlier_detection"]["pooled_cells"]
    assert pooled["n_active_tests"] == 10
    assert pooled["n_fwer_rejected"] == 0
    assert pooled["n_unadjusted_diagnostic_warnings"] == 1
    assert any(warning["scope"] == "pooled_cell" for warning in gate["diagnostic_warnings"])

    grand_rows = [
        _poisson_gate_row(f"grand_{idx}", pro_obs=13.0, pro_exp=10.0)
        for idx in range(20)
    ]
    grand_cells = {("susceptible", "cole2", "1pM"): grand_rows}
    grand_gate = _build_poisson_reconciliation_gate(grand_rows, grand_cells)
    assert grand_gate["passed"] is False
    assert any("grand-total prophage" in failure for failure in grand_gate["failures"])

    dispersion_rows = [
        _poisson_gate_row(
            f"dispersion_{idx}",
            pro_obs=15.0 if idx < 10 else 5.0,
            pro_exp=10.0,
        )
        for idx in range(20)
    ]
    dispersion_cells = {("susceptible", "cole2", "1pM"): dispersion_rows}
    dispersion_gate = _build_poisson_reconciliation_gate(dispersion_rows, dispersion_cells)
    assert dispersion_gate["passed"] is False
    assert any("cell chi-square goodness-of-fit" in failure for failure in dispersion_gate["failures"])
    assert not any("grand-total prophage" in failure for failure in dispersion_gate["failures"])


def test_nonfinite_interval_integral_telemetry_fails_closed(tmp_path: Path) -> None:
    h5 = _write_synthetic_wave_f4_h5(tmp_path / "nan_interval.h5")
    with h5py.File(h5, "r+") as handle:
        handle["summary/step_014400/events/prophage_expected_events_total"][...] = np.nan

    info = inspect_wave_f4_arm_hdf5(h5, include_poisson_failures=False, verify_integral_consistency=True)
    assert info["poisson_prophage"]["integral_consistent"] is None
    assert any("prophage_expected_events_total" in failure for failure in info["failures"])


def test_small_lambda_poisson_z_score_not_clamped() -> None:
    res = exact_poisson_telemetry_check(2, 0.2, channel="small_lambda")
    expected_z = (2.0 - 0.2) / math.sqrt(0.2)
    assert math.isclose(res["z_score"], expected_z, rel_tol=1e-12)
    assert res["z_score"] > 3.0
    assert res["passed"] is False


def test_missing_lysogen_telemetry_fails_closed(tmp_path: Path) -> None:
    h5_missing = _write_synthetic_wave_f4_h5(
        tmp_path / "no_lysogen_data.h5",
        include_agents_layer=False,
        include_summary_n_lysogens=False,
    )
    insp = inspect_wave_f4_arm_hdf5(h5_missing)
    assert any("missing lysogen telemetry" in msg for msg in insp["failures"])
    assert insp["day5_lysogen_retention_fraction"] == 0.0


def test_bootstrap_ratio_ci_targets_exposure_weighted_pooled_rate() -> None:
    # Arm 0 has tiny exposure (1e4) & high rate (1e-4); Arms 1-19 have huge exposure (1e8) & low rate (1e-7).
    # Unweighted mean is ~5.1e-6 whereas pooled ratio is ~1.0e-7.
    nums = [1.0] + [10.0] * 19
    dens = [1.0e4] + [1.0e8] * 19
    ci = bootstrap_ratio_ci(nums, dens, n_boot=500, seed=12345)
    pooled_exact = sum(nums) / sum(dens)
    assert math.isclose(ci["estimate"], pooled_exact, rel_tol=1e-12)
    assert ci["ci_low"] <= pooled_exact <= ci["ci_high"]
    assert ci["ci_high"] < 1.0e-6  # firmly tracks pooled rate, not unweighted mean (~5.1e-6)


def test_f4b_smoke_selects_one_seed_per_required_representative_cell() -> None:
    manifests: dict[str, dict[str, Any]] = {}
    for sub_wave, producer_state, treatment, b12_label in TARGET_CELLS:
        manifests.setdefault(sub_wave, {"sub_wave": sub_wave, "arms": []})["arms"].append(
            {
                "arm_id": f"arm_{sub_wave}_{producer_state}_{treatment}_{b12_label}",
                "sub_wave": sub_wave,
                "producer_state": producer_state,
                "treatment": treatment,
                "b12_label": b12_label,
                "seed": 20280501,
                "relative_config_path": "unused.json",
            }
        )
    selected = select_representative_arms(list(manifests.values()))
    assert len(selected) == len(TARGET_CELLS)
    assert {tuple(row[key] for key in ("sub_wave", "producer_state", "treatment", "b12_label")) for row in selected} == set(TARGET_CELLS)
    assert all(int(row["seed"]) == 20280501 for row in selected)


def test_f4b_smoke_excludes_only_short_horizon_poisson_noise_from_schema_gate() -> None:
    evaluator = {
        "failures": [
            "prophage: exact Poisson p=0.001 < 0.01",
            "prophage: |z|=30.5 > 3.0",
            "sos: exact Poisson p=0.001 < 0.01",
            "missing lysogen telemetry at day5/final step",
        ]
    }
    assert nonstatistical_evaluator_failures(evaluator) == ["missing lysogen telemetry at day5/final step"]


def test_f4b_canary_manifest_reindexes_one_cell_and_scales_cost_invariants() -> None:
    arms = []
    for seed in range(20280501, 20280521):
        arms.append(
            {
                "arm_id": f"target_{seed}",
                "producer_state": "susceptible",
                "treatment": "cole2",
                "b12_label": "1pM",
                "seed": seed,
                "index": seed - 20280501 + 20,
            }
        )
    arms.append(
        {
            "arm_id": "distractor",
            "producer_state": "susceptible",
            "treatment": "cole2",
            "b12_label": "1uM",
            "seed": 20280601,
            "index": 99,
        }
    )
    production = {
        "sub_wave": "F4b_primary",
        "total_arms": 140,
        "arms": arms,
        "compute": {
            "estimated_gpu_hours": 45.254,
            "estimated_spot_cost_usd": 19.01,
            "packed_concurrency": 2,
        },
    }
    canary = build_canary_manifest(
        production,
        production_manifest_sha256="0" * 64,
        measured_unit_gpu_hours=0.1,
        spot_rate_usd_per_gpu_hour=0.5,
    )
    assert canary["total_arms"] == 20
    assert [row["index"] for row in canary["arms"]] == list(range(20))
    assert {row["arm_id"] for row in canary["arms"]} == {f"target_{seed}" for seed in range(20280501, 20280521)}
    assert canary["compute"]["estimated_gpu_hours"] == pytest.approx(2.0)
    assert canary["compute"]["estimated_spot_cost_usd"] == pytest.approx(1.0)
    assert 0.0 < canary["compute"]["design_ceiling_gpu_hours_prorated"] < production["compute"]["estimated_gpu_hours"]


def test_f4b_canary_selection_fails_closed_without_twenty_unique_seeds() -> None:
    production = {
        "sub_wave": "F4b_primary",
        "arms": [
            {
                "arm_id": "same_seed",
                "producer_state": "susceptible",
                "treatment": "cole2",
                "b12_label": "1pM",
                "seed": 20280501,
            }
        ]
        * 20
    }
    with pytest.raises(ValueError, match="unique-seed canary arms"):
        select_canary_arms(production)


def test_f4b_smoke_prepares_agent_snapshots_every_step(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    workspace = tmp_path / "work"
    workspace.mkdir()
    config_path = tmp_path / "input.json"
    config_path.write_text(json.dumps({"total_time": 864000.0}), encoding="utf-8")
    digest = hashlib.sha256(config_path.read_bytes()).hexdigest()
    prepare_input(config_path, workspace, "case", 300.0, digest)
    prepared = json.loads((workspace / "case.json").read_text(encoding="utf-8"))
    assert prepared["hdf5"]["schedule"]["agents"] == 1
    assert prepared["hdf5"]["schedule"]["summary"] == 1


def test_f4b_smoke_checksum_mismatch_fails_before_docker(tmp_path: Path) -> None:
    config_root = tmp_path / "configs"
    config_root.mkdir()
    (config_root / "arm.json").write_text(json.dumps({"total_time": 864000.0}), encoding="utf-8")
    arm = {
        "arm_id": "mismatched_arm",
        "sub_wave": "F4b_primary",
        "producer_state": "susceptible",
        "treatment": "cole2",
        "b12_label": "1pM",
        "seed": 20280501,
        "relative_config_path": "arm.json",
        "config_sha256": "0" * 64,
    }
    row = smoke_one(config_root, tmp_path, arm, 300.0, 0)
    assert row["checks"]["smoke_exception_free"] is False
    assert row["failures"] == ["mismatched_arm:smoke_exception_free"]
    assert "config checksum mismatch" in row["error"]
    assert row["run"] == {}


def test_f4b_smoke_broken_hdf5_is_reported_as_failed_arm(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    config_root = tmp_path / "configs"
    config_root.mkdir()
    config_path = config_root / "arm.json"
    config_path.write_text(json.dumps({"total_time": 864000.0}), encoding="utf-8")
    digest = hashlib.sha256(config_path.read_bytes()).hexdigest()
    workspace = tmp_path / "work"
    workspace.mkdir()

    def fake_run_exact_image(workdir: Path, input_name: str) -> dict[str, Any]:
        (workdir / f"{input_name}.stdout.txt").write_text("", encoding="utf-8")
        (workdir / f"{input_name}.stderr.txt").write_text("", encoding="utf-8")
        with h5py.File(workdir / f"{input_name}.h5", "w"):
            pass
        return {"returncode": 0, "wall_time_s": 0.0, "stdout_file": "stdout", "stderr_file": "stderr"}

    import experiments.wave_f4.verify_f4b_startup_smoke as smoke_mod

    monkeypatch.setattr(smoke_mod, "run_exact_image", fake_run_exact_image)
    arm = {
        "arm_id": "broken_hdf5_arm",
        "sub_wave": "F4b_primary",
        "producer_state": "susceptible",
        "treatment": "cole2",
        "b12_label": "1pM",
        "seed": 20280501,
        "relative_config_path": "arm.json",
        "config_sha256": digest,
    }
    row = smoke_one(config_root, workspace, arm, 300.0, 0)
    assert row["checks"]["smoke_exception_free"] is False
    assert row["failures"] == ["broken_hdf5_arm:smoke_exception_free"]
    assert "run_provenance" in row["error"]
