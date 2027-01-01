"""Unit tests for Stage 1 PR-B1 INTERFACES_V2 PatchTableV2 Schema v2 campaign."""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

try:
    import jsonschema

    _VALIDATION_ERRORS: tuple[type[Exception], ...] = (
        ValueError,
        jsonschema.ValidationError,
    )
except ImportError:
    _VALIDATION_ERRORS = (ValueError,)

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "generate_patch_table_v2_campaign.py"
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"


def _load_campaign_module():
    spec = importlib.util.spec_from_file_location(
        "generate_patch_table_v2_campaign", SCRIPT_PATH
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_schema_path_resolves_to_live_schema_v2() -> None:
    mod = _load_campaign_module()
    assert mod.SCHEMA_PATH == SCHEMA_PATH
    assert SCHEMA_PATH.is_file()
    assert mod.oxygen_preset_hash() == "7bfe901346d98657"


def test_cli_self_test_passes_schema_v2() -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT_PATH), "--self-test"],
        check=True,
        capture_output=True,
        text=True,
    )
    report = json.loads(proc.stdout)
    assert report["schema_path"] == "data/patch_table_v2_schema_v2.json"
    assert report["manifest_total_jobs"] == 730
    assert report["demographic_jobs"] == 600
    assert report["heldout_validation_jobs"] == 40
    assert report["colicin_kernel_jobs"] == 90
    assert report["base_seeds_per_knot"] == 10
    assert report["adaptive_escalation_preview_jobs_at_cv25"] == 5
    val = report["schema_validation"]
    assert val["status"] == "PASS"
    assert val["format_version"] == 4
    assert val["contract_id"] == "INTERFACES_V2"
    assert val["n_stratum_regime_blocks"] == 12
    assert val["n_calibration_knots"] == 60
    assert val["n_validation_knots"] == 4
    assert val["oxygen_preset_hash"] == "7bfe901346d98657"
    assert val["area_scaling_ratio_l3_to_b4"] == pytest.approx(25.0, rel=1e-6)


def test_cli_emit_manifest_produces_730_jobs(tmp_path: Path) -> None:
    manifest_path = tmp_path / "ptv2_v2_manifest.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--emit-manifest",
            str(manifest_path),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    jobs = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(jobs) == 730
    assert sum(1 for j in jobs if j["block"] == "demographic_tensor") == 600
    assert sum(1 for j in jobs if j["block"] == "heldout_validation") == 40
    assert sum(1 for j in jobs if j["block"] == "colicin_kernel") == 90
    assert len({j["arm_id"] for j in jobs}) == 730
    demo = next(j for j in jobs if j["block"] == "demographic_tensor")
    assert demo["config"]["time"]["total_time"] == pytest.approx(96.0 * 3600.0)
    assert demo["config"]["mucosal_adhesion"]["site_density_per_m3"] == pytest.approx(1.7e13)
    assert demo["config"]["space_limited_growth"]["arrest_areal_fraction"] == pytest.approx(0.045)
    assert demo["config"]["motility"]["swim_speed"] == pytest.approx(0.776e-6)
    assert demo["config"]["motility"]["surface_sensing_enabled"] is False
    assert demo["config"]["closure"]["fail_on_negative_o2_excursion"] is False
    o2_regimes = {
        j["oxygen_regime"] for j in jobs if j["block"] == "demographic_tensor"
    }
    assert o2_regimes == {
        "anoxic",
        "tissue_robin_healthy_dtn",
        "tissue_robin_antibiotic_dtn",
        "tissue_robin_inflamed_dtn",
    }
    strata = {j["stratum"] for j in jobs if j["block"] == "demographic_tensor"}
    assert strata == {"Crypt", "ExposedProximal", "ExposedDistal"}


def test_adaptive_escalation_triggers_at_cv_above_021() -> None:
    mod = _load_campaign_module()
    low_cv = mod.build_adaptive_escalation_jobs(
        {("Crypt", "tissue_robin_healthy_dtn", 1.0): 0.18}
    )
    assert low_cv == []
    mid_cv = mod.build_adaptive_escalation_jobs(
        {("ExposedProximal", "tissue_robin_antibiotic_dtn", 1.0): 0.22}
    )
    assert len(mid_cv) == 4  # 10 -> 14 seeds
    high_cv = mod.build_adaptive_escalation_jobs(
        {("ExposedDistal", "tissue_robin_inflamed_dtn", 2.0): 0.25}
    )
    assert len(high_cv) == 5  # 10 -> 15 seeds


def test_cli_rejects_parent_traversal_output(tmp_path: Path) -> None:
    bad_path = tmp_path / ".." / "escape_manifest.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--emit-manifest",
            str(bad_path),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0


def test_cli_reduce_requires_t_unit_patch_json(tmp_path: Path) -> None:
    results_dir = tmp_path / "empty_results"
    results_dir.mkdir()
    out_json = tmp_path / "out.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(results_dir),
            "--out",
            str(out_json),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "--t-unit-patch-json" in proc.stderr


def test_schema_v2_fail_closed_rejections() -> None:
    mod = _load_campaign_module()
    base = mod.build_synthetic_reference_table()

    # Non-zero internal negative-delivery excursions are diagnostics, not a hard gate.
    diagnostic_o2 = copy.deepcopy(base)
    diagnostic_o2["provenance"]["max_negative_o2_excursions"] = 1
    mod.validate_against_schema(diagnostic_o2, schema_path=SCHEMA_PATH)

    # Terminal post-step negative oxygen remains fail-closed.
    bad_terminal_o2 = copy.deepcopy(base)
    bad_terminal_o2["provenance"]["max_terminal_o2_negative_cells"] = 1
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_terminal_o2, schema_path=SCHEMA_PATH)

    # Delivery-infeasible oxygen remains fail-closed.
    bad_delivery = copy.deepcopy(base)
    bad_delivery["provenance"]["max_delivery_infeasible_steps"] = 1
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_delivery, schema_path=SCHEMA_PATH)

    # Strict-zero reaction clipping remains fail-closed.
    bad_strict_zero = copy.deepcopy(base)
    bad_strict_zero["provenance"]["strict_zero_reaction_clip_violations"] = 1
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_strict_zero, schema_path=SCHEMA_PATH)

    # Missing/unlocked motility provenance is fail-closed.
    missing_motility = copy.deepcopy(base)
    del missing_motility["provenance"]["motility_swim_speed_m_per_s"]
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(missing_motility, schema_path=SCHEMA_PATH)
    bad_motility = copy.deepcopy(base)
    bad_motility["provenance"]["motility_swim_speed_m_per_s"] = 0.777e-6
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_motility, schema_path=SCHEMA_PATH)
    bad_surface = copy.deepcopy(base)
    bad_surface["provenance"]["motility_surface_sensing_enabled"] = "false"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_surface, schema_path=SCHEMA_PATH)

    # bio_dt_s > 60 s
    bad_dt = copy.deepcopy(base)
    bad_dt["provenance"]["bio_dt_s"] = 300.0
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_dt, schema_path=SCHEMA_PATH)

    # Mutable ECR tag (:latest)
    bad_tag = copy.deepcopy(base)
    bad_tag["provenance"]["ecr_archival_tag"] = "gutibm:latest"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_tag, schema_path=SCHEMA_PATH)

    # Clip-to-flux ratio > 1e-4
    bad_clip = copy.deepcopy(base)
    bad_clip["provenance"]["max_all_species_clip_to_flux_ratio"] = 2.0e-4
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_clip, schema_path=SCHEMA_PATH)

    # n < 10 seeds
    bad_n = copy.deepcopy(base)
    bad_n["strata"][0]["knots"][0]["n_seeds"] = 5
    bad_n["strata"][0]["knots"][0]["k_micro_per_mm2"]["n"] = 5
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_n, schema_path=SCHEMA_PATH)

    # uniform_dilution mode forbidden
    bad_mode = copy.deepcopy(base)
    bad_mode["microcolony_coupling_law"]["mode"] = "uniform_dilution"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_mode, schema_path=SCHEMA_PATH)


def test_reducer_fail_closed_and_succeeds_with_t_unit_json(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    synth = mod.build_synthetic_reference_table()
    clean_dir = tmp_path / "clean_results"
    clean_dir.mkdir()

    # Emit 10 verified seeds per primary calibration knot (600 files)
    idx = 0
    for block in synth["strata"]:
        for knot in block["knots"]:
            k_mean = knot["k_micro_per_mm2"]["mean"]
            mu_mean = knot["mu_gross_per_s"]["mean"]
            shed_mean = knot["shed_rate_per_s"]["mean"]
            for s_idx in range(10):
                jitter = 1.0 + 0.01 * ((s_idx % 5) - 2)
                rec = {
                    **_amended_closure_fields(),
                    "block": "demographic_tensor",
                    "stratum": block["stratum"],
                    "oxygen_regime": block["oxygen_regime"],
                    "supply_mult": knot["supply_mult"],
                    "seed": 20262001 + s_idx,
                    "bio_dt_s": 60.0,
                    "negative_o2_excursions": 0,
                    "max_reaction_clip_ratio": 1.0e-5,
                    "k_micro_per_mm2": k_mean * jitter,
                    "mu_gross_per_s": mu_mean * jitter,
                    "shed_rate_per_s": shed_mean * jitter,
                }
                (clean_dir / f"demo_{idx:03d}_s{s_idx:02d}.json").write_text(
                    json.dumps(rec), encoding="utf-8"
                )
            idx += 1

    # Emit 10 verified seeds per held-out midpoint (40 files)
    for v_idx, vknot in enumerate(synth["validation_knots"]):
        k_mean = vknot["observed_k_micro_per_mm2"]["mean"]
        mu_mean = vknot["observed_mu_gross_per_s"]["mean"]
        for s_idx in range(10):
            jitter = 1.0 + 0.01 * ((s_idx % 5) - 2)
            rec = {
                **_amended_closure_fields(),
                "block": "heldout_validation",
                "stratum": vknot["stratum"],
                "oxygen_regime": vknot["oxygen_regime"],
                "supply_mult": vknot["supply_mult"],
                "seed": 20262001 + s_idx,
                "bio_dt_s": 60.0,
                "negative_o2_excursions": 0,
                "max_reaction_clip_ratio": 1.0e-5,
                "k_micro_per_mm2": k_mean * jitter,
                "mu_gross_per_s": mu_mean * jitter,
            }
            (clean_dir / f"val_{v_idx:02d}_s{s_idx:02d}.json").write_text(
                json.dumps(rec), encoding="utf-8"
            )

    t_unit_json = tmp_path / "t_unit_fixture.json"
    t_unit_json.write_text(
        json.dumps(
            {
                "t_unit_patch_mol_m3": 3.0e-8,
                "t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION",
            }
        ),
        encoding="utf-8",
    )
    signoff_json = tmp_path / "wave_f0_signoff.json"
    signoff_json.write_text(
        json.dumps(
            {
                "wave_f0_signed_pass": True,
                "signed_by": "wave-f0-reviewer",
                "git_sha": "2abbf8d3",
            }
        ),
        encoding="utf-8",
    )

    out_json = tmp_path / "reduced_ptv2_v2.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(clean_dir),
            "--t-unit-patch-json",
            str(t_unit_json),
            "--wave-f0-signoff",
            str(signoff_json),
            "--out",
            str(out_json),
            "--git-sha",
            "2abbf8d3",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    reduced = json.loads(out_json.read_text(encoding="utf-8"))
    assert reduced["format_version"] == 4
    assert reduced["contract_id"] == "INTERFACES_V2"
    assert len(reduced["strata"]) == 12
    assert len(reduced["validation_knots"]) == 4
    assert reduced["provenance"]["max_negative_o2_excursions"] == 0
    assert reduced["colicin_and_prophage_binding"]["t_unit_patch_mol_m3"] == pytest.approx(
        3.0e-8
    )

    # A nonzero internal intra-step negative-delivery count is retained as a
    # diagnostic and no longer independently rejects reduction.
    diagnostic_path = clean_dir / "demo_000_s00.json"
    diagnostic = json.loads(diagnostic_path.read_text(encoding="utf-8"))
    diagnostic["negative_o2_excursions"] = 1
    diagnostic_path.write_text(json.dumps(diagnostic), encoding="utf-8")
    diagnostic_table = mod.reduce_calibration_results(
        clean_dir,
        git_sha="2abbf8d3",
        t_unit_patch_json=t_unit_json,
        wave_f0_signoff=signoff_json,
        schema_path=SCHEMA_PATH,
    )
    assert diagnostic_table["provenance"]["max_negative_o2_excursions"] == 1

    # Terminal post-step negative oxygen remains fail-closed.
    diagnostic["terminal_o2_negative_cells"] = 1
    diagnostic_path.write_text(json.dumps(diagnostic), encoding="utf-8")
    with pytest.raises(ValueError, match="terminal oxygen positivity"):
        mod.reduce_calibration_results(
            clean_dir,
            git_sha="2abbf8d3",
            t_unit_patch_json=t_unit_json,
            wave_f0_signoff=signoff_json,
            schema_path=SCHEMA_PATH,
        )


def _amended_closure_fields() -> dict[str, object]:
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


def _write_seed_summary(path: Path, **overrides: object) -> None:
    rec = {
        **_amended_closure_fields(),
        "block": "demographic_tensor",
        "stratum": "Crypt",
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "supply_mult": 1.0,
        "seed": 20262001,
        "bio_dt_s": 60.0,
        "negative_o2_excursions": 0,
        "max_reaction_clip_ratio": 1.0e-5,
        "k_micro_per_mm2": 4.8e4,
        "mu_gross_per_s": 1.55e-4,
        "shed_rate_per_s": 1.8e-5,
    }
    rec.update(overrides)
    path.write_text(json.dumps(rec), encoding="utf-8")


def test_cli_reduce_requires_wave_f0_signoff(tmp_path: Path) -> None:
    results_dir = tmp_path / "empty_results"
    results_dir.mkdir()
    t_unit_json = tmp_path / "t_unit.json"
    t_unit_json.write_text(
        json.dumps(
            {
                "t_unit_patch_mol_m3": 3.0e-8,
                "t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION",
            }
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(results_dir),
            "--t-unit-patch-json",
            str(t_unit_json),
            "--out",
            str(tmp_path / "out.json"),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "--wave-f0-signoff" in proc.stderr


def test_wave_f0_signoff_rejects_unsigned_evidence(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    unsigned = tmp_path / "unsigned.json"
    unsigned.write_text(
        json.dumps(
            {
                "wave_f0_signed_pass": False,
                "signed_by": "wave-f0-reviewer",
                "git_sha": "2abbf8d3",
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="wave_f0_signed_pass"):
        mod.load_wave_f0_signoff(unsigned)


def test_heldout_zero_mean_error_rule() -> None:
    mod = _load_campaign_module()
    assert mod._heldout_rel_err_pct(0.0, 0.0) == pytest.approx(0.0)
    mismatch = mod._heldout_rel_err_pct(0.0, 43342.0)
    assert mismatch > 15.0
    graded = [
        mod._heldout_rel_err_pct(100.0, predicted)
        for predicted in (100.0, 110.0, 130.0)
    ]
    assert graded == sorted(graded)
    assert graded[0] == pytest.approx(0.0)
    assert graded[2] > graded[1] > graded[0]


def test_reducer_requires_spd010_execution_provenance(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    missing_dir = tmp_path / "missing_motility"
    missing_dir.mkdir()
    missing_path = missing_dir / "seed.json"
    _write_seed_summary(missing_path)
    missing = json.loads(missing_path.read_text(encoding="utf-8"))
    del missing["motility_swim_speed_m_per_s"]
    missing_path.write_text(json.dumps(missing), encoding="utf-8")
    with pytest.raises(ValueError, match="motility_swim_speed_m_per_s"):
        mod._load_calibration_records(missing_dir)

    wrong_dir = tmp_path / "wrong_motility"
    wrong_dir.mkdir()
    _write_seed_summary(
        wrong_dir / "seed.json",
        motility_swim_speed_m_per_s=0.777e-6,
    )
    with pytest.raises(ValueError, match="SPD010 execution provenance"):
        mod._load_calibration_records(wrong_dir)

    surface_dir = tmp_path / "surface_motility"
    surface_dir.mkdir()
    _write_seed_summary(
        surface_dir / "seed.json",
        motility_surface_sensing_enabled=True,
    )
    with pytest.raises(ValueError, match="motility_surface_sensing_enabled"):
        mod._load_calibration_records(surface_dir)


def test_missing_and_nonfinite_diagnostics_fail_closed(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    missing_dir = tmp_path / "missing_clip"
    missing_dir.mkdir()
    rec_path = missing_dir / "seed.json"
    _write_seed_summary(rec_path)
    rec = json.loads(rec_path.read_text(encoding="utf-8"))
    del rec["max_reaction_clip_ratio"]
    rec_path.write_text(json.dumps(rec), encoding="utf-8")
    with pytest.raises(ValueError, match="max_reaction_clip_ratio"):
        mod._load_calibration_records(missing_dir)

    nan_dir = tmp_path / "nan_dt"
    nan_dir.mkdir()
    _write_seed_summary(nan_dir / "seed.json", bio_dt_s=float("nan"))
    with pytest.raises(ValueError, match="bio_dt_s"):
        mod._load_calibration_records(nan_dir)

    missing_o2_dir = tmp_path / "missing_o2_species_evidence"
    missing_o2_dir.mkdir()
    missing_o2_path = missing_o2_dir / "seed.json"
    _write_seed_summary(missing_o2_path)
    missing_o2 = json.loads(missing_o2_path.read_text(encoding="utf-8"))
    del missing_o2["oxygen_species_present"]
    missing_o2_path.write_text(json.dumps(missing_o2), encoding="utf-8")
    with pytest.raises(ValueError, match="oxygen_species_present"):
        mod._load_calibration_records(missing_o2_dir)

    false_o2_dir = tmp_path / "false_o2_species_evidence"
    false_o2_dir.mkdir()
    _write_seed_summary(false_o2_dir / "seed.json", oxygen_species_present=False)
    with pytest.raises(ValueError, match="oxygenated regime"):
        mod._load_calibration_records(false_o2_dir)

    nan_window_dir = tmp_path / "nan_gate_window"
    nan_window_dir.mkdir()
    _write_seed_summary(nan_window_dir / "seed.json", gate_window_h=[86.0, float("nan")])
    with pytest.raises(ValueError, match="evaluation-window"):
        mod._load_calibration_records(nan_window_dir)

    anoxic_dir = tmp_path / "anoxic_absent_o2"
    anoxic_dir.mkdir()
    _write_seed_summary(
        anoxic_dir / "seed.json",
        oxygen_regime="anoxic",
        oxygen_species_present=False,
        oxygen_grid_present=False,
        terminal_o2_negative_cells=None,
        o2_delivery_infeasible_cumulative=None,
    )
    demo_groups, val_groups, _col_groups, _max_neg_o2, _max_clip = mod._load_calibration_records(anoxic_dir)
    assert ("Crypt", "anoxic", 1.0) in demo_groups
    assert val_groups == {}


def test_duplicate_seed_ids_cannot_satisfy_minimum(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    results_dir = tmp_path / "dup_seeds"
    results_dir.mkdir()
    _write_seed_summary(results_dir / "seed_a.json", seed=20262001)
    _write_seed_summary(results_dir / "seed_a_retry.json", seed=20262001)
    with pytest.raises(ValueError, match="Duplicate seed"):
        mod._load_calibration_records(results_dir)


def test_cli_emit_escalation_uses_measured_cvs(tmp_path: Path) -> None:
    results_dir = tmp_path / "cv_results"
    results_dir.mkdir()
    for s_idx in range(10):
        high = s_idx < 5
        _write_seed_summary(
            results_dir / f"seed_{s_idx:02d}.json",
            seed=20262001 + s_idx,
            k_micro_per_mm2=2.0e4 if high else 8.0e4,
            mu_gross_per_s=1.0e-4 if high else 2.2e-4,
        )
    out_json = tmp_path / "escalation.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--emit-escalation",
            str(results_dir),
            "--out",
            str(out_json),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    jobs = json.loads(out_json.read_text(encoding="utf-8"))
    assert len(jobs) >= 4
    seeds = {int(job["seed"]) for job in jobs}
    assert seeds <= {20262011, 20262012, 20262013, 20262014, 20262015}
    assert all(job["stratum"] == "Crypt" for job in jobs)
    assert all(job["supply_mult"] == pytest.approx(1.0) for job in jobs)



def _write_colicin_seed_summary(
    path: Path,
    *,
    seed: int = 0,
    stratum: str = "ExposedProximal",
    supply_mult: float = 1.0,
    implied_t_unit: float = 2.4e-9,
    kills_per_sos: float = 0.8,
) -> None:
    """Minimal closure-valid colicin-kernel per-seed record fixture."""
    rec = {
        "seed": seed,
        "block": "colicin_kernel",
        "stratum": stratum,
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "supply_mult": supply_mult,
        "arm_id": f"colicin_{stratum}_s{supply_mult}_seed{seed}",
        "motility_swim_speed_m_per_s": 0.776e-6,
        "motility_surface_sensing_enabled": False,
        "bio_dt_s": 60.0,
        "gate_window_h": [86.0, 92.0],
        "negative_o2_excursions": 0,
        "oxygen_species_present": True,
        "oxygen_grid_present": True,
        "terminal_o2_negative_cells": 0,
        "o2_delivery_infeasible_cumulative": 0,
        "strict_zero_clip_violation": False,
        "species_table_present": True,
        "max_reaction_clip_ratio": 0.0,
        "termination_cause": "horizon_reached",
        "termination_time_h": 96.0,
        "implied_t_unit_mol_m3": implied_t_unit,
        "kills_per_sos": kills_per_sos,
        "window_delta_colicin_kills": 12.0,
        "window_delta_sos_inductions": 15.0,
        "producer_fraction": 0.45,
    }
    path.write_text(json.dumps(rec), encoding="utf-8")


def test_colicin_records_group_and_reduce(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    recs_dir = tmp_path / "colicin"
    recs_dir.mkdir()
    for seed in range(10):
        _write_colicin_seed_summary(
            recs_dir / f"colicin_seed{seed}.json",
            seed=seed,
            implied_t_unit=2.4e-9 * (1.0 + 0.01 * seed),
            kills_per_sos=0.8 + 0.005 * seed,
        )
    _, _, col_groups, _, _ = mod._load_calibration_records(recs_dir)
    key = ("ExposedProximal", "tissue_robin_healthy_dtn", 1.0)
    assert key in col_groups
    assert len(col_groups[key]) == 10
    knot = mod._reduce_colicin_knot("ExposedProximal", "tissue_robin_healthy_dtn", 1.0, col_groups[key])
    assert knot["colicin_t_unit_mol_m3"]["mean"] == pytest.approx(2.4e-9 * 1.045, rel=1e-2)
    assert knot["colicin_kills_per_sos"]["mean"] == pytest.approx(0.8225, rel=1e-2)
    assert knot["colicin_t_unit_mol_m3"]["n"] == 10


def test_colicin_measurement_gate_fails_closed_on_nan(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    recs_dir = tmp_path / "bad_colicin"
    recs_dir.mkdir()
    for seed in range(10):
        _write_colicin_seed_summary(recs_dir / f"colicin_seed{seed}.json", seed=seed)
    bad = json.loads((recs_dir / "colicin_seed3.json").read_text(encoding="utf-8"))
    bad["implied_t_unit_mol_m3"] = None
    (recs_dir / "colicin_seed3.json").write_text(json.dumps(bad), encoding="utf-8")
    with pytest.raises(ValueError, match="colicin-kernel measurement gate"):
        mod._load_calibration_records(recs_dir)


def test_colicin_knot_rejects_nonpositive_t_unit() -> None:
    mod = _load_campaign_module()
    recs = [
        {
            "arm_id": f"arm{i}",
            "implied_t_unit_mol_m3": 2.4e-9 if i else 0.0,
            "kills_per_sos": 0.8,
            "window_delta_colicin_kills": 1.0,
            "window_delta_sos_inductions": 1.0,
        }
        for i in range(10)
    ]
    with pytest.raises(ValueError, match="non-positive implied t_unit"):
        mod._reduce_colicin_knot("ExposedProximal", "tissue_robin_healthy_dtn", 1.0, recs)


def _kernel_probe_records(t_unit_vals: list[float], kps_vals: list[float]) -> list[dict]:
    return [
        {
            "arm_id": f"arm{i}",
            "implied_t_unit_mol_m3": tu,
            "kills_per_sos": kp,
            "window_delta_colicin_kills": 1.0,
            "window_delta_sos_inductions": 1.0,
        }
        for i, (tu, kp) in enumerate(zip(t_unit_vals, kps_vals, strict=True))
    ]


def test_colicin_knot_escalation_gates_on_t_unit_cv_only() -> None:
    """kills_per_sos spread is intrinsic replicate divergence (measured CV
    0.36-0.85 in the 2026-12-31 campaign) and must not trigger escalation;
    only the consumed t_unit observable gates."""
    mod = _load_campaign_module()
    # tight t_unit (CV ~0.04) but wildly variable kills_per_sos (CV ~0.7,
    # mirroring the measured production spread) -> no escalation
    tight_tu = [2.4e-9 * (1.0 + 0.02 * ((i % 5) - 2)) for i in range(10)]
    wild_kps = [0.2, 1.8, 0.3, 1.5, 0.4, 1.3, 0.5, 1.1, 0.25, 1.7]
    knot = mod._reduce_colicin_knot(
        "Crypt",
        "tissue_robin_healthy_dtn",
        1.0,
        _kernel_probe_records(tight_tu, wild_kps),
    )
    assert knot["colicin_kills_per_sos"]["cv"] > 0.21
    assert knot["n_seeds"] == 10
    # inverted: high t_unit CV must still escalate even when kills_per_sos is tight
    wild_tu = [1.0e-9, 4.0e-9, 1.2e-9, 3.6e-9, 1.4e-9, 3.2e-9, 1.6e-9, 2.8e-9, 1.1e-9, 3.9e-9]
    tight_kps = [0.8] * 10
    with pytest.raises(ValueError, match="t_unit CV"):
        mod._reduce_colicin_knot(
            "Crypt",
            "tissue_robin_healthy_dtn",
            1.0,
            _kernel_probe_records(wild_tu, tight_kps),
        )

    # escalation planning mirrors the gate: high kills_per_sos spread with
    # tight t_unit must not emit escalation jobs either
    probe_recs = _kernel_probe_records(tight_tu, wild_kps)
    for i, r in enumerate(probe_recs):
        r["seed"] = i
    key = ("Crypt", "tissue_robin_healthy_dtn", 1.0)
    cv_map, seeds_map = mod._colicin_knot_cv_and_seeds({key: probe_recs})
    assert cv_map[key] <= mod.CV_ESCALATION_THRESHOLD
    assert mod.build_colicin_escalation_jobs(cv_map, seeds_map) == []


def test_implied_t_unit_inversion_roundtrip(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "experiments"))
    from wave_f2.extract_f2a_colicin_records import invert_implied_t_unit

    kmax_h = 3600.0 * 1.0e-3
    t_ratio = 0.5 * 2.45e-9 / 5.0e-7
    b12r = 1.0e-9 / 1.0e-6
    theta = t_ratio / (1.0 + t_ratio + b12r)
    inv = invert_implied_t_unit(kmax_h * theta, 0.5)
    assert inv == pytest.approx(2.45e-9, rel=1e-9)
    # saturating or zero kill rates cannot determine t_unit
    assert math.isnan(invert_implied_t_unit(0.0, 0.5))
    assert math.isnan(invert_implied_t_unit(kmax_h, 0.5))
    assert math.isnan(invert_implied_t_unit(kmax_h * 0.5, 0.0))
