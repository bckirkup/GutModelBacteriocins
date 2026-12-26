"""Unit and synthetic-HDF5 integration tests for Cycle 7 Wave F1 harness."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from adv023_physics_canary.physics_pins import validate_locked_physics_pins
from campaign_numerics import LEGACY_NEUMANN_OXYGEN_PRESETS, validate_campaign_numerics
from wave_f1 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    EXCLUDED_LITERATURE,
    MAX_ARMS_PER_SUB_WAVE,
    WAVE_F1_SUB_WAVES,
)
from wave_f1.configs import (
    BASE_PROTEASE_HALF_LIFE_S,
    PAYNE_1997_COLB_KD_BOUNDS_MOL_M3,
    build_all_wave_f1_configs,
    build_f1a_core_configs,
    build_f1a_groupb_configs,
    build_f1b_configs,
    build_f1c_cal_btub_configs,
    build_f1c_clean_kill_null_configs,
    locked_bio_dt_for_dilution,
    resolve_bio_dt,
    washout_coupled_protease_half_life_s,
)
from wave_f1.evaluators import (
    bootstrap_ci,
    evaluate_f1a,
    evaluate_f1b,
    holm_bonferroni_adjust,
    tost_equivalence,
    validate_f1_prelaunch,
    wilson_ci,
)
from wave_f1.manifests import (
    assert_no_quarantined_constants,
    build_sub_wave_manifest,
    write_wave_f1_manifests,
)
from wave_f1.orchestrate import load_diagnostic_exclusions
from wave_f1.orchestrate import main as orchestrate_main
from wave_f1.prepare_f1c_calibration_index import (
    main as prepare_f1c_calibration_index_main,
)
from wave_f1.prepare_f1c_calibration_index import repo_portable_path
from wave_f1.t_unit_patch_refit import (
    STATUS_CALIBRATED,
    STATUS_REJECTED,
    CalibrationArmSpec,
    fit_t_unit_patch_from_arms,
    load_calibration_arms_from_index,
    predict_well_mixed_kill_rate_per_h,
)

VALID_DIGEST = "a" * 64
VALID_ECR_IMAGE = f"994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:{VALID_DIGEST}"


class _FakeEcrClient:
    """Minimal mock boto3 ECR client for deterministic ecr_guard tests."""

    def __init__(self, tags: list[str], *, region: str = "us-east-1") -> None:
        self._tags = list(tags)
        self.meta = type("Meta", (), {"region_name": region})()

    def describe_images(self, **_kwargs: Any) -> dict[str, Any]:
        return {"imageDetails": [{"imageTags": list(self._tags)}]}


def _write_synthetic_track_d_h5(
    path: Path,
    *,
    times_s: list[float],
    n_by_type_series: list[list[int]],
    cum_colicin_kills: list[float],
    termination_code: int = 0,
    clip_val: float = 0.0,
    negative_o2_excursions: int = 0,
) -> Path:
    """Write a minimal Track D HDF5 matching GutIBM summary/provenance schema."""
    with h5py.File(path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=int(termination_code))
        prov.create_dataset("negative_o2_excursions", data=int(negative_o2_excursions))

        summary = handle.create_group("summary")
        for idx, (t_s, counts, kills) in enumerate(
            zip(times_s, n_by_type_series, cum_colicin_kills, strict=True)
        ):
            step = summary.create_group(f"step_{idx * 10}")
            step.create_dataset("time", data=float(t_s))
            step.create_dataset("n_total", data=int(sum(counts)))
            step.create_dataset("n_by_type", data=np.asarray(counts, dtype=np.int64))
            events = step.create_group("events")
            events.create_dataset("cumulative_mortality_colicin", data=float(kills))
            events.create_dataset("cumulative_mortality_lysis", data=float(max(1.0, 0.1 * kills)))

            if idx == len(times_s) - 1:
                flux = step.create_group("nutrient_flux")
                flux.create_dataset(
                    "species_names",
                    data=np.asarray([b"oxygen", b"carbon", b"b12", b"ColE2"]),
                )
                flux.create_dataset(
                    "reaction_clip_cumulative",
                    data=np.asarray([0.0, 0.0, 0.0, float(clip_val)], dtype=np.float64),
                )
                flux.create_dataset(
                    "boundary_cumulative",
                    data=np.asarray([0.0, 1.0, 1.0, 1.0], dtype=np.float64),
                )
                flux.create_dataset(
                    "gradient_source_cumulative",
                    data=np.asarray([0.0, 0.0, 0.0, 0.0], dtype=np.float64),
                )
                flux.create_dataset(
                    "agent_uptake_cumulative",
                    data=np.asarray([0.0, 1.0, 0.1, 1.0], dtype=np.float64),
                )
    return path


def _make_calibration_fixture(
    tmp_path: Path,
    *,
    t_true: float = 2.5e-7,
    overlap_true: float = 0.45,
    b12_levels: list[float] | None = None,
    replicates_per_level: int = 2,
    n_hetero: int = 2,
    log10_noise_sd: float = 0.01,
    seed: int = 12345,
    bad_conservation_arm: int | None = None,
    bad_termination_arm: int | None = None,
) -> list[CalibrationArmSpec]:
    rng = np.random.default_rng(seed)
    levels = b12_levels if b12_levels is not None else [1.0e-9, 3.0e-6, 44.3e-6, 1.0e-3]
    specs: list[CalibrationArmSpec] = []
    arm_counter = 0

    for b12 in levels:
        for rep in range(replicates_per_level):
            f_prod = 0.5
            k_true = float(predict_well_mixed_kill_rate_per_h(t_true, b12, f_prod))
            noise = float(rng.normal(0.0, log10_noise_sd)) if log10_noise_sd > 0.0 else 0.0
            k_obs = k_true * (10.0**noise)
            mean_sens = 500.0
            duration_h = 24.0
            delta_kills = k_obs * duration_h * mean_sens
            h5_file = tmp_path / f"cal_b12_{arm_counter}_r{rep}.h5"
            _write_synthetic_track_d_h5(
                h5_file,
                times_s=[0.0, 43200.0, 86400.0],
                n_by_type_series=[[0, 500, 500], [0, 500, 500], [0, 500, 500]],
                cum_colicin_kills=[0.0, 0.5 * delta_kills, delta_kills],
                termination_code=1 if arm_counter == bad_termination_arm else 0,
                clip_val=1.0e-2 if arm_counter == bad_conservation_arm else 0.0,
            )
            specs.append(
                CalibrationArmSpec(
                    arm_id=f"cal_btub_{arm_counter}",
                    h5_path=h5_file,
                    b12_conc_mol_m3=b12,
                    calibration_role="btub_b12_titration",
                    producer_type_id=1,
                    sensitive_type_id=2,
                    t_start_s=0.0,
                )
            )
            arm_counter += 1

    for h_idx in range(n_hetero):
        k_wm = float(predict_well_mixed_kill_rate_per_h(t_true, 1.0e-9, 0.5))
        noise = float(rng.normal(0.0, log10_noise_sd)) if log10_noise_sd > 0.0 else 0.0
        k_obs = k_wm * overlap_true * (10.0**noise)
        delta_kills = k_obs * 24.0 * 500.0
        h5_file = tmp_path / f"cal_hetero_{h_idx}.h5"
        _write_synthetic_track_d_h5(
            h5_file,
            times_s=[0.0, 43200.0, 86400.0],
            n_by_type_series=[[0, 500, 500], [0, 500, 500], [0, 500, 500]],
            cum_colicin_kills=[0.0, 0.5 * delta_kills, delta_kills],
        )
        specs.append(
            CalibrationArmSpec(
                arm_id=f"cal_hetero60_{h_idx}",
                h5_path=h5_file,
                b12_conc_mol_m3=1.0e-9,
                calibration_role="spatial_hetero_overlap",
                producer_type_id=1,
                sensitive_type_id=2,
                t_start_s=0.0,
            )
        )
    return specs


# ---------------------------------------------------------------------------
# 1. Config generation, budgets, bio_dt parameterization & physics hygiene
# ---------------------------------------------------------------------------


def test_wave_f1_sub_wave_counts_and_fractional_ceilings() -> None:
    all_waves = build_all_wave_f1_configs()
    assert tuple(all_waves.keys()) == WAVE_F1_SUB_WAVES
    expected_counts = {
        "F1a_core_part1": 40,
        "F1a_core_part2": 40,
        "F1a_core_hetero": 20,
        "F1a_groupb_part1": 80,
        "F1a_groupb_part2": 70,
        "F1b": 150,
    }
    assert {name: len(arms) for name, arms in all_waves.items()} == expected_counts
    assert sum(expected_counts.values()) == 400

    aggregate_ids = {
        arm.arm_id
        for arms in (build_f1a_core_configs(), build_f1a_groupb_configs(), build_f1b_configs())
        for arm in arms
    }
    split_ids = {arm.arm_id for arms in all_waves.values() for arm in arms}
    assert split_ids == aggregate_ids

    for sub_wave, arms in all_waves.items():
        assert len(arms) <= MAX_ARMS_PER_SUB_WAVE
        seen_ids = {arm.arm_id for arm in arms}
        assert len(seen_ids) == len(arms), f"duplicate arm_id in {sub_wave}"
        for arm in arms:
            assert arm.sub_wave == sub_wave
            validate_locked_physics_pins(arm.config, physical_regime="vitro")
            validate_campaign_numerics(arm.config, f"Wave F1 {sub_wave} {arm.arm_id}")
            assert arm.config["prophage.enabled"] is False
            assert arm.config["closure.enforce_reaction_clip"] is True
            assert arm.config["closure.all_species_clip_to_flux_max"] <= 1.0e-4


def test_f1c_calibration_and_clean_kill_null_generation_contract(tmp_path: Path) -> None:
    cal_arms = build_f1c_cal_btub_configs()
    assert len(cal_arms) == 40
    assert {arm.benchmark_id for arm in cal_arms} == {"F1C-CAL-BTUB"}
    assert {arm.metadata["b12_label"] for arm in cal_arms} == {"1pM", "3nM", "20nM", "100nM"}
    for arm in cal_arms:
        assert arm.config["bio_dt"] == pytest.approx(15.0)
        assert arm.config["total_time"] == pytest.approx(86400.0)
        assert arm.config["culture.dilution_rate"] == pytest.approx(0.40 / 3600.0)
        assert arm.config["culture.mix_positions_each_step"] is True
        assert arm.config["initial_strains"][0]["type"] == arm.metadata["producer_type_id"] == 1
        assert arm.config["initial_strains"][0]["count"] == 60
        assert arm.config["initial_strains"][0]["plasmids"] == ["ColE2"]
        assert arm.config["initial_strains"][1]["type"] == arm.metadata["sensitive_type_id"] == 2
        assert arm.config["initial_strains"][1]["count"] == 60
        assert arm.metadata["t_start_s"] == pytest.approx(0.0)
        assert arm.metadata["t_end_s"] == pytest.approx(86400.0)

    # Config-index parity: the explicit extraction metadata round-trips through
    # the strict refit index loader without any implicit type/window fallback.
    arm = cal_arms[0]
    index_path = tmp_path / "f1c_calibration_index.json"
    index_path.write_text(
        json.dumps(
            {
                "arms": [
                    {
                        "arm_id": arm.arm_id,
                        "h5_path": "unused.h5",
                        "b12_conc_mol_m3": arm.metadata["b12_conc_mol_m3"],
                        "calibration_role": arm.metadata["calibration_role"],
                        "producer_type_id": arm.metadata["producer_type_id"],
                        "sensitive_type_id": arm.metadata["sensitive_type_id"],
                        "t_start_s": arm.metadata["t_start_s"],
                        "t_end_s": arm.metadata["t_end_s"],
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    specs, _ = load_calibration_arms_from_index(index_path)
    assert specs[0].producer_type_id == arm.config["initial_strains"][0]["type"]
    assert specs[0].sensitive_type_id == arm.config["initial_strains"][1]["type"]
    assert specs[0].t_start_s == pytest.approx(0.0)

    missing_payload = json.loads(index_path.read_text(encoding="utf-8"))
    del missing_payload["arms"][0]["producer_type_id"]
    missing_path = tmp_path / "missing_explicit_refit_fields.json"
    missing_path.write_text(json.dumps(missing_payload), encoding="utf-8")
    with pytest.raises(ValueError, match="missing explicit producer_type_id"):
        load_calibration_arms_from_index(missing_path)

    source_col01_null = next(
        arm
        for arm in build_f1a_core_configs()
        if arm.benchmark_id == "COL-01" and arm.treatment == "kill_null"
    )
    source_col04_null = next(
        arm
        for arm in build_f1b_configs()
        if arm.benchmark_id == "COL-04" and arm.treatment == "kill_null"
    )
    for source in (source_col01_null, source_col04_null):
        assert source.config["kill_rate_colicin"] == pytest.approx(0.0)
        assert all(
            strain.get("receptor_expression", {}).get("BtuB") == pytest.approx(1.0)
            for strain in source.config["initial_strains"]
        )

    clean_arms = build_f1c_clean_kill_null_configs()
    assert len(clean_arms) == 100
    assert sum(arm.benchmark_id == "COL-01" for arm in clean_arms) == 40
    assert sum(arm.benchmark_id == "COL-04" for arm in clean_arms) == 60
    for clean in clean_arms:
        assert clean.treatment == "kill_null"
        assert clean.config["kill_rate_colicin"] == pytest.approx(0.0)
        assert all(
            strain.get("receptor_expression", {}).get("BtuB") == pytest.approx(1.0)
            for strain in clean.config["initial_strains"]
        )
        assert clean.metadata["clean_kill_null_method"] == "kill_rate_colicin_zero_btub_expression_preserved"

    cal_manifest, _ = build_sub_wave_manifest("F1c_cal_btub", image=VALID_ECR_IMAGE, skip_aws=True)
    clean_manifest, _ = build_sub_wave_manifest("F1c_clean_kill_null", image=VALID_ECR_IMAGE, skip_aws=True)
    measured_cpu_hours = (
        cal_manifest["compute"]["estimated_cpu_hours"]
        + clean_manifest["compute"]["estimated_cpu_hours"]
    )
    fallback_spot_usd = measured_cpu_hours * 0.034
    assert cal_manifest["total_arms"] == 40
    assert clean_manifest["total_arms"] == 100
    assert measured_cpu_hours == pytest.approx(99.716, abs=0.001)
    assert fallback_spot_usd == pytest.approx(3.390, abs=0.001)


def test_f1c_combined_calibration_index_injects_config_derived_hetero_contract(tmp_path: Path) -> None:
    f1c_rows = []
    for arm in build_f1c_cal_btub_configs():
        row = {
            "arm_id": arm.arm_id,
            "h5_path": "f1c.h5",
            "benchmark_id": arm.benchmark_id,
            "treatment": arm.treatment,
        }
        row.update(
            {
                key: arm.metadata[key]
                for key in (
                    "b12_conc_mol_m3",
                    "calibration_role",
                    "producer_type_id",
                    "sensitive_type_id",
                    "t_start_s",
                    "t_end_s",
                )
            }
        )
        f1c_rows.append(row)
    hetero_rows = [
        {
            "arm_id": arm.arm_id,
            "h5_path": "hetero.h5",
            "benchmark_id": arm.benchmark_id,
            "treatment": arm.treatment,
            "b12_conc_mol_m3": arm.metadata["b12_conc_mol_m3"],
            "calibration_role": arm.metadata["calibration_role"],
        }
        for arm in build_f1a_core_configs()
        if arm.benchmark_id == "HETERO60" and arm.treatment == "cole2_producer"
    ]
    f1c_index = tmp_path / "f1c.json"
    hetero_index = tmp_path / "hetero.json"
    combined = tmp_path / "combined.json"
    f1c_index.write_text(json.dumps({"arms": f1c_rows}), encoding="utf-8")
    hetero_index.write_text(json.dumps({"arms": hetero_rows}), encoding="utf-8")

    assert prepare_f1c_calibration_index_main(
        [
            "--f1c-index",
            str(f1c_index),
            "--hetero-index",
            str(hetero_index),
            "--output",
            str(combined),
        ]
    ) == 0
    payload = json.loads(combined.read_text(encoding="utf-8"))
    assert len(payload["arms"]) == 50
    assert payload["btub_arm_count"] == 40
    assert payload["spatial_hetero_overlap_arm_count"] == 10
    hetero_out = payload["arms"][-1]
    assert hetero_out["producer_type_id"] == 1
    assert hetero_out["sensitive_type_id"] == 2
    assert hetero_out["t_start_s"] == pytest.approx(0.0)
    specs, _ = load_calibration_arms_from_index(combined)
    assert len(specs) == 50


def test_f1c_repo_portable_path_preserves_external_absolute_paths() -> None:
    external = Path("/wave-f1c-scratch/arm.h5")
    assert repo_portable_path(str(external)) == external.as_posix()
    inside = REPO_ROOT / "experiments" / "wave_f1" / "arm.h5"
    assert repo_portable_path(str(inside)) == "experiments/wave_f1/arm.h5"


def test_calibration_index_repo_relative_h5_path_resolves_from_repo_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    index = tmp_path / "index.json"
    index.write_text(
        json.dumps(
            {
                "arms": [
                    {
                        "arm_id": "arm",
                        "h5_path": "experiments/wave_f1/arm.h5",
                        "b12_conc_mol_m3": 1.0e-9,
                        "calibration_role": "btub_b12_titration",
                        "producer_type_id": 1,
                        "sensitive_type_id": 2,
                        "t_start_s": 0.0,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    specs, _ = load_calibration_arms_from_index(index)
    assert specs[0].h5_path == REPO_ROOT / "experiments" / "wave_f1" / "arm.h5"


def test_bio_dt_parameterization_and_pending_wave_f0_lock() -> None:
    dt, pending = resolve_bio_dt()
    assert dt is None
    assert pending is False
    assert locked_bio_dt_for_dilution(0.0) == pytest.approx(60.0)
    assert locked_bio_dt_for_dilution(0.0333) == pytest.approx(60.0)
    assert locked_bio_dt_for_dilution(0.1) == pytest.approx(60.0)
    assert locked_bio_dt_for_dilution(0.15) == pytest.approx(15.0)
    assert locked_bio_dt_for_dilution(0.4) == pytest.approx(15.0)

    dt_signed, pending_signed = resolve_bio_dt(wave_f0_signed_bio_dt=15.0)
    assert dt_signed == 15.0
    assert pending_signed is False

    for bad_dt in (0.0, -5.0, 30.0, 120.0):
        with pytest.raises(ValueError, match="bio_dt_s"):
            resolve_bio_dt(bio_dt_s=bad_dt)

    # Confirm the signed regime lock drives COL-01 timing and summary cadence.
    core_default = build_f1a_core_configs()
    col01_arm = next(a for a in core_default if a.benchmark_id == "COL-01")
    assert col01_arm.config["bio_dt"] == 15.0
    assert col01_arm.config["immigration"]["step"] == 1920
    assert col01_arm.config["hdf5"]["schedule"]["summary"] == 20
    assert col01_arm.metadata["pending_wave_f0_lock"] is False
    assert col01_arm.metadata["bio_dt_policy"] == "wave_f0_regime_stratified_lock.v1"

    groupb_default = build_f1a_groupb_configs()
    assert all(
        a.config["bio_dt"] == 60.0
        for a in groupb_default
        if a.metadata.get("dilution_per_h") == pytest.approx(0.0333)
    )
    assert all(
        a.config["bio_dt"] == 15.0
        for a in groupb_default
        if a.metadata.get("dilution_per_h", 0.4) > 0.1
    )
    assert all(a.config["bio_dt"] == 60.0 for a in build_f1b_configs())

    core_override = build_f1a_core_configs(bio_dt_s=60.0)
    col01_override = next(a for a in core_override if a.benchmark_id == "COL-01")
    assert col01_override.config["bio_dt"] == 60.0
    assert col01_override.metadata["bio_dt_policy"] == "explicit_scalar_override"


def test_tr12_washout_half_lives_and_groupb_payne1997_bounds() -> None:
    expected = {
        0.0333: math.log(2.0) / (math.log(2.0) / 1800.0 + 0.0333 / 3600.0),
        0.15: math.log(2.0) / (math.log(2.0) / 1800.0 + 0.15 / 3600.0),
        0.40: math.log(2.0) / (math.log(2.0) / 1800.0 + 0.40 / 3600.0),
        0.60: math.log(2.0) / (math.log(2.0) / 1800.0 + 0.60 / 3600.0),
    }
    for d_val, target in expected.items():
        assert math.isclose(washout_coupled_protease_half_life_s(d_val), target, rel_tol=1e-12)

    arms = build_f1a_groupb_configs()
    uncoupled = [a for a in arms if a.treatment == "cole2_producer_uncoupled"]
    assert len(uncoupled) == 10
    assert all(
        math.isclose(
            a.config["plasmid_overrides"]["ColE2"]["protease_half_life"],
            BASE_PROTEASE_HALF_LIFE_S,
        )
        for a in uncoupled
    )

    colb_arms = [a for a in arms if a.benchmark_id == "GROUPB-COLB-SENSITIVITY"]
    assert len(colb_arms) == 40
    observed_bounds = {
        (a.config["kd_colicinB_fepA"], a.config["kd_enterobactin"])
        for a in colb_arms
    }
    assert observed_bounds == set(PAYNE_1997_COLB_KD_BOUNDS_MOL_M3.values())
    assert all(a.config["siderophore.enabled"] is True for a in colb_arms)
    assert all(a.config["prophage.enabled"] is False for a in colb_arms)
    assert all("WS2A-ColB-FepA" in a.metadata["excluded_positive_controls"] for a in colb_arms)


def test_f1b_col04_tiers_and_col05_col06_specifications() -> None:
    arms = build_f1b_configs()
    col04 = [a for a in arms if a.benchmark_id == "COL-04"]
    assert len(col04) == 120
    counts_by_founder: dict[str, int] = {}
    tiers_by_founder: dict[str, set[str]] = {}
    for arm in col04:
        lbl = arm.metadata["founder_label"]
        counts_by_founder[lbl] = counts_by_founder.get(lbl, 0) + 1
        tiers_by_founder.setdefault(lbl, set()).add(arm.tier)
        assert arm.config["carbon.initial_conc"] == 10.0
        assert arm.config["culture.dilution_rate"] == 0.0
        assert sum(s["count"] for s in arm.config["initial_strains"]) == 1000

    assert counts_by_founder == {"0p5pct": 40, "1p0pct": 40, "2p0pct": 20, "50pct": 20}
    assert tiers_by_founder["0p5pct"] == {"tier2"}
    assert tiers_by_founder["1p0pct"] == {"tier2"}
    assert tiers_by_founder["2p0pct"] == {"tier1"}
    assert tiers_by_founder["50pct"] == {"tier1"}

    col05 = [a for a in arms if a.benchmark_id == "COL-05"]
    assert len(col05) == 10
    assert all(a.config["bacteriocin.exogenous_conc.ColE2"] == 1.0e-6 for a in col05)

    col06 = [a for a in arms if a.benchmark_id == "COL-06"]
    assert len(col06) == 20
    assert sum(1 for a in col06 if a.config["culture.mix_positions_each_step"] is False) == 10
    assert sum(1 for a in col06 if a.config["culture.mix_positions_each_step"] is True) == 10


# ---------------------------------------------------------------------------
# 2. C++ Config Parser Key Parity Check (input_parser.cpp + config_json.cpp)
# ---------------------------------------------------------------------------


def test_all_wave_f1_config_keys_recognized_by_cpp_parser() -> None:
    input_parser_src = (REPO_ROOT / "src/io/input_parser.cpp").read_text(encoding="utf-8")
    config_json_src = (REPO_ROOT / "src/io/config_json.cpp").read_text(encoding="utf-8")
    plasmid_src = (REPO_ROOT / "src/genome/plasmid.cpp").read_text(encoding="utf-8")
    combined_cpp = input_parser_src + "\n" + config_json_src

    # Collect all quoted string tokens recognized in the C++ config parsers & plasmid registry.
    cpp_quoted_tokens = set(re.findall(r'"([A-Za-z0-9_.-]+)"', combined_cpp))
    plasmid_tokens = set(re.findall(r'"([A-Za-z0-9_.-]+)"', plasmid_src))

    stripped_prefixes = ("bacteriocin.", "layer2.", "layer3.")
    all_waves = build_all_wave_f1_configs()
    config_groups = list(all_waves.values()) + [
        build_f1c_cal_btub_configs(),
        build_f1c_clean_kill_null_configs(),
    ]
    unrecognized: set[str] = set()
    for arms in config_groups:
        for arm in arms:
            for key, val in arm.config.items():
                if key.startswith("bacteriocin.exogenous_conc."):
                    toxin = key.removeprefix("bacteriocin.exogenous_conc.")
                    if "bacteriocin.exogenous_conc." not in combined_cpp or toxin not in plasmid_tokens:
                        unrecognized.add(key)
                    continue
                matched_prefix = next((p for p in stripped_prefixes if key.startswith(p)), None)
                if matched_prefix is not None:
                    subkey = key.removeprefix(matched_prefix)
                    if key not in cpp_quoted_tokens and subkey not in cpp_quoted_tokens:
                        unrecognized.add(key)
                    continue
                if key not in cpp_quoted_tokens:
                    unrecognized.add(key)
                if key == "initial_strains":
                    for strain in val:
                        for s_key in strain:
                            if s_key not in cpp_quoted_tokens:
                                unrecognized.add(f"initial_strains.{s_key}")
                elif key == "plasmid_overrides":
                    for plasmid, fields in val.items():
                        if plasmid not in plasmid_tokens:
                            unrecognized.add(f"plasmid_overrides.{plasmid}")
                        for f_key in fields:
                            if f_key not in cpp_quoted_tokens:
                                unrecognized.add(f"plasmid_overrides.*.{f_key}")
                elif key == "immigration":
                    for imm_key in val:
                        if f"immigration.{imm_key}" not in cpp_quoted_tokens and imm_key not in cpp_quoted_tokens:
                            unrecognized.add(f"immigration.{imm_key}")

    assert not unrecognized, f"Unrecognized C++ config parser keys: {sorted(unrecognized)}"


# ---------------------------------------------------------------------------
# 3. Fail-closed rejections: legacy Neumann, >150 ceiling, biosafety, ECR guard
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("legacy_preset", sorted(LEGACY_NEUMANN_OXYGEN_PRESETS))
def test_legacy_neumann_oxygen_presets_rejected(legacy_preset: str) -> None:
    cfg = dict(build_f1a_core_configs()[0].config)
    cfg["oxygen.preset"] = legacy_preset
    with pytest.raises(ValueError, match="legacy Neumann"):
        validate_campaign_numerics(cfg, "Wave F1 test")


def test_prelaunch_rejects_ceiling_biosafety_excluded_and_quarantined(tmp_path: Path) -> None:
    manifest, _ = build_sub_wave_manifest(
        "F1a_core_part1",
        bio_dt_s=60.0,
        image=VALID_ECR_IMAGE,
        skip_aws=True,
    )

    # Exceeds <= 150 arm ceiling
    oversized = json.loads(json.dumps(manifest))
    oversized["arms"] = oversized["arms"] * 4
    oversized["total_arms"] = len(oversized["arms"])
    with pytest.raises(ValueError, match="exceeds ceiling 150"):
        validate_f1_prelaunch(oversized, skip_aws=True)

    # Missing/altered ADV-035 biosafety_scope_boundaries
    bad_bio = json.loads(json.dumps(manifest))
    bad_bio["biosafety_scope_boundaries"]["transduction_modeled"] = True
    with pytest.raises(ValueError, match="biosafety_scope_boundaries"):
        validate_f1_prelaunch(bad_bio, skip_aws=True)

    # Pending wave F0 lock rejected when require_signed_bio_dt is enforced
    pending_manifest = json.loads(json.dumps(manifest))
    pending_manifest["pending_wave_f0_lock"] = True
    with pytest.raises(ValueError, match="pending_wave_f0_lock"):
        validate_f1_prelaunch(pending_manifest, skip_aws=True, allow_pending_wave_f0_lock=False)

    # Explicit scalar overrides are sensitivity audits, not the signed launch policy.
    override_manifest, _ = build_sub_wave_manifest("F1a_core_part1", bio_dt_s=15.0, skip_aws=True)
    with pytest.raises(ValueError, match="explicit override"):
        validate_f1_prelaunch(override_manifest, skip_aws=True, allow_pending_wave_f0_lock=False)

    # Excluded WS2A-ColB-FepA positive control rejected
    bad_ctrl = json.loads(json.dumps(manifest))
    bad_ctrl["arms"][0]["benchmark_id"] = "WS2A-ColB-FepA"
    with pytest.raises(ValueError, match="WS2A-ColB-FepA"):
        validate_f1_prelaunch(bad_ctrl, skip_aws=True)

    # Dynamic quarantine check without embedding raw quarantined literals in source
    q_head, q_tail = "3", "139272"
    synthetic_quarantined = f"{q_head}.{q_tail}e-8"
    with pytest.raises(ValueError, match="quarantined constant"):
        assert_no_quarantined_constants(synthetic_quarantined, context="unit_test")

    p_head, p_tail = "1", "9"
    synthetic_prophage = f"{p_head}.{p_tail}e-7"
    with pytest.raises(ValueError, match="quarantined constant"):
        assert_no_quarantined_constants(synthetic_prophage, context="unit_test")

    # Confirm manifest carries exact biosafety & exclusion records
    assert manifest["biosafety_scope_boundaries"] == BIOSAFETY_SCOPE_BOUNDARIES
    assert manifest["excluded_controls_and_literature"] == EXCLUDED_LITERATURE


def test_prelaunch_ecr_guard_rejections_and_archival_acceptance() -> None:
    base_manifest, _ = build_sub_wave_manifest(
        "F1a_core_part1",
        skip_aws=True,
    )

    # Reject :latest and :cuda mutable tags
    for bad_uri in (
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:latest",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:cuda",
    ):
        m = json.loads(json.dumps(base_manifest))
        m["ecr_image"] = {"image": bad_uri}
        with pytest.raises(ValueError, match="canonical digest-only URI"):
            validate_f1_prelaunch(
                m,
                ecr=_FakeEcrClient(["campaign-wavef1-00baef79-20261221"]),
                skip_aws=False,
                allow_pending_wave_f0_lock=False,
            )

    # Reject untagged @sha256 digest
    m_untagged = json.loads(json.dumps(base_manifest))
    m_untagged["ecr_image"] = {"image": VALID_ECR_IMAGE}
    with pytest.raises(ValueError, match="untagged"):
        validate_f1_prelaunch(
            m_untagged,
            ecr=_FakeEcrClient([]),
            skip_aws=False,
            allow_pending_wave_f0_lock=False,
        )

    # Reject gputest-* expiring tag even alongside archival tag
    with pytest.raises(ValueError, match="lifecycle-expiring"):
        validate_f1_prelaunch(
            m_untagged,
            ecr=_FakeEcrClient(["campaign-wavef1-00baef79-20261221", "gputest-20261221"]),
            skip_aws=False,
            allow_pending_wave_f0_lock=False,
        )

    # Accept canonical @sha256 digest with permanent archival tag
    res = validate_f1_prelaunch(
        m_untagged,
        ecr=_FakeEcrClient(["campaign-wavef1-00baef79-20261221"]),
        skip_aws=False,
        allow_pending_wave_f0_lock=False,
    )
    assert res["passed"] is True
    assert res["ecr_verification"]["archival_tags"] == ["campaign-wavef1-00baef79-20261221"]


# ---------------------------------------------------------------------------
# 4. Synthetic HDF5 End-to-End Tests for T_unit_patch Bootstrap Refit
# ---------------------------------------------------------------------------


def test_t_unit_patch_refit_passes_clean_fixture_and_recovers_parameters(tmp_path: Path) -> None:
    t_true = 2.5e-7
    overlap_true = 0.45
    specs = _make_calibration_fixture(
        tmp_path,
        t_true=t_true,
        overlap_true=overlap_true,
        replicates_per_level=2,
        n_hetero=2,
        log10_noise_sd=0.01,
    )
    out_json = tmp_path / "t_unit_refit_out.json"
    artifact = fit_t_unit_patch_from_arms(
        specs,
        n_bootstrap=2000,
        bootstrap_seed=20270901,
        upstream_git_sha="00baef790c051924de9c59c23caa7e506bdbb375",
        ecr_archival_image=VALID_ECR_IMAGE,
        ecr_archival_tags=["campaign-wavef1-00baef79-20261221"],
        input_manifest_sha256=hashlib.sha256(b"fixture").hexdigest(),
        output_json_path=out_json,
    )

    assert artifact["t_unit_recalibration_status"] == STATUS_CALIBRATED
    assert artifact["gate_passed"] is True
    assert artifact["n_arms_total"] == 10
    assert artifact["all_arms_conservation_ok"] is True
    assert artifact["all_arms_horizon_reached"] is True
    assert artifact["t_unit_patch_mol_m3"]["ci95_ratio"] <= 1.5
    assert artifact["btub_log_rmse"] <= 0.15
    assert math.isclose(artifact["t_unit_patch_mol_m3"]["median"], t_true, rel_tol=0.10)
    assert math.isclose(artifact["spatial_hetero_overlap"]["median"], overlap_true, rel_tol=0.10)
    assert out_json.is_file()
    assert len(artifact["provenance"]["arm_input_sha256s"]) == 10


def test_t_unit_patch_refit_fails_closed_on_gate_violations(tmp_path: Path) -> None:
    # 1. Insufficient arms (< 6)
    few_dir = tmp_path / "few_ok"
    few_dir.mkdir()
    too_few = _make_calibration_fixture(
        few_dir,
        b12_levels=[1.0e-9, 3.0e-6],
        replicates_per_level=2,
        n_hetero=0,
    )
    res_few = fit_t_unit_patch_from_arms(too_few, n_bootstrap=2000)
    assert res_few["t_unit_recalibration_status"] == STATUS_REJECTED
    assert res_few["gate_passed"] is False
    assert any("insufficient usable calibration arms" in f for f in res_few["gate_failures"])
    assert res_few["n_usable_calibration_arms"] == 4

    # 1b. 6 supplied arms but 2 have zero colicin kills -> only 4 usable (< 6) -> REJECTED
    zero_kill_1 = _write_synthetic_track_d_h5(
        few_dir / "zero_kill_1.h5",
        times_s=[0.0, 3600.0, 7200.0],
        n_by_type_series=[[50, 950], [50, 950], [50, 950]],
        cum_colicin_kills=[0.0, 0.0, 0.0],
    )
    zero_kill_2 = _write_synthetic_track_d_h5(
        few_dir / "zero_kill_2.h5",
        times_s=[0.0, 3600.0, 7200.0],
        n_by_type_series=[[50, 950], [50, 950], [50, 950]],
        cum_colicin_kills=[0.0, 0.0, 0.0],
    )
    mixed_specs = list(too_few) + [
        CalibrationArmSpec(
            arm_id="zero_kill_arm_1",
            h5_path=zero_kill_1,
            b12_conc_mol_m3=44.3e-6,
            calibration_role="btub_titration",
            producer_type_id=1,
            sensitive_type_id=2,
            t_start_s=0.0,
        ),
        CalibrationArmSpec(
            arm_id="zero_kill_arm_2",
            h5_path=zero_kill_2,
            b12_conc_mol_m3=1.0e-3,
            calibration_role="btub_titration",
            producer_type_id=1,
            sensitive_type_id=2,
            t_start_s=0.0,
        ),
    ]
    res_mixed = fit_t_unit_patch_from_arms(mixed_specs, n_bootstrap=2000)
    assert res_mixed["t_unit_recalibration_status"] == STATUS_REJECTED
    assert res_mixed["n_arms_total"] == 6
    assert res_mixed["n_usable_calibration_arms"] == 4
    assert any("insufficient usable calibration arms" in f for f in res_mixed["gate_failures"])

    # 2. High noise -> wide CI ratio (> 1.5) and high RMSE (> 0.15)
    noisy_dir = tmp_path / "noisy"
    noisy_dir.mkdir()
    noisy_specs = _make_calibration_fixture(
        noisy_dir,
        replicates_per_level=2,
        n_hetero=2,
        log10_noise_sd=0.45,
        seed=99,
    )
    res_noisy = fit_t_unit_patch_from_arms(noisy_specs, n_bootstrap=2000)
    assert res_noisy["t_unit_recalibration_status"] == STATUS_REJECTED
    assert res_noisy["gate_passed"] is False
    assert res_noisy["t_unit_patch_mol_m3"]["ci95_ratio"] > 1.5
    assert res_noisy["btub_log_rmse"] > 0.15

    # 3. Conservation violation on one arm -> REJECTED_GATE_FAILED
    bad_cons_dir = tmp_path / "bad_cons"
    bad_cons_dir.mkdir()
    bad_cons_specs = _make_calibration_fixture(
        bad_cons_dir,
        replicates_per_level=2,
        n_hetero=2,
        bad_conservation_arm=0,
    )
    res_cons = fit_t_unit_patch_from_arms(bad_cons_specs, n_bootstrap=2000)
    assert res_cons["t_unit_recalibration_status"] == STATUS_REJECTED
    assert res_cons["all_arms_conservation_ok"] is False

    # 4. Rejects n_bootstrap < 2000
    with pytest.raises(ValueError, match="n_bootstrap"):
        fit_t_unit_patch_from_arms(bad_cons_specs, n_bootstrap=500)


# ---------------------------------------------------------------------------
# 5. Statistical Primitives & F1a / F1b Evaluators + CLI Smoke
# ---------------------------------------------------------------------------


def test_statistical_helpers_wilson_holm_and_tost() -> None:
    # Wilson CI stays strictly inside [0, 1] at extremes (no Wald overshoot)
    w0 = wilson_ci(0, 10)
    w1 = wilson_ci(10, 10)
    assert 0.0 <= w0["ci_low"] <= w0["proportion"] <= w0["ci_high"] <= 1.0
    assert 0.0 <= w1["ci_low"] <= w1["proportion"] <= w1["ci_high"] <= 1.0
    assert w0["ci_low"] == 0.0 and w1["ci_high"] == 1.0

    # Holm-Bonferroni adjustment
    adj = holm_bonferroni_adjust([0.01, 0.04, 0.03, 0.20])
    assert math.isclose(adj[0], 0.04, rel_tol=1e-12)
    assert math.isclose(adj[2], 0.09, rel_tol=1e-12)
    assert math.isclose(adj[1], 0.09, rel_tol=1e-12)
    assert math.isclose(adj[3], 0.20, rel_tol=1e-12)

    # TOST equivalence inside vs outside bounds
    eq_in = tost_equivalence([0.01, -0.02, 0.00, 0.02, -0.01, 0.01], delta_low=-0.15, delta_high=0.15)
    assert eq_in["equivalent"] is True
    eq_out = tost_equivalence([0.30, 0.28, 0.35, 0.32, 0.29, 0.31], delta_low=-0.15, delta_high=0.15)
    assert eq_out["equivalent"] is False

    # Bootstrap CI determinism
    b1 = bootstrap_ci([1.0, 2.0, 3.0, 4.0, 5.0], seed=42)
    b2 = bootstrap_ci([1.0, 2.0, 3.0, 4.0, 5.0], seed=42)
    assert b1 == b2


def test_evaluate_f1a_and_f1b_synthetic_hdf5(tmp_path: Path) -> None:
    # --- Synthetic F1a records (COL-01 B12 + TR-12 turnover + Group B) ---
    f1a_records: list[dict[str, Any]] = []
    for b12_lbl, prod_final in (("1pM", 400), ("1uM", 12)):
        for s_idx in range(4):
            seed = 20270101 + s_idx
            p_h5 = _write_synthetic_track_d_h5(
                tmp_path / f"f1a_col01_{b12_lbl}_prod_{seed}.h5",
                times_s=[0.0, 86400.0],
                n_by_type_series=[[0, 1950, 0], [0, 1500, prod_final + s_idx]],
                cum_colicin_kills=[0.0, 500.0],
            )
            n_h5 = _write_synthetic_track_d_h5(
                tmp_path / f"f1a_col01_{b12_lbl}_null_{seed}.h5",
                times_s=[0.0, 86400.0],
                n_by_type_series=[[0, 1950, 0], [0, 1940, 10]],
                cum_colicin_kills=[0.0, 0.0],
            )
            f1a_records.append(
                {
                    "arm_id": f"col01_{b12_lbl}_prod_{seed}",
                    "benchmark_id": "COL-01",
                    "b12_label": b12_lbl,
                    "treatment": "cole2_producer",
                    "seed": seed,
                    "h5_path": str(p_h5),
                }
            )
            f1a_records.append(
                {
                    "arm_id": f"col01_{b12_lbl}_null_{seed}",
                    "benchmark_id": "COL-01",
                    "b12_label": b12_lbl,
                    "treatment": "kill_null",
                    "seed": seed,
                    "h5_path": str(n_h5),
                }
            )

    for d_val, prod_c in ((0.0333, 900), (0.15, 700), (0.40, 400), (0.60, 150)):
        h5_tr = _write_synthetic_track_d_h5(
            tmp_path / f"f1a_tr12_{d_val}.h5",
            times_s=[0.0, 86400.0],
            n_by_type_series=[[0, 60, 60], [0, prod_c, 1000 - prod_c]],
            cum_colicin_kills=[0.0, 200.0],
        )
        f1a_records.append(
            {
                "arm_id": f"tr12_{d_val}",
                "benchmark_id": "TR-12",
                "dilution_per_h": d_val,
                "treatment": "cole2_producer",
                "washout_coupled": True,
                "seed": 20270301,
                "h5_path": str(h5_tr),
            }
        )

    f1a_res = evaluate_f1a(f1a_records, expected_arm_ids=[r["arm_id"] for r in f1a_records], n_bootstrap=500)
    assert f1a_res["passed"] is True
    assert f1a_res["tr12_turnover_gradient"]["monotone_positive_gradient"] is True
    assert f1a_res["col01_b12_titration"]["1pM"]["holm_p_value"] <= 1.0

    # --- Synthetic F1b records (COL-04 0.5% Tier-2 + COL-05 + COL-06) ---
    f1b_records: list[dict[str, Any]] = []
    for s_idx in range(6):
        seed = 20270501 + s_idx
        p_h5 = _write_synthetic_track_d_h5(
            tmp_path / f"f1b_col04_prod_{seed}.h5",
            times_s=[0.0, 86400.0],
            n_by_type_series=[[0, 5, 995], [0, 40 + s_idx, 900]],
            cum_colicin_kills=[0.0, 50.0],
        )
        n_h5 = _write_synthetic_track_d_h5(
            tmp_path / f"f1b_col04_null_{seed}.h5",
            times_s=[0.0, 86400.0],
            n_by_type_series=[[0, 5, 995], [0, 38 + s_idx, 902]],
            cum_colicin_kills=[0.0, 0.0],
        )
        f1b_records.extend(
            [
                {
                    "arm_id": f"col04_0p5_prod_{seed}",
                    "benchmark_id": "COL-04",
                    "founder_label": "0p5pct",
                    "treatment": "cole2_producer",
                    "tier": "tier2",
                    "seed": seed,
                    "h5_path": str(p_h5),
                },
                {
                    "arm_id": f"col04_0p5_null_{seed}",
                    "benchmark_id": "COL-04",
                    "founder_label": "0p5pct",
                    "treatment": "kill_null",
                    "tier": "tier2",
                    "seed": seed,
                    "h5_path": str(n_h5),
                },
            ]
        )

    c5_h5 = _write_synthetic_track_d_h5(
        tmp_path / "f1b_col05.h5",
        times_s=[0.0, 1800.0],
        n_by_type_series=[[0, 1000], [0, 400]],
        cum_colicin_kills=[0.0, 600.0],
    )
    f1b_records.append(
        {
            "arm_id": "col05_s1",
            "benchmark_id": "COL-05",
            "treatment": "exogenous_cole2_filtrate",
            "seed": 20270601,
            "h5_path": str(c5_h5),
        }
    )

    c6_static = _write_synthetic_track_d_h5(
        tmp_path / "f1b_col06_static.h5",
        times_s=[0.0, 86400.0],
        n_by_type_series=[[0, 300, 300, 300], [0, 280, 310, 310]],
        cum_colicin_kills=[0.0, 100.0],
    )
    c6_mixed = _write_synthetic_track_d_h5(
        tmp_path / "f1b_col06_mixed.h5",
        times_s=[0.0, 86400.0],
        n_by_type_series=[[0, 300, 300, 300], [0, 0, 10, 890]],
        cum_colicin_kills=[0.0, 100.0],
    )
    f1b_records.extend(
        [
            {
                "arm_id": "col06_static_1",
                "benchmark_id": "COL-06",
                "treatment": "static_2d",
                "seed": 20270701,
                "h5_path": str(c6_static),
            },
            {
                "arm_id": "col06_mixed_1",
                "benchmark_id": "COL-06",
                "treatment": "mixed_control",
                "seed": 20270701,
                "h5_path": str(c6_mixed),
            },
        ]
    )

    f1b_res = evaluate_f1b(f1b_records, expected_arm_ids=[r["arm_id"] for r in f1b_records], n_bootstrap=500)
    assert f1b_res["passed"] is True
    col04_0p5 = f1b_res["col04_closed_batch"]["0p5pct"]
    assert col04_0p5["statistical_tier"] == "tier2"
    assert "tost_equivalence" in col04_0p5
    assert 0.0 <= col04_0p5["positive_advantage_wilson_ci95"]["ci_low"] <= 1.0
    assert f1b_res["col05_exogenous_filtrate"]["kill_fraction_ci95"]["estimate"] == pytest.approx(0.6)
    assert f1b_res["col06_2d_lattice"]["static_2d"]["coexistence_wilson_ci95"]["proportion"] == 1.0
    assert f1b_res["col06_2d_lattice"]["mixed_control"]["coexistence_wilson_ci95"]["proportion"] == 0.0


def test_orchestrate_cli_dry_run_generate_and_validate(tmp_path: Path) -> None:
    assert orchestrate_main(["dry-run", "--bio-dt-s", "60.0"]) == 0

    out_dir = tmp_path / "wave_f1_gen"
    summary = write_wave_f1_manifests(
        out_dir,
        image=VALID_ECR_IMAGE,
        skip_aws=True,
        upstream_git_sha="00baef790c051924de9c59c23caa7e506bdbb375",
    )
    assert summary["total_arms"] == 400
    assert summary["pending_wave_f0_lock"] is False

    for sub_wave in WAVE_F1_SUB_WAVES:
        manifest_path = out_dir / f"manifest_{sub_wave.lower()}.json"
        assert manifest_path.is_file()
        rc = orchestrate_main(
            [
                "validate-prelaunch",
                "--manifest",
                str(manifest_path),
                "--config-root",
                str(out_dir),
                "--skip-aws",
                "--require-signed-bio-dt",
            ]
        )
        assert rc == 0


def test_diagnostic_exclusion_report_loading(tmp_path: Path) -> None:
    report_path = tmp_path / "population_stop_report.json"
    report_path.write_text(
        json.dumps(
            {
                "arms": [
                    {"arm_id": "arm_b", "termination_cause": "population_stop"},
                    {"arm_id": "arm_a", "termination_cause": "population_stop"},
                    {"arm_id": "arm_a", "termination_cause": "population_stop"},
                ]
            }
        ),
        encoding="utf-8",
    )

    exclusions = load_diagnostic_exclusions(
        report_path,
        classification="WASHED_OUT_LOW_FE_HIGH_D",
    )

    assert exclusions["classification"] == "WASHED_OUT_LOW_FE_HIGH_D"
    assert exclusions["excluded_arm_count"] == 2
    assert exclusions["excluded_arm_ids"] == ["arm_a", "arm_b"]
    assert exclusions["termination_causes"] == ["population_stop"]
    assert len(exclusions["report_sha256"]) == 64
    assert "termination_reason_code_gate" in exclusions["excluded_from"]


def test_manifest_generation_validates_all_sub_waves_before_first_write(tmp_path: Path) -> None:
    out_dir = tmp_path / "f1_atomic_generation"
    with pytest.raises(ValueError, match="estimated_cpu_hours=.*exceeds ceiling 40.0"):
        write_wave_f1_manifests(out_dir, bio_dt_s=15.0, image=VALID_ECR_IMAGE, skip_aws=True)
    assert not out_dir.exists() or not list(out_dir.rglob("*.json"))


def test_prelaunch_rejects_mismatched_config_checksum_and_bio_dt(tmp_path: Path) -> None:
    out_dir = tmp_path / "f1_mismatch"
    write_wave_f1_manifests(
        out_dir,
        sub_waves=("F1a_core_part1",),
        wave_f0_signed_bio_dt=60.0,
        image=VALID_ECR_IMAGE,
        skip_aws=True,
    )
    manifest_path = out_dir / "manifest_f1a_core_part1.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    # Require config_root when enforced
    with pytest.raises(ValueError, match="requires config_root"):
        validate_f1_prelaunch(manifest, require_config_root=True, skip_aws=True)

    # Regenerate arm files at 15s while keeping retained 60s manifest -> fails checksum check
    tampered_dir = tmp_path / "f1_15s"
    write_wave_f1_manifests(
        tampered_dir,
        sub_waves=("F1a_core_part1",),
        bio_dt_s=15.0,
        image=VALID_ECR_IMAGE,
        skip_aws=True,
    )
    with pytest.raises(ValueError, match="checksum mismatch"):
        validate_f1_prelaunch(manifest, config_root=tampered_dir, require_config_root=True, skip_aws=True)

    # Even if checksum is updated to match a 15s config, bio_dt mismatch against manifest fails closed
    arm0 = manifest["arms"][0]
    cfg15_bytes = (tampered_dir / arm0["relative_config_path"]).read_bytes()
    arm0["config_sha256"] = hashlib.sha256(cfg15_bytes).hexdigest()
    with pytest.raises(ValueError, match="arm bio_dt=15.0 != expected policy bio_dt=60.0"):
        validate_f1_prelaunch(manifest, config_root=tampered_dir, require_config_root=True, skip_aws=True)


def test_prelaunch_recomputes_cpu_cost_from_referenced_configs(tmp_path: Path) -> None:
    out_dir = tmp_path / "f1_cpu_recompute"
    write_wave_f1_manifests(
        out_dir,
        sub_waves=("F1a_core_part1",),
        image=VALID_ECR_IMAGE,
        skip_aws=True,
    )
    manifest = json.loads((out_dir / "manifest_f1a_core_part1.json").read_text(encoding="utf-8"))
    for entry in manifest["arms"]:
        cfg_path = out_dir / entry["relative_config_path"]
        cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
        cfg["total_time"] = float(cfg["total_time"]) * 2.0
        cfg_bytes = (json.dumps(cfg, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
        cfg_path.write_bytes(cfg_bytes)
        entry["config_sha256"] = hashlib.sha256(cfg_bytes).hexdigest()

    with pytest.raises(ValueError, match="recomputed estimated_cpu_hours=.*exceeds ceiling"):
        validate_f1_prelaunch(
            manifest,
            config_root=out_dir,
            require_config_root=True,
            skip_aws=True,
        )


def test_incomplete_wave_fails_closed_and_strict_json_has_no_nan_or_inf(tmp_path: Path) -> None:
    # 1. Incomplete F1b wave (1 healthy arm out of 150) fails closed
    single_h5 = _write_synthetic_track_d_h5(
        tmp_path / "single_f1b.h5",
        times_s=[0.0, 1800.0],
        n_by_type_series=[[0, 1000], [0, 400]],
        cum_colicin_kills=[0.0, 600.0],
    )
    partial_res = evaluate_f1b(
        [
            {
                "arm_id": "f1b_col05_exogenous_cole2_s20270601",
                "benchmark_id": "COL-05",
                "treatment": "exogenous_cole2_filtrate",
                "seed": 20270601,
                "h5_path": str(single_h5),
            }
        ],
        n_bootstrap=300,
    )
    assert partial_res["passed"] is False
    assert partial_res["completeness"]["wave_complete"] is False
    assert partial_res["completeness"]["missing_arm_count"] == 149

    # 2. Six supplied calibration arms where 4 have unusable (zero-kill) windows -> REJECTED_GATE_FAILED
    usable_specs = _make_calibration_fixture(
        tmp_path,
        b12_levels=[1.0e-9, 3.0e-6],
        replicates_per_level=1,
        n_hetero=0,
    )
    for idx in range(4):
        zero_h5 = _write_synthetic_track_d_h5(
            tmp_path / f"unusable_{idx}.h5",
            times_s=[0.0, 86400.0],
            n_by_type_series=[[0, 500, 500], [0, 500, 500]],
            cum_colicin_kills=[0.0, 0.0],
        )
        usable_specs.append(
            CalibrationArmSpec(
                arm_id=f"unusable_arm_{idx}",
                h5_path=zero_h5,
                b12_conc_mol_m3=1.0e-9,
                calibration_role="btub_b12_titration",
                producer_type_id=1,
                sensitive_type_id=2,
                t_start_s=0.0,
            )
        )
    out_rejected = tmp_path / "rejected_strict.json"
    rej = fit_t_unit_patch_from_arms(usable_specs, n_bootstrap=2000, output_json_path=out_rejected)
    assert rej["t_unit_recalibration_status"] == STATUS_REJECTED
    assert rej["n_arms_total"] == 6
    assert rej["n_usable_calibration_arms"] == 2

    # 3. Strict RFC-8259 JSON check on no-fit rejected artifact AND zero-variance TOST
    no_fit_path = tmp_path / "no_fit_strict.json"
    no_fit = fit_t_unit_patch_from_arms(usable_specs[2:], n_bootstrap=2000, output_json_path=no_fit_path)
    assert no_fit["t_unit_recalibration_status"] == STATUS_REJECTED
    assert no_fit["btub_log_rmse"] is None

    def _reject_constants(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 JSON constant: {tok}")

    json.loads(no_fit_path.read_text(encoding="utf-8"), parse_constant=_reject_constants)

    zero_var_tost = tost_equivalence([0.05, 0.05, 0.05, 0.05], delta_low=-0.15, delta_high=0.15)
    assert zero_var_tost["t_lower"] is None and zero_var_tost["t_upper"] is None
    strict_tost_str = json.dumps(zero_var_tost, allow_nan=False)
    json.loads(strict_tost_str, parse_constant=_reject_constants)


def test_wave_f1_reused_launch_s3_prefixes_fail_closed() -> None:
    from wave_f1.submit_cpu_spot import assert_s3_prefix_empty

    class _OccupiedS3:
        def list_objects_v2(self, **kwargs: Any) -> dict[str, Any]:
            assert kwargs["MaxKeys"] == 1
            return {"KeyCount": 1}

    with pytest.raises(ValueError, match="refusing to reuse launch paths"):
        assert_s3_prefix_empty(
            _OccupiedS3(),
            "s3://gutibm-outputs-994254241749/wavef1/5cef4d36/reused/checkpoints",
            "checkpoint prefix",
        )


def test_wave_f1_cached_output_requires_matching_batch_job_id(tmp_path: Path) -> None:
    from wave_f1.collect_cpu_spot import (
        cached_output_matches_job,
        execution_metadata_failures,
    )

    path = tmp_path / "cached.h5"
    with h5py.File(path, "w") as handle:
        provenance = handle.create_group("run_provenance")
        metadata = {
            "backend": "host",
            "delivery_mode": "delivery",
            "gpu_enabled": False,
            "omp_threads": "1",
            "mpi_ranks": "1",
            "hardware_queue": "gutibm-cpu-spot",
            "job_definition": "gutibm-stage0-cpu-5cef4d36:2",
            "batch_job_id": "old-parent:0",
        }
        provenance.create_dataset("execution_metadata", data=np.bytes_(json.dumps(metadata)))

    assert not cached_output_matches_job(path, "new-parent:0")
    assert execution_metadata_failures(metadata, "gutibm-stage0-cpu-5cef4d36:2", "new-parent:0") == [
        "execution_metadata/batch_job_id='old-parent:0' != 'new-parent:0'"
    ]
    assert execution_metadata_failures(metadata, "gutibm-stage0-cpu-5cef4d36:2", "old-parent:0") == []


def test_wave_f1_readout_indexes_exclude_execution_metadata_mismatch() -> None:
    from wave_f1.collect_cpu_spot import readout_valid_records

    valid = {"arm_id": "valid", "downloaded": True}
    wrong_job = {
        "arm_id": "wrong-job",
        "downloaded": True,
        "execution_metadata_failures": ["execution_metadata/batch_job_id='old:0' != 'new:0'"],
    }
    bad_integrity = {
        "arm_id": "bad-integrity",
        "downloaded": True,
        "scientific_integrity_failures": ["termination_reason_code=1 != 0"],
    }
    missing = {"arm_id": "missing", "downloaded": False}

    assert readout_valid_records([valid, wrong_job, bad_integrity, missing]) == [valid]


def test_wave_f1_collection_runtime_inventory() -> None:
    from wave_f1.collect_cpu_spot import runtime_inventory

    inventory = runtime_inventory([
        {"batch_run_ms": 3_600_000},
        {"batch_run_ms": 7_200_000},
        {"batch_run_ms": None},
    ])

    assert inventory["measured_jobs"] == 2
    assert inventory["runtime_hours_total"] == pytest.approx(3.0)
    assert inventory["runtime_hours_mean"] == pytest.approx(1.5)
    assert inventory["runtime_hours_max"] == pytest.approx(2.0)


def test_wave_f1_spot_cost_estimate_uses_live_or_fallback_quote() -> None:
    from wave_f1.collect_cpu_spot import (
        FALLBACK_SPOT_USD_PER_HOUR,
        spot_cost_estimate,
        spot_price_quote,
    )

    live_quote = spot_price_quote(lambda _instance_type: 0.02)
    assert live_quote["live_price_available"] is True
    live_cost = spot_cost_estimate(3.0, live_quote)
    assert live_cost["estimated_spot_cost_usd"] == pytest.approx(0.06)

    fallback_quote = spot_price_quote(lambda _instance_type: None)
    assert fallback_quote["live_price_available"] is False
    assert fallback_quote["usd_per_instance_hour"] == pytest.approx(FALLBACK_SPOT_USD_PER_HOUR)
    fallback_cost = spot_cost_estimate(2.0, fallback_quote)
    assert fallback_cost["estimated_spot_cost_usd"] == pytest.approx(0.068)


def test_wave_f1_inspection_rejects_noncontinuous_summary_steps(tmp_path: Path) -> None:
    from wave_f1.evaluators import inspect_arm_hdf5

    path = _write_synthetic_track_d_h5(
        tmp_path / "gap.h5",
        times_s=[0.0, 10.0, 20.0, 30.0],
        n_by_type_series=[[0, 10, 10]] * 4,
        cum_colicin_kills=[0.0, 1.0, 2.0, 3.0],
    )
    with h5py.File(path, "a") as handle:
        del handle["summary"]["step_10"]

    info = inspect_arm_hdf5(path)

    assert info["summary_first_step"] == 0
    assert any("uniform stride" in failure for failure in info["failures"])


def test_wave_f1_runtime_inventory_includes_superseded_repair_consumption() -> None:
    from wave_f1.collect_cpu_spot import runtime_inventory

    inventory = runtime_inventory([
        {"batch_run_ms": 3_600_000, "superseded_batch_run_ms": [1_800_000]},
    ])

    assert inventory["measured_jobs"] == 2
    assert inventory["runtime_hours_total"] == pytest.approx(1.5)


def test_wave_f1_repair_entries_select_latest_iteration(tmp_path: Path) -> None:
    from wave_f1.collect_cpu_spot import repair_entries_by_index

    path = tmp_path / "repairs.json"
    payload = {
        "schema_version": "wave_f1_cpu_spot_repair_record.v1",
        "repairs": [
            {"sub_wave": "F1b", "index": 3, "repair_iteration": 2, "job_id": "new", "submitted": True},
            {"sub_wave": "F1b", "index": 3, "repair_iteration": 1, "job_id": "old", "submitted": True},
        ],
    }
    path.write_text(json.dumps(payload), encoding="utf-8")

    entries = repair_entries_by_index([str(path)])

    assert [item["job_id"] for item in entries[("F1b", 3)]] == ["old", "new"]


def test_wave_f1_remediation_targets_only_latest_terminal_failures() -> None:
    from wave_f1.remediate_cpu_spot import indexes_requiring_repair

    base = {0: "FAILED", 1: "FAILED", 2: "RUNNING", 3: "SUCCEEDED", 4: "FAILED"}
    repairs = {0: "SUCCEEDED", 1: "RUNNING", 4: "FAILED"}

    assert indexes_requiring_repair(base, repairs) == [4]


def test_wave_f1_download_output_records_compressed_and_hdf5_sha256(tmp_path: Path) -> None:
    from wave_f1.collect_cpu_spot import download_output

    payload = b"wave-f1-hdf5-payload"
    compressed = gzip.compress(payload, mtime=0)

    class FakeS3:
        def download_file(self, bucket: str, key: str, target: str) -> None:
            assert bucket == "outputs"
            assert key == "arm/output.h5.gz"
            Path(target).write_bytes(compressed)

    h5_path = tmp_path / "arm.h5"
    result = download_output(FakeS3(), "s3://outputs/arm/output.h5.gz", h5_path)

    assert result["output_s3_sha256"] == hashlib.sha256(compressed).hexdigest()
    assert result["output_h5_sha256"] == hashlib.sha256(payload).hexdigest()
    assert h5_path.read_bytes() == payload
    assert not h5_path.with_suffix(".h5.gz").exists()


def test_wave_f1_readout_packaging_rewrites_only_h5_paths() -> None:
    from wave_f1.package_readout import REPO_ROOT, portable_h5_paths

    inside = REPO_ROOT / "experiments/wave_f1/x.h5"
    payload = {
        "h5_path": str(inside),
        "nested": [{"h5_path": str(inside), "output_uri": "s3://bucket/x.h5.gz"}],
    }

    rewritten = portable_h5_paths(payload)

    assert rewritten["h5_path"] == "experiments/wave_f1/x.h5"
    assert rewritten["nested"][0]["h5_path"] == "experiments/wave_f1/x.h5"
    assert rewritten["nested"][0]["output_uri"] == "s3://bucket/x.h5.gz"
