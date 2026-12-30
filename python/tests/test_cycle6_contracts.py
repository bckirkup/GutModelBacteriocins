"""
CI Contract Verification Suite for GutIBM Cycle 6 Foundation Contracts.

Verifies cross-artifact parity and fail-closed invariants across:
  - data/patch_table_v2_schema_v2.json
  - docs/contracts/INTERFACES_V2.md
  - experiments/layer3_ecology/benchmark_partition_manifest.json
  - experiments/layer3_ecology/parameter_provenance_table_v2.csv
  - python/verification/o2_radiation_bvp_verification.py
"""

from __future__ import annotations

import copy
import csv
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

try:
    import jsonschema
except ImportError:
    jsonschema = None

REPO_ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"
CONTRACT_MD_PATH = REPO_ROOT / "docs" / "contracts" / "INTERFACES_V2.md"
MANIFEST_PATH = REPO_ROOT / "experiments" / "layer3_ecology" / "benchmark_partition_manifest.json"
PROVENANCE_CSV_PATH = REPO_ROOT / "experiments" / "layer3_ecology" / "parameter_provenance_table_v2.csv"
O2_SCRIPT_PATH = REPO_ROOT / "python" / "verification" / "o2_radiation_bvp_verification.py"


def _load_o2_module():
    spec = importlib.util.spec_from_file_location("o2_radiation_bvp_verification", O2_SCRIPT_PATH)
    assert spec is not None
    assert spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _make_valid_patch_table_v2() -> dict:
    """Construct a minimal, fully conformant PatchTableV2 v2.0.0 instance."""
    knots = [0.25, 0.5, 1.0, 2.0, 4.0]
    midpoints = [0.35, 0.71, 1.41, 2.83]

    def _knot_stat(mean_val: float, cv: float = 0.12, n: int = 10) -> dict:
        sd = mean_val * cv
        ci_half_pct = 100.0 * 2.262157 * cv / math.sqrt(n)
        return {
            "mean": mean_val,
            "sd": sd,
            "n": n,
            "cv": cv,
            "ci95_rel_half_width_pct": ci_half_pct,
        }

    def _stratum_obj(
        name: str, oxygen_regime: str, depth_um: float, k_base_mm2: float, mu_base: float
    ) -> dict:
        area_mm2 = 0.09
        return {
            "stratum": name,
            "oxygen_regime": oxygen_regime,
            "domain_depth_um": depth_um,
            "patch_area_mm2": area_mm2,
            "knots": [
                {
                    "supply_mult": s,
                    "n_seeds": 10,
                    "mu_gross_per_s": _knot_stat(mu_base * (0.8 + 0.2 * math.tanh(s))),
                    "k_micro_per_mm2": _knot_stat(k_base_mm2 * math.sqrt(s)),
                    "k_micro_cells": _knot_stat(k_base_mm2 * area_mm2 * math.sqrt(s)),
                    "shed_rate_per_s": _knot_stat(2.5e-5),
                    "b_peak_cells": _knot_stat(k_base_mm2 * area_mm2 * math.sqrt(s)),
                    "max_reaction_clip_ratio": 0.0,
                    "negative_o2_excursions": 0,
                }
                for s in knots
            ],
        }

    return {
        "schema_version": "2.0.0",
        "format_version": 4,
        "contract_id": "INTERFACES_V2",
        "provenance": {
            "gutibm_git_sha": "0438578954f57635a9114c5a4aed2d29a38934a7",
            "generated_utc": "2026-12-19T12:00:00Z",
            "binary_platform": "linux_x86_64_cuda_t4",
            "ecr_archival_tag": "campaign-wavef0-04385789-20261219",
            "oxygen_preset_name": "tissue_robin_healthy_dtn",
            "oxygen_preset_hash": "1234567890abcdef",
            "bio_dt_s": 60.0,
            "calibration_horizon_h": 96.0,
            "evaluation_horizon_h": 92.0,
            "terminal_window_start_h": 86.0,
            "seeds_per_point": 10,
            "mucosal_adhesion_site_density_per_m3": 1.7e13,
            "space_limited_growth_arrest_areal_fraction": 0.045,
            "motility_swim_speed_m_per_s": 0.776e-6,
            "motility_surface_sensing_enabled": False,
            "max_negative_o2_excursions": 0,
            "o2_closure_semantics": "terminal_end_of_step_positive_delivery_feasible_strict_zero_clip_mass_closed",
            "max_terminal_o2_negative_cells": 0,
            "max_delivery_infeasible_steps": 0,
            "strict_zero_reaction_clip_violations": 0,
            "max_all_species_clip_to_flux_ratio": 0.0,
            "wave_f0_signed_pass": True,
            "acid_inhibition_enabled": True,
        },
        "stage0_oxygen_contract": {
            "stage0_lock_status": "LOCKED_WITH_SUBAGENT_6A_PR_S0_2",
            "d_o2_ref_m2_s": 2.1e-9,
            "c_tissue_mol_m3": 0.055,
            "po2_tissue_mmhg": 42.0,
            "henry_mmhg_per_mol_m3": 42.0 / 0.055,
            "robin_face_extrapolated_default": True,
            "presets": {
                "anoxic": {
                    "luminal_robin_enabled": False,
                    "k_transfer_m_s": 0.0,
                    "vbf_sink_per_s": 0.0,
                    "k_out_m_s": 0.0,
                    "luminal_boundary_conc_mol_m3": 0.0,
                    "lambda_um": 0.0,
                    "bi_lambda": 0.0,
                    "po2_z0_mmhg": 0.0,
                    "po2_z150_mmhg": 0.0,
                    "outer_100_150_mean_mmhg": 0.0,
                    "outer_ratio_vs_healthy": 0.0,
                },
                "tissue_robin_healthy_dtn": {
                    "luminal_robin_enabled": True,
                    "k_transfer_m_s": 6.0e-6,
                    "vbf_sink_per_s": 0.40,
                    "k_out_m_s": math.sqrt(2.1e-9 * 0.40),
                    "luminal_boundary_conc_mol_m3": 0.0,
                    "lambda_um": 72.4569,
                    "bi_lambda": 0.2070,
                    "po2_z0_mmhg": 7.204,
                    "po2_z150_mmhg": 0.909,
                    "outer_100_150_mean_mmhg": 1.309,
                    "outer_ratio_vs_healthy": 1.0,
                },
                "tissue_robin_antibiotic_dtn": {
                    "luminal_robin_enabled": True,
                    "k_transfer_m_s": 6.0e-6,
                    "vbf_sink_per_s": 0.04,
                    "k_out_m_s": math.sqrt(2.1e-9 * 0.04),
                    "luminal_boundary_conc_mol_m3": 0.0,
                    "lambda_um": 229.1288,
                    "bi_lambda": 0.6547,
                    "po2_z0_mmhg": 16.617,
                    "po2_z150_mmhg": 8.635,
                    "outer_100_150_mean_mmhg": 9.647,
                    "outer_ratio_vs_healthy": 7.37,
                },
                "tissue_robin_inflamed_dtn": {
                    "luminal_robin_enabled": True,
                    "k_transfer_m_s": 3.6e-6,
                    "vbf_sink_per_s": 2.0e-4,
                    "k_out_m_s": math.sqrt(2.1e-9 * 2.0e-4),
                    "luminal_boundary_conc_mol_m3": 0.0,
                    "lambda_um": 3240.3703,
                    "bi_lambda": 5.5549,
                    "po2_z0_mmhg": 35.593,
                    "po2_z150_mmhg": 33.983,
                    "outer_100_150_mean_mmhg": 34.248,
                    "outer_ratio_vs_healthy": 26.16,
                },
            },
        },
        "microcolony_coupling_law": {
            "mode": "sparse_microcolony_occupancy",
            "forbid_uniform_k_dilution_for_colicins": True,
            "f_ecoli_default_human": 0.003,
            "f_ecoli_bounds": {"min": 0.001, "max": 1.0},
            "k_macro_formula": "K_macro = f_ecoli * K_micro",
            "k_micro_areal_normalization": {
                "units": "cells_per_mm2",
                "k_micro_cells_formula": "K_micro_cells = K_micro_per_mm2 * A_patch_mm2",
                "reference_patch_area_mm2": 0.09,
            },
            "inv_a2_outer_ge_inner_enforced": True,
            "exit_scaling_law": {
                "scale_pool_exit_by_area_fraction": True,
                "regime_large_host_formula": "if A_sim <= f_ecoli * A_region: S_exit = f_ecoli / area_frac, n_active = n_patches",
                "regime_small_host_formula": "if f_ecoli * A_region < A_sim: S_exit = 1.0, n_active = max(1, round(f_ecoli * A_region / A_patch))",
                "arbitrary_cap_prohibited": True,
            },
            "regional_monod_carbon_coupling": {
                "c_mucin_baseline_mol_m3": 0.002,
                "km_carbon_mol_m3": 0.005,
                "c_ref_mol_m3": 0.010,
            },
        },
        "mucus_barrier_contract": {
            "legacy_mucus_accessibility_deprecated": True,
            "c1_smooth_guaranteed": True,
            "weights": {
                "w_disrupt": 0.80,
                "w_entrainment": 0.85,
                "w_wash": 0.75,
                "w_pool_exit": 0.85,
                "c_reattach_amp": 8.0,
                "c_establish_amp": 2.0,
            },
            "human_mri_v2_defaults": {
                "cecum": {"inner_penetration": 0.90, "outer_retention": 0.50},
                "transverse": {"inner_penetration": 0.40, "outer_retention": 0.50},
                "descending": {"inner_penetration": 0.05, "outer_retention": 0.50},
            },
        },
        "acid_inhibition_contract": {
            "symmetric_layers_1_to_3": True,
            "legacy_lumen_only_bug_prohibited": True,
            "scfa_background_mM": {
                "cecum": 125.0,
                "transverse": 100.0,
                "descending": 80.0,
            },
            "acetate_pka": 4.76,
            "acid_inhibition_ki_mM": 2.0,
            "acid_inhibition_max": 0.8,
            "mucosal_ph_policy": {
                "default_mode": "juxtamucosal_hco3_buffered",
                "juxtamucosal_buffered_ph": 7.05,
                "bulk_luminal_ph": {
                    "cecum": 6.25,
                    "transverse": 6.60,
                    "descending": 6.80,
                },
                "pro04_sensitivity_documented": True,
            },
        },
        "colicin_and_prophage_binding": {
            "receptor_source_of_truth": "cpp_head_fix_receptor_0438578_read_only",
            "plasmid_cost_default": 0.006,
            "resistance_cost_default": 0.003,
            "per_benchmark_cost_override_prohibited": True,
            "btub_kd_cole_mol_m3": 5.0e-7,
            "btub_kd_b12_mol_m3": 1.0e-6,
            "fepa_kd_colb_mol_m3": 2.0e-6,
            "fepa_kd_feent_mol_m3": 1.0e-6,
            "cira_kd_colia_mol_m3": 3.0e-6,
            "cira_kd_lin_feent_mol_m3": 7.3e-3,
            "cira_linearized_fraction": 0.30,
            "t_unit_patch_mol_m3": 3.139272e-8,
            "t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION",
            "prophage_inducible_hazard_decoupled_from_sos": True,
            "prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION",
            "mucus_retardation_by_region": {
                "cecum": 1.5,
                "transverse": 3.5,
                "descending": 3.5,
                "area_weighted_mean": 2.92,
            },
            "rho_half_colicin_per_mm2": 2.0e4,
            "hill_exponent": 2.0,
        },
        "uncertainty_propagation": {
            "mode": "layer3_monte_carlo_knot_sampling",
            "sampling_distribution": "lognormal_moment_matched",
            "adaptive_escalation": {
                "base_seeds_per_knot": 10,
                "cv_escalation_threshold": 0.21,
                "target_ci95_rel_half_width_pct": 15.0,
                "escalated_seeds_min": 14,
                "escalated_seeds_cv25_recommended": 15,
            },
            "min_layer3_mc_replicates": 50,
            "require_per_knot_mean_sd_n": True,
        },
        "calibration_grid": {
            "supply_mult_knots": knots,
            "heldout_midpoint_knots": midpoints,
            "oxygen_regimes": ["anoxic", "tissue_robin_healthy_dtn"],
            "patch_strata": ["Crypt", "ExposedProximal", "ExposedDistal"],
        },
        "strata": [
            _stratum_obj("Crypt", "anoxic", 60.0, 4.0e4, 2.2e-4),
            _stratum_obj("ExposedProximal", "anoxic", 150.0, 5.2e4, 3.1e-4),
            _stratum_obj("ExposedDistal", "anoxic", 150.0, 4.9e4, 2.8e-4),
            _stratum_obj("Crypt", "tissue_robin_healthy_dtn", 60.0, 4.8e4, 2.8e-4),
            _stratum_obj("ExposedProximal", "tissue_robin_healthy_dtn", 150.0, 6.5e4, 4.2e-4),
            _stratum_obj("ExposedDistal", "tissue_robin_healthy_dtn", 150.0, 5.9e4, 3.6e-4),
        ],
        "validation_knots": [
            {
                "stratum": "ExposedProximal",
                "oxygen_regime": "tissue_robin_healthy_dtn",
                "supply_mult": m,
                "n_seeds": 10,
                "observed_k_micro_per_mm2": _knot_stat(6.5e4 * math.sqrt(m)),
                "interpolated_k_micro_per_mm2": 6.5e4 * math.sqrt(m) * 1.03,
                "k_rel_err_pct": 3.0,
                "observed_mu_gross_per_s": _knot_stat(4.2e-4),
                "interpolated_mu_gross_per_s": 4.2e-4 * 1.02,
                "mu_rel_err_pct": 2.0,
                "pass_interpolation_gate": True,
            }
            for m in midpoints
        ],
        "validation_summary": {
            "heldout_supply_knots_verified": midpoints,
            "max_interpolation_rel_err_pct": 3.0,
            "interpolation_gate_threshold_pct": 15.0,
            "all_knots_n_ge_10": True,
            "inv_a2_outer_ge_inner_pass": True,
            "validation_passed": True,
        },
    }


def _build_negative_patch_table_cases(valid: dict) -> list[tuple[str, dict]]:
    neg_cases: list[tuple[str, dict]] = []

    n1 = copy.deepcopy(valid)
    n1["provenance"]["seeds_per_point"] = 5
    neg_cases.append(("N1_seeds_lt_10", n1))

    n2 = copy.deepcopy(valid)
    n2["microcolony_coupling_law"]["mode"] = "uniform_dilution"
    neg_cases.append(("N2_uniform_dilution", n2))

    n3 = copy.deepcopy(valid)
    n3["provenance"]["ecr_archival_tag"] = "cuda"
    neg_cases.append(("N3_mutable_ecr_tag", n3))

    n4 = copy.deepcopy(valid)
    n4["stage0_oxygen_contract"]["presets"]["tissue_robin_healthy_dtn"]["po2_z150_mmhg"] = 9.22
    neg_cases.append(("N4_po2_150_gt_1", n4))

    n5 = copy.deepcopy(valid)
    n5["stage0_oxygen_contract"]["presets"]["tissue_robin_antibiotic_dtn"]["outer_ratio_vs_healthy"] = 2.1
    neg_cases.append(("N5_dysbiosis_ratio_lt_3x", n5))

    n6 = copy.deepcopy(valid)
    n6["provenance"]["max_all_species_clip_to_flux_ratio"] = 0.01
    neg_cases.append(("N6_clip_ratio_gt_1e4", n6))

    n7 = copy.deepcopy(valid)
    n7["mucus_barrier_contract"]["legacy_mucus_accessibility_deprecated"] = False
    neg_cases.append(("N7_mucus_accessibility_not_deprecated", n7))

    n8 = copy.deepcopy(valid)
    n8["validation_knots"] = n8["validation_knots"][:2]
    neg_cases.append(("N8_lt_4_heldout_knots", n8))

    n9 = copy.deepcopy(valid)
    n9["validation_knots"] = [copy.deepcopy(n9["validation_knots"][0]) for _ in range(4)]
    neg_cases.append(("N9_repeated_heldout_midpoint", n9))

    n10 = copy.deepcopy(valid)
    n10["strata"] = [s for s in n10["strata"] if s["oxygen_regime"] != "anoxic"]
    neg_cases.append(("N10_missing_declared_regime", n10))

    n11 = copy.deepcopy(valid)
    n11["strata"][0]["knots"][1] = copy.deepcopy(n11["strata"][0]["knots"][0])
    neg_cases.append(("N11_repeated_supply_knot", n11))

    n12 = copy.deepcopy(valid)
    n12["strata"].append(copy.deepcopy(n12["strata"][0]))
    neg_cases.append(("N12_duplicate_stratum_regime_key", n12))

    return neg_cases


def test_patch_table_v2_schema_valid_and_fail_closed():
    with SCHEMA_PATH.open("r", encoding="utf-8") as f:
        schema = json.load(f)

    # Always-on pure-Python checks (runs even in minimal CI without jsonschema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    prov = schema["properties"]["provenance"]["properties"]
    assert prov["seeds_per_point"]["minimum"] == 10
    assert prov["max_all_species_clip_to_flux_ratio"]["maximum"] == pytest.approx(1.0e-4)
    assert "campaign-" in prov["ecr_archival_tag"]["pattern"]
    mc = schema["properties"]["microcolony_coupling_law"]["properties"]
    assert mc["mode"]["const"] == "sparse_microcolony_occupancy"
    o2_presets = schema["properties"]["stage0_oxygen_contract"]["properties"]["presets"]["properties"]
    assert o2_presets["tissue_robin_healthy_dtn"]["allOf"][1]["properties"]["po2_z150_mmhg"]["maximum"] == 1.0
    assert o2_presets["tissue_robin_antibiotic_dtn"]["allOf"][1]["properties"]["outer_ratio_vs_healthy"]["minimum"] == 3.0
    muc = schema["properties"]["mucus_barrier_contract"]["properties"]
    assert muc["legacy_mucus_accessibility_deprecated"]["const"] is True
    assert schema["properties"]["validation_knots"]["minItems"] == 4
    assert len(schema["properties"]["validation_knots"]["allOf"]) == 4
    assert len(schema["properties"]["strata"]["items"]["properties"]["knots"]["allOf"]) == 5
    assert len(schema["allOf"]) == 4

    valid = _make_valid_patch_table_v2()
    assert valid["provenance"]["seeds_per_point"] >= 10
    assert len(valid["validation_knots"]) == 4
    assert len(valid["strata"]) == 6

    if jsonschema is None:
        return

    # Full Draft 2020-12 JSON Schema validation when jsonschema is installed
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)

    errors = list(validator.iter_errors(valid))
    assert not errors, f"Conformant PatchTableV2 failed validation: {errors[:3]}"

    for label, payload in _build_negative_patch_table_cases(valid):
        errs = list(validator.iter_errors(payload))
        assert errs, f"Fail-closed negative test {label} unexpectedly passed schema validation"


def test_benchmark_partition_manifest_disjoint_and_synced():
    with SCHEMA_PATH.open("r", encoding="utf-8") as f:
        schema = json.load(f)
    with MANIFEST_PATH.open("r", encoding="utf-8") as f:
        manifest = json.load(f)

    train_ids = {x["benchmark_id"] for x in manifest["train_calibration_fits"]}
    held_ids = {x["benchmark_id"] for x in manifest["held_out_frozen_validation"]}
    excl_ids = {x["benchmark_id"] for x in manifest["excluded_or_quarantined_controls"]}

    assert not (train_ids & held_ids), "Overlap between Train and Held-Out partitions"
    assert not (train_ids & excl_ids), "Overlap between Train and Excluded controls"
    assert not (held_ids & excl_ids), "Overlap between Held-Out and Excluded controls"
    assert {"LONG-07", "LONG-04", "LONG-06"}.issubset(train_ids)
    assert {"LONG-01", "LONG-02", "LONG-08", "HOST-ECO-01", "KIN-COL-10", "COL-07", "TR-12"}.issubset(held_ids)
    assert "WS2A-ColB-FepA" in excl_ids

    # Verify anti-circularity & INTERFACES_V2 lock parity with PatchTableV2 schema
    pol = manifest["anti_circularity_policy"]
    assert pol["train_test_disjoint"] is True
    assert pol["per_benchmark_overrides_on_heldout"] == 0

    vec = pol["frozen_mechanistic_vector"]
    assert vec["plasmid_carriage_cost"] == pytest.approx(
        schema["properties"]["colicin_and_prophage_binding"]["properties"]["plasmid_cost_default"]["const"]
    )
    assert vec["resistance_cost"] == pytest.approx(
        schema["properties"]["colicin_and_prophage_binding"]["properties"]["resistance_cost_default"]["const"]
    )
    assert vec["arbitrary_cap_prohibited"] is True
    assert vec["bio_dt_s"] == pytest.approx(60.0)
    assert "INTERFACES_V2_LOCKED" in vec["mucus_stratum_contract"]
    assert "w_disrupt=0.80" in vec["mucus_stratum_contract"]
    assert "w_entrainment=0.85" in vec["mucus_stratum_contract"]
    assert "w_wash=0.75" in vec["mucus_stratum_contract"]
    assert "w_pool_exit=0.85" in vec["mucus_stratum_contract"]
    assert "80/70/60" in vec["acid_inhibition_contract"]

    hooks = pol["upstream_quarantined_hooks"]
    assert hooks["T_unit_patch"]["interfaces_v2_schema_enum"] in (
        schema["properties"]["colicin_and_prophage_binding"]["properties"]["t_unit_recalibration_status"]["enum"]
    )
    assert hooks["prophage_inducible_hazard"]["interfaces_v2_schema_enum"] in (
        schema["properties"]["colicin_and_prophage_binding"]["properties"]["prophage_recalibration_status"]["enum"]
    )


def test_parameter_provenance_table_hygiene_and_parity():
    raw_text = PROVENANCE_CSV_PATH.read_text(encoding="utf-8")
    for banned in ("Pasqualini", "Shoemaker 2023", "bioRxiv", "Mailhe", "10.1101/2023", "10.1101/2021"):
        assert banned.lower() not in raw_text.lower(), f"Banned preprint/retracted string found: {banned}"
    assert "0.008 / 0.004" not in raw_text
    assert "0.006 / 0.003" in raw_text
    assert "80/70/60" in raw_text
    assert "INTERFACES_V2_LOCKED" in raw_text
    assert "EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL" in raw_text

    with PROVENANCE_CSV_PATH.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 24
    for idx, row in enumerate(rows, 2):
        assert None not in row, f"CSV column overflow on line {idx}: {row.get(None)}"
        assert all(val is not None for val in row.values()), f"CSV missing column on line {idx}"
    assert rows[-1]["cpp_field"] == "Layer3Config::{bio_dt_s, ecological_macro_dt_s}"
    assert rows[-1]["units"] == "s"


def test_stage0_o2_bvp_matches_schema_1_to_1():
    with SCHEMA_PATH.open("r", encoding="utf-8") as f:
        schema = json.load(f)
    o2_source = O2_SCRIPT_PATH.read_text(encoding="utf-8")
    assert "np.trapezoid" not in o2_source, "Use scipy.integrate.trapezoid for NumPy 1.x compatibility"
    o2 = _load_o2_module()

    o2_schema = schema["properties"]["stage0_oxygen_contract"]["properties"]
    assert o2.D_O2 == pytest.approx(o2_schema["d_o2_ref_m2_s"]["const"], rel=1e-12)
    assert o2.C_TISSUE == pytest.approx(o2_schema["c_tissue_mol_m3"]["const"], rel=1e-12)

    presets_by_name = {p.name: p for p in o2.PRESETS}
    healthy = presets_by_name["stage0_locked_healthy_dtn"]
    abx = presets_by_name["stage0_locked_antibiotic_dtn"]
    infl = presets_by_name["stage0_locked_inflamed_dtn"]

    h_props = o2_schema["presets"]["properties"]["tissue_robin_healthy_dtn"]["allOf"][1]["properties"]
    assert healthy.k_transfer == pytest.approx(h_props["k_transfer_m_s"]["const"], rel=1e-12)
    assert healthy.vbf_outer == pytest.approx(h_props["vbf_sink_per_s"]["const"], rel=1e-12)
    assert healthy.k_out == pytest.approx(math.sqrt(o2.D_O2 * healthy.vbf_outer), rel=1e-12)

    po2_0 = float(o2.analytic_po2_profile(healthy, np.array([0.0]), 150.0)[0])
    po2_150 = float(o2.analytic_po2_profile(healthy, np.array([150.0]), 150.0)[0])
    po2_200 = float(o2.analytic_po2_profile(healthy, np.array([200.0]), 500.0)[0])
    po2_60_0 = float(o2.analytic_po2_profile(healthy, np.array([0.0]), 60.0)[0])

    assert h_props["po2_z0_mmhg"]["minimum"] <= po2_0 <= h_props["po2_z0_mmhg"]["maximum"]
    assert po2_150 <= h_props["po2_z150_mmhg"]["maximum"]
    assert po2_200 < 1.0
    assert h_props["bi_lambda"]["minimum"] <= healthy.bi_lambda <= h_props["bi_lambda"]["maximum"]
    assert abs(po2_60_0 - po2_0) < 1e-12  # 0.00% continuum reflection across 60 vs 150 um

    # Verify Domain::init exact fixed grid_dx spacing (domain.cpp:24-44)
    zc_4, _, _, _ = o2.fv_steady_state(healthy, 150.0, 4.0, face_extrapolated_robin=True)
    assert len(zc_4) == 38
    assert float(zc_4[1] - zc_4[0]) == pytest.approx(4.0, rel=1e-12)
    zc_5, po2_fv_5, _, _ = o2.fv_steady_state(healthy, 150.0, 5.0, face_extrapolated_robin=True)
    assert len(zc_5) == 30
    assert float(zc_5[1] - zc_5[0]) == pytest.approx(5.0, rel=1e-12)
    assert float(po2_fv_5[-1]) <= 1.0

    healthy_outer = o2.outer_mucus_mean_po2(healthy, 150.0, 100.0, 150.0)
    assert o2.outer_mucus_mean_po2(abx, 150.0, 100.0, 150.0) / healthy_outer >= 3.0
    assert o2.outer_mucus_mean_po2(infl, 150.0, 100.0, 150.0) / healthy_outer >= 3.0

    # Verify sweep row pairs analytic and FV outlet pO2 at the same realized height L_eff_um
    healthy_ref = o2._compute_preset_ref_metrics(healthy, healthy_outer, po2_150)
    row_150_4 = o2._evaluate_sweep_row(
        healthy, healthy_ref, 150.0, 4.0, o2.STENCIL_FACE_EXTRAP, True
    )
    assert row_150_4["L_um"] == "150.0"
    assert row_150_4["L_eff_um"] == "152.0"
    assert abs(float(row_150_4["po2_zL_fv_mmHg"]) - float(row_150_4["po2_zL_ana_mmHg"])) < 0.005
    assert float(row_150_4["po2_150_ana_mmHg"]) == pytest.approx(po2_150, abs=1e-3)


def test_interfaces_v2_markdown_hygiene():
    text = CONTRACT_MD_PATH.read_text(encoding="utf-8")
    assert "/home/sandbox" not in text
    assert "multiscale_redesign" not in text
    for i, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("|"):
            assert "$" not in line, f"LaTeX '$' delimiter found in Markdown table at line {i}"


def test_stage0_docs_self_contained_and_hygiene():
    stage0_dir = REPO_ROOT / "docs/stage0"
    blueprint = (stage0_dir / "STAGE0_PATCH_BLUEPRINT.md").read_text(encoding="utf-8")
    track_d = (stage0_dir / "TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md").read_text(encoding="utf-8")
    wave_f0 = (stage0_dir / "WAVE_F0_VERIFICATION_PROTOCOL.md").read_text(encoding="utf-8")

    for name, text in [
        ("STAGE0_PATCH_BLUEPRINT.md", blueprint),
        ("TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md", track_d),
        ("WAVE_F0_VERIFICATION_PROTOCOL.md", wave_f0),
    ]:
        assert "/home/sandbox" not in text, f"Sandbox path leak in {name}"
        assert "multiscale_redesign" not in text, f"Workbench path leak in {name}"
        assert "25/25" not in text, f"Stale hardcoded 25/25 GPU count in {name}"
        for banned in ("Pasqualini", "Shoemaker 2023", "bioRxiv", "Mailhe"):
            assert banned.lower() not in text.lower(), f"Banned citation {banned} in {name}"
        for i, line in enumerate(text.splitlines(), 1):
            if line.lstrip().startswith("|"):
                assert "$" not in line, f"LaTeX '$' delimiter in {name} table line {i}"

    # Verify all Devin audit resolutions and second-pass clarifications are locked
    assert "oxygen.luminal_dtn_auto" in blueprint
    assert "gradient_source_for_step" in blueprint
    assert "vbf_source_for_step" in blueprint
    assert "vbf_sink_for_step" in blueprint
    assert "5.0e-4" in blueprint
    assert "ros_hazard_scale = 1.0" in blueprint
    assert "prophage.ros_damage_weight" in blueprint
    assert "conc_old * std::exp(-lambda * dt)" in blueprint
    assert "virions_decayed" in blueprint
    assert "virions_adsorbed" in blueprint
    assert "infect_probs" in blueprint
    assert "MUTABLE_WITH_EXCLUSION" in blueprint
    assert "verification bridge" in blueprint.lower()
    assert "7.862e-18" in blueprint
    assert "PR-S0-5" in wave_f0
    assert "Mandatory Phase 0B Entry Gate" in wave_f0
    assert "Explicit Owner Architectural Approval" in wave_f0
    assert "checkpoint_interval = 3600.0" in wave_f0
    assert "Dockerfile.gputest" in wave_f0
    assert "100% of GPU-labelled tests" in wave_f0
    assert "couple_dilution_washout" in track_d
    assert "S1" in track_d
    assert "S4" in track_d
