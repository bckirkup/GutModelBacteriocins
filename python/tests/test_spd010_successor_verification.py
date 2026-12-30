from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
for path in (
    REPO_ROOT / "experiments" / "wave_f2" / "local_verification",
    REPO_ROOT / "experiments",
    REPO_ROOT / "python",
):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import exact_state_regression as exact
import spd010_successor_verification as spd
from wave_f2.configs import build_f2a_sub_wave_configs


def test_l1_manifest_shape_and_spd010_motility(tmp_path: Path) -> None:
    manifest = spd.generate_l1_manifest(tmp_path)
    assert manifest["total_arms"] == 720
    assert manifest["batch_counts"] == {
        "SPD_L1_B1": 144,
        "SPD_L1_B2": 144,
        "SPD_L1_B3": 144,
        "SPD_L1_B4": 144,
        "SPD_L1_B5": 144,
    }
    entry = manifest["arms"][0]
    cfg_path = tmp_path / entry["relative_config_path"]
    import json

    cfg = json.loads(cfg_path.read_text())
    assert cfg["motility.swim_speed"] == pytest.approx(0.776e-6)
    assert cfg["motility.surface_sensing_enabled"] is False
    assert cfg["mucosal_adhesion.site_density_per_m3"] in spd.C_SITE_GRID
    assert cfg["space_limited_growth.arrest_areal_fraction"] in spd.THETA_ARREST_GRID


def test_confirmation_manifest_has_ten_midpoint_seeds_and_f2b_motility(tmp_path: Path) -> None:
    manifest = spd.generate_confirmation_manifest(
        tmp_path,
        c_site=spd.CENTER_C_SITE,
        theta_arrest=spd.CENTER_THETA_ARREST,
        evaluation_horizon_h=92.0,
    )
    assert manifest["total_arms"] == 688
    midpoint = [a for a in manifest["arms"] if a["metadata"].get("subset") == "midpoints"]
    assert len(midpoint) == 40
    assert len({a["metadata"]["seed"] for a in midpoint}) == 10
    f2b = next(a for a in manifest["arms"] if a["kind"] == "f2b")
    import json

    cfg = json.loads((tmp_path / f2b["relative_config_path"]).read_text())
    assert cfg["motility.swim_speed"] == pytest.approx(0.776e-6)
    assert cfg["motility.surface_sensing_enabled"] is False
    dead = next(a for a in manifest["arms"] if a["kind"] == "f2c_dead_key_rejection")
    dead_cfg = json.loads((tmp_path / dead["relative_config_path"]).read_text())
    assert dead_cfg["motility.swim_speed"] == pytest.approx(0.776e-6)
    assert "motility" in dead["metadata"]["required_stderr_tokens"]
    provenance = json.loads((tmp_path / "reference_patch_table_v2.json").read_text())["provenance"]
    assert provenance["motility_swim_speed_m_per_s"] == pytest.approx(0.776e-6)
    assert provenance["motility_surface_sensing_enabled"] is False


def test_wave_f2a_flattened_config_carries_spd010_provenance() -> None:
    arms = build_f2a_sub_wave_configs("F2a_knots_anoxic")
    assert len(arms) == 150
    cfg = arms[0].config
    assert cfg["motility.swim_speed"] == pytest.approx(0.776e-6)
    assert cfg["motility.surface_sensing_enabled"] is False
    metadata = cfg["_wave_f2_metadata"]
    assert metadata["motility_swim_speed_m_per_s"] == pytest.approx(0.776e-6)
    assert metadata["motility_surface_sensing_enabled"] is False
    assert metadata["c_site"] == pytest.approx(1.7e13)
    assert metadata["theta_arrest"] == pytest.approx(0.045)


def test_exact_state_plain_f2a_fixture_excludes_campaign_motility() -> None:
    cfg = exact.fixture_f2a()
    assert not any(key.startswith("motility.") for key in cfg)
    assert "mucosal_adhesion.enabled" not in cfg
    assert "space_limited_growth.enabled" not in cfg


def test_crypt_capacity_gate_is_hard() -> None:
    metrics = {
        "termination_cause": "horizon_reached",
        "final_n": 100.0,
        "k_micro_cells": 100.0,
        "k_micro_per_mm2": 1000.0,
        "finite_nonnegative_rates": True,
        "cumulative_immigrations": 0,
        "halt_reason_code": 0,
        "species_table_present": True,
        "oxygen_grid_present": True,
        "terminal_o2_negative_cells": 0,
        "o2_delivery_infeasible_cumulative": 0.0,
        "strict_zero_clip_violation": False,
        "max_clip_to_flux_ratio": 0.0,
        "n_in_crypt_max": 51.0,
    }
    gate = spd.evaluate_spd010_layer1_arm(metrics, require_oxygen=True)
    assert not gate["pass"]
    assert "crypt_carrying_capacity_exceeded" in gate["failure_reasons"]


def _scan_row(
    c_site: float,
    theta: float,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
) -> dict:
    exposed = stratum == "ExposedDistal"
    k_micro = (2000.0 if exposed else 1000.0) * (2.0 if supply == 4.0 else 1.0)
    windows = {}
    for horizon in spd.HORIZON_CANDIDATES_H:
        slope = 0.02 if horizon == 48.0 else 0.0
        windows[f"{horizon:g}"] = {
            "terminal_window_regression_slope_per_h": slope,
            "k_micro_per_mm2": k_micro,
        }
    return {
        "stage": "L1",
        "pass": True,
        "output_present": True,
        "job_status": "SUCCEEDED",
        "gate": {"pass": True, "failure_reasons": []},
        "metadata": {
            "c_site": c_site,
            "theta_arrest": theta,
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "seed": seed,
        },
        "metrics": {
            "terminal_window_regression_slope_per_h": 0.0,
            "k_micro_per_mm2": k_micro,
            "horizon_window_metrics": windows,
        },
    }


def test_scan_evaluator_selects_center_and_zero_compatible_horizon() -> None:
    rows = [
        _scan_row(c_site, theta, stratum, regime, supply, seed)
        for c_site in spd.C_SITE_GRID
        for theta in spd.THETA_ARREST_GRID
        for stratum in ("Crypt", "ExposedDistal")
        for regime in ("anoxic", "tissue_robin_healthy_dtn")
        for supply in (0.25, 4.0)
        for seed in spd.L1_SEEDS
    ]
    verdict = spd.evaluate_scan_campaign(rows)
    assert verdict["overall_pass"] is True
    assert verdict["stages"]["L1"]["selected_pair"] == {
        "c_site": 1.7e13,
        "theta_arrest": 0.045,
        "adjacent_passing_neighbors": 4,
    }
    horizon = verdict["stages"]["horizon"]
    assert horizon["selected_evaluation_horizon_h"] == pytest.approx(60.0)
    assert horizon["windows"][0]["all_cells_pass"] is False
    assert horizon["windows"][1]["all_cells_pass"] is True


def test_l2_midpoint_missing_measurements_returns_failure_verdict() -> None:
    rows = []
    for supply in (0.375, 0.75, 1.5, 3.0):
        for seed in spd.CONFIRMATION_SEEDS:
            measured = supply != 0.75
            rows.append({
                "stage": "L2",
                "pass": measured,
                "metadata": {
                    "subset": "midpoints",
                    "stratum": "ExposedProximal",
                    "regime": "tissue_robin_healthy_dtn",
                    "supply_mult": supply,
                    "seed": seed,
                },
                "metrics": {
                    "terminal_window_regression_slope_per_h": 0.0,
                    "k_micro_per_mm2": 1000.0 if measured else None,
                },
            })
    verdict = spd.evaluate_l2_confirmation(rows)
    assert verdict["pass"] is False
    assert verdict["monotone_bracketing"] is False
    missing = next(r for r in verdict["midpoint_cells"] if r["supply_mult"] == pytest.approx(0.75))
    assert missing["k_micro_stats"]["mean"] is None
