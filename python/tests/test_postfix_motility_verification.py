from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCAL_VERIF_DIR = REPO_ROOT / "experiments" / "wave_f2" / "local_verification"
for path in (str(REPO_ROOT), str(REPO_ROOT / "experiments"), str(REPO_ROOT / "python"), str(LOCAL_VERIF_DIR)):
    if path not in sys.path:
        sys.path.insert(0, path)

import postfix_motility_verification as postfix
import run_successor_verification as succ


def test_postfix_l1_manifest_inventory_and_hashes(tmp_path: Path) -> None:
    manifest = postfix.generate_l1_manifest(tmp_path)
    assert manifest["schema"] == postfix.POSTFIX_SCHEMA_VERSION
    assert manifest["total_arms"] == 720
    assert manifest["batch_counts"] == {
        "PF_L1_B1": 144,
        "PF_L1_B2": 144,
        "PF_L1_B3": 144,
        "PF_L1_B4": 144,
        "PF_L1_B5": 144,
    }
    assert manifest["postfix_spec"]["matched_seeds"] == list(postfix.L1_SEEDS)
    for arm in manifest["arms"]:
        raw = (tmp_path / arm["relative_config_path"]).read_bytes()
        import hashlib

        assert hashlib.sha256(raw).hexdigest() == arm["config_sha256"]
    cfg = json.loads((tmp_path / manifest["arms"][0]["relative_config_path"]).read_text())
    assert cfg["total_time"] == pytest.approx(96.0 * 3600.0)
    assert cfg["hdf5.schedule.grid"] == 5760
    assert "mucosal_retention.enabled" not in cfg
    assert "carbon_z_diagnostic" not in cfg


def test_postfix_canary_manifest_inventory(tmp_path: Path) -> None:
    manifest = postfix.generate_canary_manifest(tmp_path)
    assert manifest["total_arms"] == 20
    assert manifest["batch_counts"] == {"PF_CANARY": 20}
    cfg = json.loads((tmp_path / manifest["arms"][0]["relative_config_path"]).read_text())
    assert cfg["total_time"] == pytest.approx(96.0 * 3600.0)
    assert "carbon_z_diagnostic" not in cfg


def test_postfix_confirmation_manifest_inventory(tmp_path: Path) -> None:
    manifest = postfix.generate_confirmation_manifest(
        tmp_path,
        c_site=1.0e13,
        theta_arrest=0.03,
        evaluation_horizon_h=48.0,
    )
    assert manifest["total_arms"] == 652
    assert manifest["batch_counts"] == {
        "PF_C_B1": 150,
        "PF_C_B2": 150,
        "PF_C_B3": 150,
        "PF_C_B4": 150,
        "PF_C_B5": 52,
    }
    layer1 = next(a for a in manifest["arms"] if a["kind"] == "layer1")
    cfg = json.loads((tmp_path / layer1["relative_config_path"]).read_text())
    assert cfg["total_time"] == pytest.approx(52.0 * 3600.0)
    assert cfg["hdf5.schedule.grid"] == 3120
    f2b = next(a for a in manifest["arms"] if a["kind"] == "f2b")
    assert f2b["metadata"]["simulation_horizon_h"] == pytest.approx(52.0)


def _scan_row(pair: tuple[float, float], stratum: str, regime: str, supply: float, seed: int, slope: float, k: float) -> dict[str, Any]:
    windows = {
        f"{h:g}": {
            "terminal_window_regression_slope_per_h": slope,
            "k_micro_per_mm2": k,
        }
        for h in postfix.HORIZON_CANDIDATES_H
    }
    return {
        "stage": "L1",
        "pass": True,
        "output_present": True,
        "job_status": "SUCCEEDED",
        "gate": {"pass": True},
        "metadata": {
            "c_site": pair[0],
            "theta_arrest": pair[1],
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "seed": seed,
        },
        "metrics": {
            "terminal_window_regression_slope_per_h": slope,
            "k_micro_per_mm2": k,
            "horizon_window_metrics": windows,
        },
    }


def test_postfix_canary_evaluator_requires_all_twenty_hard_passes() -> None:
    rows = [
        {
            "stage": "canary",
            "pass": True,
            "metadata": {"seed": seed},
            "metrics": {"terminal_window_regression_slope_per_h": 0.01},
        }
        for seed in postfix.CANARY_SEEDS
    ]
    assert postfix.evaluate_canary(rows)["pass"] is True
    rows[-1]["pass"] = False
    assert postfix.evaluate_canary(rows)["pass"] is False


def test_postfix_l1_pair_selection_and_horizon_rule() -> None:
    rows: list[dict[str, Any]] = []
    pairs = [(c, t) for c in succ.DEFAULT_C_SITE_GRID for t in succ.DEFAULT_THETA_ARREST_GRID]
    for pair_index, pair in enumerate(pairs):
        passing = pair_index < 4
        for stratum in succ.L1_STRATA:
            for regime in succ.L1_REGIMES:
                for supply in succ.L1_SUPPLIES:
                    for seed in postfix.L1_SEEDS:
                        slope = 0.01 if passing else 0.20
                        crypt_k = 100.0 if stratum == "Crypt" else 150.0
                        rows.append(_scan_row(pair, stratum, regime, supply, seed, slope, crypt_k))
    verdict = postfix.evaluate_scan_campaign(rows)
    assert verdict["stages"]["L1"]["pass"] is True
    assert verdict["stages"]["L1"]["passing_pair_count"] == 4
    assert verdict["stages"]["L1"]["selected_pair"] == {
        "c_site": 1.0e13,
        "theta_arrest": 0.03,
        "adjacent_passing_neighbors": 2,
    }
    assert verdict["stages"]["horizon"]["selected_evaluation_horizon_h"] == pytest.approx(24.0)
    assert verdict["overall_pass"] is True


def test_postfix_l1_scan_fails_closed_when_a_pair_is_missing() -> None:
    rows: list[dict[str, Any]] = []
    pairs = [(c, t) for c in succ.DEFAULT_C_SITE_GRID for t in succ.DEFAULT_THETA_ARREST_GRID][:3]
    for pair in pairs:
        for stratum in succ.L1_STRATA:
            for regime in succ.L1_REGIMES:
                for supply in succ.L1_SUPPLIES:
                    for seed in postfix.L1_SEEDS:
                        crypt_k = 100.0 if stratum == "Crypt" else 150.0
                        rows.append(_scan_row(pair, stratum, regime, supply, seed, 0.01, crypt_k))
    verdict = postfix.evaluate_scan_campaign(rows)
    assert verdict["stages"]["L1"]["scan_complete"] is False
    assert verdict["stages"]["L1"]["passing_pair_count"] == 3
    assert verdict["stages"]["L1"]["pass"] is False
    assert verdict["overall_pass"] is False


def test_postfix_l1_scan_fails_closed_when_an_output_is_missing() -> None:
    rows: list[dict[str, Any]] = []
    pairs = [(c, t) for c in succ.DEFAULT_C_SITE_GRID for t in succ.DEFAULT_THETA_ARREST_GRID]
    for pair_index, pair in enumerate(pairs):
        passing = pair_index < 4
        for stratum in succ.L1_STRATA:
            for regime in succ.L1_REGIMES:
                for supply in succ.L1_SUPPLIES:
                    for seed in postfix.L1_SEEDS:
                        slope = 0.01 if passing else 0.20
                        crypt_k = 100.0 if stratum == "Crypt" else 150.0
                        rows.append(_scan_row(pair, stratum, regime, supply, seed, slope, crypt_k))
    rows[-1]["output_present"] = False
    rows[-1]["pass"] = False
    rows[-1]["gate"] = {"pass": False}
    verdict = postfix.evaluate_scan_campaign(rows)
    assert verdict["stages"]["L1"]["scan_complete"] is False
    assert verdict["stages"]["L1"]["passing_pair_count"] == 4
    assert verdict["stages"]["L1"]["pass"] is False
    assert verdict["overall_pass"] is False


def test_postfix_horizon_rule_rejects_later_instability() -> None:
    rows: list[dict[str, Any]] = []
    pair = (1.0e13, 0.03)
    for stratum in succ.L1_STRATA:
        for regime in succ.L1_REGIMES:
            for supply in succ.L1_SUPPLIES:
                for seed in postfix.L1_SEEDS:
                    row = _scan_row(pair, stratum, regime, supply, seed, 0.01, 100.0)
                    row["metrics"]["horizon_window_metrics"]["92"]["terminal_window_regression_slope_per_h"] = 0.2
                    rows.append(row)
    horizon = postfix.evaluate_horizon_windows(rows, {"c_site": pair[0], "theta_arrest": pair[1]})
    assert horizon["selected_evaluation_horizon_h"] is None
    assert horizon["pass"] is False


def test_postfix_l2_multiseed_inv_a2_requires_positive_lower_ci() -> None:
    rows: list[dict[str, Any]] = []
    for stratum in succ.ALL_STRATA:
        for regime in succ.ALL_REGIMES:
            for supply in succ.PRIMARY_SUPPLIES:
                for seed in postfix.CONFIRMATION_SEEDS:
                    k = 100.0 if stratum == "Crypt" else 150.0
                    rows.append({
                        "stage": "L2",
                        "pass": True,
                        "metadata": {
                            "subset": "primary_knots",
                            "stratum": stratum,
                            "regime": regime,
                            "supply_mult": supply,
                            "seed": seed,
                        },
                        "metrics": {
                            "terminal_window_regression_slope_per_h": 0.01,
                            "k_micro_per_mm2": k,
                        },
                    })
    for supply in succ.MIDPOINT_SUPPLIES:
        rows.append({
            "stage": "L2",
            "pass": True,
            "metadata": {
                "subset": "midpoints",
                "stratum": "ExposedProximal",
                "regime": "tissue_robin_healthy_dtn",
                "supply_mult": supply,
                "seed": succ.L2_SEED,
            },
            "metrics": {"terminal_window_regression_slope_per_h": 0.01, "k_micro_per_mm2": 120.0 + supply},
        })
    verdict = postfix.evaluate_l2_confirmation(rows)
    assert verdict["inv_a2_total"] == 40
    assert verdict["inv_a2_passed"] == 40
    assert len(verdict["replicate_sizing_by_cell"]) == 60

    for row in rows:
        meta = row.get("metadata") or {}
        if meta.get("subset") == "primary_knots" and meta.get("stratum") == "ExposedProximal":
            row["metrics"]["k_micro_per_mm2"] = 90.0
    bad = postfix.evaluate_l2_confirmation(rows)
    assert bad["inv_a2_passed"] == 20
    assert bad["pass"] is False
