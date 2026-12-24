"""Deterministic offline regression test against the signed PR #613 Wave F0 JSON."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f0.evaluators import (
    evaluate_f0_3_signed_diagnostics,
    evaluate_f0_6_signed_diagnostics,
)
from wave_f0.reevaluate_signed_readout import reevaluate_signed_wave_f0_readout

DIAGNOSTICS_PATH = REPO_ROOT / "experiments" / "wave_f0" / "wave_f0_failure_diagnostics.json"


def _diagnostics() -> dict:
    return json.loads(DIAGNOSTICS_PATH.read_text(encoding="utf-8"))


def test_signed_pr613_f0_3_regime_lock_and_carbon_convergence() -> None:
    result = evaluate_f0_3_signed_diagnostics(_diagnostics())

    assert result["passed"] is True
    assert result["failures"] == []
    assert result["locked_bio_dt_s"]["low_D"] == pytest.approx(60.0)
    assert result["locked_bio_dt_s"]["high_D"] == pytest.approx(15.0)
    assert result["bio_dt_lock"]["selection_status"] == "locked_from_signed_27of27_wave_f0"
    assert result["bio_dt_lock"]["active_selection"] == "regime_stratified"
    assert result["max_carbon_delivered_abs_drift"] == pytest.approx(0.0074697089939856146)
    assert result["max_carbon_delivered_abs_drift"] <= 0.0075
    assert result["noncarbon_min_funding_scale"] == pytest.approx(1.0)

    high_d = result["bio_dt_lock"]["regime_stratified"]["high_D"]["paired_kill_convergence"]
    assert high_d["15"]["pooled_mean_rel_drift"] == pytest.approx(-0.014935169872905782)
    assert high_d["15"]["paired_ttest_p"] == pytest.approx(0.8398996446085634)
    assert high_d["15"]["admissible"] is True
    assert high_d["60"]["pooled_mean_rel_drift"] == pytest.approx(-0.11617182779222418)
    assert high_d["60"]["paired_ttest_p"] == pytest.approx(0.0299356742211872)
    assert high_d["60"]["admissible"] is False


def test_signed_pr613_f0_3_rejects_duplicated_incomplete_seed_matrix() -> None:
    payload = _diagnostics()
    arms = list(payload["f0_3_enriched_diagnostics"]["arms"])
    arms[0] = dict(arms[1])
    payload["f0_3_enriched_diagnostics"]["arms"] = arms

    result = evaluate_f0_3_signed_diagnostics(payload)

    assert result["passed"] is False
    assert any("duplicate F0-3 arm cell" in f for f in result["failures"])
    assert any("missing paired seeds" in f or "distinct paired seeds" in f for f in result["failures"])


def test_signed_pr613_f0_3_fails_closed_when_interval_funding_is_unprovable() -> None:
    payload = _diagnostics()
    rationing = payload["f0_3_enriched_diagnostics"]["arms"][0]["rationing_0_72h"]
    rationing["max_non_carbon_delivery_reduction_cumulative"] = 1.0e-12
    rationing["max_non_carbon_uptake_demand_cumulative"] = 1.0e-10
    rationing["max_non_carbon_rationed_fraction"] = 0.01

    result = evaluate_f0_3_signed_diagnostics(payload)

    assert result["passed"] is False
    assert any("cannot prove the worst reporting-interval funding scale" in f for f in result["failures"])


def test_signed_pr613_f0_6_exact_poisson_and_attenuation() -> None:
    result = evaluate_f0_6_signed_diagnostics(_diagnostics())

    assert result["passed"] is True
    assert result["failures"] == []
    assert result["pooled_attenuation"] == pytest.approx(0.9999974948929232)
    assert result["pooled_attenuation"] >= 0.999
    pooled_p = {
        (row["dose"], row["condition"]): row["p_value"]
        for row in result["poisson_tests"]["pooled"]
    }
    assert pooled_p[("1pM", "prophage")] == pytest.approx(0.37999107402115384)
    assert pooled_p[("1pM", "sos")] == pytest.approx(0.9807503433553567)
    assert pooled_p[("1uM", "prophage")] == pytest.approx(1.0)
    assert pooled_p[("1uM", "sos")] == pytest.approx(0.11818707008569265)
    assert all(value >= 0.01 for value in pooled_p.values())


def test_signed_pr613_non_f0_2_offline_readout_is_five_of_five_pass() -> None:
    report = reevaluate_signed_wave_f0_readout()

    assert report["passed"] is True
    assert report["non_f0_2_pass_count"] == 5
    assert report["non_f0_2_expected_count"] == 5
    assert set(report["gates"]) == {"F0-1", "F0-3", "F0-4", "F0-5", "F0-6"}
    assert all(row["passed"] is True for row in report["gates"].values())
