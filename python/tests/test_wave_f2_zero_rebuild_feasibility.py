"""Unit tests for the F2a zero-rebuild feasibility diagnostic harness."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.wave_f2.diagnostics.f2a_zero_rebuild_feasibility.analyze_f2a_zero_rebuild_feasibility import (
    classify_row,
)
from experiments.wave_f2.diagnostics.f2a_zero_rebuild_feasibility.run_f2a_zero_rebuild_feasibility import (
    REGIMES,
    build_screen_cells,
    load_arms_by_seed,
    make_cell,
)


def test_screen_matrix_covers_mandatory_cells_without_touching_production_configs():
    cells = build_screen_cells(load_arms_by_seed(REGIMES))

    assert len(cells) == 144
    assert {cell["supply_mult"] for cell in cells} == {0.25, 1.0, 4.0}
    assert {cell["oxygen_regime"] for cell in cells} == {"anoxic", "tissue_robin_healthy_dtn"}
    assert {cell["stratum"] for cell in cells} == {"Crypt", "ExposedProximal", "ExposedDistal"}


def test_mandatory_baseline_is_stratum_and_regime_specific():
    by_key = load_arms_by_seed(REGIMES)
    exposed = make_cell(
        by_key,
        candidate_id="M0_mandatory_only",
        stratum="ExposedProximal",
        regime_name="anoxic",
        supply_mult=1.0,
        seed=20262001,
    )["config"]
    crypt = make_cell(
        by_key,
        candidate_id="M0_mandatory_only",
        stratum="Crypt",
        regime_name="anoxic",
        supply_mult=1.0,
        seed=20262001,
    )["config"]

    assert exposed["carbon_z_gradient"] is False
    assert "carbon_z_gradient" not in crypt
    assert exposed["oxygen.enabled"] is True
    assert exposed["oxygen.epithelial_conc"] == pytest.approx(0.0)
    assert exposed["oxygen.metabolic_switch_enabled"] is True


def test_luminal_immigration_probe_uses_top_decile_continuous_single_cell_events():
    cell = make_cell(
        load_arms_by_seed(REGIMES),
        candidate_id="M0_mandatory_only",
        stratum="Crypt",
        regime_name="anoxic",
        supply_mult=0.25,
        seed=20262001,
        immigration_rate=1.0 / 3600.0,
    )["config"]

    z_hi = float(cell["domain_z"])
    assert cell["immigration.enabled"] is True
    assert cell["immigration.count"] == 1
    assert cell["immigration.placement"] == "z_slab"
    assert cell["immigration.z_min"] == pytest.approx(0.9 * z_hi)
    assert cell["immigration.z_max"] == pytest.approx(z_hi)
    assert cell["immigration.schedule"] == "continuous"
    assert cell["immigration.rate"] == pytest.approx(1.0 / 3600.0)


def test_classify_row_distinguishes_sparse_stationary_pass_from_population_stop():
    passing = classify_row(
        {
            "candidate_validity": "valid_candidate",
            "termination_cause": "horizon_reached",
            "stationary_positive": True,
            "final_n": 25,
            "k_micro_per_mm2": 300.0,
        }
    )
    stopped = classify_row(
        {
            "candidate_validity": "valid_candidate",
            "termination_cause": "population_stop",
            "stationary_positive": False,
            "final_n": 1,
        }
    )

    assert passing["cell_pass"] is True
    assert passing["failure_mode"] == "pass"
    assert stopped["cell_pass"] is False
    assert stopped["failure_mode"] == "population_stop"
