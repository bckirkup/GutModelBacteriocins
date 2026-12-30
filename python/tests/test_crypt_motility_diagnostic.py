from __future__ import annotations

import hashlib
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

import crypt_motility_diagnostic as diag


def test_diagnostic_scan_manifest_inventory_and_strict_configs(tmp_path: Path) -> None:
    manifest = diag.generate_scan_manifest(tmp_path)
    assert manifest["schema"] == diag.SCHEMA_VERSION
    assert manifest["total_arms"] == 1440
    assert sum(manifest["batch_counts"].values()) == 1440
    assert max(manifest["batch_counts"].values()) <= 150
    assert len(manifest["batch_counts"]) == 10
    for arm in manifest["arms"][::200]:
        raw = (tmp_path / arm["relative_config_path"]).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == arm["config_sha256"]
    cfg = json.loads((tmp_path / manifest["arms"][0]["relative_config_path"]).read_text())
    assert cfg["total_time"] == pytest.approx(diag.SIMULATION_HORIZON_H * 3600.0)
    assert cfg["hdf5.schedule.grid"] == 3120
    assert cfg["motility.enabled"] is True
    assert cfg["motility.energy_taxis_enabled"] is True
    assert cfg["motility.energy_taxis_floor"] == pytest.approx(0.1)
    assert "mucosal_retention.enabled" not in cfg


def test_diagnostic_canary_inventory(tmp_path: Path) -> None:
    manifest = diag.generate_canary_manifest(tmp_path)
    assert manifest["total_arms"] == 20
    assert manifest["batch_counts"] == {"CMD_CANARY": 20}
    seeds = {arm["metadata"]["seed"] for arm in manifest["arms"]}
    assert seeds.isdisjoint(set(diag.DIAGNOSTIC_SEEDS))


def _row(
    *,
    motility_id: str,
    c_site: float,
    theta: float,
    stratum: str,
    regime: str,
    supply: float,
    seed: int,
    k: float,
    slope: float = 0.01,
) -> dict[str, Any]:
    return {
        "stage": "diagnostic",
        "pass": True,
        "output_present": True,
        "job_status": "SUCCEEDED",
        "gate": {"pass": True},
        "metadata": {
            "motility_id": motility_id,
            "c_site": c_site,
            "theta_arrest": theta,
            "stratum": stratum,
            "regime": regime,
            "supply_mult": supply,
            "seed": seed,
        },
        "metrics": {
            "terminal_window_regression_slope_per_h": slope,
            "k_micro_per_mm2": k,
        },
    }


def _passing_combination_rows(crypt_high_scale: float = 1.0) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    motility_id = "SPD010_SURF30F10"
    c_site = 1.7e13
    theta = 0.045
    supply_factor = {0.25: 1.0, 0.5: 1.4, 4.0: 2.0}
    base = {"Crypt": 100.0, "ExposedDistal": 210.0, "ExposedProximal": 240.0}
    for stratum in diag.STRATA:
        for regime in diag.REGIMES:
            for supply in diag.SUPPLIES:
                scale = supply_factor[supply]
                if stratum == "Crypt" and supply == 4.0:
                    scale *= crypt_high_scale
                for seed in diag.DIAGNOSTIC_SEEDS:
                    rows.append(_row(
                        motility_id=motility_id,
                        c_site=c_site,
                        theta=theta,
                        stratum=stratum,
                        regime=regime,
                        supply=supply,
                        seed=seed,
                        k=base[stratum] * scale,
                    ))
    return rows


def test_diagnostic_evaluator_accepts_positive_responsive_plateau() -> None:
    verdict = diag.evaluate_diagnostic_campaign(_passing_combination_rows())
    assert verdict["overall_pass"] is True
    assert verdict["combinations_passing"] == 1
    combo = verdict["combinations"][0]
    assert combo["inv_a2_passed"] == 12
    assert all(r["pass"] for r in combo["supply_dynamic_range"])


def test_diagnostic_evaluator_rejects_tight_supply_inversion() -> None:
    verdict = diag.evaluate_diagnostic_campaign(_passing_combination_rows(crypt_high_scale=4.0))
    assert verdict["overall_pass"] is False
    combo = verdict["combinations"][0]
    assert combo["inv_a2_pass"] is False
    assert combo["dynamic_range_pass"] is True


def test_diagnostic_evaluator_fails_closed_on_missing_replicate() -> None:
    rows = _passing_combination_rows()[:-1]
    verdict = diag.evaluate_diagnostic_campaign(rows)
    assert verdict["overall_pass"] is False
    assert verdict["combinations"][0]["complete_arm_matrix"] is False
