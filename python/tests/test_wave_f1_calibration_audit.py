"""Tests for offline Wave F1 T_unit_patch calibration audit helpers."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f1.calibration_audit import (
    audit_arm,
    classify_unusable_reason,
    stratify_unusable,
)


def test_classify_unusable_reason_zero_kills() -> None:
    failure = (
        "invalid kill-rate window: dt_h=72, mean_sens=0.7087, "
        "delta_kills=0, f_prod=0.9996"
    )

    assert classify_unusable_reason([failure]) == "zero_delta_colicin_kills"
    assert classify_unusable_reason([]) == ""


def test_stratify_unusable_groups_requested_key() -> None:
    rows = [
        {
            "arm_id": "b",
            "benchmark_id": "COL-01",
            "b12_label": "1uM",
            "unusable_reason": "zero_delta_colicin_kills",
            "usable": False,
        },
        {
            "arm_id": "a",
            "benchmark_id": "COL-01",
            "b12_label": "1uM",
            "unusable_reason": "zero_delta_colicin_kills",
            "usable": False,
        },
        {
            "arm_id": "ok",
            "benchmark_id": "COL-01",
            "b12_label": "1pM",
            "unusable_reason": "",
            "usable": True,
        },
    ]

    grouped = stratify_unusable(rows)

    assert grouped == [
        {
            "benchmark_id": "COL-01",
            "b12_label": "1uM",
            "unusable_reason": "zero_delta_colicin_kills",
            "count": 2,
            "arm_ids": ["a", "b"],
        }
    ]


def test_audit_arm_detects_col01_orientation_and_strict_post_pulse_window(
    tmp_path: Path,
) -> None:
    path = tmp_path / "synthetic_col01.h5"
    times = [0.0, 28800.0, 29100.0, 57600.0]
    counts = [
        [0, 1950, 0, 0, 0, 0, 0, 0],
        [0, 2000, 0, 0, 0, 0, 0, 0],
        [0, 2000, 10, 0, 0, 0, 0, 0],
        [0, 1900, 20, 0, 0, 0, 0, 0],
    ]
    kills = [0.0, 0.0, 0.0, 30.0]
    config = {
        "bio_dt": 15,
        "immigration.enabled": True,
        "immigration.schedule": "pulse",
        "immigration.step": 1920,
        "immigration.strain_index": 1,
        "immigration.count": 10,
        "initial_strains": [
            {"type": 1, "count": 1950, "plasmids": [], "receptor_expression": {}},
            {"type": 2, "count": 0, "plasmids": ["ColE2"], "receptor_expression": {}},
        ],
    }
    with h5py.File(path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("resolved_config", data=json.dumps(config))
        summary = handle.create_group("summary")
        for idx, (time_s, n_by_type, total_kills) in enumerate(
            zip(times, counts, kills, strict=True)
        ):
            grp = summary.create_group(f"step_{idx * 20:06d}")
            grp.create_dataset("time", data=time_s)
            grp.create_dataset("n_by_type", data=np.asarray(n_by_type))
            events = grp.create_group("events")
            events.create_dataset("cumulative_mortality_colicin", data=total_kills)

    entry = {
        "arm_id": "synthetic_col01",
        "benchmark_id": "COL-01",
        "b12_label": "1pM",
        "treatment": "cole2_producer",
        "h5_path": str(path),
        "b12_conc_mol_m3": 1e-9,
    }
    result = audit_arm(
        entry,
        {"failures": [], "k_obs_per_h": None, "producer_fraction": None},
        t_unit_for_prediction=1e-7,
        trusted_root=tmp_path,
    )

    assert result["refit_producer_type_id"] == 1
    assert result["refit_sensitive_type_id"] == 2
    assert result["actual_producer_type_id"] == 2
    assert result["actual_sensitive_type_id"] == 1
    assert result["refit_orientation_matches_config"] is False
    assert result["refit_window_start_h"] == 0.0
    assert result["corrected_window_start_h"] == pytest.approx(29100.0 / 3600.0)
    assert result["time_at_pulse_summary_s"] == 28800.0
    assert result["n_by_type_at_pulse_summary"][2] == 0
    assert result["time_first_post_pulse_summary_s"] == 29100.0
    assert result["n_by_type_first_post_pulse_summary"][2] == 10
    assert result["corrected_mean_producer_count"] == pytest.approx(15.0)
    assert result["corrected_mean_sensitive_count"] == pytest.approx(1950.0)
    expected_k = 30.0 / ((57600.0 - 29100.0) / 3600.0 * 1950.0)
    assert result["corrected_k_obs_per_h"] == pytest.approx(expected_k)
