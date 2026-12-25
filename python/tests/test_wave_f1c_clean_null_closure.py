"""Tests for Wave F1c clean kill-null closure analysis."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from wave_f1.evaluate_clean_kill_null_closure import evaluate_clean_kill_null_closure


def write_closure_h5(
    path: Path,
    *,
    target_counts: list[int],
    kills: list[float],
    kill_rate_colicin: float,
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        provenance = handle.create_group("run_provenance")
        config = {
            "kill_rate_colicin": kill_rate_colicin,
            "initial_strains": [
                {"type": 1, "receptor_expression": {"BtuB": 1.0}},
                {"type": 2, "receptor_expression": {"BtuB": 1.0}},
            ],
        }
        provenance.create_dataset("resolved_config", data=json.dumps(config).encode("utf-8"))
        summary = handle.create_group("summary")
        for idx, (target_count, kill_count) in enumerate(zip(target_counts, kills, strict=True)):
            step = idx * 10
            row = summary.create_group(f"step_{step:06d}")
            row.create_dataset("step", data=step)
            row.create_dataset("time", data=float(step))
            row.create_dataset("n_by_type", data=np.asarray([0, 100, target_count, 0, 0, 0, 0, 0], dtype=np.int64))
            row.create_dataset("mean_receptor_expr", data=np.ones(8, dtype=np.float64))
            events = row.create_group("events")
            events.create_dataset("cumulative_mortality_colicin", data=float(kill_count))
            events.create_dataset("cumulative_sos_inductions", data=float(idx))
    return path


def write_clean_config(config_root: Path, arm_id: str, *, kill_rate_colicin: float = 0.0) -> None:
    path = config_root / "f1c_clean_kill_null" / f"{arm_id}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "kill_rate_colicin": kill_rate_colicin,
        "initial_strains": [
            {"type": 1, "receptor_expression": {"BtuB": 1.0}},
            {"type": 2, "receptor_expression": {"BtuB": 1.0}},
        ],
    }
    path.write_text(json.dumps(payload), encoding="utf-8")


def collection_row(arm_id: str, h5_path: Path, *, treatment: str, sub_wave: str, seed: int = 20270101) -> dict[str, object]:
    row: dict[str, object] = {
        "arm_id": arm_id,
        "benchmark_id": "COL-01",
        "treatment": treatment,
        "seed": seed,
        "sub_wave": sub_wave,
        "batch_status": "SUCCEEDED",
        "termination_reason_code": 0,
        "conservation_ok": True,
        "b12_label": "1pM",
        "h5_path": str(h5_path),
    }
    if treatment == "kill_null":
        row.update(
            {
                "clean_kill_null_method": "kill_rate_colicin_zero_btub_expression_preserved",
                "paired_cole2_producer_arm_id": "producer_arm",
            }
        )
    return row


def write_closure_fixture(
    tmp_path: Path,
    *,
    null_kills: float = 0.0,
    configured_kill_rate: float = 0.0,
    resolved_kill_rate: float = 0.0,
) -> tuple[Path, Path, Path]:
    producer_h5 = write_closure_h5(
        tmp_path / "h5" / "producer.h5",
        target_counts=[0, 12, 20],
        kills=[0.0, 2.0, 5.0],
        kill_rate_colicin=0.001,
    )
    null_h5 = write_closure_h5(
        tmp_path / "h5" / "null.h5",
        target_counts=[0, 8, 10],
        kills=[0.0, null_kills / 2.0, null_kills],
        kill_rate_colicin=resolved_kill_rate,
    )
    clean_id = "f1c_col01_b12_1pM_clean_kill_null_s20270101"
    write_clean_config(tmp_path / "configs", clean_id, kill_rate_colicin=configured_kill_rate)
    f1c_collection = tmp_path / "f1c_collection.json"
    source_collection = tmp_path / "source_collection.json"
    f1c_collection.write_text(
        json.dumps({"arms": [collection_row(clean_id, null_h5, treatment="kill_null", sub_wave="F1c_clean_kill_null")]}),
        encoding="utf-8",
    )
    source_collection.write_text(
        json.dumps({"arms": [collection_row("producer_arm", producer_h5, treatment="cole2_producer", sub_wave="F1a_core_part1")]}),
        encoding="utf-8",
    )
    return f1c_collection, source_collection, tmp_path / "configs"


def test_clean_null_closure_scores_exact_common_window(tmp_path: Path) -> None:
    f1c_collection, source_collection, config_root = write_closure_fixture(tmp_path)
    result = evaluate_clean_kill_null_closure(
        f1c_collection=f1c_collection,
        source_collection=source_collection,
        config_root=config_root,
        input_root=tmp_path,
        expected_pairs=1,
        n_bootstrap=200,
        bootstrap_seed=7,
    )

    assert result["operational_passed"] is True
    assert result["contract"]["evaluated_pair_count"] == 1
    pair = result["pairs"][0]
    assert pair["common_step"] == 20
    assert pair["common_time_s"] == pytest.approx(20.0)
    assert pair["producer_target_count_common"] == pytest.approx(20.0)
    assert pair["clean_null_target_count_common"] == pytest.approx(10.0)
    assert pair["producer_minus_clean_null_log10_decades"] == pytest.approx(math.log10(2.0))
    group = result["grouped_results"]["COL-01:1pM"]
    assert group["median_log10_decades"] == pytest.approx(math.log10(2.0))
    assert group["all_clean_null_zero_kills"] is True


def test_clean_null_closure_fails_when_null_records_colicin_kills(tmp_path: Path) -> None:
    f1c_collection, source_collection, config_root = write_closure_fixture(tmp_path, null_kills=2.0)
    result = evaluate_clean_kill_null_closure(
        f1c_collection=f1c_collection,
        source_collection=source_collection,
        config_root=config_root,
        input_root=tmp_path,
        expected_pairs=1,
        n_bootstrap=200,
        bootstrap_seed=7,
    )

    assert result["operational_passed"] is False
    assert result["contract"]["all_clean_null_zero_kills"] is False
    assert result["pairs"][0]["clean_null_final_colicin_kills"] == pytest.approx(2.0)
