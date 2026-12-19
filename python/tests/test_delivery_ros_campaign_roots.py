"""Campaign analyzers must follow the same ROOT overrides as their producers."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
QO2_ANALYZER = REPO / "experiments/delivery_ros/q_o2_per_gen/analyze.py"
SUPPORT_ANALYZER = REPO / "experiments/delivery_ros/regularized_support/analyze.py"
QO2_ARMS = ["Q_n2_res2"]
SUPPORT_ARMS = [
    "P_ff10_res2",
    "P_ff10_res4",
    "P_ff10_res6",
    "P_ff0_res2",
    "P_ff0_res4",
    "P_ff0_res6",
]


def _species_names() -> np.ndarray:
    names = np.zeros((2, 48), dtype=np.uint8)
    for index, label in enumerate((b"carbon", b"oxygen")):
        names[index, : len(label)] = np.frombuffer(label, dtype=np.uint8)
    return names


def _write_arm(
    root: Path,
    arm: str,
    *,
    final_n: int,
    founders: int,
    grid_dx: float,
    radius: float,
) -> None:
    arm_dir = root / arm
    arm_dir.mkdir(parents=True)
    (arm_dir / "input.json").write_text(
        json.dumps(
            {
                "grid_dx": grid_dx,
                "initial_strains": [{"count": founders}],
                "metabolism.delivery_far_field_radius": radius,
            }
        ),
        encoding="utf-8",
    )
    with h5py.File(arm_dir / "output.h5", "w") as handle:
        summary = handle.create_group("summary")
        for step, time_s, count in (("step_0", 0.0, founders), ("step_1", 60.0, final_n)):
            record = summary.create_group(step)
            record.create_dataset("n_total", data=np.array([count]))
            record.create_dataset("mean_mu_realized", data=np.array([0.1]))
            record.create_dataset(
                "mean_realized_fermentation_fraction", data=np.array([0.2])
            )
            flux = record.create_group("nutrient_flux")
            flux.create_dataset("species_names", data=_species_names())
            flux.create_dataset("interval_end_time", data=np.array([time_s]))
            flux.create_dataset("agent_uptake_cumulative", data=np.array([1.0, 2.0]))
            flux.create_dataset("maintenance_cumulative", data=np.array([0.0, 0.5]))
            flux.create_dataset("uptake_demand_cumulative", data=np.array([1.0, 2.0]))
            flux.create_dataset(
                "delivery_rationing_factor_cumulative", data=np.array([1.0, 1.0])
            )
            flux.create_dataset(
                "delivery_infeasible_cumulative", data=np.array([0.0, 0.0])
            )
            flux.create_dataset(
                "reaction_clip_cumulative", data=np.array([0.0, 0.0])
            )
            flux.create_dataset(
                "maintenance_shortfall_cumulative", data=np.array([0.0, 0.0])
            )
            events = record.create_group("events")
            events.create_dataset("cumulative_divisions", data=np.array([3]))
            events.create_dataset("cumulative_mortality_lysis", data=np.array([0]))
            events.create_dataset("cumulative_outflow_boundary", data=np.array([0]))
        provenance = handle.create_group("run_provenance")
        provenance.create_dataset("termination_cause", data=np.bytes_("horizon"))


def _run_analyzer(script: Path, env_name: str, root: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env[env_name] = str(root)
    return subprocess.run(
        [sys.executable, str(script)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
        cwd=REPO,
    )


def test_qo2_analyzer_reads_and_writes_override_root(tmp_path: Path) -> None:
    default_root = tmp_path / "default"
    override_root = tmp_path / "override"
    _write_arm(
        default_root,
        "Q_n2_res2",
        final_n=11,
        founders=2,
        grid_dx=2e-6,
        radius=0.0,
    )
    _write_arm(
        override_root,
        "Q_n2_res2",
        final_n=29,
        founders=2,
        grid_dx=2e-6,
        radius=0.0,
    )
    (default_root / "metrics.json").write_text('[{"arm": "stale"}]\n', encoding="utf-8")

    result = _run_analyzer(QO2_ANALYZER, "GUTIBM_QO2_ROOT", override_root)
    assert result.returncode == 0, result.stderr
    override_metrics = json.loads((override_root / "metrics.json").read_text(encoding="utf-8"))
    default_metrics = json.loads((default_root / "metrics.json").read_text(encoding="utf-8"))
    assert [row["arm"] for row in override_metrics] == QO2_ARMS
    assert override_metrics[0]["final_N"] == pytest.approx(29.0)
    assert default_metrics == [{"arm": "stale"}]


def test_regularized_support_analyzer_reads_and_writes_override_root(
    tmp_path: Path,
) -> None:
    default_root = tmp_path / "default"
    override_root = tmp_path / "override"
    for arm in SUPPORT_ARMS:
        radius = 10e-6 if "ff10" in arm else 0.0
        _write_arm(
            default_root,
            arm,
            final_n=7,
            founders=4,
            grid_dx=2e-6,
            radius=radius,
        )
        _write_arm(
            override_root,
            arm,
            final_n=19,
            founders=4,
            grid_dx=4e-6,
            radius=radius,
        )
    (default_root / "metrics.json").write_text('[{"arm": "stale"}]\n', encoding="utf-8")

    result = _run_analyzer(
        SUPPORT_ANALYZER, "GUTIBM_REGULARIZED_SUPPORT_ROOT", override_root
    )
    assert result.returncode == 0, result.stderr
    override_metrics = json.loads(
        (override_root / "metrics.json").read_text(encoding="utf-8")
    )
    default_metrics = json.loads((default_root / "metrics.json").read_text(encoding="utf-8"))
    assert [row["arm"] for row in override_metrics] == SUPPORT_ARMS
    assert {row["final_N"] for row in override_metrics} == {19}
    assert default_metrics == [{"arm": "stale"}]
