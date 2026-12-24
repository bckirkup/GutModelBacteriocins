"""Dry-run and unit test suite for the Wave F0 Stage-0 verification harness (PR-S0-5).

Validates config generators, forced-SIGTERM restart driver, fail-closed gate
evaluators (F0-1..F0-6), ECR archival/mutability guards, Dockerfile provenance,
and return-bundle / SHA-256 manifest generation using synthetic HDF5 artifacts
and mocks (zero AWS execution).
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from wave_f0 import WAVE_F0_GATES
from wave_f0.configs import (
    B12_1PM_MOL_M3,
    B12_1UM_MOL_M3,
    VIVO_REANCHORED_CARBON_TRANSFER_M_S,
    build_all_wave_f0_configs,
    build_f0_1_timing_configs,
    build_f0_2_sigterm_configs,
    build_f0_3_track_d_convergence_configs,
    build_f0_4_track_d_smoke_configs,
    build_f0_5_conservation_configs,
    build_f0_6_btub_shielding_configs,
    write_wave_f0_configs,
)
from wave_f0.evaluators import (
    PO2_MMHG_PER_MOL_M3,
    discover_gpu_labelled_tests,
    evaluate_f0_1,
    evaluate_f0_2,
    evaluate_f0_3,
    evaluate_f0_4,
    evaluate_f0_5,
    evaluate_f0_6,
)
from wave_f0.orchestrate import main as orchestrate_main
from wave_f0.return_bundle import (
    ProvenanceEvidence,
    build_wave_f0_return_bundle,
    run_ecr_guard_dry_run_checks,
    verify_ecr_mutability_readout,
    verify_paired_image_provenance,
)
from wave_f0.run_f0_2_sigterm_parity import (
    build_phase1_config,
    build_resume_config,
    compare_f0_2_parity,
    discover_latest_checkpoint,
    wait_for_checkpoint_and_sigterm,
)
from wave_f0.run_f0_2_sigterm_parity import main as sigterm_main

SPECIES_LIST = [
    b"carbon",
    b"iron",
    b"b12",
    b"bacteriocin_BtuB",
    b"bacteriocin_FepA",
    b"bacteriocin_CirA",
    b"bacteriocin_FhuA",
    b"acetate",
    b"ethanolamine",
    b"siderophore",
    b"ferric_enterobactin",
]


def _write_clean_flux(
    grp: h5py.Group,
    *,
    clips: list[float] | None = None,
    rationing: float = 1.0,
    include_funding: bool = True,
) -> None:
    nf = grp.create_group("nutrient_flux")
    n = len(SPECIES_LIST)
    nf.create_dataset("species_names", data=np.array(SPECIES_LIST))
    nf.create_dataset("reaction_clip_cumulative", data=np.array(clips or [0.0] * n, dtype=np.float64))
    nf.create_dataset("boundary_cumulative", data=np.full(n, 1.0e-6, dtype=np.float64))
    nf.create_dataset("gradient_source_cumulative", data=np.zeros(n, dtype=np.float64))
    nf.create_dataset("agent_uptake_cumulative", data=np.full(n, 5.0e-7, dtype=np.float64))
    nf.create_dataset("uptake_demand_cumulative", data=np.full(n, 1.0e-6, dtype=np.float64))
    nf.create_dataset("delivery_reduction_cumulative", data=np.zeros(n, dtype=np.float64))
    if include_funding:
        nf.create_dataset("delivery_rationing_factor_interval", data=np.full(n, rationing, dtype=np.float64))
        nf.create_dataset("delivery_rationing_factor_cumulative", data=np.full(n, rationing, dtype=np.float64))
    nf.create_dataset("uptake_limited_agents_interval", data=np.full(n, 100.0, dtype=np.float64))
    nf.create_dataset("uptake_limited_agents_cumulative", data=np.full(n, 100.0, dtype=np.float64))
    nf.create_dataset("maintenance_limited_agents_interval", data=np.full(n, 100.0, dtype=np.float64))
    nf.create_dataset("maintenance_limited_agents_cumulative", data=np.full(n, 100.0, dtype=np.float64))


def _write_f0_2_h5(
    path: Path,
    *,
    first_step: int = 0,
    final_step: int = 360,
    n_total: int = 185,
    n_by_type: list[int] | None = None,
    divisions: int = 20,
    grid_offset: float = 0.0,
    telemetry_offset: float = 0.0,
    termination_code: int = 0,
    intermediate_steps: tuple[int, ...] = (),
    empty_grid: bool = False,
    execution_metadata: dict[str, Any] | None = None,
) -> Path:
    with h5py.File(path, "w") as f:
        prov = f.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(termination_code))
        metadata = {
            "backend": "host",
            "delivery_mode": "delivery",
            "gpu_enabled": False,
            "omp_threads": "1",
            "mpi_ranks": "1",
            "hardware_queue": "gutibm-cpu-spot",
            "job_definition": "gutibm-f0-cpu",
        }
        if execution_metadata:
            metadata.update(execution_metadata)
        prov.create_dataset("execution_metadata", data=np.bytes_(json.dumps(metadata, sort_keys=True)))
        summary = f.create_group("summary")
        for step in sorted({first_step, final_step, *intermediate_steps}):
            sg = summary.create_group(f"step_{step:06d}")
            sg.create_dataset("time", data=np.float64(step * 60.0))
            sg.create_dataset("step", data=np.int32(step))
            sg.create_dataset("n_total", data=np.int32(n_total))
            sg.create_dataset("n_by_type", data=np.array(n_by_type or [60, 65, 60], dtype=np.int32))
            ev = sg.create_group("events")
            ev.create_dataset("cumulative_divisions", data=np.int32(divisions))
            ev.create_dataset("cumulative_divisions_by_type", data=np.array([7, 7, 6], dtype=np.int32))
            ev.create_dataset("cumulative_sos_inductions", data=np.int32(5))
            ev.create_dataset("cumulative_phage_inductions", data=np.int32(2))
            ev.create_dataset("cumulative_prophage_inductions", data=np.int32(3))
            ev.create_dataset("cumulative_mortality_colicin", data=np.int32(7))
            ev.create_dataset("cumulative_mortality_cdi", data=np.int32(0))
            ev.create_dataset("cumulative_mortality_lysis", data=np.int32(2))
            ev.create_dataset("cumulative_prophage_lytic_kills", data=np.int32(1))
            ev.create_dataset("cumulative_prophage_lysogen_conversions", data=np.int32(0))
            ev.create_dataset("cumulative_outflow_washout", data=np.int32(3))
            ev.create_dataset("cumulative_outflow_boundary", data=np.int32(2))
            ev.create_dataset("cumulative_outflow_dilution", data=np.int32(0))
            ev.create_dataset("cumulative_immigrations", data=np.int32(0))
            ev.create_dataset("cumulative_conjugation_transfers", data=np.int32(1))
            ev.create_dataset("cumulative_mutations", data=np.int32(0))
            ev.create_dataset(
                "cumulative_prophage_nuclease_expected_events",
                data=np.float64(3.0 + telemetry_offset),
            )
            ch = sg.create_group("chem")
            ch.create_dataset("mean_oxygen", data=np.float64(0.01 + telemetry_offset))
            _write_clean_flux(sg)
        grid_step = f.create_group("grid").create_group("step_000360")
        if not empty_grid:
            grid_step.create_dataset("oxygen", data=np.full((4, 3, 3), 0.01 + grid_offset, dtype=np.float64))
            grid_step.create_dataset("carbon", data=np.full((4, 3, 3), 0.005, dtype=np.float64))
    return path


def _write_track_d_h5(
    path: Path,
    *,
    times_s: list[float],
    n_totals: list[int],
    n_by_type_series: list[list[int]],
    colicin_kills: list[int],
    lyses: int = 5,
    mean_carbon: float = 0.01,
    rationing: float = 1.0,
    termination_code: int = 0,
    clips: list[float] | None = None,
    include_funding: bool = True,
) -> Path:
    with h5py.File(path, "w") as f:
        prov = f.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(termination_code))
        summary = f.create_group("summary")
        for idx, (t_s, n_tot, by_type, kills) in enumerate(
            zip(times_s, n_totals, n_by_type_series, colicin_kills)
        ):
            sg = summary.create_group(f"step_{idx}")
            sg.create_dataset("time", data=np.float64(t_s))
            sg.create_dataset("step", data=np.int32(idx))
            sg.create_dataset("n_total", data=np.int32(n_tot))
            sg.create_dataset("n_by_type", data=np.array(by_type, dtype=np.int32))
            ev = sg.create_group("events")
            ev.create_dataset("cumulative_mortality_colicin", data=np.int32(kills))
            ev.create_dataset("cumulative_mortality_lysis", data=np.int32(lyses))
            ch = sg.create_group("chem")
            ch.create_dataset("mean_carbon", data=np.float64(mean_carbon))
            _write_clean_flux(sg, clips=clips, rationing=rationing, include_funding=include_funding)
    return path


def _write_f0_5_h5(
    path: Path,
    *,
    apical_mmhg: float = 7.0,
    luminal_mmhg: float = 0.85,
    n_steady_snapshots: int = 13,
    negative_voxel: bool = False,
    clips: list[float] | None = None,
) -> Path:
    apical_conc = apical_mmhg / PO2_MMHG_PER_MOL_M3
    luminal_conc = luminal_mmhg / PO2_MMHG_PER_MOL_M3
    z_profile = np.linspace(apical_conc, luminal_conc, 30, dtype=np.float64)
    arr = np.broadcast_to(z_profile[:, None, None], (30, 4, 4)).copy()
    with h5py.File(path, "w") as f:
        prov = f.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(0))
        summary = f.create_group("summary")
        grid = f.create_group("grid")
        for hour in range(12, 12 + n_steady_snapshots):
            step = hour * 60
            sg = summary.create_group(f"step_{step}")
            sg.create_dataset("time", data=np.float64(hour * 3600.0))
            sg.create_dataset("step", data=np.int32(step))
            sg.create_dataset("n_total", data=np.int32(180))
            _write_clean_flux(sg, clips=clips)
            gg = grid.create_group(f"step_{step}")
            step_arr = arr.copy()
            if negative_voxel and hour == 12:
                step_arr[15, 0, 0] = -1.0e-9
            gg.create_dataset("oxygen", data=step_arr)
    return path


def _write_f0_6_h5(
    path: Path,
    *,
    nuc_expected: float,
    inducible_seconds: float,
    prophage_expected_total: float,
    prophage_observed: float,
    sos_eligible_seconds: float = 1.0e7,
    sos_expected_total: float = 100.0,
    sos_observed: float = 99.0,
) -> Path:
    with h5py.File(path, "w") as f:
        prov = f.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(0))
        sg = f.create_group("summary").create_group("step_1440")
        sg.create_dataset("time", data=np.float64(86400.0))
        sg.create_dataset("step", data=np.int32(1440))
        sg.create_dataset("n_total", data=np.int32(180))
        ev = sg.create_group("events")
        ev.create_dataset("cumulative_prophage_nuclease_expected_events", data=np.float64(nuc_expected))
        ev.create_dataset("cumulative_prophage_inducible_bacterium_seconds", data=np.float64(inducible_seconds))
        ev.create_dataset("cumulative_prophage_expected_events_total", data=np.float64(prophage_expected_total))
        ev.create_dataset("cumulative_prophage_inductions", data=np.int32(round(prophage_observed)))
        ev.create_dataset("cumulative_sos_eligible_bacterium_seconds", data=np.float64(sos_eligible_seconds))
        ev.create_dataset("cumulative_sos_expected_events_total", data=np.float64(sos_expected_total))
        ev.create_dataset("cumulative_sos_inductions", data=np.int32(round(sos_observed)))
        _write_clean_flux(sg)
    return path


# ---------------------------------------------------------------------------
# 1. Config generators & Dockerfile provenance
# ---------------------------------------------------------------------------


def test_dockerfile_gputest_carries_oci_revision_label() -> None:
    dockerfile_gpu = (REPO_ROOT / "deploy" / "aws" / "Dockerfile.gputest").read_text(encoding="utf-8")
    assert 'LABEL org.opencontainers.image.revision="${GUTIBM_GIT_SHA}"' in dockerfile_gpu


def test_f0_1_timing_configs_and_vivo_stage0_deltas() -> None:
    arms = build_f0_1_timing_configs()
    assert len(arms) == 2
    by_role = {a.metadata["benchmark_role"]: a.config for a in arms}
    dtn = by_role["dtn"]
    off = by_role["o2_off"]

    assert dtn["gpu_enabled"] is True
    assert off["gpu_enabled"] is True
    assert dtn["domain_z"] == pytest.approx(0.00015)
    assert dtn["grid_dx"] == pytest.approx(5.0e-6)
    assert dtn["total_time"] == pytest.approx(3000.0)
    assert dtn["carbon.epithelial_transfer_coeff"] == pytest.approx(VIVO_REANCHORED_CARBON_TRANSFER_M_S)
    assert dtn["oxygen.preset"] == "tissue_robin_healthy_dtn"
    assert dtn["oxygen.luminal_robin_enabled"] is True
    assert dtn["oxygen.luminal_dtn_auto"] is True
    assert dtn["oxygen.robin_face_extrapolated"] is True
    assert dtn["siderophore.enabled"] is True
    assert dtn["prophage"]["enabled"] is True

    assert off["oxygen.preset"] == "o2_off"
    assert off["oxygen.enabled"] is False
    assert off["oxygen.luminal_robin_enabled"] is False
    assert off["oxygen.luminal_dtn_auto"] is False


def test_f0_2_to_f0_6_config_counts_deltas_and_seed_pairing(tmp_path: Path) -> None:
    f0_2 = build_f0_2_sigterm_configs()
    assert len(f0_2) == 4
    assert {a.seed for a in f0_2} == {20261201, 20261202}
    assert len({a.config["hdf5"]["file"] for a in f0_2}) == 4
    assert len({a.config["restart"]["directory"] for a in f0_2 if a.metadata["role"] == "sigterm_test"}) == 2
    for arm in f0_2:
        assert arm.config["total_time"] == pytest.approx(21600.0)
        assert arm.config["hdf5"]["schedule"]["grid"] == 60
        assert arm.config["hdf5"]["schedule"]["grid_species"] == ["all"]
        assert "hdf5_file" not in arm.config
        expected_restart = arm.metadata["role"] == "sigterm_test"
        assert arm.config["restart"]["enabled"] is expected_restart

    f0_3 = build_f0_3_track_d_convergence_configs()
    assert len(f0_3) == 27
    schedules_by_dt = {a.config["bio_dt"]: a.config["hdf5"]["schedule"]["summary"] for a in f0_3}
    assert schedules_by_dt == {60.0: 5, 15.0: 20, 5.0: 60}
    for arm in f0_3:
        assert arm.config["bacteriocin.couple_dilution_washout"] is True
        assert arm.config["carbon_z_gradient"] is False
        assert arm.config["vbf_density"] == pytest.approx(0.0)
        expected_k = arm.config["culture.dilution_rate"] * 1.0e-4
        assert arm.config["carbon.epithelial_transfer_coeff"] == pytest.approx(expected_k)

    f0_4 = build_f0_4_track_d_smoke_configs()
    assert [a.metadata["smoke_id"] for a in f0_4] == ["S1", "S2", "S3", "S4"]
    s1, s2, s3, s4 = [a.config for a in f0_4]
    assert s1["carbon.epithelial_boundary"] == "flux"
    assert s1["carbon.boundary_conc"] == pytest.approx(10.0)
    assert s2["culture.dilution_rate"] == pytest.approx(0.0333 / 3600.0)
    assert s3["immigration"]["schedule"] == "pulse"
    assert s3["immigration"]["step"] == 480
    assert s3["immigration"]["count"] == 10
    assert s4["bacteriocin.couple_dilution_washout"] is True
    assert "protease_half_life" not in s4

    f0_5 = build_f0_5_conservation_configs()
    assert len(f0_5) == 10
    assert [a.seed for a in f0_5] == list(range(20261201, 20261211))
    assert all(a.config["hdf5"]["schedule"]["grid"] == 60 for a in f0_5)
    assert all("oxygen" in a.config["hdf5"]["schedule"]["grid_species"] for a in f0_5)

    f0_6 = build_f0_6_btub_shielding_configs()
    assert len(f0_6) == 10
    by_seed: dict[int, dict[str, float]] = {}
    for arm in f0_6:
        by_seed.setdefault(arm.seed, {})[arm.metadata["b12_label"]] = arm.config["receptor.btuB_competitor_conc"]
    assert len(by_seed) == 5
    for levels in by_seed.values():
        assert levels["1pM"] == pytest.approx(B12_1PM_MOL_M3)
        assert levels["1uM"] == pytest.approx(B12_1UM_MOL_M3)

    manifest = write_wave_f0_configs(tmp_path / "configs")
    expected_total = sum(len(v) for v in build_all_wave_f0_configs().values())
    assert manifest["total_arms"] == expected_total
    assert (tmp_path / "configs" / "config_manifest.json").is_file()


def test_orchestrate_cli_generate_configs_and_list_gpu_tests(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    rc = orchestrate_main(["generate-configs", "--output-dir", str(tmp_path / "out"), "--gates", "F0-1", "F0-4"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["total_arms"] == 6

    rc_gpu = orchestrate_main(["list-gpu-tests"])
    assert rc_gpu == 0
    gpu_payload = json.loads(capsys.readouterr().out)
    assert gpu_payload["count"] > 0
    assert "gpu_fmm_parity" in gpu_payload["tests"]


# ---------------------------------------------------------------------------
# 2. Gate F0-1 evaluator
# ---------------------------------------------------------------------------


def test_f0_1_evaluator_pass_flag_and_fail_closed() -> None:
    discovered = discover_gpu_labelled_tests()
    expected_count = len(discovered)
    assert expected_count >= 26
    for required in (
        "gpu_reaction_residency",
        "neumann_image_series_gpu",
        "gpu_toxin_source_clearing",
        "gpu_fmm_parity",
        "gpu_prophage_parity",
    ):
        assert required in discovered
    assert "gpu_target_manifest" not in discovered
    assert not any(name.startswith("${") for name in discovered)

    ok = evaluate_f0_1(
        gpu_tests_passed=expected_count,
        gpu_tests_total=expected_count,
        manifest_check_passed=True,
        gpu_fmm_parity_rel_l2=1.0e-12,
        cpu_vs_gpu_parity_max_rel_l2=1.0e-14,
        nan_or_negative_excursions=0,
        wall_dtn_s=11.0,
        wall_o2_off_s=10.0,
        steps=50,
    )
    assert ok["passed"] is True
    assert ok["dtn_to_o2_off_ratio"] == pytest.approx(1.10)
    assert ok["flag_pre_wave_f1_gpu_isolation"] is False

    flagged = evaluate_f0_1(
        gpu_tests_passed=expected_count,
        gpu_tests_total=expected_count,
        manifest_check_passed=True,
        gpu_fmm_parity_rel_l2=1.0e-11,
        cpu_vs_gpu_parity_max_rel_l2=1.0e-13,
        nan_or_negative_excursions=0,
        wall_dtn_s=13.0,
        wall_o2_off_s=10.0,
        steps=50,
    )
    assert flagged["passed"] is True
    assert flagged["dtn_to_o2_off_ratio"] == pytest.approx(1.30)
    assert flagged["flag_pre_wave_f1_gpu_isolation"] is True

    bad = evaluate_f0_1(
        gpu_tests_passed=expected_count - 1,
        gpu_tests_total=expected_count,
        manifest_check_passed=False,
        gpu_fmm_parity_rel_l2=1.0e-9,
        cpu_vs_gpu_parity_max_rel_l2=1.0e-11,
        nan_or_negative_excursions=1,
        wall_dtn_s=10.0,
        wall_o2_off_s=10.0,
    )
    assert bad["passed"] is False
    assert len(bad["failures"]) >= 5


# ---------------------------------------------------------------------------
# 3. Gate F0-2 forced-SIGTERM driver & parity comparator
# ---------------------------------------------------------------------------


class _FakeProc:
    def __init__(self, ckpt_dir: Path, *, write_step: int | None = 180, exit_early: bool = False) -> None:
        self.pid = 424242
        self._ckpt_dir = ckpt_dir
        self._write_step = write_step
        self._exit_early = exit_early
        self._polls = 0
        self.returncode: int | None = None
        self.signaled = False

    def poll(self) -> int | None:
        self._polls += 1
        if self._exit_early:
            self.returncode = 0
            return 0
        if self._polls == 2 and self._write_step is not None:
            (self._ckpt_dir / f"step_{self._write_step}.h5").write_bytes(b"ckpt")
        return self.returncode

    def wait(self, timeout: float | None = None) -> int:
        _ = timeout
        if self.returncode is None:
            self.returncode = 0
        return self.returncode


def test_f0_2_watcher_sigterm_and_resume_config(tmp_path: Path) -> None:
    ckpt_dir = tmp_path / "restart"
    ckpt_dir.mkdir()
    proc = _FakeProc(ckpt_dir, write_step=180)
    sent: list[int] = []

    def _fake_sig(p: _FakeProc) -> None:
        p.signaled = True
        p.returncode = 143
        sent.append(p.pid)
        (ckpt_dir / "step_181.h5").write_bytes(b"ckpt_flushed")

    clock = {"t": 0.0}

    def _sleep(dt: float) -> None:
        clock["t"] += dt

    res = wait_for_checkpoint_and_sigterm(
        proc,
        ckpt_dir,
        trigger_step=180,
        poll_interval_s=2.0,
        mid_step_delay_s=10.0,
        send_signal_fn=_fake_sig,
        sleep_fn=_sleep,
        monotonic_fn=lambda: clock["t"],
    )
    assert sent == [424242]
    assert res.triggered_step == 180
    assert res.latest_checkpoint_step == 181
    assert discover_latest_checkpoint(ckpt_dir)[0] == 181

    base_cfg = {"total_time": 21600.0, "seed": 20261201}
    resumed_cfg = build_resume_config(base_cfg, res.latest_checkpoint_path, tmp_path / "out.h5")
    assert resumed_cfg["checkpoint_file"] == res.latest_checkpoint_path
    assert resumed_cfg["hdf5_file"] == str(tmp_path / "out.h5")

    early_proc = _FakeProc(tmp_path / "empty_ckpt", write_step=None, exit_early=True)
    with pytest.raises(RuntimeError, match="exited early"):
        wait_for_checkpoint_and_sigterm(
            early_proc,
            tmp_path / "empty_ckpt",
            trigger_step=180,
            poll_interval_s=1.0,
            sleep_fn=_sleep,
            monotonic_fn=lambda: clock["t"],
        )

    # Exiting during mid-step delay before SIGTERM is delivered must fail closed
    delay_exit_proc = _FakeProc(ckpt_dir, write_step=180)

    def _sleep_and_finish(dt: float) -> None:
        clock["t"] += dt
        if dt >= 10.0:
            delay_exit_proc.returncode = 0

    with pytest.raises(RuntimeError, match="before SIGTERM could be delivered"):
        wait_for_checkpoint_and_sigterm(
            delay_exit_proc,
            ckpt_dir,
            trigger_step=180,
            poll_interval_s=1.0,
            mid_step_delay_s=10.0,
            send_signal_fn=_fake_sig,
            sleep_fn=_sleep_and_finish,
            monotonic_fn=lambda: clock["t"],
        )

    # Non-graceful exit code (e.g. rc=1) after SIGTERM must fail closed
    bad_rc_proc = _FakeProc(ckpt_dir, write_step=180)

    def _fake_sig_bad_rc(p: _FakeProc) -> None:
        p.signaled = True
        p.returncode = 1

    with pytest.raises(RuntimeError, match="non-graceful status 1"):
        wait_for_checkpoint_and_sigterm(
            bad_rc_proc,
            ckpt_dir,
            trigger_step=180,
            poll_interval_s=1.0,
            mid_step_delay_s=0.0,
            send_signal_fn=_fake_sig_bad_rc,
            sleep_fn=_sleep,
            monotonic_fn=lambda: clock["t"],
        )


def test_f0_2_cli_dry_run_and_parity_comparator(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    cfg_path = tmp_path / "f0_2.json"
    cfg_path.write_text(json.dumps({"total_time": 21600.0}), encoding="utf-8")
    rc = sigterm_main(
        [
            "--config",
            str(cfg_path),
            "--checkpoint-dir",
            str(tmp_path / "ckpt"),
            "--output-dir",
            str(tmp_path / "out"),
            "--binary",
            "build/gut_ibm",
            "--dry-run",
        ]
    )
    assert rc == 0
    dry_plan = json.loads(capsys.readouterr().out)
    assert dry_plan["dry_run"] is True
    assert dry_plan["binary"] == "build/gut_ibm"

    c1 = _write_f0_2_h5(tmp_path / "ctrl_1.h5")
    r1 = _write_f0_2_h5(tmp_path / "res_1.h5")
    c2 = _write_f0_2_h5(tmp_path / "ctrl_2.h5")
    r2 = _write_f0_2_h5(tmp_path / "res_2.h5")

    eval_ok = evaluate_f0_2([(20261201, c1, r1), (20261202, c2, r2)])
    assert eval_ok["passed"] is True

    # Integer diff fails closed
    r_int_bad = _write_f0_2_h5(tmp_path / "res_int_bad.h5", divisions=21)
    assert compare_f0_2_parity(c1, r_int_bad)["passed"] is False

    # Grid rel L2 > 1e-12 fails closed
    r_grid_bad = _write_f0_2_h5(tmp_path / "res_grid_bad.h5", grid_offset=1.0e-9)
    assert compare_f0_2_parity(c1, r_grid_bad)["passed"] is False

    # Restart truncation (first_step != 0) fails closed without phase1_h5
    r_trunc = _write_f0_2_h5(tmp_path / "res_trunc.h5", first_step=180)
    res_trunc = compare_f0_2_parity(c1, r_trunc)
    assert res_trunc["passed"] is False
    assert res_trunc["restart_truncation_rows"] == 2

    # Realistic two-phase restart: phase1 covers step_000000..000180 and
    # resumed starts at step_000240, so their union covers the control cadence.
    c_two_phase = _write_f0_2_h5(
        tmp_path / "ctrl_two_phase.h5",
        intermediate_steps=(60, 120, 180, 240, 300),
    )
    p1 = _write_f0_2_h5(
        tmp_path / "phase1.h5",
        first_step=0,
        final_step=180,
        intermediate_steps=(60, 120),
    )
    r_two_phase = _write_f0_2_h5(
        tmp_path / "res_two_phase.h5",
        first_step=240,
        intermediate_steps=(300,),
    )
    res_two_phase = compare_f0_2_parity(c_two_phase, r_two_phase, phase1_h5=p1)
    assert res_two_phase["passed"] is True
    assert res_two_phase["restart_truncation_rows"] == 0

    # evaluate_f0_2 forwards a live two-phase 4-tuple through phase1_h5
    eval_two_phase = evaluate_f0_2(
        [(20261201, c_two_phase, r_two_phase, p1)],
        expected_seeds=(20261201,),
    )
    assert eval_two_phase["passed"] is True

    # A control summary step absent across phase1 | resumed fails closed
    c_gap = _write_f0_2_h5(tmp_path / "ctrl_gap.h5", intermediate_steps=(120,))
    p1_gap = _write_f0_2_h5(tmp_path / "phase1_gap.h5", first_step=0, final_step=60)
    r_gap = _write_f0_2_h5(tmp_path / "res_gap.h5", first_step=240)
    eval_gap = evaluate_f0_2(
        [(20261201, c_gap, r_gap, p1_gap)],
        expected_seeds=(20261201,),
    )
    assert eval_gap["passed"] is False
    assert any("missing across phase1+resumed" in failure for failure in eval_gap["failures"])

    # Non-3/4 tuple arity is invalid input, not a silent skip
    with pytest.raises(ValueError, match="arity 3 or 4"):
        evaluate_f0_2([(20261201, c1)], expected_seeds=(20261201,))

    # Empty /grid/step_* groups on both sides cannot produce a vacuous pass
    c_empty_grid = _write_f0_2_h5(tmp_path / "ctrl_empty_grid.h5", empty_grid=True)
    r_empty_grid = _write_f0_2_h5(tmp_path / "res_empty_grid.h5", empty_grid=True)
    empty_grid_result = compare_f0_2_parity(c_empty_grid, r_empty_grid)
    assert empty_grid_result["passed"] is False
    assert any("0 floating-point datasets" in failure for failure in empty_grid_result["failures"])

    # Phase-1 config isolation binds --checkpoint-dir and dedicated output HDF5 path
    p1_cfg = build_phase1_config(
        {"hdf5": {"file": "ctrl.h5"}, "restart": {"enabled": False, "directory": "old"}},
        tmp_path / "ckpt_custom",
        tmp_path / "out" / "phase1_output.h5",
    )
    assert p1_cfg["restart"]["enabled"] is True
    assert p1_cfg["restart"]["directory"] == str((tmp_path / "ckpt_custom").resolve())
    assert p1_cfg["hdf5"]["file"] == str(tmp_path / "out" / "phase1_output.h5")
    assert p1_cfg["hdf5_file"] == str(tmp_path / "out" / "phase1_output.h5")


def test_f0_2_execution_metadata_and_mode_stratified_tolerances(tmp_path: Path) -> None:
    ctrl = _write_f0_2_h5(tmp_path / "ctrl_meta.h5")
    bad_meta = _write_f0_2_h5(
        tmp_path / "bad_meta.h5",
        execution_metadata={"backend": "host_forced_delivery", "gpu_enabled": True},
    )
    mismatch = compare_f0_2_parity(ctrl, bad_meta)
    assert mismatch["passed"] is False
    assert any("execution metadata mismatch backend" in failure for failure in mismatch["failures"])
    assert any("execution metadata mismatch gpu_enabled" in failure for failure in mismatch["failures"])

    missing_meta = _write_f0_2_h5(tmp_path / "missing_meta.h5")
    with h5py.File(missing_meta, "r+") as handle:
        del handle["run_provenance"]["execution_metadata"]
    missing_meta_result = compare_f0_2_parity(ctrl, missing_meta)
    assert missing_meta_result["passed"] is False
    assert any("execution metadata mismatch backend" in failure for failure in missing_meta_result["failures"])

    parallel_meta = {"gpu_enabled": True, "omp_threads": "8", "backend": "device_delivery"}
    ctrl_parallel = _write_f0_2_h5(tmp_path / "ctrl_parallel.h5", execution_metadata=parallel_meta)
    res_parallel = _write_f0_2_h5(tmp_path / "res_parallel.h5", execution_metadata=parallel_meta)
    final_step = "summary/step_000360/nutrient_flux/uptake_limited_agents_cumulative"
    with h5py.File(res_parallel, "r+") as handle:
        handle[final_step][...] = np.full(len(handle[final_step]), 100.4)

    parallel_result = compare_f0_2_parity(ctrl_parallel, res_parallel)
    assert parallel_result["passed"] is True
    assert parallel_result["execution_mode"] == "parallel_or_multithreaded"

    invalid_backend_meta = {**parallel_meta, "backend": "device"}
    invalid_backend = _write_f0_2_h5(
        tmp_path / "invalid_backend.h5", execution_metadata=invalid_backend_meta
    )
    invalid_backend_result = compare_f0_2_parity(invalid_backend, invalid_backend)
    assert invalid_backend_result["passed"] is False
    assert any("invalid backend" in failure for failure in invalid_backend_result["failures"])

    res_deterministic_counter = _write_f0_2_h5(tmp_path / "res_det_counter.h5")
    with h5py.File(res_deterministic_counter, "r+") as handle:
        handle[final_step][...] = np.full(len(handle[final_step]), 100.4)
    deterministic_result = compare_f0_2_parity(ctrl, res_deterministic_counter)
    assert deterministic_result["passed"] is False
    assert deterministic_result["execution_mode"] == "deterministic_1rank_cpu"

    res_parallel_grid = _write_f0_2_h5(
        tmp_path / "res_parallel_grid.h5",
        grid_offset=5.0e-6,
        execution_metadata=parallel_meta,
    )
    assert compare_f0_2_parity(ctrl_parallel, res_parallel_grid)["passed"] is True
    res_parallel_grid_bad = _write_f0_2_h5(
        tmp_path / "res_parallel_grid_bad.h5",
        grid_offset=5.0e-5,
        execution_metadata=parallel_meta,
    )
    assert compare_f0_2_parity(ctrl_parallel, res_parallel_grid_bad)["passed"] is False


def test_retry_trajectory_merge_preserves_pre_resume_rows(tmp_path: Path) -> None:
    """Simulated SIGTERM attempt + retry resume must retain the full control cadence."""
    control = _write_f0_2_h5(
        tmp_path / "ctrl_retry.h5",
        intermediate_steps=(60, 120, 180, 240, 300),
    )
    attempt1 = _write_f0_2_h5(
        tmp_path / "attempt1.h5",
        final_step=180,
        intermediate_steps=(60, 120),
    )
    # The retry overlaps step 180 once; the identical overlapping row is deduplicated.
    attempt2 = _write_f0_2_h5(
        tmp_path / "attempt2.h5",
        first_step=180,
        intermediate_steps=(240, 300),
    )
    merged = tmp_path / "merged.h5"
    merge_script = REPO_ROOT / "deploy" / "aws" / "merge_hdf5_trajectories.py"
    proc = subprocess.run(
        [sys.executable, str(merge_script), "--output", str(merged), str(attempt1), str(attempt2)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    merge_report = json.loads(proc.stdout)
    assert merge_report["restart_truncation_rows"] == 0

    parity = compare_f0_2_parity(control, merged)
    assert parity["passed"] is True
    assert parity["restart_truncation_rows"] == 0

    contradictory2 = _write_f0_2_h5(
        tmp_path / "contradictory2.h5",
        first_step=180,
        n_total=184,
        intermediate_steps=(240, 300),
    )
    bad_proc = subprocess.run(
        [
            sys.executable,
            str(merge_script),
            "--output",
            str(tmp_path / "bad_merged.h5"),
            str(attempt1),
            str(contradictory2),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert bad_proc.returncode != 0
    assert "contradictory duplicate" in bad_proc.stderr
    assert not (tmp_path / "bad_merged.h5").exists()


@pytest.mark.parametrize(
    "missing_h5_path",
    [
        "run_provenance/termination_reason_code",
        "summary/step_000360/n_total",
        "summary/step_000360/events/cumulative_phage_inductions",
        "summary/step_000360/events/cumulative_divisions_by_type",
        "summary/step_000360/nutrient_flux",
    ],
)
def test_f0_2_parity_missing_required_data_fails_closed(tmp_path: Path, missing_h5_path: str) -> None:
    ctrl = _write_f0_2_h5(tmp_path / "ctrl_missing.h5")
    resumed = _write_f0_2_h5(tmp_path / f"res_missing_{missing_h5_path.replace('/', '_')}.h5")
    with h5py.File(resumed, "r+") as handle:
        del handle[missing_h5_path]

    result = compare_f0_2_parity(ctrl, resumed)
    assert result["passed"] is False
    assert result["failures"]


# ---------------------------------------------------------------------------
# 4. Gate F0-3 Track D convergence evaluator
# ---------------------------------------------------------------------------


def _make_f0_3_matrix(
    tmp_path: Path,
    *,
    n_offset_60s: int = 0,
    kill_60s_multiplier: float = 1.0,
    rationing_60s: float = 1.0,
    include_funding: bool = True,
    zero_sensitive: bool = False,
    extinct_after_24h: bool = False,
) -> list[tuple[float, float, int, Path]]:
    arms: list[tuple[float, float, int, Path]] = []
    times = [0.0, 86400.0, 172800.0, 216000.0, 259200.0]
    for d_val in (0.0333, 0.40, 0.60):
        for dt_val in (60.0, 15.0, 5.0):
            for seed in (20261201, 20261202, 20261203):
                n_base = 1800 + (n_offset_60s if dt_val > 30.0 else 0)
                kill_multiplier = kill_60s_multiplier if dt_val > 30.0 else 1.0
                k_delta = round(120 * kill_multiplier)
                k_24h = round(50 * kill_multiplier)
                sensitive = 0 if (zero_sensitive or extinct_after_24h) else 900
                initial_sensitive = 0 if zero_sensitive else 60
                p = _write_track_d_h5(
                    tmp_path / f"f0_3_{d_val}_{int(dt_val)}_{seed}.h5",
                    times_s=times,
                    n_totals=[120, n_base, n_base, n_base, n_base],
                    n_by_type_series=[
                        [0, 60, initial_sensitive],
                        [0, 900, sensitive],
                        [0, 900, sensitive],
                        [0, 900, sensitive],
                        [0, 900, sensitive],
                    ],
                    colicin_kills=[0, k_24h, 100, 100 + k_delta // 2, 100 + k_delta],
                    rationing=rationing_60s if dt_val > 30.0 else 1.0,
                    include_funding=include_funding,
                )
                arms.append((d_val, dt_val, seed, p))
    return arms


def test_f0_3_evaluator_pass_tightening_and_fail_closed(tmp_path: Path) -> None:
    ok_dir = tmp_path / "ok"
    ok_dir.mkdir()
    ok_arms = _make_f0_3_matrix(ok_dir)
    ok = evaluate_f0_3(ok_arms)
    assert ok["passed"] is True
    assert ok["locked_bio_dt_s"] == {"low_D": pytest.approx(60.0), "high_D": pytest.approx(60.0)}

    # 60s kill drift > 5% locks bio_dt to 15.0 s while still passing
    tight_dir = tmp_path / "tight"
    tight_dir.mkdir()
    tight_arms = _make_f0_3_matrix(tight_dir, kill_60s_multiplier=1.15)
    tight = evaluate_f0_3(tight_arms)
    assert tight["passed"] is True
    assert tight["locked_bio_dt_s"] == {"low_D": pytest.approx(15.0), "high_D": pytest.approx(15.0)}

    # N* drift > 5% fails closed
    bad_n_dir = tmp_path / "bad_n"
    bad_n_dir.mkdir()
    bad_n = evaluate_f0_3(_make_f0_3_matrix(bad_n_dir, n_offset_60s=200))
    assert bad_n["passed"] is False

    # non-carbon min_funding_scale < 0.99 fails closed
    bad_f_dir = tmp_path / "bad_f"
    bad_f_dir.mkdir()
    bad_f = evaluate_f0_3(_make_f0_3_matrix(bad_f_dir, rationing_60s=0.98))
    assert bad_f["passed"] is False

    # Missing funding telemetry is a fail-closed data gap, not an implicit 1.0
    missing_f_dir = tmp_path / "missing_f"
    missing_f_dir.mkdir()
    missing_f = evaluate_f0_3(_make_f0_3_matrix(missing_f_dir, include_funding=False))
    assert missing_f["passed"] is False
    assert any("missing funding telemetry" in failure for failure in missing_f["failures"])

    # Active-coexistence kill rate is evaluated over the primary 0..24h window
    fallback_dir = tmp_path / "fallback_k"
    fallback_dir.mkdir()
    fallback = evaluate_f0_3(_make_f0_3_matrix(fallback_dir, extinct_after_24h=True))
    assert fallback["passed"] is True

    # Sensitive extinction from t=0 violates the mean_type2 >= 20 active-coexistence guard
    missing_k_dir = tmp_path / "missing_k"
    missing_k_dir.mkdir()
    missing_k = evaluate_f0_3(_make_f0_3_matrix(missing_k_dir, zero_sensitive=True))
    assert missing_k["passed"] is False
    assert any("mean_type2_0_24h" in failure for failure in missing_k["failures"])


def test_f0_3_cli_and_lock_schema(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    arms = _make_f0_3_matrix(tmp_path)
    for _, _, _, path in arms:
        with h5py.File(path, "r+") as handle:
            for step_name in handle["summary"]:
                flux = handle["summary"][step_name]["nutrient_flux"]
                carbon_idx = list(flux["species_names"][()]).index(b"carbon")
                flux["uptake_demand_cumulative"][carbon_idx] = 1.0e-6
                flux["delivery_reduction_cumulative"][carbon_idx] = 1.0e-7

    manifest = tmp_path / "arms.json"
    manifest.write_text(
        json.dumps(
            {
                "arms": [
                    {
                        "dilution_per_h": d_val,
                        "bio_dt_s": dt_val,
                        "seed": seed,
                        "h5_path": str(path),
                    }
                    for d_val, dt_val, seed, path in arms
                ]
            }
        ),
        encoding="utf-8",
    )
    rc = orchestrate_main(
        [
            "evaluate-f0-3",
            "--arms-json",
            str(manifest),
        ]
    )
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["passed"] is True
    assert payload["carbon_reference_rationed_frac_max"] == pytest.approx(0.15)
    assert payload["carbon_delivered_drift_max"] == pytest.approx(0.02)
    assert payload["bio_dt_lock"]["schema_version"] == "wave_f0_bio_dt_lock.v1"
    assert payload["bio_dt_lock"]["regime_stratified"]["low_D"]["locked_bio_dt_s"] == pytest.approx(60.0)
    assert payload["bio_dt_lock"]["regime_stratified"]["high_D"]["locked_bio_dt_s"] == pytest.approx(60.0)


# ---------------------------------------------------------------------------
# 5. Gate F0-4 Track D smokes S1..S4 evaluator
# ---------------------------------------------------------------------------


def test_f0_4_evaluator_pass_and_fail_closed(tmp_path: Path) -> None:
    s1 = _write_track_d_h5(
        tmp_path / "s1.h5",
        times_s=[0.0, 86400.0],
        n_totals=[1000, 4000],
        n_by_type_series=[[500, 500], [2000, 2000]],
        colicin_kills=[0, 0],
        mean_carbon=0.01,
    )
    s2 = _write_track_d_h5(
        tmp_path / "s2.h5",
        times_s=[0.0, 86400.0],
        n_totals=[120, 1800],
        n_by_type_series=[[120], [1800]],
        colicin_kills=[0, 0],
    )
    s3 = _write_track_d_h5(
        tmp_path / "s3.h5",
        times_s=[0.0, 28500.0, 28800.0, 29100.0, 216000.0, 237600.0, 259200.0],
        n_totals=[1950, 1950, 1950, 1960, 1955, 1958, 1960],
        n_by_type_series=[
            [0, 1950, 0],
            [0, 1950, 0],
            [0, 1950, 0],
            [0, 1950, 10],
            [0, 1945, 10],
            [0, 1948, 10],
            [0, 1950, 10],
        ],
        colicin_kills=[0, 0, 0, 0, 0, 0, 0],
    )
    s4 = _write_track_d_h5(
        tmp_path / "s4.h5",
        times_s=[0.0, 86400.0],
        n_totals=[120, 1500],
        n_by_type_series=[[60, 60], [800, 700]],
        colicin_kills=[0, 42],
        lyses=12,
    )

    ok = evaluate_f0_4({"S1": s1, "S2": s2, "S3": s3, "S4": s4})
    assert ok["passed"] is True

    # S1 fails when carbon is not depleted
    s1_bad = _write_track_d_h5(
        tmp_path / "s1_bad.h5",
        times_s=[0.0, 86400.0],
        n_totals=[1000, 4000],
        n_by_type_series=[[500, 500], [2000, 2000]],
        colicin_kills=[0, 0],
        mean_carbon=0.20,
    )
    assert evaluate_f0_4({"S1": s1_bad, "S2": s2, "S3": s3, "S4": s4})["passed"] is False

    # S4 fails when zero toxin kills
    s4_bad = _write_track_d_h5(
        tmp_path / "s4_bad.h5",
        times_s=[0.0, 86400.0],
        n_totals=[120, 1500],
        n_by_type_series=[[60, 60], [800, 700]],
        colicin_kills=[0, 0],
        lyses=12,
    )
    assert evaluate_f0_4({"S1": s1, "S2": s2, "S3": s3, "S4": s4_bad})["passed"] is False


# ---------------------------------------------------------------------------
# 6. Gate F0-5 conservation & steady-state O2 evaluator
# ---------------------------------------------------------------------------


def test_f0_5_evaluator_pass_and_fail_closed(tmp_path: Path) -> None:
    seeds = list(range(20261201, 20261211))
    arms = [(s, _write_f0_5_h5(tmp_path / f"f0_5_{s}.h5")) for s in seeds]
    ok = evaluate_f0_5(arms)
    assert ok["passed"] is True
    assert ok["arms"][0]["apical_po2_mmhg"] == pytest.approx(7.0)
    assert ok["arms"][0]["luminal_po2_mmhg"] == pytest.approx(0.85)

    # Luminal pO2 > 1.0 mmHg fails closed
    bad_lum = list(arms)
    bad_lum[0] = (seeds[0], _write_f0_5_h5(tmp_path / "bad_lum.h5", luminal_mmhg=1.5))
    assert evaluate_f0_5(bad_lum)["passed"] is False

    # Negative O2 voxel fails closed
    bad_neg = list(arms)
    bad_neg[0] = (seeds[0], _write_f0_5_h5(tmp_path / "bad_neg.h5", negative_voxel=True))
    assert evaluate_f0_5(bad_neg)["passed"] is False

    # Nonzero siderophore clip fails closed via validate_hdf5_species_conservation
    bad_clip = list(arms)
    bad_clip[0] = (
        seeds[0],
        _write_f0_5_h5(tmp_path / "bad_clip.h5", clips=[0.0, 1.0e-12, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    )
    assert evaluate_f0_5(bad_clip)["passed"] is False


# ---------------------------------------------------------------------------
# 7. Gate F0-6 paired B12 shielding & telemetry reconciliation evaluator
# ---------------------------------------------------------------------------


def test_f0_6_evaluator_pass_and_fail_closed(tmp_path: Path) -> None:
    seeds = list(range(20261201, 20261206))
    pairs: list[tuple[int, Path, Path]] = []
    for s in seeds:
        low = _write_f0_6_h5(
            tmp_path / f"f0_6_1pM_{s}.h5",
            nuc_expected=100.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=105.0,
            prophage_observed=104.0,
            sos_expected_total=200.0,
            sos_observed=198.0,
        )
        high = _write_f0_6_h5(
            tmp_path / f"f0_6_1uM_{s}.h5",
            nuc_expected=1.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=6.0,
            prophage_observed=6.0,
        )
        pairs.append((s, low, high))

    ok = evaluate_f0_6(pairs, unit_test_attenuation=0.9999)
    assert ok["passed"] is True
    assert ok["pooled_attenuation"] == pytest.approx(0.99)
    assert len(ok["poisson_tests"]["per_arm"]) == 20
    assert len(ok["poisson_tests"]["pooled"]) == 4
    assert all(row["p_value"] >= 0.01 for row in ok["poisson_tests"]["per_arm"])
    example = next(
        row for row in ok["poisson_tests"]["per_arm"]
        if row["seed"] == seeds[0] and row["dose"] == "1pM" and row["condition"] == "prophage"
    )
    assert example["z_score"] == pytest.approx((104.0 - 105.0) / np.sqrt(105.0))

    # Weak attenuation (< 95%) on a single pair fails closed
    weak_pairs = list(pairs)
    weak_pairs[0] = (
        seeds[0],
        pairs[0][1],
        _write_f0_6_h5(
            tmp_path / "weak_1uM.h5",
            nuc_expected=10.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=15.0,
            prophage_observed=15.0,
        ),
    )
    assert evaluate_f0_6(weak_pairs)["passed"] is False

    # Silent 0.0 hazard on 1pM arm fails closed
    zero_pairs = list(pairs)
    zero_pairs[0] = (
        seeds[0],
        _write_f0_6_h5(
            tmp_path / "zero_1pM.h5",
            nuc_expected=0.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=5.0,
            prophage_observed=5.0,
        ),
        pairs[0][2],
    )
    assert evaluate_f0_6(zero_pairs)["passed"] is False

    # Exact Poisson telemetry mismatch fails closed
    bad_recon = list(pairs)
    bad_recon[0] = (
        seeds[0],
        _write_f0_6_h5(
            tmp_path / "bad_recon.h5",
            nuc_expected=100.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=105.0,
            prophage_observed=250.0,
        ),
        pairs[0][2],
    )
    assert evaluate_f0_6(bad_recon)["passed"] is False

    # Conservation validation is mandatory for every F0-6 HDF5 arm
    bad_cons = list(pairs)
    cons_path = _write_f0_6_h5(
        tmp_path / "bad_conservation.h5",
        nuc_expected=100.0,
        inducible_seconds=1.0e7,
        prophage_expected_total=105.0,
        prophage_observed=104.0,
    )
    with h5py.File(cons_path, "r+") as handle:
        handle["summary/step_1440/nutrient_flux/reaction_clip_cumulative"][0] = 1.0e-12
    bad_cons[0] = (seeds[0], cons_path, pairs[0][2])
    cons_result = evaluate_f0_6(bad_cons)
    assert cons_result["passed"] is False
    assert any("reaction_clip_cumulative" in failure for failure in cons_result["failures"])


# ---------------------------------------------------------------------------
# 8. Return bundle, ECR guard dry-run, mutability & SHA-256 manifest
# ---------------------------------------------------------------------------


class _FakeEcrClient:
    def __init__(self, tags_by_digest: dict[str, list[str]]) -> None:
        self._tags_by_digest = tags_by_digest

    def describe_images(self, *, registryId: str, repositoryName: str, imageIds: list[dict[str, str]]) -> dict[str, Any]:
        _ = (registryId, repositoryName)
        digest = imageIds[0]["imageDigest"]
        if digest not in self._tags_by_digest:
            return {"imageDetails": []}
        return {"imageDetails": [{"imageDigest": digest, "imageTags": self._tags_by_digest[digest]}]}


def test_ecr_guard_mutability_provenance_and_return_bundle(tmp_path: Path) -> None:
    prod_digest = "sha256:" + ("a" * 64)
    gpu_digest = "sha256:" + ("b" * 64)
    untagged_digest = "sha256:" + ("c" * 64)
    repo_prefix = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"

    fake_ecr = _FakeEcrClient(
        {
            prod_digest: ["campaign-wavef0-80ed1af8-20261219"],
            gpu_digest: ["gputest-wavef0-80ed1af8"],
            untagged_digest: [],
        }
    )
    dry_run = run_ecr_guard_dry_run_checks(
        fake_ecr,
        production_image=f"{repo_prefix}@{prod_digest}",
        gputest_image=f"{repo_prefix}@{gpu_digest}",
        mutable_cuda_ref=f"{repo_prefix}:cuda",
        untagged_image=f"{repo_prefix}@{untagged_digest}",
    )
    assert dry_run["accepted_production"]["archival_tags"] == ["campaign-wavef0-80ed1af8-20261219"]
    assert set(dry_run["rejected_candidates"].keys()) == {"mutable_cuda", "gputest_image", "untagged_digest"}

    good_mut = {
        "mutability": "MUTABLE_WITH_EXCLUSION",
        "filters": [
            {"filterType": "WILDCARD", "filter": "campaign-*"},
            {"filterType": "WILDCARD", "filter": "release-*"},
        ],
    }
    assert verify_ecr_mutability_readout(good_mut)["verified"] is True

    with pytest.raises(ValueError, match="MUTABLE_WITH_EXCLUSION"):
        verify_ecr_mutability_readout({"mutability": "MUTABLE", "filters": []})

    full_sha = "80ed1af8" + ("0" * 32)
    verify_paired_image_provenance(
        full_sha=full_sha,
        production_oci_revision=full_sha,
        gputest_oci_revision=full_sha,
    )
    with pytest.raises(ValueError, match="org.opencontainers.image.revision"):
        verify_paired_image_provenance(
            full_sha=full_sha,
            production_oci_revision=full_sha,
            gputest_oci_revision="deadbeef",
        )

    prov = ProvenanceEvidence(
        full_sha=full_sha,
        production_image=f"{repo_prefix}@{prod_digest}",
        production_archival_tag="campaign-wavef0-80ed1af8-20261219",
        production_oci_revision=full_sha,
        gputest_image=f"{repo_prefix}@{gpu_digest}",
        gputest_tag="gputest-wavef0-80ed1af8",
        gputest_oci_revision=full_sha,
        ecr_mutability_readout=good_mut,
        ecr_guard_dry_run=dry_run,
        merged_pr_urls={"PR-S0-1": "https://github.com/bckirkup/GutModelBacteriocins/pull/594"},
    )
    # Partial gate results must NOT claim overall PASS
    bundle = build_wave_f0_return_bundle(
        tmp_path / "bundle",
        gate_results={"F0-1": {"passed": True, "gpu_tests_passed": 5, "gpu_tests_total": 5, "dtn_to_o2_off_ratio": 1.05, "flag_pre_wave_f1_gpu_isolation": False, "failures": []}},
        provenance=prov,
    )
    assert bundle["all_passed"] is False

    report_text = Path(bundle["report_path"]).read_text(encoding="utf-8")
    assert "FAIL / INCOMPLETE" in report_text
    assert "PENDING" in report_text

    manifest_text = Path(bundle["manifest_path"]).read_text(encoding="utf-8")
    assert prod_digest in manifest_text
    assert "MUTABLE_WITH_EXCLUSION" in manifest_text

    # Verify SHA-256 checksums in manifest match actual files on disk
    for fname in ("WAVE_F0_VERIFICATION_REPORT.md", "wave_f0_summary.csv"):
        actual_sha = hashlib.sha256((tmp_path / "bundle" / fname).read_bytes()).hexdigest()
        assert bundle["checksums"][fname] == actual_sha
        assert f"{actual_sha}  {fname}" in manifest_text

    # Verify summary CSV contains all 6 gates
    with Path(bundle["summary_csv_path"]).open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    gate_summary_gates = [r["gate"] for r in rows if r["record_type"] == "gate_summary"]
    assert gate_summary_gates == list(WAVE_F0_GATES)


def test_wave_f1_bio_dt_contingency_audit_counts_and_costs() -> None:
    from wave_f0.audit_wave_f1_bio_dt import audit_wave_f1_bio_dt_contingency

    report = audit_wave_f1_bio_dt_contingency()
    assert report["passed"] is True
    assert report["totals"]["total_arms"] == 400
    assert report["totals"]["high_d_arms"] == 230
    assert report["totals"]["low_d_arms"] == 170
    assert report["totals"]["dilution_arm_counts"] == {
        "0.0": 150,
        "0.0333": 20,
        "0.15": 20,
        "0.4": 180,
        "0.6": 30,
    }
    assert report["totals"]["bio_dt_arm_counts"] == {"15.0": 230, "60.0": 170}
    assert report["totals"]["estimated_cpu_hours"] == pytest.approx(137.617, abs=1.0e-3)
    rows = {row["sub_wave"]: row for row in report["sub_waves"]}
    assert rows["F1a_core_part1"]["total_arms"] == 40
    assert rows["F1a_core_part1"]["estimated_cpu_hours"] == pytest.approx(38.4)
    assert rows["F1a_core_part2"]["estimated_cpu_hours"] == pytest.approx(38.4)
    assert rows["F1a_core_hetero"]["estimated_cpu_hours"] == pytest.approx(6.4)
    assert rows["F1a_groupb_part1"]["total_arms"] == 80
    assert rows["F1a_groupb_part1"]["estimated_cpu_hours"] == pytest.approx(20.8)
    assert rows["F1a_groupb_part2"]["total_arms"] == 70
    assert rows["F1a_groupb_part2"]["estimated_cpu_hours"] == pytest.approx(22.4)
    assert rows["F1b"]["estimated_cpu_hours"] == pytest.approx(11.217, abs=1.0e-3)
    assert all(row["within_arm_ceiling"] and row["within_cpu_ceiling"] for row in rows.values())


def _strict_scalar_nodes(handle: h5py.File) -> list[tuple[str, Any]]:
    scalar_nodes: list[tuple[str, Any]] = []

    def collect(name: str, obj: Any) -> None:
        if isinstance(obj, h5py.Dataset) and obj.shape == ():
            scalar_nodes.append((name, obj[()]))

    handle.visititems(collect)
    return scalar_nodes


def test_f0_3_evaluator_accepts_strict_scalar_array_layout(tmp_path: Path) -> None:
    arms = _make_f0_3_matrix(tmp_path)
    for _, _, _, path in arms:
        with h5py.File(path, "r+") as handle:
            for name, value in _strict_scalar_nodes(handle):
                del handle[name]
                handle.create_dataset(name, data=np.array([value]))

    result = evaluate_f0_3(arms)
    assert result["passed"] is True
    assert result["bio_dt_lock"]["single"]["locked_bio_dt_s"] == pytest.approx(60.0)
    assert result["locked_bio_dt_s"]["high_D"] == pytest.approx(60.0)


def test_f0_6_evaluator_accepts_strict_scalar_array_layout(tmp_path: Path) -> None:
    pairs: list[tuple[int, Path, Path]] = []
    for seed in range(20261201, 20261206):
        low = _write_f0_6_h5(
            tmp_path / f"strict_1pM_{seed}.h5",
            nuc_expected=100.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=105.0,
            prophage_observed=104.0,
        )
        high = _write_f0_6_h5(
            tmp_path / f"strict_1uM_{seed}.h5",
            nuc_expected=1.0,
            inducible_seconds=1.0e7,
            prophage_expected_total=6.0,
            prophage_observed=6.0,
        )
        for path in (low, high):
            with h5py.File(path, "r+") as handle:
                for name, value in _strict_scalar_nodes(handle):
                    del handle[name]
                    handle.create_dataset(name, data=np.array([value]))
        pairs.append((seed, low, high))

    result = evaluate_f0_6(pairs)
    assert result["passed"] is True
    assert len(result["poisson_tests"]["per_arm"]) == 20


def test_f0_2_parity_accepts_strict_scalar_array_layout(tmp_path: Path) -> None:
    control = _write_f0_2_h5(tmp_path / "ctrl_strict.h5")
    resumed = _write_f0_2_h5(tmp_path / "res_strict.h5")
    for path in (control, resumed):
        with h5py.File(path, "r+") as handle:
            for name, value in _strict_scalar_nodes(handle):
                del handle[name]
                handle.create_dataset(name, data=np.array([value]))

    result = compare_f0_2_parity(control, resumed)
    assert result["passed"] is True
    assert result["integer_diff_count"] == 0


def test_entrypoint_sigterm_retry_preserves_merged_trajectory(tmp_path: Path) -> None:
    """End-to-end local AWS/Batch stub: SIGTERM attempt + retry merge loses zero rows."""
    stubbin = tmp_path / "stubbin"
    store = tmp_path / "s3store"
    stubbin.mkdir()
    store.mkdir()

    aws_impl = tmp_path / "aws_impl.py"
    aws_impl.write_text(
        '''#!/usr/bin/env python3
import json
import os
import shutil
import sys
from pathlib import Path
from urllib.parse import urlparse

root = Path(os.environ["AWS_STUB_ROOT"])

def parse(uri):
    parsed = urlparse(uri)
    return parsed.netloc, parsed.path.lstrip("/")

def obj(uri):
    _, key = parse(uri)
    return root / key

def is_s3(value):
    return value.startswith("s3://")

def cp(src, dst):
    if is_s3(src) and is_s3(dst):
        source, target = obj(src), obj(dst)
    elif is_s3(src):
        source, target = obj(src), Path(dst)
    elif is_s3(dst):
        source, target = Path(src), obj(dst)
    else:
        source, target = Path(src), Path(dst)
    if not source.is_file():
        return 1
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)
    return 0

args = sys.argv[1:]
if args[:2] == ["s3", "cp"]:
    raise SystemExit(cp(args[2], args[3]))
if args[:2] == ["s3", "ls"]:
    path = obj(args[2])
    if path.is_file():
        print(path.stat().st_size, path.name)
        raise SystemExit(0)
    raise SystemExit(1)
if args[:2] == ["s3", "mv"]:
    source, target = obj(args[2]), obj(args[3])
    if not source.is_file():
        raise SystemExit(1)
    target.parent.mkdir(parents=True, exist_ok=True)
    source.replace(target)
    raise SystemExit(0)
if args[:2] == ["s3", "rm"]:
    obj(args[2]).unlink(missing_ok=True)
    raise SystemExit(0)
if args[:2] == ["s3api", "list-objects-v2"]:
    bucket = args[args.index("--bucket") + 1]
    prefix = args[args.index("--prefix") + 1]
    contents = [
        {"Key": str(path.relative_to(root))}
        for path in root.rglob("*")
        if path.is_file() and str(path.relative_to(root)).startswith(prefix)
    ]
    print(json.dumps({"Contents": contents}))
    raise SystemExit(0)
if args[:2] == ["s3api", "delete-object"]:
    key = args[args.index("--key") + 1]
    (root / key).unlink(missing_ok=True)
    raise SystemExit(0)
print("unsupported aws stub invocation: " + " ".join(args), file=sys.stderr)
raise SystemExit(2)
''',
        encoding="utf-8",
    )
    (stubbin / "aws").write_text(
        f'#!/usr/bin/env bash\nexec "{sys.executable}" "{aws_impl}" "$@"\n',
        encoding="utf-8",
    )
    (stubbin / "python3").write_text(
        f'#!/usr/bin/env bash\nexec "{sys.executable}" "$@"\n',
        encoding="utf-8",
    )
    (stubbin / "mpirun").write_text(
        '''#!/usr/bin/env bash
while [[ $# -gt 0 ]]; do
  case "$1" in
    -np) shift 2 ;;
    --allow-run-as-root) shift ;;
    *) exec "$@" ;;
  esac
done
exit 2
''',
        encoding="utf-8",
    )
    for name in ("aws", "python3", "mpirun"):
        (stubbin / name).chmod(0o755)

    fake_binary = tmp_path / "fake_gut_ibm.py"
    fake_binary.write_text(
        f'''#!{sys.executable}
import json
import os
import signal
import sys
from pathlib import Path

import h5py
import numpy as np

def write_output(path, steps):
    with h5py.File(path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("chemistry_placement", data=np.bytes_("host"))
        prov.create_dataset("termination_reason_code", data=np.int32(0))
        summary = handle.create_group("summary")
        for step in steps:
            grp = summary.create_group(f"step_{{step:06d}}")
            grp.create_dataset("time", data=np.float64(step * 60.0))
            grp.create_dataset("step", data=np.int32(step))
            grp.create_dataset("n_total", data=np.int32(100 + step))

def write_checkpoint(path):
    with h5py.File(path, "w") as handle:
        handle.create_group("agents").create_group("step_000120").create_dataset("x", data=np.array([1.0]))
        handle.create_group("grid").create_group("step_000120").create_dataset("carbon", data=np.array([1.0]))

cfg = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
output = Path(cfg["hdf5_file"])
resumed = bool(cfg.get("checkpoint_file"))
if resumed:
    write_output(output, [120, 180, 240, 300, 360])
    print("Step 360 t=21600s dt=60s global_agents=460 mu_avg=0.0 pct=100 rate=1 eta_s=0", flush=True)
else:
    restart_dir = Path(cfg["restart"]["directory"])
    restart_dir.mkdir(parents=True, exist_ok=True)
    write_checkpoint(restart_dir / "step_000120.h5")
    write_output(output, [0, 60, 120, 180])
    print("Step 180 t=10800s dt=60s global_agents=280 mu_avg=0.0 pct=50 rate=1 eta_s=10", flush=True)
    os.kill(os.getpid(), signal.SIGTERM)
''',
        encoding="utf-8",
    )
    fake_binary.chmod(0o755)

    input_key = store / "input" / "input.json"
    input_key.parent.mkdir(parents=True)
    input_key.write_text(
        json.dumps(
            {
                "total_time": 21600.0,
                "gpu_enabled": False,
                "metabolism.uptake_limit": "delivery",
                "hdf5_file": "output.h5",
            }
        ),
        encoding="utf-8",
    )

    base_env = os.environ.copy()
    base_env.update(
        {
            "PATH": str(stubbin) + os.pathsep + base_env.get("PATH", ""),
            "AWS_STUB_ROOT": str(store),
            "INPUT_S3_URI": "s3://bucket/input/input.json",
            "OUTPUT_S3_URI": "s3://bucket/out/output.h5.gz",
            "CHECKPOINT_S3_PREFIX": "s3://bucket/ckpt/",
            "AWS_BATCH_JOB_ID": "job-local",
            "AWS_BATCH_JOB_ATTEMPT": "1",
            "BATCH_JOB_QUEUE": "gutibm-cpu-spot",
            "BATCH_JOB_DEFINITION": "gutibm-f0-cpu",
            "OMP_NUM_THREADS": "1",
            "MPI_RANKS": "1",
            "GUTIBM_BINARY": str(fake_binary),
            "CHECKPOINT_INTERVAL_SECONDS": "1",
            "MEMORY_MIN_AVAILABLE_MB": "1",
            "GPU_MIN_FREE_MB": "0",
        }
    )
    entrypoint = REPO_ROOT / "deploy" / "aws" / "entry.sh"

    attempt1_env = dict(base_env)
    attempt1_env["GUTIBM_WORK_DIR"] = str(tmp_path / "attempt1_work")
    first = subprocess.run(
        ["bash", str(entrypoint)],
        env=attempt1_env,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert first.returncode != 0, first.stderr + first.stdout
    assert (store / "out" / "output.attempt_1.h5.gz").is_file()
    assert (store / "ckpt" / "step_000120.h5").is_file()
    assert (store / "ckpt" / "latest.json").is_file()

    attempt2_env = dict(base_env)
    attempt2_env["AWS_BATCH_JOB_ATTEMPT"] = "2"
    attempt2_env["GUTIBM_WORK_DIR"] = str(tmp_path / "attempt2_work")
    second = subprocess.run(
        ["bash", str(entrypoint)],
        env=attempt2_env,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert second.returncode == 0, second.stderr + second.stdout
    assert (store / "out" / "output.attempt_2.h5.gz").is_file()

    import gzip

    merged_path = tmp_path / "merged_output.h5"
    with gzip.open(store / "out" / "output.h5.gz", "rb") as src, merged_path.open("wb") as dst:
        dst.write(src.read())
    with h5py.File(merged_path, "r") as handle:
        steps = sorted(
            int(name.removeprefix("step_"))
            for name in handle["summary"]
            if name.startswith("step_")
        )
        assert steps == [0, 60, 120, 180, 240, 300, 360]
        metadata = json.loads(handle["run_provenance"]["execution_metadata"][()].decode("utf-8"))
    assert metadata["backend"] == "host"
    assert metadata["delivery_mode"] == "delivery"
    assert metadata["gpu_enabled"] is False
    assert metadata["omp_threads"] == "1"
    assert metadata["mpi_ranks"] == "1"
    assert metadata["hardware_queue"] == "gutibm-cpu-spot"
    assert metadata["job_definition"] == "gutibm-f0-cpu"

    verify_proc = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "deploy" / "aws" / "merge_hdf5_trajectories.py"),
            "--output",
            str(tmp_path / "verify_copy.h5"),
            str(merged_path),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert verify_proc.returncode == 0, verify_proc.stderr
    assert json.loads(verify_proc.stdout)["restart_truncation_rows"] == 0


def test_f0_3_regime_stratified_lock_schema_distinguishes_low_and_high_d(tmp_path: Path) -> None:
    arms = _make_f0_3_matrix(tmp_path)
    for d_val, dt_val, _, path in arms:
        if d_val >= 0.4 and dt_val > 30.0:
            with h5py.File(path, "r+") as handle:
                handle["summary/step_1/events/cumulative_mortality_colicin"][...] = 58

    result = evaluate_f0_3(arms)
    assert result["passed"] is True
    lock = result["bio_dt_lock"]
    assert lock["schema_version"] == "wave_f0_bio_dt_lock.v1"
    assert lock["selection_status"] == "locked_from_signed_27of27_wave_f0"
    assert lock["active_selection"] == "regime_stratified"
    assert lock["regime_stratified"]["low_D"]["locked_bio_dt_s"] == pytest.approx(60.0)
    assert lock["regime_stratified"]["high_D"]["locked_bio_dt_s"] == pytest.approx(15.0)
    assert lock["single"]["locked_bio_dt_s"] == pytest.approx(15.0)
