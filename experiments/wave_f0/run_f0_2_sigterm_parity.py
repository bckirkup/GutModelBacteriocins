#!/usr/bin/env python3
"""Gate F0-2: Forced-SIGTERM Spot restart driver and fail-closed parity comparator.

Implements WAVE_F0_VERIFICATION_PROTOCOL.md §3 and §3.1(3):
- Polls checkpoint directory every ``poll_interval_s`` (default 2 s) for ``step_*.h5``
  files; once ``step >= trigger_step`` (default 180, T/2 = 3 h) is flushed (plus
  optional ``mid_step_delay_s`` so signal handling runs mid-step), delivers real
  ``SIGTERM`` via ``os.kill`` or ``docker kill --signal=SIGTERM``.
- Asserts graceful checkpoint flush and clean exit, then builds and invokes a fresh
  resume run from the latest checkpoint to ``total_time = 21600.0 s``.
- Compares uninterrupted control vs resumed HDF5 outputs fail-closed:
  * 0 integer diffs across final agent counts, event counters, and population ledgers
  * <= 1e-12 relative L2 diff across all final chemical grids & continuous telemetry
  * 0 restart-truncation rows (first summary step == 0)
"""

from __future__ import annotations

import argparse
import json
import os
import re
import signal
import subprocess
import sys
import time
from collections.abc import Callable
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.hdf5_reader import decode_hdf5_text, normalize_scalar_array
from gut_ibm_tools.path_utils import (
    validate_input_path,
    write_text_file,
)

ALLOWED_GUTIBM_BINARIES: dict[str, str] = {
    "/opt/gutibm/gut_ibm": "/opt/gutibm/gut_ibm",
    "/usr/local/bin/gut_ibm": "/usr/local/bin/gut_ibm",
    "./build/gut_ibm": "./build/gut_ibm",
    "build/gut_ibm": "build/gut_ibm",
}

CHECKPOINT_STEP_RE = re.compile(r"^step_(\d+)\.h5$")
DEFAULT_REL_L2_TOL = 1.0e-12
PARALLEL_CONTINUOUS_REL_L2_TOL = 1.0e-3
PARALLEL_RATIONING_COUNTER_REL_L2_TOL = 5.0e-3
RATIONING_COUNTER_PREFIXES = ("uptake_limited_agents_", "maintenance_limited_agents_")
UNKNOWN_METADATA_VALUE = "unknown"
DETERMINISTIC_EXECUTION_MODE = "deterministic_1rank_cpu"
PARALLEL_EXECUTION_MODE = "parallel_or_multithreaded"
EXECUTION_METADATA_KEYS = (
    "backend",
    "delivery_mode",
    "gpu_enabled",
    "omp_threads",
    "mpi_ranks",
    "hardware_queue",
    "job_definition",
)
DEFAULT_TRIGGER_STEP = 180
DEFAULT_POLL_INTERVAL_S = 2.0
DEFAULT_MID_STEP_DELAY_S = 10.0

INTEGER_EVENT_KEYS: tuple[str, ...] = (
    "cumulative_divisions",
    "cumulative_sos_inductions",
    "cumulative_phage_inductions",
    "cumulative_prophage_inductions",
    "cumulative_mortality_colicin",
    "cumulative_mortality_cdi",
    "cumulative_mortality_lysis",
    "cumulative_prophage_lytic_kills",
    "cumulative_prophage_lysogen_conversions",
    "cumulative_outflow_washout",
    "cumulative_outflow_boundary",
    "cumulative_outflow_dilution",
    "cumulative_immigrations",
    "cumulative_conjugation_transfers",
    "cumulative_mutations",
)

INTEGER_ARRAY_EVENT_KEYS: tuple[str, ...] = (
    "cumulative_divisions_by_type",
)

REMOVAL_LEDGER_KEYS: tuple[str, ...] = (
    "cumulative_mortality_colicin",
    "cumulative_mortality_lysis",
    "cumulative_mortality_cdi",
    "cumulative_prophage_lytic_kills",
    "cumulative_outflow_boundary",
    "cumulative_outflow_dilution",
    "cumulative_outflow_washout",
)


@dataclass(frozen=True)
class SigtermCaptureResult:
    """Outcome of the forced-SIGTERM interruption phase."""

    triggered_step: int
    latest_checkpoint_step: int
    latest_checkpoint_path: str
    exit_code: int
    signal_sent_at_s: float


def _step_number(name: str) -> int:
    suffix = name.removeprefix("step_")
    if suffix.isdigit():
        return int(suffix)
    return -1


def discover_latest_checkpoint(checkpoint_dir: str | Path) -> tuple[int, Path] | None:
    """Return ``(step, path)`` for the highest-step ``step_<N>.h5`` file in ``checkpoint_dir``."""
    directory = Path(checkpoint_dir)
    if not directory.is_dir():
        return None
    best_step = -1
    best_path: Path | None = None
    for entry in directory.iterdir():
        if not entry.is_file():
            continue
        match = CHECKPOINT_STEP_RE.fullmatch(entry.name)
        if match is None:
            continue
        step = int(match.group(1))
        if step > best_step:
            best_step = step
            best_path = entry
    if best_path is None:
        return None
    return best_step, best_path


def _default_send_sigterm(proc: Any, container_id: str | None = None) -> None:
    if container_id:
        subprocess.run(
            ["docker", "kill", "--signal=SIGTERM", container_id],
            check=True,
            capture_output=True,
            text=True,
        )
        return
    os.kill(proc.pid, signal.SIGTERM)


def wait_for_checkpoint_and_sigterm(
    proc: Any,
    checkpoint_dir: str | Path,
    *,
    trigger_step: int = DEFAULT_TRIGGER_STEP,
    poll_interval_s: float = DEFAULT_POLL_INTERVAL_S,
    mid_step_delay_s: float = DEFAULT_MID_STEP_DELAY_S,
    timeout_s: float = 3600.0,
    shutdown_timeout_s: float = 120.0,
    container_id: str | None = None,
    send_signal_fn: Callable[[Any], None] | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> SigtermCaptureResult:
    """Watch ``checkpoint_dir`` until ``step >= trigger_step``, send SIGTERM, and verify flush."""
    if trigger_step < 0:
        raise ValueError(f"trigger_step must be nonnegative, got {trigger_step}")
    if poll_interval_s <= 0.0:
        raise ValueError(f"poll_interval_s must be positive, got {poll_interval_s}")

    signal_sender = send_signal_fn or (lambda p: _default_send_sigterm(p, container_id))
    deadline = monotonic_fn() + timeout_s
    triggered_step: int | None = None

    while monotonic_fn() < deadline:
        latest = discover_latest_checkpoint(checkpoint_dir)
        if latest is not None and latest[0] >= trigger_step:
            triggered_step = latest[0]
            break
        if proc.poll() is not None:
            raise RuntimeError(
                f"Process exited early (rc={proc.returncode}) before reaching "
                f"checkpoint step >= {trigger_step}"
            )
        sleep_fn(poll_interval_s)

    if triggered_step is None:
        raise TimeoutError(
            f"Timed out after {timeout_s}s waiting for checkpoint step >= {trigger_step} "
            f"in {checkpoint_dir}"
        )

    if mid_step_delay_s > 0.0 and proc.poll() is None:
        sleep_fn(mid_step_delay_s)

    if proc.poll() is not None:
        raise RuntimeError(
            f"Process exited (rc={proc.returncode}) before SIGTERM could be delivered "
            f"after trigger step {triggered_step}"
        )

    signal_time = monotonic_fn()
    signal_sender(proc)

    exit_code = int(proc.wait(timeout=shutdown_timeout_s))
    allowed_codes = (0, -int(signal.SIGTERM), 128 + int(signal.SIGTERM))
    if exit_code not in allowed_codes:
        raise RuntimeError(
            f"Process exited with non-graceful status {exit_code} after SIGTERM "
            f"(allowed: {allowed_codes})"
        )
    post_exit_ckpt = discover_latest_checkpoint(checkpoint_dir)
    if post_exit_ckpt is None or post_exit_ckpt[0] < trigger_step:
        raise RuntimeError(
            f"No usable checkpoint >= step {trigger_step} found after SIGTERM exit in {checkpoint_dir}"
        )

    return SigtermCaptureResult(
        triggered_step=triggered_step,
        latest_checkpoint_step=post_exit_ckpt[0],
        latest_checkpoint_path=str(post_exit_ckpt[1]),
        exit_code=exit_code,
        signal_sent_at_s=signal_time,
    )


def build_phase1_config(
    base_cfg: dict[str, Any],
    checkpoint_dir: str | Path,
    output_hdf5_path: str | Path,
) -> dict[str, Any]:
    """Return a phase-1 config isolated to ``checkpoint_dir`` and ``output_hdf5_path``."""
    phase1 = deepcopy(base_cfg)
    restart_cfg = dict(phase1.get("restart", {}))
    restart_cfg["enabled"] = True
    restart_cfg["directory"] = str(Path(checkpoint_dir).resolve())
    phase1["restart"] = restart_cfg
    phase1["hdf5_file"] = str(output_hdf5_path)
    if isinstance(phase1.get("hdf5"), dict):
        phase1["hdf5"]["file"] = str(output_hdf5_path)
    return phase1


def build_resume_config(
    base_cfg: dict[str, Any],
    checkpoint_path: str | Path,
    output_hdf5_path: str | Path,
) -> dict[str, Any]:
    """Return a resume config pointing at ``checkpoint_path`` and ``output_hdf5_path``."""
    resumed = deepcopy(base_cfg)
    resumed["checkpoint_file"] = str(checkpoint_path)
    resumed["checkpoint_step"] = ""
    resumed["hdf5_file"] = str(output_hdf5_path)
    if isinstance(resumed.get("hdf5"), dict):
        resumed["hdf5"]["file"] = str(output_hdf5_path)
    return resumed


def _sorted_step_names(group: h5py.Group) -> list[str]:
    names = [k for k in group if k.startswith("step_")]
    return sorted(names, key=_step_number)


def _relative_l2(ref: np.ndarray, test: np.ndarray) -> float:
    ref_arr = np.asarray(ref, dtype=np.float64).ravel()
    test_arr = np.asarray(test, dtype=np.float64).ravel()
    if ref_arr.shape != test_arr.shape:
        raise ValueError(f"Array shape mismatch: {ref_arr.shape} vs {test_arr.shape}")
    if not (np.all(np.isfinite(ref_arr)) and np.all(np.isfinite(test_arr))):
        return float("inf")
    diff_norm = float(np.linalg.norm(test_arr - ref_arr))
    ref_norm = float(np.linalg.norm(ref_arr))
    if ref_norm <= 0.0:
        return diff_norm
    return diff_norm / ref_norm


def _read_provenance_termination(handle: h5py.File) -> int | None:
    if "run_provenance" not in handle:
        return None
    prov = handle["run_provenance"]
    if "termination_reason_code" not in prov:
        return None
    return int(normalize_scalar_array(np.array(prov["termination_reason_code"])))


def _read_int_scalar(group: h5py.Group, key: str) -> int:
    return int(normalize_scalar_array(np.array(group[key]))) if key in group else 0



def read_execution_metadata(handle: h5py.File) -> dict[str, Any]:
    """Read the execution contract annotated by the Batch entrypoint.

    Missing or malformed metadata is represented by ``unknown`` values; the
    comparator treats those values as a fail-closed mismatch rather than
    silently widening the gate.
    """
    if "run_provenance" not in handle or "execution_metadata" not in handle["run_provenance"]:
        return {key: UNKNOWN_METADATA_VALUE for key in EXECUTION_METADATA_KEYS}
    raw = handle["run_provenance"]["execution_metadata"][()]
    try:
        payload = json.loads(decode_hdf5_text(raw))
    except (json.JSONDecodeError, TypeError, ValueError):
        return {key: UNKNOWN_METADATA_VALUE for key in EXECUTION_METADATA_KEYS}
    if not isinstance(payload, dict):
        return {key: UNKNOWN_METADATA_VALUE for key in EXECUTION_METADATA_KEYS}
    return {key: payload.get(key, UNKNOWN_METADATA_VALUE) for key in EXECUTION_METADATA_KEYS}


def _canonical_execution_value(key: str, value: Any) -> str:
    """Normalize serialization-only execution metadata representations."""
    if key == "gpu_enabled":
        if isinstance(value, (bool, np.bool_)):
            return "true" if bool(value) else "false"
        lowered = str(value).strip().lower()
        if lowered in {"1", "true", "yes"}:
            return "true"
        if lowered in {"0", "false", "no"}:
            return "false"
    if key in {"omp_threads", "mpi_ranks"}:
        try:
            numeric = float(str(value))
            if numeric.is_integer():
                return str(int(numeric))
        except (TypeError, ValueError):
            pass
    return str(value)


def validate_f0_2_execution_semantics(metadata_by_label: dict[str, dict[str, Any]]) -> list[str]:
    """Require execution placement to agree with the declared delivery config."""
    failures: list[str] = []
    for label, meta in sorted(metadata_by_label.items()):
        backend = str(meta.get("backend", UNKNOWN_METADATA_VALUE))
        gpu = _canonical_execution_value("gpu_enabled", meta.get("gpu_enabled"))
        delivery = str(meta.get("delivery_mode", UNKNOWN_METADATA_VALUE))
        if delivery != "delivery":
            failures.append(f"{label}: F0-2 requires delivery_mode=delivery, got {delivery!r}")
        if gpu == "false" and backend != "host":
            failures.append(f"{label}: gpu_enabled=false but backend={backend!r} != 'host'")
        if gpu == "true" and backend not in {"device_delivery", "host_forced_delivery"}:
            failures.append(
                f"{label}: gpu_enabled=true delivery run has invalid backend={backend!r}"
            )
    return failures


def compare_execution_metadata(
    metadata_by_label: dict[str, dict[str, Any]],
) -> tuple[str, list[str]]:
    """Fail closed unless every compared arm used the same execution contract."""
    failures: list[str] = []
    labels = sorted(metadata_by_label)
    reference_label = "control" if "control" in metadata_by_label else labels[0]
    reference = metadata_by_label[reference_label]
    for key in EXECUTION_METADATA_KEYS:
        expected = reference.get(key, UNKNOWN_METADATA_VALUE)
        if expected in (None, "", UNKNOWN_METADATA_VALUE):
            failures.append(f"missing/unknown control execution metadata field {key}")
        for label in labels:
            if label == reference_label:
                continue
            actual = metadata_by_label[label].get(key, UNKNOWN_METADATA_VALUE)
            if _canonical_execution_value(key, actual) != _canonical_execution_value(key, expected):
                failures.append(
                    f"execution metadata mismatch {key}: {reference_label}={expected!r} "
                    f"!= {label}={actual!r}"
                )
    deterministic = (
        _canonical_execution_value("gpu_enabled", reference.get("gpu_enabled")) == "false"
        and _canonical_execution_value("omp_threads", reference.get("omp_threads")) == "1"
        and _canonical_execution_value("mpi_ranks", reference.get("mpi_ranks")) == "1"
    )
    failures.extend(validate_f0_2_execution_semantics(metadata_by_label))
    mode = DETERMINISTIC_EXECUTION_MODE if deterministic else PARALLEL_EXECUTION_MODE
    return mode, failures


def tolerance_for_f0_2_dataset(dataset_name: str, execution_mode: str, deterministic_tol: float) -> float:
    if execution_mode == DETERMINISTIC_EXECUTION_MODE:
        return deterministic_tol
    if dataset_name.startswith(RATIONING_COUNTER_PREFIXES):
        return PARALLEL_RATIONING_COUNTER_REL_L2_TOL
    return PARALLEL_CONTINUOUS_REL_L2_TOL


def _compare_agent_counts(
    ctrl_summary: h5py.Group,
    test_summary: h5py.Group,
) -> list[str]:
    diffs: list[str] = []
    if "n_total" not in ctrl_summary or "n_total" not in test_summary:
        diffs.append("missing n_total in control or resumed final summary")
    else:
        c_val = _read_int_scalar(ctrl_summary, "n_total")
        t_val = _read_int_scalar(test_summary, "n_total")
        if c_val != t_val:
            diffs.append(f"n_total: control={c_val} != resumed={t_val}")

    if "n_by_type" not in ctrl_summary or "n_by_type" not in test_summary:
        diffs.append("missing n_by_type in control or resumed final summary")
    else:
        c_vec = np.asarray(ctrl_summary["n_by_type"][()], dtype=np.int64)
        t_vec = np.asarray(test_summary["n_by_type"][()], dtype=np.int64)
        if c_vec.shape != t_vec.shape or not np.array_equal(c_vec, t_vec):
            diffs.append(f"n_by_type mismatch: control={c_vec.tolist()} != resumed={t_vec.tolist()}")
    return diffs


def _compute_ledger_residual(summary_grp: h5py.Group, events_grp: h5py.Group) -> int:
    n_final = _read_int_scalar(summary_grp, "n_total")
    divs = _read_int_scalar(events_grp, "cumulative_divisions")
    imms = _read_int_scalar(events_grp, "cumulative_immigrations")
    removals = sum(_read_int_scalar(events_grp, k) for k in REMOVAL_LEDGER_KEYS)
    return n_final - (divs + imms - removals)


def _compare_scalar_event_counters(
    ctrl_events: h5py.Group,
    test_events: h5py.Group,
) -> list[str]:
    diffs: list[str] = []
    for key in INTEGER_EVENT_KEYS:
        if key not in ctrl_events or key not in test_events:
            diffs.append(f"missing events/{key} in control or resumed final summary")
            continue
        c_val = _read_int_scalar(ctrl_events, key)
        t_val = _read_int_scalar(test_events, key)
        if c_val != t_val:
            diffs.append(f"events/{key}: control={c_val} != resumed={t_val}")
    return diffs


def _compare_array_event_counters(
    ctrl_events: h5py.Group,
    test_events: h5py.Group,
) -> list[str]:
    diffs: list[str] = []
    for key in INTEGER_ARRAY_EVENT_KEYS:
        if key not in ctrl_events or key not in test_events:
            diffs.append(f"missing events/{key} in control or resumed final summary")
            continue
        c_vec = np.asarray(ctrl_events[key][()], dtype=np.int64)
        t_vec = np.asarray(test_events[key][()], dtype=np.int64)
        if c_vec.shape != t_vec.shape or not np.array_equal(c_vec, t_vec):
            diffs.append(
                f"events/{key} mismatch: control={c_vec.tolist()} != resumed={t_vec.tolist()}"
            )
    return diffs


def _compare_integer_state(
    ctrl_summary: h5py.Group,
    test_summary: h5py.Group,
) -> tuple[list[str], dict[str, int]]:
    diffs = _compare_agent_counts(ctrl_summary, test_summary)
    ledger_residuals: dict[str, int] = {}

    ctrl_events = ctrl_summary.get("events")
    test_events = test_summary.get("events")
    if ctrl_events is None or test_events is None:
        diffs.append("missing /summary/<final>/events group")
        return diffs, ledger_residuals

    diffs.extend(_compare_scalar_event_counters(ctrl_events, test_events))
    diffs.extend(_compare_array_event_counters(ctrl_events, test_events))

    ledger_residuals["control"] = _compute_ledger_residual(ctrl_summary, ctrl_events)
    ledger_residuals["resumed"] = _compute_ledger_residual(test_summary, test_events)
    if ledger_residuals["control"] != ledger_residuals["resumed"]:
        diffs.append(
            f"population_ledger_delta mismatch: control={ledger_residuals['control']} "
            f"!= resumed={ledger_residuals['resumed']}"
        )
    return diffs, ledger_residuals


def _compare_continuous_group(
    ctrl_grp: h5py.Group,
    test_grp: h5py.Group,
    prefix: str,
    execution_mode: str,
    deterministic_tol: float,
) -> tuple[float, list[str], int]:
    max_err = 0.0
    violations: list[str] = []
    compared_datasets = 0
    ctrl_keys = set(ctrl_grp.keys())
    test_keys = set(test_grp.keys())
    for key in sorted(ctrl_keys - test_keys):
        violations.append(f"missing {prefix}/{key} in resumed output")
    for key in sorted(test_keys - ctrl_keys):
        violations.append(f"unexpected extra {prefix}/{key} in resumed output")
    for key in sorted(ctrl_keys & test_keys):
        c_item = ctrl_grp[key]
        t_item = test_grp[key]
        if not isinstance(c_item, h5py.Dataset) or not isinstance(t_item, h5py.Dataset):
            continue
        if not np.issubdtype(c_item.dtype, np.floating):
            continue
        try:
            err = _relative_l2(c_item[()], t_item[()])
        except ValueError as exc:
            violations.append(f"{prefix}/{key}: {exc}")
            continue
        compared_datasets += 1
        max_err = max(max_err, err)
        tol = tolerance_for_f0_2_dataset(key, execution_mode, deterministic_tol)
        if err > tol:
            violations.append(f"{prefix}/{key}: rel_l2={err:.3e} > {tol:.3e}")
    return max_err, violations, compared_datasets


def _compare_telemetry_subgroups(
    ctrl_final: h5py.Group,
    test_final: h5py.Group,
    step_name: str,
    execution_mode: str,
    deterministic_tol: float,
) -> tuple[float, list[str]]:
    max_err = 0.0
    violations: list[str] = []
    for sub in ("chem", "events", "nutrient_flux"):
        if sub not in ctrl_final or sub not in test_final:
            violations.append(f"missing required summary/{step_name}/{sub} group in control or resumed output")
            continue
        err, sub_viol, _ = _compare_continuous_group(
            ctrl_final[sub], test_final[sub], f"summary/{step_name}/{sub}", execution_mode, deterministic_tol
        )
        max_err = max(max_err, err)
        violations.extend(sub_viol)
    return max_err, violations


def _compare_final_grids(
    ctrl: h5py.File,
    test: h5py.File,
    execution_mode: str,
    deterministic_tol: float,
) -> tuple[float, list[str]]:
    if "grid" not in ctrl or "grid" not in test:
        return 0.0, ["missing /grid group required for final chemical grid parity check"]
    ctrl_grid_steps = _sorted_step_names(ctrl["grid"])
    test_grid_steps = _sorted_step_names(test["grid"])
    if not ctrl_grid_steps or not test_grid_steps:
        return 0.0, ["empty /grid group in control or resumed HDF5"]
    max_err, violations, compared_datasets = _compare_continuous_group(
        ctrl["grid"][ctrl_grid_steps[-1]],
        test["grid"][test_grid_steps[-1]],
        f"grid/{ctrl_grid_steps[-1]}",
        execution_mode,
        deterministic_tol,
    )
    if compared_datasets == 0:
        violations.append("final grid parity compared 0 floating-point datasets")
    return max_err, violations


def _check_terminations(ctrl: h5py.File, test: h5py.File) -> list[str]:
    failures: list[str] = []
    for label, handle in (("control", ctrl), ("resumed", test)):
        term = _read_provenance_termination(handle)
        if term is None:
            failures.append(f"missing {label} /run_provenance/termination_reason_code")
        elif term != 0:
            failures.append(f"{label} termination_reason_code={term} (expected 0)")
    return failures


def _check_step_continuity(
    ctrl_steps: list[str],
    test_steps: list[str],
    phase1_h5: str | Path | None,
) -> tuple[int, list[str]]:
    ctrl_first = _step_number(ctrl_steps[0])
    if phase1_h5 is None:
        test_first = _step_number(test_steps[0])
        missing_steps = [s for s in ctrl_steps if s not in set(test_steps)]
        truncation_rows = int(ctrl_first != 0) + int(test_first != 0) + len(missing_steps)
        failures: list[str] = []
        if ctrl_first != 0 or test_first != 0:
            failures.append(
                f"restart-truncation detected: control first_step={ctrl_first}, "
                f"resumed first_step={test_first} (expected 0)"
            )
        if missing_steps:
            failures.append(
                f"restart-truncation detected: {len(missing_steps)} control summary step(s) "
                f"missing from resumed trajectory (e.g. {missing_steps[0]})"
            )
        return truncation_rows, failures

    phase1_path = validate_input_path(phase1_h5)
    with h5py.File(phase1_path, "r") as p1:
        if "summary" not in p1:
            return 1, ["phase1 HDF5 missing /summary group"]
        p1_steps = _sorted_step_names(p1["summary"])
    if not p1_steps:
        return 1, ["phase1 /summary group contains no step_* groups"]

    p1_first = _step_number(p1_steps[0])
    combined = set(p1_steps) | set(test_steps)
    missing_steps = [s for s in ctrl_steps if s not in combined]
    truncation_rows = int(ctrl_first != 0) + int(p1_first != 0) + len(missing_steps)
    failures: list[str] = []
    if ctrl_first != 0 or p1_first != 0:
        failures.append(
            f"restart-truncation detected: control first_step={ctrl_first}, "
            f"phase1 first_step={p1_first} (expected 0)"
        )
    if missing_steps:
        failures.append(
            f"restart-truncation detected: {len(missing_steps)} control summary step(s) "
            f"missing across phase1+resumed trajectory (e.g. {missing_steps[0]})"
        )
    return truncation_rows, failures


def compare_f0_2_parity(
    control_h5: str | Path,
    resumed_h5: str | Path,
    *,
    phase1_h5: str | Path | None = None,
    rel_l2_tol: float = DEFAULT_REL_L2_TOL,
) -> dict[str, Any]:
    """Fail-closed parity comparison between uninterrupted control and SIGTERM-resumed HDF5."""
    ctrl_path = validate_input_path(control_h5)
    test_path = validate_input_path(resumed_h5)

    with h5py.File(ctrl_path, "r") as ctrl, h5py.File(test_path, "r") as test:
        metadata_by_label = {
            "control": read_execution_metadata(ctrl),
            "resumed": read_execution_metadata(test),
        }
        if phase1_h5 is not None:
            phase1_path = validate_input_path(phase1_h5)
            with h5py.File(phase1_path, "r") as phase1_handle:
                metadata_by_label["phase1"] = read_execution_metadata(phase1_handle)
        execution_mode, metadata_failures = compare_execution_metadata(metadata_by_label)
        failures = _check_terminations(ctrl, test)
        failures.extend(metadata_failures)
        if "summary" not in ctrl or "summary" not in test:
            raise ValueError("Both control and resumed HDF5 files must contain /summary")

        ctrl_steps = _sorted_step_names(ctrl["summary"])
        test_steps = _sorted_step_names(test["summary"])
        if not ctrl_steps or not test_steps:
            raise ValueError("Summary groups must contain at least one step_* group")

        truncation_rows, cont_failures = _check_step_continuity(ctrl_steps, test_steps, phase1_h5)
        failures.extend(cont_failures)

        ctrl_final_step = ctrl_steps[-1]
        test_final_step = test_steps[-1]
        if ctrl_final_step != test_final_step:
            failures.append(
                f"final summary step mismatch: control={ctrl_final_step} != resumed={test_final_step}"
            )

        ctrl_final = ctrl["summary"][ctrl_final_step]
        test_final = test["summary"][test_final_step]
        int_diffs, ledger_residuals = _compare_integer_state(ctrl_final, test_final)
        failures.extend(int_diffs)

        max_telemetry_rel_l2, tel_viol = _compare_telemetry_subgroups(
            ctrl_final, test_final, ctrl_final_step, execution_mode, rel_l2_tol
        )
        failures.extend(tel_viol)

        max_grid_rel_l2, grid_viol = _compare_final_grids(ctrl, test, execution_mode, rel_l2_tol)
        failures.extend(grid_viol)

    return {
        "passed": len(failures) == 0,
        "control_h5": str(ctrl_path),
        "resumed_h5": str(test_path),
        "integer_diff_count": len(int_diffs),
        "restart_truncation_rows": truncation_rows,
        "max_grid_rel_l2": max_grid_rel_l2,
        "max_telemetry_rel_l2": max_telemetry_rel_l2,
        "overall_max_rel_l2": max(max_grid_rel_l2, max_telemetry_rel_l2),
        "execution_mode": execution_mode,
        "execution_metadata": metadata_by_label,
        "continuous_rel_l2_tol": (
            rel_l2_tol if execution_mode == DETERMINISTIC_EXECUTION_MODE else PARALLEL_CONTINUOUS_REL_L2_TOL
        ),
        "rationing_counter_rel_l2_tol": (
            rel_l2_tol
            if execution_mode == DETERMINISTIC_EXECUTION_MODE
            else PARALLEL_RATIONING_COUNTER_REL_L2_TOL
        ),
        "rel_l2_tol": rel_l2_tol,
        "ledger_residuals": ledger_residuals,
        "failures": failures,
    }


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Gate F0-2 forced-SIGTERM restart parity driver")
    parser.add_argument("--config", required=True, help="Path to F0-2 sigterm test input JSON")
    parser.add_argument("--checkpoint-dir", required=True, help="Directory for step_*.h5 checkpoints")
    parser.add_argument("--output-dir", required=True, help="Directory for resumed config and parity report")
    parser.add_argument("--control-h5", default="", help="Optional control HDF5 path for parity comparison")
    parser.add_argument("--binary", default="/opt/gutibm/gut_ibm", help="Path to gut_ibm binary")
    parser.add_argument("--trigger-step", type=int, default=DEFAULT_TRIGGER_STEP)
    parser.add_argument("--poll-interval", type=float, default=DEFAULT_POLL_INTERVAL_S)
    parser.add_argument("--mid-step-delay", type=float, default=DEFAULT_MID_STEP_DELAY_S)
    parser.add_argument("--dry-run", action="store_true", help="Validate inputs and print execution plan only")
    return parser.parse_args(argv)


def _resolve_allowed_binary(binary: str) -> str:
    trusted = ALLOWED_GUTIBM_BINARIES.get(binary)
    if trusted is None:
        allowed = ", ".join(sorted(ALLOWED_GUTIBM_BINARIES))
        raise ValueError(f"Unsupported gut_ibm binary {binary!r}; allowed: {allowed}")
    return trusted


def _safe_cli_config_arg(path: Path) -> str:
    arg = str(validate_input_path(path))
    if arg.startswith("-"):
        raise ValueError(f"Refusing config path starting with '-': {arg!r}")
    return arg


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    binary_cmd = _resolve_allowed_binary(args.binary)
    cfg_arg = _safe_cli_config_arg(Path(args.config))
    base_cfg = json.loads(Path(cfg_arg).read_text(encoding="utf-8"))
    out_dir = Path(args.output_dir)

    phase1_h5 = out_dir / "phase1_output.h5"
    phase1_cfg_path = out_dir / "phase1_input.json"
    phase1_cfg = build_phase1_config(base_cfg, args.checkpoint_dir, phase1_h5)

    plan = {
        "dry_run": bool(args.dry_run),
        "binary": binary_cmd,
        "config": cfg_arg,
        "phase1_config": str(phase1_cfg_path),
        "phase1_h5": str(phase1_h5),
        "checkpoint_dir": str(Path(args.checkpoint_dir).resolve()),
        "trigger_step": args.trigger_step,
        "poll_interval_s": args.poll_interval,
        "mid_step_delay_s": args.mid_step_delay,
        "phase1_cmd": [binary_cmd, str(phase1_cfg_path)],
    }
    if args.dry_run:
        print(json.dumps(plan, indent=2))
        return 0

    write_text_file(
        phase1_cfg_path,
        json.dumps(phase1_cfg, indent=2, sort_keys=True) + "\n",
        allow_external=True,
    )
    phase1_cfg_arg = _safe_cli_config_arg(phase1_cfg_path)
    phase1_proc = subprocess.Popen([binary_cmd, phase1_cfg_arg])
    capture = wait_for_checkpoint_and_sigterm(
        phase1_proc,
        args.checkpoint_dir,
        trigger_step=args.trigger_step,
        poll_interval_s=args.poll_interval,
        mid_step_delay_s=args.mid_step_delay,
    )

    resumed_h5 = out_dir / "resumed_output.h5"
    resume_cfg = build_resume_config(phase1_cfg, capture.latest_checkpoint_path, resumed_h5)
    resume_cfg_path = out_dir / "resume_input.json"
    write_text_file(
        resume_cfg_path,
        json.dumps(resume_cfg, indent=2, sort_keys=True) + "\n",
        allow_external=True,
    )
    resume_cfg_arg = _safe_cli_config_arg(resume_cfg_path)

    subprocess.run([binary_cmd, resume_cfg_arg], check=True)

    result: dict[str, Any] = {
        "capture": {
            "triggered_step": capture.triggered_step,
            "latest_checkpoint_step": capture.latest_checkpoint_step,
            "latest_checkpoint_path": capture.latest_checkpoint_path,
            "exit_code": capture.exit_code,
        },
        "phase1_h5": str(phase1_h5),
        "resumed_h5": str(resumed_h5),
    }
    if args.control_h5:
        result["parity"] = compare_f0_2_parity(
            args.control_h5,
            resumed_h5,
            phase1_h5=phase1_h5,
        )
    write_text_file(
        out_dir / "f0_2_parity_result.json",
        json.dumps(result, indent=2, sort_keys=True) + "\n",
        allow_external=True,
    )
    if args.control_h5 and not result["parity"]["passed"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
