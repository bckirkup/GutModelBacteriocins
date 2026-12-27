#!/usr/bin/env python3
"""Bounded exact-image Wave F4b startup/telemetry smoke.

Diagnostic-only: runs short local containers from the immutable archival image,
never submits AWS Batch jobs, and deletes no evidence except uncommitted raw HDF5
outputs after extracting schema/telemetry metrics.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)
from wave_f2.verify_local_startup_smoke import (
    TOPOLOGY_XML,
    docker_inspect_digest,
    run_exact_image,
)

from wave_f4.evaluators import inspect_wave_f4_arm_hdf5

EXECUTION_SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
SMOKE_SEED = 20280501
TARGET_CELLS: tuple[tuple[str, str, str, str], ...] = (
    ("F4b_primary", "susceptible", "null", "1pM"),
    ("F4b_primary", "susceptible", "cole2", "1pM"),
    ("F4b_primary", "susceptible", "cole2", "1uM"),
    ("F4b_primary", "susceptible", "cole2_kill_null", "1pM"),
    ("F4b_primary", "susceptible", "matched_non_dnase_comparator", "1pM"),
    ("F4b_interaction", "inducible_lysogen", "cole2", "1pM"),
    ("F4b_interaction", "inducible_lysogen", "cole2", "1uM"),
    ("F4b_interaction", "inducible_lysogen", "cole2_kill_null", "1pM"),
    ("F4b_interaction", "inducible_lysogen", "matched_non_dnase_comparator", "1pM"),
    ("F4b_interaction", "susceptible", "cole2_sublethal_dnase", "1pM"),
)
REQUIRED_TELEMETRY_KEYS: tuple[str, ...] = (
    "cumulative_prophage_inductions",
    "cumulative_prophage_lytic_kills",
    "cumulative_prophage_lysogen_conversions",
    "cumulative_virions_released",
    "cumulative_prophage_inducible_bacterium_seconds",
    "cumulative_prophage_spontaneous_expected_events",
    "cumulative_prophage_nuclease_expected_events",
    "cumulative_prophage_ros_expected_events",
    "cumulative_prophage_exogenous_expected_events",
    "cumulative_prophage_expected_events_total",
    "cumulative_sos_inductions",
    "cumulative_sos_eligible_bacterium_seconds",
    "cumulative_sos_basal_expected_events",
    "cumulative_sos_post_division_expected_events",
    "cumulative_sos_nuclease_cross_expected_events",
    "cumulative_sos_ros_expected_events",
    "cumulative_sos_expected_events_total",
)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")


def load_manifest(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def select_representative_arms(manifests: list[dict[str, Any]]) -> list[dict[str, Any]]:
    selected: list[dict[str, Any]] = []
    for sub_wave, producer_state, treatment, b12_label in TARGET_CELLS:
        manifest = next((item for item in manifests if item.get("sub_wave") == sub_wave), None)
        if manifest is None:
            raise ValueError(f"missing manifest for {sub_wave}")
        matches = [
            arm
            for arm in manifest.get("arms", [])
            if arm.get("producer_state") == producer_state
            and arm.get("treatment") == treatment
            and arm.get("b12_label") == b12_label
            and int(arm.get("seed", -1)) == SMOKE_SEED
        ]
        if len(matches) != 1:
            raise ValueError(
                f"expected exactly one smoke arm for {(sub_wave, producer_state, treatment, b12_label)}, got {len(matches)}"
            )
        selected.append(dict(matches[0]))
    return selected


def read_hdf5_metrics(path: Path) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        prov = handle["run_provenance"]
        summary_steps = sorted(
            [name for name in handle["summary"] if name.startswith("step_")],
            key=lambda name: int(name.removeprefix("step_")),
        )
        final_events = handle["summary"][summary_steps[-1]]["events"]
        missing_telemetry = sorted(key for key in REQUIRED_TELEMETRY_KEYS if key not in final_events)
        return {
            "git_sha": prov["git_sha"][()].decode("utf-8"),
            "gpu_compiled": bool(prov["gpu_compiled"][()].reshape(-1)[0]),
            "chemistry_placement": prov["chemistry_placement"][()].decode("utf-8"),
            "termination_reason_code": int(prov["termination_reason_code"][()].reshape(-1)[0]),
            "termination_step": int(prov["termination_step"][()].reshape(-1)[0]),
            "termination_time_s": float(prov["termination_time"][()].reshape(-1)[0]),
            "summary_first_step": int(summary_steps[0].removeprefix("step_")),
            "summary_final_step": int(summary_steps[-1].removeprefix("step_")),
            "summary_step_count": len(summary_steps),
            "missing_telemetry_keys": missing_telemetry,
        }


def prepare_input(
    config_path: Path,
    workspace: Path,
    input_name: str,
    total_time_s: float,
    expected_config_sha256: str,
) -> None:
    raw_bytes = validate_input_path(config_path).read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if digest != expected_config_sha256:
        raise ValueError(
            f"config checksum mismatch: manifest expects {expected_config_sha256}, file is {digest}"
        )
    config = json.loads(raw_bytes.decode("utf-8"))
    config["total_time"] = float(total_time_s)
    config["hdf5_file"] = f"/work/{input_name}.h5"
    config.setdefault("hdf5", {}).setdefault("schedule", {})["summary"] = 1
    config["hdf5"]["schedule"]["agents"] = 1
    write_json(workspace / f"{input_name}.json", config)


def nonstatistical_evaluator_failures(evaluator: dict[str, Any]) -> list[str]:
    """Exclude short-horizon Poisson noise while preserving schema/conservation failures."""
    return [
        failure
        for failure in evaluator.get("failures", [])
        if not str(failure).startswith(("prophage:", "sos:"))
    ]


def smoke_exception_result(
    arm: dict[str, Any],
    input_name: str,
    exc: Exception,
) -> dict[str, Any]:
    arm_id = str(arm.get("arm_id", "unknown"))
    error = f"{type(exc).__name__}: {exc}"[:500]
    checks = {"smoke_exception_free": False}
    return {
        "arm_id": arm_id,
        "sub_wave": arm.get("sub_wave"),
        "producer_state": arm.get("producer_state"),
        "treatment": arm.get("treatment"),
        "b12_label": arm.get("b12_label"),
        "seed": arm.get("seed"),
        "run": {},
        "metrics": {},
        "evaluator": {
            "conservation_ok": None,
            "termination_reason_code": None,
            "poisson_prophage_passed": None,
            "poisson_sos_passed": None,
            "failures": [],
            "nonstatistical_failures": [],
            "short_horizon_poisson_diagnostic_not_production_gate": True,
        },
        "gpu_active_locally": False,
        "cuda_fallback_observed": False,
        "checks": checks,
        "failures": [f"{arm_id}:smoke_exception_free"],
        "error": error,
        "stdout_excerpt": "",
        "stderr_excerpt": "",
        "input_name": input_name,
    }


def smoke_one(
    config_root: Path,
    workspace: Path,
    arm: dict[str, Any],
    total_time_s: float,
    position: int,
) -> dict[str, Any]:
    input_name = f"f4b_smoke_{position:02d}"
    try:
        return run_smoke_one(config_root, workspace, arm, total_time_s, input_name)
    except (ValueError, KeyError, OSError, RuntimeError, TypeError, subprocess.SubprocessError) as exc:
        return smoke_exception_result(arm, input_name, exc)


def run_smoke_one(
    config_root: Path,
    workspace: Path,
    arm: dict[str, Any],
    total_time_s: float,
    input_name: str,
) -> dict[str, Any]:
    arm_id = str(arm["arm_id"])
    config_path = validate_input_path_within(config_root, str(arm["relative_config_path"]))
    prepare_input(
        config_path,
        workspace,
        input_name,
        total_time_s,
        str(arm["config_sha256"]),
    )
    run = run_exact_image(workspace, input_name)
    stdout_text = (workspace / f"{input_name}.stdout.txt").read_text(encoding="utf-8")
    stderr_text = (workspace / f"{input_name}.stderr.txt").read_text(encoding="utf-8")
    h5_path = workspace / f"{input_name}.h5"
    metrics: dict[str, Any] = {}
    evaluator: dict[str, Any] = {}
    if run["returncode"] == 0 and h5_path.exists():
        metrics = read_hdf5_metrics(h5_path)
        evaluator = inspect_wave_f4_arm_hdf5(h5_path)
    checks = {
        "smoke_exception_free": True,
        "returncode_zero": run["returncode"] == 0,
        "output_h5_exists": h5_path.exists(),
        "git_sha_exact": metrics.get("git_sha") == EXECUTION_SHA,
        "gpu_compiled": bool(metrics.get("gpu_compiled")),
        "termination_reason_zero": metrics.get("termination_reason_code") == 0,
        "summary_starts_at_zero": metrics.get("summary_first_step") == 0,
        "summary_reaches_termination": metrics.get("summary_final_step") == metrics.get("termination_step"),
        "telemetry_schema_complete": metrics.get("missing_telemetry_keys") == [],
        "evaluator_conservation_and_nonstatistical_schema_clean": bool(evaluator)
        and evaluator.get("conservation_ok") is True
        and not nonstatistical_evaluator_failures(evaluator),
    }
    failures = [f"{arm_id}:{name}" for name, passed in checks.items() if not passed]
    result = {
        "arm_id": arm_id,
        "sub_wave": arm["sub_wave"],
        "producer_state": arm["producer_state"],
        "treatment": arm["treatment"],
        "b12_label": arm["b12_label"],
        "seed": arm["seed"],
        "run": run,
        "metrics": metrics,
        "evaluator": {
            "conservation_ok": evaluator.get("conservation_ok"),
            "termination_reason_code": evaluator.get("termination_reason_code"),
            "poisson_prophage_passed": (evaluator.get("poisson_prophage") or {}).get("passed"),
            "poisson_sos_passed": (evaluator.get("poisson_sos") or {}).get("passed"),
            "failures": evaluator.get("failures", []),
            "nonstatistical_failures": nonstatistical_evaluator_failures(evaluator),
            "short_horizon_poisson_diagnostic_not_production_gate": True,
        },
        "gpu_active_locally": "GPU: ON" in stdout_text,
        "cuda_fallback_observed": "GPU requested (gpu_enabled) but inactive" in stderr_text,
        "checks": checks,
        "failures": failures,
        "stdout_excerpt": stdout_text[:600],
        "stderr_excerpt": stderr_text[:600],
        "input_name": input_name,
    }
    h5_path.unlink(missing_ok=True)
    return result


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", action="append", required=True)
    parser.add_argument("--config-root", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--total-time-s", type=float, default=600.0)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    workspace = prepare_output_directory(args.output_dir)
    write_text_file(workspace / "hwloc_topology.xml", TOPOLOGY_XML)
    manifests = [load_manifest(Path(path)) for path in args.manifest]
    arms = select_representative_arms(manifests)
    image_info = docker_inspect_digest()
    config_root = Path(args.config_root)
    rows = [
        smoke_one(config_root, workspace, arm, float(args.total_time_s), position)
        for position, arm in enumerate(arms)
    ]
    failures = [failure for row in rows for failure in row["failures"]]
    if not image_info["exact_digest_present"]:
        failures.append("exact archival digest is not present locally")
    report = {
        "schema": "wave_f4b_startup_smoke.v1",
        "passed": not failures,
        "failures": failures,
        "image": image_info,
        "horizon_s": float(args.total_time_s),
        "smoke_seed": SMOKE_SEED,
        "representative_cell_count": len(rows),
        "cuda_validation_status": (
            "LOCAL_CUDA_ACTIVE"
            if any(row["gpu_active_locally"] for row in rows)
            else "CPU_FALLBACK_ONLY_BATCH_CUDA_HARDWARE_REQUIRED"
        ),
        "rows": rows,
    }
    write_json(Path(args.report), report)
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
