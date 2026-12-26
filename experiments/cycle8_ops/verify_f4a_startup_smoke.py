#!/usr/bin/env python3
"""Exact-image F4a startup smoke with transparent local CUDA fallback evidence."""

from __future__ import annotations

import argparse
import json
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
    write_text_file,
)
from wave_f2.verify_local_startup_smoke import (
    TOPOLOGY_XML,
    docker_inspect_digest,
    run_exact_image,
)

EXECUTION_SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
DEFAULT_CONFIG = (
    "experiments/cycle8_ops/canaries/f4/f4a/"
    "f4a_cole1_pI9p0_burst1e5_1pM_s20280401.json"
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=DEFAULT_CONFIG)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--total-time-s", type=float, default=600.0)
    return parser.parse_args(argv)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")


def read_hdf5_metrics(path: Path) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        prov = handle["run_provenance"]
        summary_steps = sorted(
            [name for name in handle["summary"] if name.startswith("step_")],
            key=lambda name: int(name.removeprefix("step_")),
        )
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
        }


def prepare_input(config_path: Path, workspace: Path, total_time_s: float) -> None:
    config = json.loads(validate_input_path(config_path).read_text(encoding="utf-8"))
    config["total_time"] = float(total_time_s)
    config["hdf5_file"] = "/work/f4a_startup.h5"
    config.setdefault("hdf5", {}).setdefault("schedule", {})["summary"] = 1
    config["hdf5"]["schedule"]["agents"] = 10
    write_json(workspace / "f4a_startup.json", config)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    workspace = prepare_output_directory(args.output_dir)
    write_text_file(workspace / "hwloc_topology.xml", TOPOLOGY_XML)
    prepare_input(Path(args.config), workspace, float(args.total_time_s))
    image_info = docker_inspect_digest()
    run = run_exact_image(workspace, "f4a_startup")
    failures: list[str] = []
    stdout_text = (workspace / "f4a_startup.stdout.txt").read_text(encoding="utf-8")
    stderr_text = (workspace / "f4a_startup.stderr.txt").read_text(encoding="utf-8")
    metrics: dict[str, Any] = {}
    h5_path = workspace / "f4a_startup.h5"
    if run["returncode"] == 0 and h5_path.exists():
        metrics = read_hdf5_metrics(h5_path)
    checks = {
        "exact_digest_present": bool(image_info["exact_digest_present"]),
        "returncode_zero": run["returncode"] == 0,
        "output_h5_exists": h5_path.exists(),
        "git_sha_exact": metrics.get("git_sha") == EXECUTION_SHA,
        "gpu_compiled": bool(metrics.get("gpu_compiled")),
        "termination_reason_zero": metrics.get("termination_reason_code") == 0,
        "summary_starts_at_zero": metrics.get("summary_first_step") == 0,
        "summary_reaches_termination": metrics.get("summary_final_step") == metrics.get("termination_step"),
    }
    failures.extend(f"{name} failed" for name, passed in checks.items() if not passed)
    gpu_active_locally = "GPU: ON" in stdout_text
    cuda_fallback_observed = "GPU requested (gpu_enabled) but inactive" in stderr_text
    report = {
        "schema": "cycle8_f4a_startup_smoke.v1",
        "passed": not failures,
        "failures": failures,
        "image": image_info,
        "input_config": args.config,
        "horizon_s": float(args.total_time_s),
        "run": run,
        "metrics": metrics,
        "gpu_active_locally": gpu_active_locally,
        "cuda_fallback_observed": cuda_fallback_observed,
        "cuda_validation_status": (
            "LOCAL_CUDA_ACTIVE" if gpu_active_locally else "CPU_FALLBACK_ONLY_BATCH_CANARY_REQUIRED_FOR_CUDA"
        ),
        "stdout_excerpt": stdout_text[:1200],
        "stderr_excerpt": stderr_text[:1200],
    }
    write_json(Path(args.report), report)
    h5_path.unlink(missing_ok=True)
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
