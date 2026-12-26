#!/usr/bin/env python3
"""Fast exact-image Wave F2 startup and F2c clean kill-null smoke verification.

Runs scaled smoke inputs in the immutable local archival Docker image.  The
F2c PatchTableV2 input is a synthetic test-only reference table generated at
runtime; production manifests continue to reference ``data/patch_table_v2_locked.json``
with ``allow_reference_patch_table_v2=false``.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import subprocess
import sys
import time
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

from wave_f2.configs import (
    build_wave_f2_sub_wave,
    load_post_wave_f1_t_unit_patch,
    load_ptv2_campaign_module,
)

ARCHIVAL_IMAGE = (
    "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
    "@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
)
EXPECTED_DIGEST = "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
FAST_HORIZON_S = 600.0

# The session VM's host/kernel topology makes hwloc divide by zero inside the
# archival Ubuntu 22.04 container.  A minimal two-PU topology XML is used only
# to let OpenMPI/PMIx start locally; it does not alter model physics.
TOPOLOGY_XML = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE topology SYSTEM "hwloc.dtd">
<topology>
  <object type="Machine" cpuset="0x00000003" complete_cpuset="0x00000003" online_cpuset="0x00000003" allowed_cpuset="0x00000003">
    <object type="Package" os_index="0" cpuset="0x00000003" complete_cpuset="0x00000003" online_cpuset="0x00000003" allowed_cpuset="0x00000003">
      <object type="Core" os_index="0" cpuset="0x00000001" complete_cpuset="0x00000001" online_cpuset="0x00000001" allowed_cpuset="0x00000001">
        <object type="PU" os_index="0" cpuset="0x00000001" complete_cpuset="0x00000001" online_cpuset="0x00000001" allowed_cpuset="0x00000001"/>
      </object>
      <object type="Core" os_index="1" cpuset="0x00000002" complete_cpuset="0x00000002" online_cpuset="0x00000002" allowed_cpuset="0x00000002">
        <object type="PU" os_index="1" cpuset="0x00000002" complete_cpuset="0x00000002" online_cpuset="0x00000002" allowed_cpuset="0x00000002"/>
      </object>
    </object>
  </object>
</topology>
"""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--t-unit-patch-json", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--total-time-s", type=float, default=FAST_HORIZON_S)
    return parser.parse_args(argv)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")


def docker_inspect_digest() -> dict[str, Any]:
    completed = subprocess.run(
        ["docker", "image", "inspect", ARCHIVAL_IMAGE, "--format", "{{json .RepoDigests}}"],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise RuntimeError(f"docker image inspect failed: {completed.stderr[-500:]}")
    digests = json.loads(completed.stdout.strip())
    return {
        "image": ARCHIVAL_IMAGE,
        "repo_digests": digests,
        "exact_digest_present": any(str(item).endswith("@" + EXPECTED_DIGEST) for item in digests),
    }


def run_exact_image(workspace: Path, input_name: str) -> dict[str, Any]:
    started = time.monotonic()
    stdout_path = workspace / f"{input_name}.stdout.txt"
    stderr_path = workspace / f"{input_name}.stderr.txt"
    command = [
        "docker",
        "run",
        "--rm",
        "--entrypoint",
        "mpirun",
        "-v",
        f"{workspace}:/work",
        "-e",
        "OMPI_ALLOW_RUN_AS_ROOT=1",
        "-e",
        "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1",
        "-e",
        "OMPI_MCA_hwloc_base_topo_file=/work/hwloc_topology.xml",
        "-e",
        "PMIX_MCA_pmix_hwloc_topo_file=/work/hwloc_topology.xml",
        ARCHIVAL_IMAGE,
        "-np",
        "1",
        "/opt/gutibm/gut_ibm",
        f"/work/{input_name}.json",
    ]
    with stdout_path.open("w", encoding="utf-8") as stdout, stderr_path.open("w", encoding="utf-8") as stderr:
        completed = subprocess.run(
            command,
            cwd=REPO_ROOT,
            check=False,
            stdout=stdout,
            stderr=stderr,
            text=True,
            timeout=1800,
        )
    return {
        "returncode": int(completed.returncode),
        "wall_time_s": round(time.monotonic() - started, 3),
        "stdout_file": stdout_path.name,
        "stderr_file": stderr_path.name,
    }


def layer2_checkpoint_metrics(path: Path) -> dict[str, float]:
    with h5py.File(path, "r") as handle:
        state = handle["genotype_state"]
        return {
            "cum_colicin_kills": float(state["cum_colicin_kills"][()]),
            "cum_sos_lyses": float(state["cum_sos_lyses"][()]),
            "f_producer_initial": float(state["f_producer_initial"][()]),
            "max_ledger_rel_err": float(state["max_ledger_rel_err"][()]),
        }


def hdf5_termination_metrics(path: Path) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        prov = handle["run_provenance"]
        return {
            "termination_reason_code": int(prov["termination_reason_code"][()].reshape(-1)[0]),
            "termination_time_s": float(prov["termination_time"][()].reshape(-1)[0]),
        }


def provenance_metrics(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    return {
        "termination_cause": payload.get("termination_cause"),
        "ledger_closed": payload.get("ledger_closed"),
    }


def prepare_f2c_inputs(workspace: Path, t_unit_json: Path, total_time_s: float) -> dict[str, Any]:
    mod = load_ptv2_campaign_module()
    injection = load_post_wave_f1_t_unit_patch(t_unit_json)
    table = mod.build_synthetic_reference_table(
        t_unit_patch_mol_m3=float(injection.value_mol_m3),
        t_unit_recalibration_status="CALIBRATED_POST_TRACK_D",
    )
    write_json(workspace / "patch_table_test_only.json", table)
    rows: dict[str, Any] = {}
    arms = build_wave_f2_sub_wave("F2c_b4_v2_paired", t_unit_injection=injection)
    for treatment in ("cole2_producer", "kill_null"):
        arm = next(item for item in arms if item.treatment == treatment)
        cfg = copy.deepcopy(arm.config)
        cfg["total_time"] = float(total_time_s)
        cfg["hdf5_file"] = f"/work/f2c_{treatment}.h5"
        layer2 = cfg["layer2"]
        layer2["patch_table_v2_path"] = "/work/patch_table_test_only.json"
        layer2["timeseries_file"] = f"/work/f2c_{treatment}_ts.csv"
        layer2["provenance_file"] = f"/work/f2c_{treatment}_prov.json"
        layer2["checkpoint_file"] = f"/work/f2c_{treatment}_checkpoint.h5"
        layer2["checkpoint_final"] = True
        layer2["n_patches"] = 4
        layer2["summary_interval_steps"] = 10
        write_json(workspace / f"f2c_{treatment}.json", cfg)
        rows[treatment] = {
            "arm_id": arm.arm_id,
            "input_json": f"f2c_{treatment}.json",
            "colicin_enabled": bool(layer2["colicin_enabled"]),
            "initial_strains": copy.deepcopy(cfg["initial_strains"]),
        }
    return rows


def prepare_f2a_input(workspace: Path, t_unit_json: Path, total_time_s: float) -> dict[str, Any]:
    injection = load_post_wave_f1_t_unit_patch(t_unit_json)
    arm = build_wave_f2_sub_wave("F2a_knots_healthy_dtn", t_unit_injection=injection)[0]
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = float(total_time_s)
    cfg["hdf5_file"] = "/work/f2a_startup.h5"
    write_json(workspace / "f2a_startup.json", cfg)
    return {"arm_id": arm.arm_id, "input_json": "f2a_startup.json"}


def prepare_f2b_input(workspace: Path, t_unit_json: Path, total_time_s: float) -> dict[str, Any]:
    injection = load_post_wave_f1_t_unit_patch(t_unit_json)
    arm = build_wave_f2_sub_wave("F2b_spat_microscopy", t_unit_injection=injection)[0]
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = float(total_time_s)
    cfg["hdf5_file"] = "/work/f2b_startup.h5"
    layer2 = cfg["layer2"]
    layer2["timeseries_file"] = "/work/f2b_startup_ts.csv"
    layer2["provenance_file"] = "/work/f2b_startup_prov.json"
    layer2["lean_snapshot_file"] = "/work/f2b_startup_lean.h5"
    layer2["summary_interval_steps"] = 10
    layer2["lean_snapshot_interval_steps"] = 10
    write_json(workspace / "f2b_startup.json", cfg)
    return {"arm_id": arm.arm_id, "input_json": "f2b_startup.json"}


def _run_f2c_pair(
    workspace: Path,
    t_unit_json: Path,
    total_time_s: float,
    failures: list[str],
) -> dict[str, dict[str, Any]]:
    rows = prepare_f2c_inputs(workspace, t_unit_json, total_time_s)
    for treatment, row in rows.items():
        run = run_exact_image(workspace, f"f2c_{treatment}")
        row.update(run)
        checkpoint = workspace / f"f2c_{treatment}_checkpoint.h5"
        if run["returncode"] == 0 and checkpoint.exists():
            row.update(layer2_checkpoint_metrics(checkpoint))
        if run["returncode"] != 0:
            failures.append(f"F2c {treatment}: exact-image run exited {run['returncode']}")
    return rows


def _run_startup_pair(
    workspace: Path,
    t_unit_json: Path,
    total_time_s: float,
    failures: list[str],
) -> dict[str, dict[str, Any]]:
    rows: dict[str, dict[str, Any]] = {}
    for label, preparer in (("f2a", prepare_f2a_input), ("f2b", prepare_f2b_input)):
        row = preparer(workspace, t_unit_json, total_time_s)
        rows[label] = row
        run = run_exact_image(workspace, f"{label}_startup")
        row.update(run)
        if label == "f2a" and run["returncode"] == 0:
            row.update(hdf5_termination_metrics(workspace / "f2a_startup.h5"))
        if label == "f2b" and run["returncode"] == 0:
            row.update(provenance_metrics(workspace / "f2b_startup_prov.json"))
            row["lean_snapshot_exists"] = (workspace / "f2b_startup_lean.h5").exists()
        if run["returncode"] != 0:
            failures.append(f"{label}: exact-image startup run exited {run['returncode']}")
        if label == "f2a" and row.get("termination_reason_code") != 0:
            failures.append(f"f2a: termination_reason_code={row.get('termination_reason_code')} != 0")
        if label == "f2b" and row.get("termination_cause") != "horizon_reached":
            failures.append(f"f2b: termination_cause={row.get('termination_cause')!r}")
    return rows


def _validate_f2c_pair_rows(rows: dict[str, dict[str, Any]], failures: list[str]) -> bool:
    prod = rows["cole2_producer"]
    null = rows["kill_null"]
    same_strains = prod["initial_strains"] == null["initial_strains"]
    checks = (
        (same_strains, "F2c producer/kill_null initial_strains differ"),
        (
            math.isclose(float(null.get("cum_colicin_kills", math.nan)), 0.0, rel_tol=0.0, abs_tol=1.0e-15),
            f"F2c kill_null cum_colicin_kills={null.get('cum_colicin_kills')} != 0",
        ),
        (float(null.get("cum_sos_lyses", 0.0)) > 0.0, "F2c kill_null cum_sos_lyses is not nonzero"),
        (float(prod.get("cum_colicin_kills", 0.0)) > 0.0, "F2c producer cum_colicin_kills is not nonzero"),
        (float(prod.get("cum_sos_lyses", 0.0)) > 0.0, "F2c producer cum_sos_lyses is not nonzero"),
    )
    for passed, message in checks:
        if not passed:
            failures.append(message)
    return same_strains


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    t_unit_json = validate_input_path(args.t_unit_patch_json)
    workspace = prepare_output_directory(args.output_dir)
    write_text_file(workspace / "hwloc_topology.xml", TOPOLOGY_XML)

    image_info = docker_inspect_digest()
    failures: list[str] = []
    if not image_info["exact_digest_present"]:
        failures.append(f"local Docker image does not carry exact archival digest {EXPECTED_DIGEST}")

    total_time_s = float(args.total_time_s)
    f2c_rows = _run_f2c_pair(workspace, t_unit_json, total_time_s, failures)
    startup_rows = _run_startup_pair(workspace, t_unit_json, total_time_s, failures)
    same_strains = _validate_f2c_pair_rows(f2c_rows, failures)

    report = {
        "schema": "wave_f2_local_startup_smoke.v1",
        "passed": not failures,
        "failures": failures,
        "image": image_info,
        "smoke_scope": {
            "fast_truncated_horizon_s": total_time_s,
            "f2c_n_patches": 4,
            "test_only_reference_patch_table": True,
            "production_patch_table_v2_path": "data/patch_table_v2_locked.json",
            "local_hwloc_topology_xml_workaround": True,
        },
        "f2c": {
            **f2c_rows,
            "initial_strains_identical": same_strains,
        },
        "f2a": startup_rows["f2a"],
        "f2b": startup_rows["f2b"],
    }
    write_json(Path(args.report), report)
    print(json.dumps({"passed": not failures, "failures": failures}, indent=2, sort_keys=True))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
