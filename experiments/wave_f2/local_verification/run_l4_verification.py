#!/usr/bin/env python3
"""PR #636 Gate L4 local F2b/F2c cross-layer verification."""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import h5py
from gut_ibm_tools.path_utils import (
    prepare_output_file,
    write_json_file,
    write_text_file,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
for path in (str(REPO_ROOT), str(REPO_ROOT / "experiments")):
    if path not in sys.path:
        sys.path.insert(0, path)

from experiments.wave_f2.configs import (
    TUnitPatchInjection,
    build_f2b_spat_microscopy_configs,
    build_f2c_b4_v2_paired_configs,
)

HORIZON_S = 86400.0
BIO_DT_S = 60.0
F2C_SMOKE_S = 600.0
F2B_SEED = 20262501
F2C_SEED = 20263001


def prepare_external_directory(path: Path) -> Path:
    """Validate and create an external output directory via path_utils."""
    prepare_output_file(path / ".directory-probe")
    return path


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_json_file(path, payload, indent=2, allow_external=True)


def sha256_json(payload: dict[str, Any]) -> str:
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(blob).hexdigest()


def run_binary(binary: Path, config: dict[str, Any], run_dir: Path) -> dict[str, Any]:
    prepare_external_directory(run_dir)
    prepare_external_directory(run_dir / "out")
    input_path = run_dir / "input.json"
    write_json(input_path, config)
    env = os.environ.copy()
    hwloc_xml = os.environ.get("HWLOC_XMLFILE", str(Path.home() / ".config/gutibm/minimal_hwloc.xml"))
    if Path(hwloc_xml).exists():
        env["HWLOC_XMLFILE"] = hwloc_xml
    started = time.monotonic()
    try:
        mpiexec = os.environ.get("GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra")
        proc = subprocess.run(
            [mpiexec, "-n", "1", str(binary), str(input_path)],
            cwd=run_dir,
            env=env,
            text=True,
            capture_output=True,
            timeout=8 * 3600,
            check=False,
        )
        stdout = proc.stdout
        stderr = proc.stderr
        returncode = proc.returncode
    except subprocess.TimeoutExpired as exc:
        stdout = exc.stdout or ""
        stderr = exc.stderr or ""
        if isinstance(stdout, bytes):
            stdout = stdout.decode(errors="replace")
        if isinstance(stderr, bytes):
            stderr = stderr.decode(errors="replace")
        stderr += "\nL4 verification arm timed out after 28800 s\n"
        returncode = 124
    write_text_file(run_dir / "stdout.txt", stdout, allow_external=True)
    write_text_file(run_dir / "stderr.txt", stderr, allow_external=True)
    return {
        "returncode": returncode,
        "wall_s": round(time.monotonic() - started, 3),
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "stderr_path": str(run_dir / "stderr.txt"),
    }


def apply_mechanisms(cfg: dict[str, Any], u_ret: float, phi_arrest: float) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    out.update({
        "mucosal_retention.enabled": True,
        "mucosal_retention.inward_velocity_m_per_s": u_ret,
        "mucosal_retention.depth_m": 30.0e-6,
        "space_limited_growth.enabled": True,
        "space_limited_growth.probe_radius_m": 3.0e-6,
        "space_limited_growth.arrest_volume_fraction": phi_arrest,
    })
    return out


def t_unit_injection(reference_table: Path) -> TUnitPatchInjection:
    return TUnitPatchInjection(
        value_mol_m3=3.0e-8,
        source_status="PENDING_POST_TRACK_D_RECALIBRATION",
        schema_v2_status="PENDING_POST_TRACK_D_RECALIBRATION",
        source_path=str(reference_table),
        source_sha256=hashlib.sha256(reference_table.read_bytes()).hexdigest(),
    )


def verify_f2b(
    binary: Path,
    workdir: Path,
    u_ret: float,
    phi_arrest: float,
    *,
    workers: int,
) -> list[dict[str, Any]]:
    arms = build_f2b_spat_microscopy_configs()
    selected = [a for a in arms if a.seed == F2B_SEED]
    if len(selected) != 6:
        raise RuntimeError(f"expected 6 F2b conditions for seed {F2B_SEED}, got {len(selected)}")
    expected = {
        "enabled": True,
        "inward_velocity_m_per_s": u_ret,
        "depth_m": 30.0e-6,
    }
    expected_space = {
        "enabled": True,
        "probe_radius_m": 3.0e-6,
        "arrest_volume_fraction": phi_arrest,
    }

    def run_arm(arm: Any) -> dict[str, Any]:
        cfg = apply_mechanisms(arm.config, u_ret, phi_arrest)
        if float(cfg["total_time"]) != HORIZON_S or float(cfg["bio_dt"]) != BIO_DT_S:
            raise RuntimeError(f"{arm.arm_id}: F2b config is not the exact 24 h/bio_dt=60 s production horizon")
        run_dir = workdir / "f2b" / arm.arm_id
        result = run_binary(binary, cfg, run_dir)
        failures = []
        if result["returncode"] != 0:
            failures.append(f"returncode={result['returncode']}")
        prov_path = run_dir / "out" / f"{arm.arm_id}_prov.json"
        lean_path = run_dir / "out" / f"{arm.arm_id}_lean_snapshot.h5"
        prov = json.loads(prov_path.read_text()) if prov_path.exists() else {}
        if prov.get("termination_cause") != "horizon_reached":
            failures.append(f"termination_cause={prov.get('termination_cause')!r}")
        patches = prov.get("audit_live_patches", [])
        if not patches:
            failures.append("no audit_live_patches in provenance")
        for patch in patches:
            if patch.get("mucosal_retention") != expected:
                failures.append(f"patch {patch.get('patch')}: mucosal retention provenance mismatch")
            if patch.get("space_limited_growth") != expected_space:
                failures.append(f"patch {patch.get('patch')}: space-limited growth provenance mismatch")
        snapshot_count = 0
        if lean_path.exists():
            with h5py.File(lean_path, "r") as h5:
                snapshot_count = len(h5.get("snapshots", {}))
        expected_snapshots = int(HORIZON_S // 3600.0) + 1
        if snapshot_count != expected_snapshots:
            failures.append(f"lean snapshot count={snapshot_count}, expected {expected_snapshots}")
        return {
            "arm_id": arm.arm_id,
            "pass": not failures,
            "failures": failures,
            "returncode": result["returncode"],
            "wall_s": result["wall_s"],
            "input_sha256": result["input_sha256"],
            "termination_cause": prov.get("termination_cause"),
            "live_patch_count": len(patches),
            "lean_snapshot_count": snapshot_count,
            "audit_discrepancies": prov.get("audit_records", []),
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        return list(pool.map(run_arm, selected))


def layer2_checkpoint_metrics(path: Path) -> dict[str, float]:
    with h5py.File(path, "r") as h5:
        state = h5["genotype_state"]
        return {
            "cum_colicin_kills": float(state["cum_colicin_kills"][()]),
            "cum_sos_lyses": float(state["cum_sos_lyses"][()]),
            "max_ledger_rel_err": float(state["max_ledger_rel_err"][()]),
        }


def verify_f2c(binary: Path, reference_table: Path, workdir: Path) -> dict[str, Any]:
    injection = t_unit_injection(reference_table)
    arms = build_f2c_b4_v2_paired_configs(
        patch_table_v2_path=str(reference_table),
        t_unit_injection=injection,
    )
    rows: dict[str, dict[str, Any]] = {}
    failures: list[str] = []
    for treatment in ("cole2_producer", "kill_null"):
        arm = next(a for a in arms if a.seed == F2C_SEED and a.treatment == treatment)
        cfg = copy.deepcopy(arm.config)
        cfg["total_time"] = F2C_SMOKE_S
        cfg["layer2"]["checkpoint_file"] = "layer2_checkpoint.h5"
        cfg["layer2"]["checkpoint_final"] = True
        run_dir = workdir / "f2c" / treatment
        result = run_binary(binary, cfg, run_dir)
        row: dict[str, Any] = {
            "arm_id": arm.arm_id,
            "returncode": result["returncode"],
            "wall_s": result["wall_s"],
            "input_sha256": result["input_sha256"],
            "initial_strains": copy.deepcopy(cfg["initial_strains"]),
        }
        checkpoint = run_dir / "layer2_checkpoint.h5"
        if result["returncode"] == 0 and checkpoint.exists():
            row.update(layer2_checkpoint_metrics(checkpoint))
        else:
            failures.append(f"F2c {treatment} exited {result['returncode']} or missing final checkpoint")
        rows[treatment] = row

    if rows["cole2_producer"]["initial_strains"] != rows["kill_null"]["initial_strains"]:
        failures.append("producer/kill_null initial strains differ")
    if not math.isclose(float(rows["kill_null"].get("cum_colicin_kills", math.nan)), 0.0, abs_tol=1.0e-15):
        failures.append("kill_null cumulative colicin kills nonzero")
    for treatment in ("cole2_producer", "kill_null"):
        if float(rows[treatment].get("cum_sos_lyses", 0.0)) <= 0.0:
            failures.append(f"{treatment} cumulative SOS lyses not nonzero")
    if float(rows["cole2_producer"].get("cum_colicin_kills", 0.0)) <= 0.0:
        failures.append("producer cumulative colicin kills not nonzero")

    rejection_cfg = copy.deepcopy(next(a for a in arms if a.seed == F2C_SEED and a.treatment == "cole2_producer").config)
    rejection_cfg["total_time"] = F2C_SMOKE_S
    rejection_cfg.update({
        "mucosal_retention.enabled": False,
        "mucosal_retention.inward_velocity_m_per_s": 0.0,
        "mucosal_retention.depth_m": 0.0,
        "space_limited_growth.enabled": False,
        "space_limited_growth.probe_radius_m": 0.0,
        "space_limited_growth.arrest_volume_fraction": 0.0,
    })
    rejection = run_binary(binary, rejection_cfg, workdir / "f2c" / "dead_key_rejection")
    stderr = Path(rejection["stderr_path"]).read_text()
    rejection_pass = (
        rejection["returncode"] != 0
        and "mucosal_retention" in stderr
        and "space_limited_growth" in stderr
    )
    if not rejection_pass:
        failures.append("pure-tabulated F2c did not reject explicit Layer-1 dead keys")
    return {
        "pass": not failures,
        "failures": failures,
        "producer": rows["cole2_producer"],
        "kill_null": rows["kill_null"],
        "dead_key_rejection": {
            "pass": rejection_pass,
            "returncode": rejection["returncode"],
            "wall_s": rejection["wall_s"],
            "input_sha256": rejection["input_sha256"],
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--reference-table", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--u-ret", type=float, required=True)
    parser.add_argument("--phi-arrest", type=float, required=True)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()

    started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    f2b_rows = verify_f2b(
        args.binary.resolve(),
        args.workdir.resolve(),
        args.u_ret,
        args.phi_arrest,
        workers=args.workers,
    )
    write_json(args.ledger, {"schema": "wave_f2_pr636_l4_v1", "started_utc": started, "f2b": f2b_rows, "f2c": None, "overall_pass": False})
    f2c = verify_f2c(args.binary.resolve(), args.reference_table.resolve(), args.workdir.resolve())
    failures = [f"{row['arm_id']}: {'; '.join(row['failures'])}" for row in f2b_rows if not row["pass"]]
    failures.extend(f2c["failures"])
    ledger = {
        "schema": "wave_f2_pr636_l4_v1",
        "started_utc": started,
        "coefficients": {
            "mucosal_retention.inward_velocity_m_per_s": args.u_ret,
            "mucosal_retention.depth_m": 30.0e-6,
            "space_limited_growth.probe_radius_m": 3.0e-6,
            "space_limited_growth.arrest_volume_fraction": args.phi_arrest,
        },
        "f2b": f2b_rows,
        "f2c": f2c,
        "failures": failures,
        "overall_pass": not failures,
    }
    write_json(args.ledger, ledger)
    print(json.dumps({"pass": ledger["overall_pass"], "ledger": str(args.ledger), "failures": failures}, indent=2))
    return 0 if ledger["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
