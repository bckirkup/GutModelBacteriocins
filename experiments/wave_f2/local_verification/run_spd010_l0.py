#!/usr/bin/env python3
"""Bounded local L0 verification for the SPD010_SURF0 successor candidate.

Runs the exact-state container regression fixtures, the enabled SPD010
repeat/restart supplement, the crypt-capacity C++ regression binary, and one
short F2b live-inherit smoke with explicit SPD010 motility.  The output ledger
is the local gate that must pass before any AWS array is submitted.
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

REPO_ROOT = Path(__file__).resolve().parents[3]
for path in (
    REPO_ROOT,
    REPO_ROOT / "experiments",
    REPO_ROOT / "python",
    REPO_ROOT / "experiments/wave_f2/local_verification",
):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import exact_state_regression as exact
import run_successor_verification as succ
import spd010_successor_verification as spd
from gut_ibm_tools.path_utils import validate_input_path, write_json_file

from experiments.wave_f2.configs import build_f2b_spat_microscopy_configs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-binary", type=Path, required=True)
    parser.add_argument("--candidate-binary", type=Path, required=True)
    parser.add_argument("--baseline-digest-tool", type=Path, required=True)
    parser.add_argument("--candidate-digest-tool", type=Path, required=True)
    parser.add_argument("--reference-table", type=Path, required=True)
    parser.add_argument("--crypt-test-binary", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--execution-sha", required=True)
    parser.add_argument("--run-workers", type=int, default=2)
    return parser.parse_args()


def exact_fixture_rows(args: argparse.Namespace) -> list[dict[str, Any]]:
    reference_table = validate_input_path(args.reference_table)
    fixtures = {
        "f1a_col01_cpu": exact.fixture_f1a(),
        "f2a_crypt_healthy_s1_cpu_np1": exact.fixture_f2a(),
        "f2b_live_inherit_representative": exact.fixture_f2b(reference_table),
        "f2c_pure_tabulated_producer_smoke": exact.fixture_f2c(reference_table, "cole2_producer"),
        "f2c_pure_tabulated_kill_null_smoke": exact.fixture_f2c(reference_table, "kill_null"),
    }
    rows: list[dict[str, Any]] = []
    for name, cfg in fixtures.items():
        print(f"[spd010-l0] exact fixture {name}", flush=True)
        rows.extend(exact.run_fixture(
            name,
            cfg,
            baseline_binary=validate_input_path(args.baseline_binary),
            candidate_binary=validate_input_path(args.candidate_binary),
            workdir=args.workdir.resolve() / "exact",
            np=1,
            restart_split=True,
            run_workers=max(1, args.run_workers),
            archival_image=None,
            baseline_digest_tool=validate_input_path(args.baseline_digest_tool),
            candidate_digest_tool=validate_input_path(args.candidate_digest_tool),
            postfix_verification_mode=True,
        ))
    return rows


def crypt_capacity_row(test_binary: Path, workdir: Path) -> dict[str, Any]:
    workdir.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        [str(validate_input_path(test_binary))],
        cwd=workdir,
        text=True,
        capture_output=True,
        timeout=600,
        check=False,
    )
    (workdir / "crypt_capacity_stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (workdir / "crypt_capacity_stderr.txt").write_text(proc.stderr, encoding="utf-8")
    return {
        "comparison": "crypt_carrying_capacity_cpp_regression",
        "pass": proc.returncode == 0,
        "returncode": proc.returncode,
        "stdout_tail": proc.stdout[-1000:],
        "stderr_tail": proc.stderr[-1000:],
    }


def f2b_spd010_inherit_row(candidate_binary: Path, workdir: Path) -> dict[str, Any]:
    arm = next(
        a for a in build_f2b_spat_microscopy_configs()
        if a.seed == 20262501 and a.arm_id.startswith("f2b_spat08_09_healthy_proximal")
    )
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = 100.0 * float(cfg.get("bio_dt", 60.0))
    cfg["hdf5.enabled"] = False
    cfg["layer2.checkpoint_file"] = "layer2_checkpoint.h5"
    cfg["layer2.checkpoint_final"] = True
    cfg = succ.apply_successor_mechanisms(
        cfg,
        c_site=spd.CENTER_C_SITE,
        theta_arrest=spd.CENTER_THETA_ARREST,
    )
    cfg = spd.apply_spd010_motility(cfg)
    result = exact.run_binary(
        validate_input_path(candidate_binary),
        cfg,
        workdir / "f2b_spd010_inherit",
        np=1,
    )
    failures: list[str] = []
    if result["returncode"] != 0:
        failures.append(f"returncode={result['returncode']}")
    prov_path = workdir / "f2b_spd010_inherit" / "out" / f"{arm.arm_id}_prov.json"
    patches: list[dict[str, Any]] = []
    if not prov_path.exists():
        failures.append("missing F2b provenance JSON")
    else:
        prov = json.loads(prov_path.read_text(encoding="utf-8"))
        patches = list(prov.get("audit_live_patches", []))
        if not patches:
            failures.append("no audit_live_patches in F2b provenance")
        for patch in patches:
            mot = patch.get("motility") or {}
            swim = float(mot.get("swim_speed_m_per_s", 0.0) or 0.0)
            if not mot.get("enabled") or not math.isclose(
                swim, spd.MOTILITY_SWIM_SPEED_M_PER_S, rel_tol=1.0e-12, abs_tol=0.0
            ):
                failures.append(f"patch {patch.get('patch')}: SPD010 swim speed not inherited")
            if mot.get("surface_sensing_enabled") is not False:
                failures.append(f"patch {patch.get('patch')}: surface sensing not false")
            adhesion = patch.get("mucosal_adhesion") or {}
            if not adhesion.get("enabled"):
                failures.append(f"patch {patch.get('patch')}: adhesion not inherited")
            slg = patch.get("space_limited_growth") or {}
            if not slg.get("enabled") or slg.get("mode") != "projected_2d":
                failures.append(f"patch {patch.get('patch')}: projected_2d growth not inherited")
    return {
        "comparison": "f2b_live_inherit_spd010_smoke",
        "pass": not failures,
        "failures": failures,
        "returncode": result["returncode"],
        "live_patch_count": len(patches),
        "input_sha256": result["input_sha256"],
    }


def enabled_restart_row(candidate_binary: Path, digest_tool: Path, workdir: Path) -> dict[str, Any]:
    workdir.mkdir(parents=True, exist_ok=True)
    ledger = workdir / "enabled_restart.json"
    script = Path(__file__).resolve().with_name("run_l0_enabled_restart.py")
    proc = subprocess.run(
        [
            sys.executable,
            str(script),
            "--binary", str(validate_input_path(candidate_binary)),
            "--digest-tool", str(validate_input_path(digest_tool)),
            "--workdir", str(workdir / "runs"),
            "--ledger", str(ledger),
            "--physics", "successor",
        ],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        timeout=3600,
        check=False,
    )
    (workdir / "stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (workdir / "stderr.txt").write_text(proc.stderr, encoding="utf-8")
    payload = json.loads(ledger.read_text(encoding="utf-8")) if ledger.exists() else {}
    return {
        "comparison": "enabled_spd010_repeat_and_restart_parity",
        "pass": bool(proc.returncode == 0 and payload.get("overall_pass") is True),
        "returncode": proc.returncode,
        "ledger": str(ledger),
        "subresults": payload.get("results", []),
        "stderr_tail": proc.stderr[-1000:],
    }


def f1a_delivery_isolation_row(args: argparse.Namespace) -> dict[str, Any]:
    """Positive non-interference evidence for the post-#655 delivery divergence:
    with uptake_limit=none the archival and candidate images must remain bitwise
    identical, isolating the intentional delivery numerics correction as the sole
    divergence source in the delivery-active fixture."""
    cfg = exact.fixture_f1a()
    cfg["metabolism.uptake_limit"] = "none"
    # With uptake disabled the strict-zero reaction-clip closure gate trips on
    # denormal-scale clip noise (4e-20 mol) at step 3 in BOTH images identically.
    # The isolation test measures FP-numerics parity over the full 300 steps, so
    # the orthogonal closure gate is disabled exactly as fixture_f2a already does;
    # both binaries still execute the byte-identical config.
    cfg.pop("closure.enforce_reaction_clip", None)
    workdir = args.workdir.resolve() / "delivery_isolation"
    baseline = exact.run_binary(
        validate_input_path(args.baseline_binary),
        cfg,
        workdir / "baseline_uptake_none",
        np=1,
        digest_tool=validate_input_path(args.baseline_digest_tool),
    )
    candidate = exact.run_binary(
        validate_input_path(args.candidate_binary),
        copy.deepcopy(cfg),
        workdir / "candidate_uptake_none",
        np=1,
        digest_tool=validate_input_path(args.candidate_digest_tool),
    )
    row = exact.compare_pair(
        fixture="f1a_col01_cpu",
        label="archival_vs_candidate_uptake_none_delivery_isolation",
        baseline=baseline,
        candidate=candidate,
        expectation="exact state equality with delivery uptake disabled",
    )
    row["comparison"] = "f1a_uptake_none_delivery_isolation"
    return row


def main() -> int:
    args = parse_args()
    if not all(c in "0123456789abcdef" for c in args.execution_sha) or len(args.execution_sha) != 40:
        raise ValueError("--execution-sha must be a full lowercase 40-hex Git SHA")
    rows = exact_fixture_rows(args)
    rows.append(f1a_delivery_isolation_row(args))
    rows.append(enabled_restart_row(
        args.candidate_binary,
        args.candidate_digest_tool,
        args.workdir.resolve() / "enabled_restart",
    ))
    rows.append(crypt_capacity_row(
        args.crypt_test_binary,
        args.workdir.resolve() / "crypt_capacity",
    ))
    rows.append(f2b_spd010_inherit_row(
        args.candidate_binary,
        args.workdir.resolve() / "spd010_smoke",
    ))
    failures = [
        f"{row.get('fixture', '-')}/{row.get('comparison')}: {row.get('failures') or 'digest/returncode gate failed'}"
        for row in rows
        if not row.get("pass")
    ]
    ledger = {
        "schema": "wave_f2_spd010_l0_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "execution_sha": args.execution_sha,
        "motility": spd.motility_metadata(),
        "selected_coefficients": {
            "c_site": spd.CENTER_C_SITE,
            "theta_arrest": spd.CENTER_THETA_ARREST,
        },
        "rows": rows,
        "failures": failures,
        "overall_pass": not failures,
    }
    write_json_file(args.ledger, ledger, indent=2, allow_external=True)
    print(json.dumps({"pass": ledger["overall_pass"], "failures": len(failures), "ledger": str(args.ledger)}, indent=2))
    return 0 if ledger["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
