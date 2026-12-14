#!/usr/bin/env python3
"""Fail-closed dry-run validation for the WS2A Confirmation v2 package."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

from adv023_physics_canary.physics_pins import missing_or_mismatched_pins
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare import CARBON_BOUNDARY_KEY
from prepare_workstream2a_v2 import (
    CARRIAGE_COST,
    COMPACT_MANIFEST,
    DILUTION_PER_H,
    HORIZON_S,
    LOW_IRON,
    PACKAGE,
    SEEDS,
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "workstream2a_v2_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    parser.add_argument("--output-json", type=Path, default=ROOT / "WORKSTREAM2A_V2_PRELAUNCH_VALIDATION.json")
    parser.add_argument("--output-md", type=Path, default=ROOT / "WORKSTREAM2A_V2_PRELAUNCH.md")
    parser.add_argument("--skip-aws", action="store_true", help="skip AWS Batch queue/CE dry-run validation")
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def expect(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def close(actual: Any, expected: float) -> bool:
    return isinstance(actual, (int, float)) and math.isclose(float(actual), expected, rel_tol=0.0, abs_tol=1e-15)


def validate_rows(manifest: dict[str, Any], package_dir: Path, errors: list[str]) -> dict[str, Any]:
    rows = manifest.get("arms", [])
    expect(len(rows) == 280, f"expected 280 rows, found {len(rows)}", errors)
    indexes = sorted(int(row.get("array_index", -1)) for row in rows)
    expect(indexes == list(range(len(rows))), "array indexes are not contiguous from zero", errors)
    expect(len({row.get("arm") for row in rows}) == len(rows), "duplicate arm names", errors)
    block_counts = Counter(row.get("confirmation_block") for row in rows)
    expected_counts = {
        "corrinoid_bridge_legacy": 140,
        "sos_timing_attenuation": 40,
        "lowiron_receptor_specificity": 100,
    }
    expect(dict(block_counts) == expected_counts, f"block counts drifted: {dict(block_counts)}", errors)
    pairing: dict[tuple[str, str, str], set[int]] = defaultdict(set)
    pin_mismatches = 0
    input_hash_mismatches = 0
    input_rows = 0
    for row in rows:
        index = int(row["array_index"])
        input_path = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
        cfg = read_json(input_path)
        input_rows += 1
        digest = hashlib.sha256(input_path.read_bytes()).hexdigest()
        if digest != row.get("input_sha256"):
            input_hash_mismatches += 1
        if missing_or_mismatched_pins(cfg, physical_regime="vitro_chemostat"):
            pin_mismatches += 1
        for key, expected in (
            (CARBON_BOUNDARY_KEY, 5.0e-3),
            ("total_time", HORIZON_S),
            ("culture.dilution_rate", DILUTION_PER_H / 3600.0),
            ("metabolism.plasmid_cost_per_locus", CARRIAGE_COST),
        ):
            expect(close(cfg.get(key), expected), f"{row['arm']}: {key}={cfg.get(key)!r} expected {expected!r}", errors)
        expect(cfg.get("metabolism.b12_growth_essential") is False, f"{row['arm']}: B12 growth essential drifted", errors)
        if row.get("confirmation_block") == "lowiron_receptor_specificity":
            expect(close(cfg.get("iron.initial_conc"), LOW_IRON), f"{row['arm']}: low-iron concentration drifted", errors)
        pairing[(str(row.get("confirmation_block")), str(row.get("effective_b12_label")), str(row.get("treatment")))].add(int(row.get("seed", -1)))
    expect(pin_mismatches == 0, f"{pin_mismatches}/{input_rows} inputs have missing/mismatched locked physics pins", errors)
    expect(input_hash_mismatches == 0, f"{input_hash_mismatches}/{input_rows} input hashes do not match manifest", errors)
    bad_seed_sets = {str(key): sorted(seeds) for key, seeds in pairing.items() if seeds != set(SEEDS)}
    expect(not bad_seed_sets, f"unpaired/incomplete seed sets: {list(bad_seed_sets)[:3]}", errors)
    return {
        "rows": input_rows,
        "block_counts": dict(block_counts),
        "paired_seed_count": len(SEEDS),
        "explicit_locked_physics_pin_fraction": 1.0 if pin_mismatches == 0 else (input_rows - pin_mismatches) / input_rows,
        "input_hash_match_fraction": 1.0 if input_hash_mismatches == 0 else (input_rows - input_hash_mismatches) / input_rows,
    }


def committed_hdf5_paths() -> list[str]:
    output = subprocess.check_output(
        ["git", "ls-files", "experiments/spec14_sec8", "experiments/prophage_biocontainment", "experiments/layer2_48h_sweep", "experiments/adv023_vitro_calibration"],
        cwd=REPO,
        text=True,
    )
    return sorted(line for line in output.splitlines() if line.endswith((".h5", ".hdf5", ".h5.gz")))


def validate_gpu_queue(skip_aws: bool, errors: list[str]) -> dict[str, Any]:
    if skip_aws:
        return {"checked": False, "reason": "skip_aws"}
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        errors.append("boto3 unavailable for AWS Batch dry-run validation")
        return {"checked": False, "error": str(exc)}
    try:
        batch = boto3.client("batch", region_name="us-east-1")
        queues = batch.describe_job_queues(jobQueues=["gutibm-gpu-campaign"]).get("jobQueues", [])
        expect(len(queues) == 1, "gutibm-gpu-campaign queue is missing or non-unique", errors)
        if len(queues) != 1:
            return {"checked": True, "valid": False, "error": "queue_not_unique"}
        queue = queues[0]
        order = queue.get("computeEnvironmentOrder", [])
        ce_names = [str(item.get("computeEnvironment", "")).rsplit("/", 1)[-1] for item in order]
        environments = batch.describe_compute_environments(computeEnvironments=ce_names).get("computeEnvironments", [])
        first = environments[0] if environments else {}
        resources = first.get("computeResources", {})
        report = {
            "checked": True,
            "job_queue": "gutibm-gpu-campaign",
            "queue_state": queue.get("state"),
            "queue_status": queue.get("status"),
            "compute_environments": ce_names,
            "compute_environment_type": resources.get("type"),
            "allocation_strategy": resources.get("allocationStrategy"),
            "instance_types": resources.get("instanceTypes", []),
            "maxvcpus": resources.get("maxvCpus"),
            "job_vcpus": 8,
        }
        expect(queue.get("state") == "ENABLED", "GPU campaign queue is not ENABLED", errors)
        expect(resources.get("type") == "SPOT", "GPU campaign CE is not SPOT", errors)
        expect(resources.get("instanceTypes") == ["g5.2xlarge"], "GPU campaign CE is not pinned exactly to g5.2xlarge", errors)
        expect(int(resources.get("maxvCpus") or 0) == 16, "GPU campaign CE maxvCpus is not 16", errors)
        report["g5_2xlarge_packing_concurrency"] = int(resources.get("maxvCpus") or 0) // 8
        expect(report["g5_2xlarge_packing_concurrency"] == 2, "g5.2xlarge packing concurrency is not 2", errors)
        report["valid"] = not errors
        return report
    except (BotoCoreError, ClientError) as exc:
        errors.append(f"AWS Batch dry-run validation failed: {exc}")
        return {"checked": True, "valid": False, "error": str(exc)}


def validate(args: argparse.Namespace) -> dict[str, Any]:
    errors: list[str] = []
    manifest = read_json(args.package_dir / "manifest.json")
    compact = read_json(args.compact_manifest)
    expect(manifest.get("package") == PACKAGE, "package identity drifted", errors)
    expect(compact.get("package") == PACKAGE, "compact package identity drifted", errors)
    expect(manifest.get("submission_authorized") is False, "submission guard missing", errors)
    expect(manifest.get("full_campaign_launch_authorized") is False, "full-launch guard missing", errors)
    expect(compact.get("submission_authorized") is False, "compact submission guard missing", errors)
    manifest_hash = hashlib.sha256(validate_input_path(args.package_dir / "manifest.json").read_bytes()).hexdigest()
    expect(compact.get("full_manifest_sha256") == manifest_hash, "compact/full manifest hash mismatch", errors)
    row_report = validate_rows(manifest, args.package_dir, errors)
    digest = hashlib.sha256()
    for row in sorted(manifest.get("arms", []), key=lambda item: int(item["array_index"])):
        digest.update(f"{row['array_index']}:{row['input_sha256']}\n".encode())
    expect(compact.get("input_inventory_sha256") == digest.hexdigest(), "compact input inventory hash mismatch", errors)
    hdf5_paths = committed_hdf5_paths()
    expect(not hdf5_paths, f"raw HDF5 artifacts are committed in scoped experiment paths: {hdf5_paths[:3]}", errors)
    aws_error_count = len(errors)
    aws_batch = validate_gpu_queue(args.skip_aws, errors)
    aws_batch["valid"] = len(errors) == aws_error_count
    valid = not errors
    return {
        "valid": valid,
        "errors": errors,
        "package": PACKAGE,
        "array_size": manifest.get("array_size"),
        "dry_run_validated": valid,
        "submission_authorized": False,
        "raw_hdf5_committed_in_scoped_paths": bool(hdf5_paths),
        "committed_hdf5_paths": hdf5_paths,
        "full_manifest_sha256": manifest_hash,
        "input_inventory_sha256": digest.hexdigest(),
        **row_report,
        "aws_batch_dry_run": aws_batch,
        "runtime_estimate": manifest.get("runtime_estimate"),
    }


def render_markdown(report: dict[str, Any]) -> str:
    estimate = report["runtime_estimate"]
    status = "PASS" if report["valid"] else "FAIL"
    return f"""# Workstream 2A Confirmation v2 pre-launch manifest

Status: **{status}** dry-run validation; **not submitted** and not launch-authorized.

| item | value |
|---|---:|
| package | `{report['package']}` |
| array size | {report['array_size']} arms |
| paired seeds | {report['paired_seed_count']} |
| explicit locked-physics pin coverage | {100.0 * report['explicit_locked_physics_pin_fraction']:.1f}% |
| input hash coverage | {100.0 * report['input_hash_match_fraction']:.1f}% |
| raw HDF5 committed in scoped paths | {report['raw_hdf5_committed_in_scoped_paths']} |
| AWS Batch queue/CE dry-run | {'PASS' if report['aws_batch_dry_run'].get('valid') else 'FAIL/unchecked'} |

Block geometry: 140 corrinoid/B12 bridge arms (including one shared 20-seed plasmid-free null), 40 SOS timing attenuation arms, and 100 low-iron receptor-specificity arms.  All arms use the unadjusted `5.0e-3 mol/m^3` carbon feed, `0.4 h^-1` dilution, and matched `86400 s` horizon.  The AWS dry-run check verifies the enabled campaign queue is backed by exactly SPOT `g5.2xlarge` at `maxvCpus=16`, giving two packed 8-vCPU/1-GPU jobs; it does not upload inputs, register a job definition, or submit an array.

Cost/runtime estimate at two concurrent packed `g5.2xlarge` Spot jobs:

| basis | GPU-hours | wall hours | table cost |
|---|---:|---:|---:|
| median locked WS2A child runtime | {estimate['estimated_gpu_hours_median_basis']:.2f} | {estimate['estimated_wall_hours_at_2x_g5_2xlarge_median_basis']:.2f} | ${estimate['estimated_cost_usd_median_basis']:.2f} |
| mean locked WS2A child runtime (conservative) | {estimate['estimated_gpu_hours_mean_basis']:.2f} | {estimate['estimated_wall_hours_at_2x_g5_2xlarge_mean_basis']:.2f} | ${estimate['estimated_cost_usd_mean_basis']:.2f} |

Cost basis: {estimate['cost_basis_caveat']}.

Full-manifest SHA-256: `{report['full_manifest_sha256']}`
Input-inventory SHA-256: `{report['input_inventory_sha256']}`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_workstream2a_v2.py`; the compact manifest and this validation report are the committed handoff artifacts.
"""


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    report = validate(args)
    write_text_file(args.output_json, json.dumps(report, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(args.output_md, render_markdown(report), allow_external=True)
    print(json.dumps({"valid": report["valid"], "array_size": report["array_size"], "errors": len(report["errors"])}, sort_keys=True))
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
