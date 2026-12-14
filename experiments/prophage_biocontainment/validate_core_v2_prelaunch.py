#!/usr/bin/env python3
"""Fail-closed dry-run validation for the Prophage Core v2 pre-launch package."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

from adv023_physics_canary.physics_pins import missing_or_mismatched_pins
from design import (
    CARBON_BOUNDARY_KEY,
    CARBON_EPITHELIAL_TRANSFER_KEY,
    CULTURE_DILUTION_KEY,
    TARGET_BATCH_INSTANCE_TYPE,
    VITRO_CALIBRATED_OPERATING_POINT,
    VIVO_REANCHORED_OPERATING_POINT,
)
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare_core_factorial import PACKAGE, SHARD_ORDER
from validate_core_manifest import validate as validate_core_geometry

COMPACT_MANIFEST = "PROPHAGE_CORE_V2_PRELAUNCH_MANIFEST.json"
VALIDATION_JSON = "PROPHAGE_CORE_V2_PRELAUNCH_VALIDATION.json"
VALIDATION_MD = "PROPHAGE_CORE_V2_PRELAUNCH.md"
HORIZON_VITRO_CORE_S = 21600.0
SELECTED_CALIBRATION_MEAN_24H_BATCH_S = 260.78555555555556
PR528_HUMAN_VIVO_MEAN_BATCH_S = 1289.111652173913
PR528_HUMAN_VIVO_MAX_BATCH_S = 2186.486
PR540_MURINE_REANCHORED_VIVO_MEAN_BATCH_S = 120.88
PR540_MURINE_REANCHORED_VIVO_MAX_BATCH_S = 128.65
G5_2XLARGE_SPOT_TABLE_USD_PER_H = 0.42
G5_2XLARGE_CONCURRENCY = 2


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "core_factorial_v2_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    parser.add_argument("--output-json", type=Path, default=ROOT / VALIDATION_JSON)
    parser.add_argument("--output-md", type=Path, default=ROOT / VALIDATION_MD)
    parser.add_argument("--skip-aws", action="store_true")
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def expect(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def close(actual: Any, expected: float, tolerance: float = 1.0e-15) -> bool:
    return isinstance(actual, (int, float)) and math.isclose(float(actual), expected, rel_tol=0.0, abs_tol=tolerance)


def add_example(examples: dict[str, list[str]], key: str, row: dict[str, Any], detail: str) -> None:
    bucket = examples.setdefault(key, [])
    if len(bucket) < 5:
        bucket.append(f"{row.get('shard')}/{row.get('array_index')}:{row.get('arm')}:{detail}")


def scan_inputs(manifest: dict[str, Any], package_dir: Path, errors: list[str]) -> dict[str, Any]:
    total_rows = 0
    pin_bad = 0
    hash_bad = 0
    operating_bad = 0
    examples: dict[str, list[str]] = {}
    target_bad = 0
    for shard_name, shard in manifest.get("shards", {}).items():
        for row in shard.get("arms", []):
            total_rows += 1
            index = int(row["array_index"])
            input_path = validate_input_path(package_dir / shard_name / "jobs" / str(index) / "input.json")
            cfg = read_json(input_path)
            if hashlib.sha256(input_path.read_bytes()).hexdigest() != row.get("input_sha256"):
                hash_bad += 1
                add_example(examples, "input_hash", row, "sha256 mismatch")
            pin_regime = "stress_probe" if row.get("kind") == "stress_probe" else str(row.get("physical_regime"))
            pin_problems = missing_or_mismatched_pins(cfg, physical_regime=pin_regime)
            if pin_problems:
                pin_bad += 1
                add_example(examples, "locked_physics", row, json.dumps(pin_problems, sort_keys=True)[:160])
            if row.get("kind") == "factorial":
                regime = str(row.get("physical_regime"))
                if regime == "vitro":
                    expected_point = VITRO_CALIBRATED_OPERATING_POINT["name"]
                    point_ok = row.get("operating_point") == expected_point
                    feed_ok = close(cfg.get(CARBON_BOUNDARY_KEY), VITRO_CALIBRATED_OPERATING_POINT["carbon_feed_mol_m3"])
                    dilution_ok = close(
                        cfg.get(CULTURE_DILUTION_KEY),
                        VITRO_CALIBRATED_OPERATING_POINT["dilution_per_h"] / 3600.0,
                    )
                    horizon_ok = close(cfg.get("total_time"), HORIZON_VITRO_CORE_S)
                    if not (point_ok and feed_ok and dilution_ok and horizon_ok):
                        operating_bad += 1
                        add_example(examples, "vitro_operating_point", row, "feed/dilution/horizon/point mismatch")
                elif regime == "vivo":
                    expected_point = VIVO_REANCHORED_OPERATING_POINT["name"]
                    point_ok = row.get("operating_point") == expected_point
                    transfer_ok = close(
                        cfg.get(CARBON_EPITHELIAL_TRANSFER_KEY),
                        VIVO_REANCHORED_OPERATING_POINT["epithelial_transfer_coeff_m_per_s"],
                    )
                    if not (point_ok and transfer_ok):
                        operating_bad += 1
                        add_example(examples, "vivo_operating_point", row, "transfer coefficient/point mismatch")
                if row.get("target_batch_instance_type") != TARGET_BATCH_INSTANCE_TYPE:
                    target_bad += 1
                    add_example(examples, "batch_target", row, str(row.get("target_batch_instance_type")))
    expect(pin_bad == 0, f"{pin_bad}/{total_rows} inputs have missing/mismatched locked physics pins", errors)
    expect(hash_bad == 0, f"{hash_bad}/{total_rows} input hashes do not match manifest", errors)
    expect(operating_bad == 0, f"{operating_bad}/{total_rows} factorial inputs have operating-point drift", errors)
    expect(target_bad == 0, f"{target_bad}/{total_rows} factorial rows lack the g5.2xlarge target pin", errors)
    return {
        "rows": total_rows,
        "explicit_locked_physics_pin_fraction": 1.0 if total_rows and pin_bad == 0 else (total_rows - pin_bad) / max(total_rows, 1),
        "input_hash_match_fraction": 1.0 if total_rows and hash_bad == 0 else (total_rows - hash_bad) / max(total_rows, 1),
        "operating_point_match_fraction": 1.0 if total_rows and operating_bad == 0 else (total_rows - operating_bad) / max(total_rows, 1),
        "mismatch_examples": examples,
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
        ce_names = [str(item.get("computeEnvironment", "")).rsplit("/", 1)[-1] for item in queue.get("computeEnvironmentOrder", [])]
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
        return report
    except (BotoCoreError, ClientError) as exc:
        errors.append(f"AWS Batch dry-run validation failed: {exc}")
        return {"checked": True, "valid": False, "error": str(exc)}


def runtime_estimate() -> dict[str, Any]:
    vitro_unit_central = SELECTED_CALIBRATION_MEAN_24H_BATCH_S / 4.0
    vitro_unit_high = SELECTED_CALIBRATION_MEAN_24H_BATCH_S
    shard_units = {
        "vitro_core": {"count": 2880, "central_s": vitro_unit_central, "high_s": vitro_unit_high},
        "acute_sos_probes": {"count": 80, "central_s": vitro_unit_central, "high_s": vitro_unit_high},
        "vivo_core": {
            "count": 1200,
            "central_s": (600 * PR528_HUMAN_VIVO_MEAN_BATCH_S + 600 * PR540_MURINE_REANCHORED_VIVO_MEAN_BATCH_S) / 1200,
            "high_s": (600 * PR528_HUMAN_VIVO_MAX_BATCH_S + 600 * PR540_MURINE_REANCHORED_VIVO_MAX_BATCH_S) / 1200,
        },
        "vivo_targeted_sublethal": {
            "count": 40,
            "central_s": (20 * PR528_HUMAN_VIVO_MEAN_BATCH_S + 20 * PR540_MURINE_REANCHORED_VIVO_MEAN_BATCH_S) / 40,
            "high_s": (20 * PR528_HUMAN_VIVO_MAX_BATCH_S + 20 * PR540_MURINE_REANCHORED_VIVO_MAX_BATCH_S) / 40,
        },
    }
    shards = {}
    total_central = 0.0
    total_high = 0.0
    for name, spec in shard_units.items():
        central_hours = spec["count"] * spec["central_s"] / 3600.0
        high_hours = spec["count"] * spec["high_s"] / 3600.0
        total_central += central_hours
        total_high += high_hours
        shards[name] = {
            "array_size": spec["count"],
            "central_runtime_s_per_arm": round(spec["central_s"], 3),
            "high_runtime_s_per_arm": round(spec["high_s"], 3),
            "central_gpu_hours": round(central_hours, 3),
            "high_gpu_hours": round(high_hours, 3),
        }
    return {
        "basis": [
            "vitro/stress central: selected calibration 24 h mean Batch runtime scaled by the 6 h/24 h horizon ratio; high scenario makes no downscaling",
            "human vivo: measured PR #528 human_commensal/1pM vivo-core Batch runtimes, because no locked human-vivo replacement measurement exists",
            "murine vivo: measured PR #540 locked reanchored murine-vivo canary Batch runtimes",
        ],
        "uncertainty": "scenario estimate, not a bound; reanchored human-vivo cost is unmeasured and a post-v2 canary remains required before launch",
        "shards": shards,
        "total_central_gpu_hours": round(total_central, 3),
        "total_high_gpu_hours": round(total_high, 3),
        "wall_hours_at_2x_g5_2xlarge_central": round(total_central / G5_2XLARGE_CONCURRENCY, 3),
        "wall_hours_at_2x_g5_2xlarge_high": round(total_high / G5_2XLARGE_CONCURRENCY, 3),
        "wall_days_at_2x_g5_2xlarge_central": round(total_central / G5_2XLARGE_CONCURRENCY / 24.0, 3),
        "wall_days_at_2x_g5_2xlarge_high": round(total_high / G5_2XLARGE_CONCURRENCY / 24.0, 3),
        "spot_table_usd_per_g5_2xlarge_hour": G5_2XLARGE_SPOT_TABLE_USD_PER_H,
        "cost_usd_central": round(total_central * G5_2XLARGE_SPOT_TABLE_USD_PER_H, 2),
        "cost_usd_high_scenario": round(total_high * G5_2XLARGE_SPOT_TABLE_USD_PER_H, 2),
        "cost_basis_caveat": "checked-in approximate us-east-1 g5.2xlarge Spot table price; live Spot-price lookup is not available to the repo role",
    }


def inventory_hash(rows: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for row in rows:
        digest.update(f"{row['shard']}:{row['array_index']}:{row['input_sha256']}\n".encode())
    return digest.hexdigest()


def validate(args: argparse.Namespace) -> dict[str, Any]:
    errors: list[str] = []
    manifest = read_json(args.package_dir / "manifest.json")
    geometry = validate_core_geometry(manifest)
    errors.extend(str(error) for error in geometry.get("errors", []))
    scan = scan_inputs(manifest, args.package_dir, errors)
    rows = [row for shard_name in SHARD_ORDER for row in manifest.get("shards", {}).get(shard_name, {}).get("arms", [])]
    manifest_hash = hashlib.sha256(validate_input_path(args.package_dir / "manifest.json").read_bytes()).hexdigest()
    input_hash = inventory_hash(rows)
    estimate = runtime_estimate()
    compact = {
        "compact_manifest": True,
        "package": PACKAGE,
        "campaign_version": "prophage_core_v2_locked_physics_reanchored_vivo_calibrated_vitro",
        "execution_source_sha": manifest.get("execution_source_sha"),
        "array_size": manifest.get("array_size"),
        "shard_sizes": {name: manifest.get("shards", {}).get(name, {}).get("array_size") for name in SHARD_ORDER},
        "submission_authorized": False,
        "full_campaign_launch_authorized": False,
        "paired_seed_count": manifest.get("paired_seed_count"),
        "operating_points": {
            "vitro": VITRO_CALIBRATED_OPERATING_POINT,
            "vivo": VIVO_REANCHORED_OPERATING_POINT,
        },
        "batch_target": {
            "job_queue": "gutibm-gpu-campaign",
            "instance_type": TARGET_BATCH_INSTANCE_TYPE,
            "job_vcpus": 8,
            "gpu_per_job": 1,
            "expected_packed_concurrency": G5_2XLARGE_CONCURRENCY,
        },
        "runtime_estimate": estimate,
        "full_manifest_sha256": manifest_hash,
        "input_inventory_sha256": input_hash,
        "raw_hdf5_committed": False,
        "full_package_path_is_regenerable": "core_factorial_v2_package/ (ignored; regenerate deterministically at execution_source_sha)",
    }
    write_text_file(args.compact_manifest, json.dumps(compact, indent=1, sort_keys=True) + "\n", allow_external=True)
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
        "shard_array_sizes": {name: manifest.get("shards", {}).get(name, {}).get("array_size") for name in SHARD_ORDER},
        "geometry_validation": geometry,
        "dry_run_validated": valid,
        "submission_authorized": False,
        "raw_hdf5_committed_in_scoped_paths": bool(hdf5_paths),
        "committed_hdf5_paths": hdf5_paths,
        "full_manifest_sha256": manifest_hash,
        "input_inventory_sha256": input_hash,
        **scan,
        "aws_batch_dry_run": aws_batch,
        "runtime_estimate": estimate,
    }


def render_markdown(report: dict[str, Any]) -> str:
    estimate = report["runtime_estimate"]
    status = "PASS" if report["valid"] else "FAIL"
    shard_sizes = report["geometry_validation"].get("shards", {})
    shard_array_sizes = report.get("shard_array_sizes", {})
    shard_text = ", ".join(
        f"{name}={shard_array_sizes.get(name, '?')} arms"
        for name in shard_sizes
    )
    return f"""# Prophage Core v2 pre-launch manifest

Status: **{status}** dry-run validation; **not submitted** and not launch-authorized.

| item | value |
|---|---:|
| package | `{report['package']}` |
| array size | {report['array_size']} arms |
| explicit locked-physics pin coverage | {100.0 * report['explicit_locked_physics_pin_fraction']:.1f}% |
| input hash coverage | {100.0 * report['input_hash_match_fraction']:.1f}% |
| operating-point coverage | {100.0 * report['operating_point_match_fraction']:.1f}% |
| raw HDF5 committed in scoped paths | {report['raw_hdf5_committed_in_scoped_paths']} |
| AWS Batch queue/CE dry-run | {'PASS' if report['aws_batch_dry_run'].get('valid') else 'FAIL/unchecked'} |

Geometry validation: {shard_text}.  The vitro core keeps its `21600 s` mechanistic endpoint but uses the ADV-023 calibrated feed/dilution operating point (`1.0e-2 mol/m^3`, `0.6 h^-1`) that was stress-tested through `86400 s`; vivo uses the explicit re-anchored Robin transfer coefficient `8.55102e-7 m/s`.  All rows target packed `g5.2xlarge` jobs.  The AWS dry-run check verifies queue/CE shape only; it does not upload inputs, register a job definition, or submit arrays.

Cost/runtime scenarios at two concurrent packed `g5.2xlarge` Spot jobs:

| scenario | GPU-hours | wall time | table cost |
|---|---:|---:|---:|
| central | {estimate['total_central_gpu_hours']:.2f} | {estimate['wall_days_at_2x_g5_2xlarge_central']:.2f} d | ${estimate['cost_usd_central']:.2f} |
| high-runtime scenario | {estimate['total_high_gpu_hours']:.2f} | {estimate['wall_days_at_2x_g5_2xlarge_high']:.2f} d | ${estimate['cost_usd_high_scenario']:.2f} |

These are scenario estimates, not bounds.  Human-community vivo cost under the re-anchored locked operating point is unmeasured; the estimate combines measured stale-core human vivo runtime with measured locked reanchored murine vivo runtime.  A bounded post-v2 canary remains required before any 4200-child launch.

Full-manifest SHA-256: `{report['full_manifest_sha256']}`
Input-inventory SHA-256: `{report['input_inventory_sha256']}`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_core_factorial.py --output-dir core_factorial_v2_package`; the compact manifest and this validation report are the committed handoff artifacts.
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
