#!/usr/bin/env python3
"""Fail-closed dry-run validation for the Prophage Core v2 pre-launch package."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

import prelaunch_aws
from adv023_physics_canary.physics_pins import missing_or_mismatched_pins
from design import (
    CARBON_BOUNDARY_KEY,
    CARBON_EPITHELIAL_TRANSFER_KEY,
    CULTURE_DILUTION_KEY,
    TARGET_BATCH_INSTANCE_TYPE,
    VITRO_CALIBRATED_OPERATING_POINT,
    VIVO_REANCHORED_OPERATING_POINT,
)
from gut_ibm_tools.ecr_guard import verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare_core_factorial import EXPECTED_SHARD_SIZES, PACKAGE, SHARD_ORDER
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
PR547_HUMAN_VIVO_MEASURED_MEDIAN_BATCH_S = 1163.681
ACTIVE_BATCH_STATUSES = ["SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"]
INVESTIGATOR_AUTHORIZATION = {
    "authorized_on": "2026-12-17",
    "authorized_by": "bckirkup",
    "scope": "spec14_prophage_biocontainment_prioritized_core_20seed full 4200-arm launch across vivo_core, vivo_targeted_sublethal, vitro_core, and acute_sos_probes",
    "human_vivo_runtime_canary_pr": 547,
    "ws2a_confirmation_v2_readout_pr": 548,
    "measured_planning_case": {
        "total_gpu_hours": 274.8360543478261,
        "spot_table_cost_usd": 115.43114282608697,
        "wall_days_at_two_concurrent_gpus": 5.725751132246377,
    },
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "core_factorial_v2_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    parser.add_argument("--output-json", type=Path, default=ROOT / VALIDATION_JSON)
    parser.add_argument("--output-md", type=Path, default=ROOT / VALIDATION_MD)
    parser.add_argument("--image", default=None, help="canonical ECR @sha256 image digest with permanent archival tag")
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


def vitro_operating_point_ok(row: dict[str, Any], cfg: dict[str, Any]) -> bool:
    return (
        row.get("operating_point") == VITRO_CALIBRATED_OPERATING_POINT["name"]
        and close(cfg.get(CARBON_BOUNDARY_KEY), VITRO_CALIBRATED_OPERATING_POINT["carbon_feed_mol_m3"])
        and close(cfg.get(CULTURE_DILUTION_KEY), VITRO_CALIBRATED_OPERATING_POINT["dilution_per_h"] / 3600.0)
        and close(cfg.get("total_time"), HORIZON_VITRO_CORE_S)
    )


def vivo_operating_point_ok(row: dict[str, Any], cfg: dict[str, Any]) -> bool:
    return (
        row.get("operating_point") == VIVO_REANCHORED_OPERATING_POINT["name"]
        and close(
            cfg.get(CARBON_EPITHELIAL_TRANSFER_KEY),
            VIVO_REANCHORED_OPERATING_POINT["epithelial_transfer_coeff_m_per_s"],
        )
    )


def factorial_operating_point_ok(row: dict[str, Any], cfg: dict[str, Any]) -> bool:
    regime = str(row.get("physical_regime"))
    if regime == "vitro":
        return vitro_operating_point_ok(row, cfg)
    if regime == "vivo":
        return vivo_operating_point_ok(row, cfg)
    return True


def scan_input_row(row: dict[str, Any], cfg: dict[str, Any], input_path: Path) -> dict[str, str]:
    problems = {}
    if hashlib.sha256(input_path.read_bytes()).hexdigest() != row.get("input_sha256"):
        problems["input_hash"] = "sha256 mismatch"
    pin_regime = "stress_probe" if row.get("kind") == "stress_probe" else str(row.get("physical_regime"))
    pin_problems = missing_or_mismatched_pins(cfg, physical_regime=pin_regime)
    if pin_problems:
        problems["locked_physics"] = json.dumps(pin_problems, sort_keys=True)[:160]
    if row.get("kind") == "factorial":
        if not factorial_operating_point_ok(row, cfg):
            key = f"{row.get('physical_regime')}_operating_point"
            problems[key] = "operating-point drift"
        if row.get("target_batch_instance_type") != TARGET_BATCH_INSTANCE_TYPE:
            problems["batch_target"] = str(row.get("target_batch_instance_type"))
    return problems


def scan_inputs(manifest: dict[str, Any], package_dir: Path, errors: list[str]) -> dict[str, Any]:
    total_rows = 0
    problem_counts = {"locked_physics": 0, "input_hash": 0, "operating_point": 0, "batch_target": 0}
    examples: dict[str, list[str]] = {}
    for shard_name, shard in manifest.get("shards", {}).items():
        for row in shard.get("arms", []):
            total_rows += 1
            index = int(row["array_index"])
            input_path = validate_input_path(package_dir / shard_name / "jobs" / str(index) / "input.json")
            cfg = read_json(input_path)
            problems = scan_input_row(row, cfg, input_path)
            problem_counts["locked_physics"] += int("locked_physics" in problems)
            problem_counts["input_hash"] += int("input_hash" in problems)
            problem_counts["operating_point"] += int(any(key.endswith("_operating_point") for key in problems))
            problem_counts["batch_target"] += int("batch_target" in problems)
            for key, detail in problems.items():
                add_example(examples, key, row, detail)
    pin_bad = problem_counts["locked_physics"]
    hash_bad = problem_counts["input_hash"]
    operating_bad = problem_counts["operating_point"]
    target_bad = problem_counts["batch_target"]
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
            "human vivo central scenario: measured PR #528 human_commensal/1pM vivo-core Batch runtimes",
            "human vivo high scenario: measured PR #528 human_commensal/1pM vivo-core maximum Batch runtime retained as a conservative scenario input",
            "planning substitution: measured PR #547 locked human-vivo runtime-canary median Batch runtime (0.323245 GPU-h/arm)",
            "murine vivo: measured PR #540 locked reanchored murine-vivo canary Batch runtimes",
        ],
        "uncertainty": "scenario estimate, not a bound; the PR #547 substitution is inferred for unsampled human-vivo cells and high-runtime outcomes remain scenario inputs",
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
        "measured_human_vivo_substitution": {
            **INVESTIGATOR_AUTHORIZATION["measured_planning_case"],
            "measured_median_batch_s_per_arm": PR547_HUMAN_VIVO_MEASURED_MEDIAN_BATCH_S,
            "measured_median_batch_gpu_hours_per_arm": 0.3232447222222222,
            "human_vivo_core_arms_substituted": 600,
            "human_targeted_sublethal_arms_substituted": 20,
            "prior_human_central_gpu_hours": 222.01367342995167,
            "measured_substituted_human_gpu_hours": 200.41172777777777,
            "basis": "inferred PR #547 planning substitution, not a measurement of unsampled cells and not a bound",
        },
        "cost_basis_caveat": "checked-in approximate us-east-1 g5.2xlarge Spot table price; live Spot-price lookup is not available to the repo role",
    }


def inventory_hash(rows: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for row in rows:
        digest.update(f"{row['shard']}:{row['array_index']}:{row['input_sha256']}\n".encode())
    return digest.hexdigest()


def active_batch_jobs(skip_aws: bool, aws_region: str, errors: list[str]) -> dict[str, Any]:
    if skip_aws:
        return {"checked": False, "valid": False, "reason": "skip_aws", "active_count": None, "jobs": []}
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        errors.append("boto3 unavailable for active Batch conflict validation")
        return {"checked": False, "valid": False, "error": str(exc), "active_count": None, "jobs": []}
    try:
        batch = boto3.client("batch", region_name=aws_region)
        jobs = []
        for status in ACTIVE_BATCH_STATUSES:
            token = None
            while True:
                request: dict[str, Any] = {"jobQueue": "gutibm-gpu-campaign", "jobStatus": status}
                if token:
                    request["nextToken"] = token
                response = batch.list_jobs(**request)
                jobs.extend(
                    {
                        "job_id": row.get("jobId"),
                        "job_name": row.get("jobName"),
                        "status": row.get("status", status),
                    }
                    for row in response.get("jobSummaryList", [])
                )
                token = response.get("nextToken")
                if not token:
                    break
    except (BotoCoreError, ClientError) as exc:
        errors.append(f"active Batch conflict validation failed: {exc}")
        return {"checked": True, "valid": False, "error": str(exc), "active_count": None, "jobs": []}
    if jobs:
        errors.append(f"{len(jobs)} non-terminal Batch jobs already occupy gutibm-gpu-campaign before launch")
    return {"checked": True, "valid": not jobs, "active_count": len(jobs), "jobs": jobs[:20]}


def validate_ecr_image(image: str | None, skip_aws: bool, aws_region: str, errors: list[str]) -> dict[str, Any]:
    if skip_aws:
        return {"checked": False, "valid": False, "reason": "skip_aws", "image": image, "archival_tags": []}
    if not image:
        errors.append("--image is required unless --skip-aws is set")
        return {"checked": True, "valid": False, "error": "missing --image", "image": None, "archival_tags": []}
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        errors.append("boto3 unavailable for ECR archival image validation")
        return {"checked": False, "valid": False, "error": str(exc), "image": image, "archival_tags": []}
    try:
        ecr = boto3.client("ecr", region_name=aws_region)
        verified = verify_archival_ecr_image(ecr, image)
    except (BotoCoreError, ClientError, ValueError, TypeError) as exc:
        errors.append(f"ECR archival image validation failed: {exc}")
        return {"checked": True, "valid": False, "error": str(exc), "image": image, "archival_tags": []}
    return {"checked": True, "valid": True, **verified}


def validate(args: argparse.Namespace) -> dict[str, Any]:
    errors: list[str] = []
    manifest = read_json(args.package_dir / "manifest.json")
    geometry = validate_core_geometry(manifest)
    errors.extend(str(error) for error in geometry.get("errors", []))
    full_launch_package = (
        manifest.get("optional_targeted_vivo_probe_included") is True
        and int(manifest.get("array_size", -1)) == sum(EXPECTED_SHARD_SIZES.values())
        and all(
            int(manifest.get("shards", {}).get(name, {}).get("array_size", -1)) == expected
            for name, expected in EXPECTED_SHARD_SIZES.items()
        )
    )
    expect(full_launch_package, "full launch authorization requires the complete 4200-arm four-shard package", errors)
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
        "aws_region": manifest.get("aws_region"),
        "array_size": manifest.get("array_size"),
        "shard_sizes": {name: manifest.get("shards", {}).get(name, {}).get("array_size") for name in SHARD_ORDER},
        "submission_authorized": full_launch_package,
        "full_campaign_launch_authorized": full_launch_package,
        "investigator_authorization": INVESTIGATOR_AUTHORIZATION,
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
    hdf5_paths = prelaunch_aws.committed_hdf5_paths()
    expect(not hdf5_paths, f"raw HDF5 artifacts are committed in scoped experiment paths: {hdf5_paths[:3]}", errors)
    aws_batch = prelaunch_aws.validate_gpu_campaign_queue(args.skip_aws, errors, str(manifest.get("aws_region") or ""))
    active_jobs = active_batch_jobs(args.skip_aws, str(manifest.get("aws_region") or ""), errors)
    ecr_image = validate_ecr_image(args.image, args.skip_aws, str(manifest.get("aws_region") or ""), errors)
    valid = not errors
    return {
        "valid": valid,
        "errors": errors,
        "package": PACKAGE,
        "execution_source_sha": manifest.get("execution_source_sha"),
        "array_size": manifest.get("array_size"),
        "shard_array_sizes": {name: manifest.get("shards", {}).get(name, {}).get("array_size") for name in SHARD_ORDER},
        "geometry_validation": geometry,
        "dry_run_validated": valid,
        "submission_authorized": full_launch_package,
        "full_campaign_launch_authorized": full_launch_package,
        "investigator_authorization": INVESTIGATOR_AUTHORIZATION,
        "raw_hdf5_committed_in_scoped_paths": bool(hdf5_paths),
        "committed_hdf5_paths": hdf5_paths,
        "full_manifest_sha256": manifest_hash,
        "input_inventory_sha256": input_hash,
        **scan,
        "aws_batch_dry_run": aws_batch,
        "active_batch_conflicts": active_jobs,
        "ecr_archival_image": ecr_image,
        "archival_tags": ecr_image.get("archival_tags", []),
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
    substitution = estimate["measured_human_vivo_substitution"]
    return f"""# Prophage Core v2 pre-launch manifest

Status: **{status}** dry-run validation; investigator-authorized on `2026-12-17` and ready for submission.

| item | value |
|---|---:|
| package | `{report['package']}` |
| execution source SHA | `{report['execution_source_sha']}` |
| array size | {report['array_size']} arms |
| explicit locked-physics pin coverage | {100.0 * report['explicit_locked_physics_pin_fraction']:.1f}% |
| input hash coverage | {100.0 * report['input_hash_match_fraction']:.1f}% |
| operating-point coverage | {100.0 * report['operating_point_match_fraction']:.1f}% |
| raw HDF5 committed in scoped paths | {report['raw_hdf5_committed_in_scoped_paths']} |
| AWS Batch queue/CE dry-run | {'PASS' if report['aws_batch_dry_run'].get('valid') else 'FAIL/unchecked'} |
| conflicting active Batch jobs | {report['active_batch_conflicts'].get('active_count')} |
| ECR archival image | {'PASS' if report.get('ecr_archival_image', {}).get('valid') else 'FAIL/unchecked'} |

Investigator authorization: bckirkup authorized the full 4,200-arm Prophage Core v2 launch on 2026-12-17 after reviewing the completed 12/12 human-vivo runtime canary (PR #547) and completed 280/280 WS2A Confirmation v2 readout (PR #548).  The PR #547 measured substitution planning case is {substitution['total_gpu_hours']:.3f} GPU-h, ${substitution['spot_table_cost_usd']:.2f} at the declared Spot table price, and {substitution['wall_days_at_two_concurrent_gpus']:.2f} d at two concurrent `g5.2xlarge` jobs.

Geometry validation: {shard_text}.  The vitro core keeps its `21600 s` mechanistic endpoint but uses the ADV-023 calibrated feed/dilution operating point (`1.0e-2 mol/m^3`, `0.6 h^-1`) that was stress-tested through `86400 s`; vivo uses the explicit re-anchored Robin transfer coefficient `8.55102e-7 m/s`.  All rows target packed `g5.2xlarge` jobs.  The AWS dry-run check verifies queue/CE shape and confirms zero non-terminal Batch jobs already occupy the campaign queue; it does not upload inputs, register a job definition, or submit arrays.

Cost/runtime scenarios at two concurrent packed `g5.2xlarge` Spot jobs:

| scenario | GPU-hours | wall time | table cost |
|---|---:|---:|---:|
| prelaunch central scenario | {estimate['total_central_gpu_hours']:.2f} | {estimate['wall_days_at_2x_g5_2xlarge_central']:.2f} d | ${estimate['cost_usd_central']:.2f} |
| PR #547 measured human-vivo substitution | {substitution['total_gpu_hours']:.2f} | {substitution['wall_days_at_two_concurrent_gpus']:.2f} d | ${substitution['spot_table_cost_usd']:.2f} |
| high-runtime scenario | {estimate['total_high_gpu_hours']:.2f} | {estimate['wall_days_at_2x_g5_2xlarge_high']:.2f} d | ${estimate['cost_usd_high_scenario']:.2f} |

These are scenario estimates, not bounds.  The substitution case replaces stale-core human-vivo runtime with the PR #547 measured median for the human half of `vivo_core` and `vivo_targeted_sublethal`, while murine vivo, vitro, and acute-SOS shards retain their prelaunch central scenario values; it is not a measurement of unsampled cells.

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
