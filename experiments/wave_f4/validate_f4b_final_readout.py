#!/usr/bin/env python3
"""Independently validate strict Wave F4b production collection provenance and integrity."""

from __future__ import annotations

import argparse
import json
import statistics
import sys
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.path_utils import (
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)


def _decode(value: Any) -> Any:
    if isinstance(value, bytes | np.bytes_):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray):
        if value.shape == (1,):
            return _decode(value[0])
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _read_required_dataset(group: Any, key: str, *, context: str) -> Any:
    if key not in group:
        raise KeyError(f"{context}: missing /run_provenance/{key}")
    return _decode(group[key][()])


def _provenance(h5_path: Path, *, context: str) -> dict[str, Any]:
    with h5py.File(h5_path, "r") as handle:
        if "run_provenance" not in handle:
            raise KeyError(f"{context}: missing /run_provenance")
        group = handle["run_provenance"]
        return {
            "git_sha": _read_required_dataset(group, "git_sha", context=context),
            "container_image_digest": _read_required_dataset(
                group, "container_image_digest", context=context
            ),
            "chemistry_placement": _read_required_dataset(
                group, "chemistry_placement", context=context
            ),
            "job_id": _read_required_dataset(group, "job_id", context=context),
            "termination_reason_code": int(
                _read_required_dataset(group, "termination_reason_code", context=context)
            ),
            "termination_step": int(_read_required_dataset(group, "termination_step", context=context)),
            "termination_time": float(
                _read_required_dataset(group, "termination_time", context=context)
            ),
        }


def _validate_collection_totals(
    collection: dict[str, Any],
    records: list[Any],
    launch: dict[str, Any],
    *,
    expected_total_arms: int,
    failures: list[str],
) -> dict[str, int]:
    if collection.get("complete") is not True:
        failures.append("collection complete is not true")
    if int(collection.get("failure_count", -1)) != 0:
        failures.append(f"collection failure_count={collection.get('failure_count')!r} != 0")
    if int(collection.get("readout_valid_arm_count", -1)) != len(records):
        failures.append(
            f"readout_valid_arm_count={collection.get('readout_valid_arm_count')!r} != records={len(records)}"
        )

    subwave_records = {
        str(item.get("sub_wave")): item for item in launch.get("sub_waves", []) if isinstance(item, dict)
    }
    expected_counts = {
        sub_wave: int(item.get("array_size", -1)) for sub_wave, item in subwave_records.items()
    }
    if sum(expected_counts.values()) != expected_total_arms:
        failures.append(
            f"launch total arms={sum(expected_counts.values())} != production expected_total_arms={expected_total_arms}"
        )
    observed_counts = Counter(str(record.get("sub_wave")) for record in records)
    if observed_counts != Counter(expected_counts):
        failures.append(
            f"sub-wave record counts mismatch: observed={dict(observed_counts)} expected={expected_counts}"
        )
    return expected_counts


def _validate_batch_metadata(
    record: dict[str, Any],
    sub_record: dict[str, Any],
    *,
    expected_backend: str,
    failures: list[str],
    wrong_job_ids: list[str],
) -> str:
    arm_id = str(record.get("arm_id", ""))
    index = int(record.get("index", -1))
    expected_job_id = f"{sub_record.get('parent_job_id')}:{index}"
    if record.get("batch_status") != "SUCCEEDED":
        failures.append(f"{arm_id}: batch_status={record.get('batch_status')!r}")
    if record.get("batch_job_id") != expected_job_id:
        wrong_job_ids.append(arm_id)
        failures.append(f"{arm_id}: collection job {record.get('batch_job_id')!r} != {expected_job_id!r}")
    metadata = record.get("execution_metadata") or {}
    if metadata.get("backend") != expected_backend:
        failures.append(f"{arm_id}: execution backend {metadata.get('backend')!r} != {expected_backend!r}")
    if metadata.get("job_definition") != sub_record.get("job_definition"):
        failures.append(f"{arm_id}: job definition metadata mismatch")
    if metadata.get("batch_job_id") != expected_job_id:
        wrong_job_ids.append(arm_id)
        failures.append(f"{arm_id}: embedded batch_job_id mismatch")
    return expected_job_id


def _validate_integrity(
    record: dict[str, Any],
    *,
    expected_horizon_step: int,
    failures: list[str],
) -> int:
    arm_id = str(record.get("arm_id", ""))
    integrity = record.get("scientific_integrity") or {}
    if integrity.get("failures"):
        failures.extend(f"{arm_id}: {failure}" for failure in integrity["failures"])
    if integrity.get("conservation_ok") is not True:
        failures.append(f"{arm_id}: conservation check is not true")
    if int(integrity.get("termination_reason_code", -1)) != 0:
        failures.append(f"{arm_id}: integrity termination_reason_code != 0")
    if int(integrity.get("summary_first_step", -1)) != 0 or int(
        integrity.get("summary_final_step", -1)
    ) != expected_horizon_step:
        failures.append(f"{arm_id}: summary first/final steps do not span 0..{expected_horizon_step}")
    if int(integrity.get("summary_missing_rows", -1)) != 0:
        failures.append(f"{arm_id}: summary trajectory has missing rows")
    return int(integrity.get("final_n_total", 0))


def _validate_provenance(
    h5_path: Path,
    *,
    arm_id: str,
    expected_job_id: str,
    expected_execution_sha: str,
    expected_image_digest: str,
    expected_backend: str,
    expected_horizon_step: int,
    expected_horizon_time_s: float,
    failures: list[str],
    wrong_job_ids: list[str],
    identity_counts: dict[str, Counter[str]],
) -> None:
    provenance = _provenance(h5_path, context=arm_id)
    for key, counter in identity_counts.items():
        counter[str(provenance[key])] += 1
    if provenance["git_sha"] != expected_execution_sha:
        failures.append(f"{arm_id}: git_sha mismatch")
    if provenance["container_image_digest"] != expected_image_digest:
        failures.append(f"{arm_id}: container image digest mismatch")
    if provenance["chemistry_placement"] != expected_backend:
        failures.append(f"{arm_id}: provenance chemistry placement mismatch")
    if provenance["job_id"] != expected_job_id:
        wrong_job_ids.append(arm_id)
        failures.append(f"{arm_id}: provenance job_id mismatch")
    if provenance["termination_reason_code"] != 0:
        failures.append(f"{arm_id}: provenance termination_reason_code != 0")
    if provenance["termination_step"] != expected_horizon_step:
        failures.append(f"{arm_id}: provenance termination_step != {expected_horizon_step}")
    if abs(provenance["termination_time"] - expected_horizon_time_s) > 1.0e-6:
        failures.append(f"{arm_id}: provenance termination_time != {expected_horizon_time_s}")


def _final_population_summary(
    valid_rows: list[dict[str, Any]], per_subwave_final: defaultdict[str, list[int]]
) -> dict[str, Any]:
    final_values = [int((row.get("scientific_integrity") or {}).get("final_n_total", 0)) for row in valid_rows]
    return {
        "min": min(final_values) if final_values else None,
        "median": statistics.median(final_values) if final_values else None,
        "max": max(final_values) if final_values else None,
        "zero_count": sum(value == 0 for value in final_values),
        "per_subwave": {
            sub_wave: {
                "min": min(values),
                "median": statistics.median(values),
                "max": max(values),
                "zero_count": sum(value == 0 for value in values),
            }
            for sub_wave, values in sorted(per_subwave_final.items())
            if values
        },
    }


def validate_collection(
    collection: dict[str, Any],
    launch: dict[str, Any],
    *,
    expected_execution_sha: str,
    expected_image_digest: str,
    expected_backend: str,
    expected_horizon_step: int,
    expected_horizon_time_s: float,
    spot_rate_per_gpu_hour: float,
    collection_dir: Path,
    expected_total_arms: int,
) -> dict[str, Any]:
    failures: list[str] = []
    records = collection.get("records")
    if not isinstance(records, list):
        raise TypeError("collection records must be a list")
    expected_counts = _validate_collection_totals(
        collection,
        records,
        launch,
        expected_total_arms=expected_total_arms,
        failures=failures,
    )
    subwave_records = {
        str(item.get("sub_wave")): item for item in launch.get("sub_waves", []) if isinstance(item, dict)
    }

    valid_rows: list[dict[str, Any]] = []
    wrong_job_ids: list[str] = []
    identity_counts: dict[str, Counter[str]] = {
        "git_sha": Counter(),
        "container_image_digest": Counter(),
        "chemistry_placement": Counter(),
    }
    per_subwave_runtime: defaultdict[str, float] = defaultdict(float)
    per_subwave_final: defaultdict[str, list[int]] = defaultdict(list)
    repair_count = 0
    compressed_output_bytes = 0

    for record in records:
        arm_id = str(record.get("arm_id", ""))
        sub_wave = str(record.get("sub_wave", ""))
        sub_record = subwave_records.get(sub_wave, {})
        expected_job_id = _validate_batch_metadata(
            record,
            sub_record,
            expected_backend=expected_backend,
            failures=failures,
            wrong_job_ids=wrong_job_ids,
        )
        repair_count += int(record.get("repair_count") or 0)
        compressed_output_bytes += int((record.get("output_object") or {}).get("size_bytes") or 0)
        per_subwave_final[sub_wave].append(
            _validate_integrity(record, expected_horizon_step=expected_horizon_step, failures=failures)
        )
        h5_path = validate_input_path_within(collection_dir, str(record.get("h5_path", "")))
        _validate_provenance(
            h5_path,
            arm_id=arm_id,
            expected_job_id=expected_job_id,
            expected_execution_sha=expected_execution_sha,
            expected_image_digest=expected_image_digest,
            expected_backend=expected_backend,
            expected_horizon_step=expected_horizon_step,
            expected_horizon_time_s=expected_horizon_time_s,
            failures=failures,
            wrong_job_ids=wrong_job_ids,
            identity_counts=identity_counts,
        )
        per_subwave_runtime[sub_wave] += float(record.get("batch_run_ms") or 0.0) / 3_600_000.0
        valid_rows.append(record)

    checkpoint_objects = sum(
        int((summary.get("checkpoints") or {}).get("object_count") or 0)
        for summary in (collection.get("sub_wave_summaries") or {}).values()
    )
    if repair_count != 0:
        failures.append(f"repair_count={repair_count} != 0")
    if checkpoint_objects != 0:
        failures.append(f"checkpoint_objects={checkpoint_objects} != 0")

    total_runtime_hours = sum(per_subwave_runtime.values())
    return {
        "schema": "wave_f4b_production_final_validation.v1",
        "created_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "passed": not failures,
        "failures": failures,
        "launch_id": collection.get("launch_id"),
        "validated_arm_count": len(valid_rows),
        "expected_subwave_arm_counts": expected_counts,
        "wrong_job_id_count": len(set(wrong_job_ids)),
        "repair_count": repair_count,
        "checkpoint_object_count": checkpoint_objects,
        "identity_counts": {key: dict(counter) for key, counter in identity_counts.items()},
        "expected_identity": {
            "git_sha": expected_execution_sha,
            "container_image_digest": expected_image_digest,
            "chemistry_placement": expected_backend,
        },
        "expected_horizon": {
            "termination_step": expected_horizon_step,
            "termination_time_s": expected_horizon_time_s,
        },
        "runtime": {
            "measured_gpu_instance_hours_total": total_runtime_hours,
            "fallback_spot_cost_usd_total": total_runtime_hours * spot_rate_per_gpu_hour,
            "spot_rate_per_gpu_hour_usd": spot_rate_per_gpu_hour,
            "per_subwave_gpu_instance_hours": dict(sorted(per_subwave_runtime.items())),
        },
        "outputs": {
            "compressed_output_bytes": compressed_output_bytes,
        },
        "final_population": _final_population_summary(valid_rows, per_subwave_final),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True)
    parser.add_argument("--launch-record", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--expected-execution-sha", required=True)
    parser.add_argument("--expected-image-digest", required=True)
    parser.add_argument("--expected-backend", required=True)
    parser.add_argument("--expected-horizon-step", type=int, default=14400)
    parser.add_argument("--expected-horizon-time-s", type=float, default=864000.0)
    parser.add_argument("--spot-rate-per-gpu-hour", type=float, default=0.42)
    parser.add_argument("--expected-total-arms", type=int, default=280)
    args = parser.parse_args(argv)

    collection_path = validate_input_path(args.collection)
    collection = json.loads(collection_path.read_text(encoding="utf-8"))
    launch_path = validate_input_path(args.launch_record)
    launch = json.loads(launch_path.read_text(encoding="utf-8"))
    report = validate_collection(
        collection,
        launch,
        expected_execution_sha=args.expected_execution_sha,
        expected_image_digest=args.expected_image_digest,
        expected_backend=args.expected_backend,
        expected_horizon_step=args.expected_horizon_step,
        expected_horizon_time_s=args.expected_horizon_time_s,
        spot_rate_per_gpu_hour=args.spot_rate_per_gpu_hour,
        collection_dir=collection_path.parent,
        expected_total_arms=args.expected_total_arms,
    )
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    write_text_file(args.output, text, allow_external=True)
    print(json.dumps({"passed": report["passed"], "failures": len(report["failures"]), "output": args.output}))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
