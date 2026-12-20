#!/usr/bin/env python3
"""Collect and summarize the two-cell Spec 14 prophage canary.

Downloads array-child `output.h5.gz` objects, reconstructs per-arm analysis
directories from the committed package manifest, runs the standard analyzer,
and writes a bounded canary ledger.  This script never submits or resubmits
Batch jobs and never authorizes the full factorial array.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import math
import re
import shutil
import statistics
import sys
from pathlib import Path
from typing import Any

from gut_ibm_tools.aws_batch_estimate import PRICE_TABLE_USD_PER_HOUR
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

ROOT = Path(__file__).resolve().parent
if str(ROOT.parent) not in sys.path:
    sys.path.insert(0, str(ROOT.parent))
from campaign_numerics import validate_hdf5_species_conservation


def load_sibling_module(filename: str, alias: str) -> Any:
    path = ROOT / filename
    spec = importlib.util.spec_from_file_location(alias, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load sibling module: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[alias] = module
    spec.loader.exec_module(module)
    return module


_analyze_module = load_sibling_module("analyze.py", "spec14_prophage_canary_analyze")
_prepare_module = load_sibling_module("prepare.py", "spec14_prophage_canary_prepare")
analyze_arm = _analyze_module.analyze_arm
analyze_run_root = _analyze_module.analyze_run_root
write_bounded_analysis = _analyze_module.write_bounded_analysis
write_csv = _analyze_module.write_csv
OUTPUT_H5 = _prepare_module.OUTPUT_H5
render_json = _prepare_module.render_json
write_rendered_json = _prepare_module.write_rendered_json

ARM_METADATA_JSON = "arm_metadata.json"
S3_PREFIX_RE = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._-]*(?:/[A-Za-z0-9][A-Za-z0-9._/-]*)?$")
ARM_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
CANONICAL_INSTANCE_TYPE = "g5.2xlarge"
CANONICAL_SPOT_USD_PER_HOUR = PRICE_TABLE_USD_PER_HOUR[CANONICAL_INSTANCE_TYPE]["spot"]
CORE_FACTORIAL_CELLS = 288
CORE_FACTORIAL_SEEDS = 10
PRIORITIZED_FACTORIAL_SEEDS = 20
MAX_CANARY_ARRAY_SIZE = 1000
SNAPSHOT_MAX_ROWS_PER_ARM = 500
SUMMARY_BY_ARM_CSV = "summary_by_arm.csv"
SUMMARY_CSV = "summary.csv"
DOWNLOAD_ROWS_JSON = "download_rows.json"
BATCH_RUNTIME_ROWS_JSON = "batch_runtime_rows.json"
CHECKPOINT_STORAGE_ROWS_JSON = "checkpoint_storage_rows.json"
SNAPSHOT_ARM_TEXT_FILES = ("arm_metadata.json", "provenance.json")
SNAPSHOT_ANALYSIS_FILES = (SUMMARY_BY_ARM_CSV, "bounded_diagnostic_summary.json")
SNAPSHOT_TOP_LEVEL_FILES = (DOWNLOAD_ROWS_JSON, BATCH_RUNTIME_ROWS_JSON, CHECKPOINT_STORAGE_ROWS_JSON)
CONTRAST_SPECS = [
    ("cole2", "null", "cole2_minus_null"),
    ("cole2", "cole2_kill_null", "cole2_minus_kill_null"),
    ("cole2", "cole2_sublethal_dnase", "cole2_minus_sublethal_dnase"),
    ("cole2_sublethal_dnase", "cole2_kill_null", "sublethal_dnase_minus_kill_null"),
]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--s3-output-prefix", required=True)
    parser.add_argument("--run-root", type=Path, default=ROOT / "canary_run")
    parser.add_argument("--ledger", type=Path, default=ROOT / "CANARY_LEDGER.md")
    parser.add_argument("--summary-json", type=Path, default=ROOT / "CANARY_SUMMARY.json")
    parser.add_argument("--aws-record", type=Path, default=ROOT / "CANARY_AWS_RECORD.json")
    parser.add_argument("--snapshot-dir", type=Path, default=ROOT / "canary_snapshot")
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument("--skip-runtime-query", action="store_true")
    parser.add_argument("--skip-storage-query", action="store_true")
    parser.add_argument(
        "--reference-runtime-hours",
        action="append",
        default=[],
        metavar="REGIME=HOURS",
        help="settled prior per-arm runtime for a regime absent from this collection",
    )
    return parser.parse_args(argv)


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def checked_s3_prefix(prefix: str) -> str:
    if not S3_PREFIX_RE.fullmatch(prefix):
        raise ValueError(f"unsafe S3 output prefix: {prefix!r}")
    return prefix.rstrip("/")


def validated_array_index(arm: dict[str, Any], array_size: int) -> int:
    raw = arm.get("array_index")
    if isinstance(raw, bool) or not isinstance(raw, int) or not 0 <= raw < array_size:
        raise ValueError(f"invalid array index in canary manifest for arm {arm.get('arm')!r}: {raw!r}")
    return raw


def validated_arm_name(arm: dict[str, Any]) -> str:
    name = arm.get("arm")
    if not isinstance(name, str) or not ARM_NAME_RE.fullmatch(name):
        raise ValueError(f"unsafe arm name in canary manifest: {name!r}")
    return name


def expected_arm_names(manifest: dict[str, Any]) -> set[str]:
    names = [validated_arm_name(arm) for arm in manifest["arms"]]
    if len(set(names)) != len(names):
        raise ValueError("duplicate arm names in canary manifest would overwrite per-arm outputs")
    return set(names)


def reject_unexpected_arm_dirs(run_root: Path, expected: set[str]) -> None:
    present = {path.name for path in run_root.iterdir() if path.is_dir() and path.name != "analysis"}
    unexpected = sorted(present - expected)
    if unexpected:
        raise FileExistsError(
            f"run directory contains outputs outside this canary package: {unexpected[0]}; "
            "use a fresh run directory instead of mixing canary results"
        )


def s3_client_and_errors() -> tuple[Any, tuple[type[Exception], ...]]:
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        raise RuntimeError("collect_canary downloads require boto3; install the python aws extra") from exc
    return boto3.client("s3"), (BotoCoreError, ClientError)


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    without_scheme = prefix.removeprefix("s3://")
    bucket, separator, base_key = without_scheme.partition("/")
    if not separator:
        base_key = ""
    return bucket, base_key.strip("/")


def download_one(
    client: Any,
    download_errors: tuple[type[Exception], ...],
    bucket: str,
    base_key: str,
    arm: dict[str, Any],
    arm_dir: Path,
    array_size: int,
) -> dict[str, Any]:
    index = validated_array_index(arm, array_size)
    validated_arm_name(arm)
    key = f"{base_key}/{index}/output.h5.gz" if base_key else f"{index}/output.h5.gz"
    uri = f"s3://{bucket}/{key}"
    gz_path = arm_dir / "output.h5.gz"
    row = {"arm": arm["arm"], "array_index": index, "uri": uri, "download_rc": 0}
    try:
        client.download_file(bucket, key, str(gz_path))
    except download_errors as exc:
        row["download_rc"] = 1
        row["download_error"] = f"{type(exc).__name__}: {exc}"[-500:]
        return row
    row["output_bytes"] = gz_path.stat().st_size
    with gzip.open(gz_path, "rb") as source, (arm_dir / OUTPUT_H5).open("wb") as target:
        shutil.copyfileobj(source, target)
    gz_path.unlink()
    return row


def cleanup_raw_output(arm_dir: Path) -> None:
    for filename in (OUTPUT_H5, "output.h5.gz"):
        path = arm_dir / filename
        if path.exists():
            path.unlink()


def download_analyze_outputs(
    manifest: dict[str, Any],
    prefix: str,
    run_root: Path,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    download_rows = []
    analysis_rows = []
    array_size = int(manifest["array_size"])
    client, download_errors = s3_client_and_errors()
    bucket, base_key = parse_s3_prefix(prefix)
    for arm in manifest["arms"]:
        arm_dir = prepare_output_directory(run_root / validated_arm_name(arm))
        write_rendered_json(arm_dir / ARM_METADATA_JSON, render_json(metadata_row(arm)))
        download_row = download_one(client, download_errors, bucket, base_key, arm, arm_dir, array_size)
        download_rows.append(download_row)
        h5_path = arm_dir / OUTPUT_H5
        if h5_path.exists():
            validate_hdf5_species_conservation(h5_path)
        analysis_row, _ = analyze_arm(arm_dir)
        analysis_rows.append(analysis_row)
        cleanup_raw_output(arm_dir)
        print(f"downloaded/analyzed {len(analysis_rows)}/{array_size}: {arm['arm']}")
    write_rendered_json(run_root / DOWNLOAD_ROWS_JSON, render_json({"rows": download_rows}))
    return download_rows, analysis_rows


def metadata_row(arm: dict[str, Any]) -> dict[str, Any]:
    excluded = {"array_index", "arm", "kind", "input_sha256"}
    return {key: value for key, value in arm.items() if key not in excluded}


def read_analysis_rows(run_root: Path) -> list[dict[str, str]]:
    path = run_root / "analysis" / SUMMARY_BY_ARM_CSV
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_analysis_rows(run_root: Path, rows: list[dict[str, Any]]) -> None:
    path = run_root / "analysis" / SUMMARY_BY_ARM_CSV
    keys = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def bounded_series_rows(rows: list[dict[str, str]], max_rows: int = SNAPSHOT_MAX_ROWS_PER_ARM) -> list[dict[str, str]]:
    if len(rows) <= max_rows:
        return rows
    stride = math.ceil((len(rows) - 1) / (max_rows - 1))
    indices = list(range(0, len(rows) - 1, stride))
    if not indices or indices[-1] != len(rows) - 1:
        indices.append(len(rows) - 1)
    return [rows[index] for index in indices]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def copy_snapshot_text(source: Path, target: Path) -> bool:
    if not source.exists():
        return False
    write_text_file(target, source.read_text())
    return True


def reject_unexpected_snapshot_dirs(snapshot_root: Path, expected: set[str]) -> None:
    if not snapshot_root.exists():
        return
    allowed = expected | {"analysis"}
    present = {path.name for path in snapshot_root.iterdir() if path.is_dir()}
    unexpected = sorted(present - allowed)
    if unexpected:
        raise FileExistsError(
            f"snapshot directory contains stale arm output {unexpected[0]}; use a fresh snapshot directory"
        )


def export_arm_snapshot(arm_dir: Path, snapshot_root: Path) -> dict[str, int]:
    target_dir = prepare_output_directory(snapshot_root / arm_dir.name)
    copied_files = 0
    for filename in SNAPSHOT_ARM_TEXT_FILES:
        copied_files += int(copy_snapshot_text(arm_dir / filename, target_dir / filename))
    source_rows = read_csv_rows(arm_dir / SUMMARY_CSV)
    bounded_rows = bounded_series_rows(source_rows)
    write_csv(target_dir / SUMMARY_CSV, bounded_rows)
    return {
        "files": copied_files + int(bool(bounded_rows)),
        "source_rows": len(source_rows),
        "retained_rows": len(bounded_rows),
    }


def copy_snapshot_group_files(source_dir: Path, target_dir: Path, filenames: tuple[str, ...]) -> int:
    copied = 0
    for filename in filenames:
        copied += int(copy_snapshot_text(source_dir / filename, target_dir / filename))
    return copied


def export_lightweight_snapshot(
    run_root: Path,
    snapshot_root: Path,
    top_level_files: tuple[str, ...] = SNAPSHOT_TOP_LEVEL_FILES,
) -> dict[str, Any]:
    if run_root.resolve() == snapshot_root.resolve():
        raise ValueError("snapshot directory must be distinct from the run root")
    expected = {
        path.name
        for path in run_root.iterdir()
        if path.is_dir() and path.name != "analysis"
    }
    snapshot_root = prepare_output_directory(snapshot_root)
    reject_unexpected_snapshot_dirs(snapshot_root, expected)
    arm_stats = []
    for arm_dir in sorted(run_root.iterdir()):
        if arm_dir.is_dir() and arm_dir.name != "analysis":
            arm_stats.append(export_arm_snapshot(arm_dir, snapshot_root))
    analysis_dir = prepare_output_directory(snapshot_root / "analysis")
    copied_files = sum(stat["files"] for stat in arm_stats)
    copied_files += copy_snapshot_group_files(run_root / "analysis", analysis_dir, SNAPSHOT_ANALYSIS_FILES)
    copied_files += copy_snapshot_group_files(run_root, snapshot_root, top_level_files)
    for filename in SNAPSHOT_TOP_LEVEL_FILES:
        if filename not in top_level_files:
            stale_path = snapshot_root / filename
            if stale_path.exists():
                stale_path.unlink()
    provenance = {
        "summary_csv_policy": (
            f"at most {SNAPSHOT_MAX_ROWS_PER_ARM} rows per arm; rows are evenly spaced "
            "and the final row is always retained"
        ),
        "raw_hdf5_retention": "raw output.h5.gz objects remain in S3 and are not committed",
        "max_rows_per_arm": SNAPSHOT_MAX_ROWS_PER_ARM,
    }
    write_rendered_json(snapshot_root / "snapshot_provenance.json", render_json(provenance))
    return {
        "arm_count": len(arm_stats),
        "copied_file_count": copied_files + 1,
        "source_summary_row_count": sum(stat["source_rows"] for stat in arm_stats),
        "retained_summary_row_count": sum(stat["retained_rows"] for stat in arm_stats),
    }


def float_value(row: dict[str, Any], key: str) -> float:
    raw = row.get(key)
    if raw is None or raw == "":
        return math.nan
    try:
        return float(raw)
    except (TypeError, ValueError):
        return math.nan


def finite_values(rows: list[dict[str, Any]], key: str) -> list[float]:
    return [value for value in (float_value(row, key) for row in rows) if math.isfinite(value)]


def finite_zero_preserving_values(rows: list[dict[str, Any]], key: str) -> list[float]:
    values = []
    for row in rows:
        raw = row.get(key)
        if raw is None or raw == "":
            continue
        try:
            value = float(raw)
        except (TypeError, ValueError):
            continue
        if math.isfinite(value):
            values.append(value)
    return values


def distribution(values: list[float]) -> dict[str, float | int]:
    if not values:
        return {"n": 0}
    return {
        "n": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "minimum": min(values),
        "maximum": max(values),
    }


def truthy(row: dict[str, Any], key: str) -> bool:
    return str(row.get(key, "")).lower() == "true"


def count_values(rows: list[dict[str, str]], key: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in rows:
        value = row.get(key, "missing") or "missing"
        counts[value] = counts.get(value, 0) + 1
    return dict(sorted(counts.items()))


def max_finite(rows: list[dict[str, str]], key: str) -> float:
    values = finite_values(rows, key)
    return max(values) if values else math.nan


def json_safe(value: Any) -> Any:
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    return value


def parse_reference_runtime_hours(values: list[str]) -> dict[str, float]:
    parsed = {}
    for value in values:
        regime, separator, raw_hours = value.partition("=")
        if not separator or regime not in {"vitro", "vivo"}:
            raise ValueError(f"--reference-runtime-hours must be vitro=HOURS or vivo=HOURS: {value!r}")
        hours = float(raw_hours)
        if not math.isfinite(hours) or hours < 0.0:
            raise ValueError(f"reference runtime must be a nonnegative finite hour value: {value!r}")
        parsed[regime] = hours
    return parsed


def load_optional_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(validate_input_path(path).read_text())


def validate_aws_record(record: dict[str, Any], output_prefix: str, manifest: dict[str, Any]) -> None:
    if not record:
        return
    mismatches = []
    if record.get("output_s3_prefix") != output_prefix:
        mismatches.append("output_s3_prefix")
    if record.get("execution_source_sha") != manifest.get("execution_source_sha"):
        mismatches.append("execution_source_sha")
    if record.get("array_size") != manifest.get("array_size"):
        mismatches.append("array_size")
    if mismatches:
        raise ValueError(
            "AWS record does not match this canary collection; refusing to attribute results: "
            + ",".join(mismatches)
        )
    binary_provenance = record.get("binary_payload_provenance")
    if binary_provenance is not None:
        git_sha = ""
        if isinstance(binary_provenance, dict):
            git_sha = str(binary_provenance.get("git_sha", ""))
        if (
            not isinstance(binary_provenance, dict)
            or not re.fullmatch(r"[0-9a-f]{40}", git_sha)
            or not binary_provenance.get("audit")
            or not binary_provenance.get("equivalence_evidence")
        ):
            raise ValueError(
                "binary_payload_provenance must include a full lowercase git_sha, audit, and equivalence_evidence"
            )


def batch_client() -> Any:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("Batch runtime collection requires boto3; install the python aws extra") from exc
    return boto3.client("batch")


def validated_array_size(manifest: dict[str, Any]) -> int:
    array_size = int(manifest.get("array_size") or 0)
    if array_size < 1 or array_size > MAX_CANARY_ARRAY_SIZE:
        raise ValueError(f"canary array_size outside supported bound 1..{MAX_CANARY_ARRAY_SIZE}: {array_size}")
    if len(manifest.get("arms", [])) != array_size:
        raise ValueError("manifest array_size does not match its arm rows")
    return array_size


def describe_array_children(client: Any, array_job_id: str, array_size: int) -> list[dict[str, Any]]:
    child_ids = [f"{array_job_id}:{index}" for index in range(array_size)]
    jobs = []
    for start in range(0, len(child_ids), 100):
        response = client.describe_jobs(jobs=child_ids[start:start + 100])
        jobs.extend(response.get("jobs", []))
    return jobs


def attempt_duration_ms(attempt: dict[str, Any]) -> int:
    started = int(attempt.get("startedAt") or 0)
    stopped = int(attempt.get("stoppedAt") or 0)
    if started <= 0 or stopped <= started:
        return 0
    return stopped - started


def runtime_row(job: dict[str, Any], index: int, arm: str) -> dict[str, Any]:
    attempts = job.get("attempts", [])
    runtime_ms = sum(attempt_duration_ms(attempt) for attempt in attempts)
    created = int(job.get("createdAt") or 0)
    first_started_values = [int(attempt.get("startedAt") or 0) for attempt in attempts if attempt.get("startedAt")]
    first_started = min(first_started_values, default=int(job.get("startedAt") or 0))
    gpu_hours = runtime_ms / 3_600_000.0
    return {
        "array_index": index,
        "arm": arm,
        "batch_job_id": job.get("jobId", ""),
        "status": job.get("status", "missing"),
        "status_reason": job.get("statusReason", ""),
        "attempt_count": len(attempts),
        "gpu_wall_clock_s": runtime_ms / 1000.0,
        "gpu_wall_clock_hours": gpu_hours,
        "queue_latency_s": max(0.0, (first_started - created) / 1000.0) if created and first_started else None,
        "cost_usd_at_g5_2xlarge_spot_table": gpu_hours * CANONICAL_SPOT_USD_PER_HOUR,
    }


def collect_batch_runtimes(manifest: dict[str, Any], aws_record: dict[str, Any], run_root: Path) -> list[dict[str, Any]]:
    array_job_id = str(aws_record.get("array_job_id") or "")
    if not array_job_id:
        raise ValueError("AWS record lacks array_job_id; cannot measure per-arm GPU wall clock")
    array_size = validated_array_size(manifest)
    jobs = describe_array_children(batch_client(), array_job_id, array_size)
    by_id = {str(job.get("jobId")): job for job in jobs}
    rows = []
    missing = []
    for arm in manifest["arms"]:
        index = validated_array_index(arm, array_size)
        child_id = f"{array_job_id}:{index}"
        job = by_id.get(child_id)
        if job is None:
            missing.append(child_id)
            continue
        rows.append(runtime_row(job, index, str(arm["arm"])))
    if missing:
        raise ValueError(f"missing Batch child runtime records: {missing[:3]} ({len(missing)} missing)")
    write_rendered_json(run_root / BATCH_RUNTIME_ROWS_JSON, render_json({"rows": rows}))
    return rows


def checkpoint_inventory_one(
    client: Any,
    download_errors: tuple[type[Exception], ...],
    bucket: str,
    base_key: str,
    arm: dict[str, Any],
    array_size: int,
) -> dict[str, Any]:
    index = validated_array_index(arm, array_size)
    prefix = f"{base_key}/{index}/" if base_key else f"{index}/"
    row = {
        "arm": arm["arm"],
        "array_index": index,
        "physical_regime": arm.get("physical_regime", ""),
        "prefix": f"s3://{bucket}/{prefix}",
        "object_count": 0,
        "bytes": 0,
        "inventory_rc": 0,
    }
    try:
        paginator = client.get_paginator("list_objects_v2")
        for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
            contents = page.get("Contents", [])
            row["object_count"] += len(contents)
            row["bytes"] += sum(int(obj.get("Size") or 0) for obj in contents)
    except download_errors as exc:
        row["inventory_rc"] = 1
        row["inventory_error"] = f"{type(exc).__name__}: {exc}"[-500:]
    return row


def collect_checkpoint_inventory(manifest: dict[str, Any], aws_record: dict[str, Any], run_root: Path) -> list[dict[str, Any]]:
    prefix = str(aws_record.get("checkpoint_s3_prefix") or "")
    if not prefix:
        return []
    checked = checked_s3_prefix(prefix)
    array_size = validated_array_size(manifest)
    client, download_errors = s3_client_and_errors()
    bucket, base_key = parse_s3_prefix(checked)
    rows = [
        checkpoint_inventory_one(client, download_errors, bucket, base_key, arm, array_size)
        for arm in manifest["arms"]
    ]
    write_rendered_json(run_root / CHECKPOINT_STORAGE_ROWS_JSON, render_json({"rows": rows}))
    return rows


def checkpoint_storage_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    total_bytes = sum(int(row.get("bytes") or 0) for row in rows)
    by_regime: dict[str, dict[str, Any]] = {}
    for row in rows:
        regime = str(row.get("physical_regime") or "unknown")
        bucket = by_regime.setdefault(regime, {"arm_count": 0, "object_count": 0, "bytes": 0, "max_arm_bytes": 0})
        bucket["arm_count"] += 1
        bucket["object_count"] += int(row.get("object_count") or 0)
        row_bytes = int(row.get("bytes") or 0)
        bucket["bytes"] += row_bytes
        bucket["max_arm_bytes"] = max(int(bucket["max_arm_bytes"]), row_bytes)
    for bucket in by_regime.values():
        bucket["gib"] = int(bucket["bytes"]) / float(1024**3)
        bucket["max_arm_gib"] = int(bucket["max_arm_bytes"]) / float(1024**3)
    return {
        "row_count": len(rows),
        "inventory_error_count": sum(1 for row in rows if int(row.get("inventory_rc") or 0)),
        "object_count": sum(int(row.get("object_count") or 0) for row in rows),
        "bytes": total_bytes,
        "gib": total_bytes / float(1024**3),
        "by_regime": by_regime,
    }


def runtime_index(runtime_rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {str(row["arm"]): row for row in runtime_rows}


def censored_row_class(row: dict[str, Any]) -> str:
    if row.get("analysis_status") == "ok":
        return "analyzed"
    reason = str(row.get("batch_status_reason") or "")
    if "exceeded timeout" in reason:
        return "batch_timeout_no_output"
    status = str(row.get("batch_status") or "")
    if status == "SUCCEEDED":
        return "batch_completed_missing_output"
    try:
        attempts = float(row.get("batch_attempt_count") or 0)
    except (TypeError, ValueError):
        attempts = 0.0
    user_authorized = "user-authorized" in reason.lower()
    if reason and attempts > 0:
        if user_authorized:
            return "user_terminated_after_start_no_output"
        return "batch_failed_after_start_no_output"
    if reason:
        if user_authorized:
            return "user_cancelled_before_start_no_output"
        return "batch_failed_before_start_no_output"
    return "missing_output_unclassified"


def attach_runtime_metrics(rows: list[dict[str, str]], runtime_rows: list[dict[str, Any]]) -> None:
    indexed = runtime_index(runtime_rows)
    for row in rows:
        runtime = indexed.get(str(row.get("arm", "")))
        if runtime is None:
            continue
        row["gpu_wall_clock_s"] = runtime["gpu_wall_clock_s"]
        row["gpu_wall_clock_hours"] = runtime["gpu_wall_clock_hours"]
        row["batch_attempt_count"] = runtime["attempt_count"]
        row["batch_status"] = runtime["status"]
        row["batch_status_reason"] = runtime["status_reason"]
        row["cost_usd_at_g5_2xlarge_spot_table"] = runtime["cost_usd_at_g5_2xlarge_spot_table"]
        row["censor_class"] = censored_row_class(row)


def summarize_by_toxin(rows: list[dict[str, str]]) -> dict[str, Any]:
    toxins = sorted({row.get("toxin_arm", "") for row in rows if row.get("toxin_arm")})
    by_toxin = {}
    for toxin in toxins:
        subset = [row for row in rows if row.get("toxin_arm") == toxin and row.get("analysis_status") == "ok"]
        causes: dict[str, int] = {}
        for row in subset:
            cause = row.get("termination_cause", "unknown") or "unknown"
            causes[cause] = causes.get(cause, 0) + 1
        by_toxin[toxin] = {
            "completed_analysis_rows": len(subset),
            "inductions": distribution(finite_values(subset, "prophage_inductions")),
            "inducible_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_inducible_per_bacterium_day")
            ),
            "community_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_community_per_bacterium_day")
            ),
            "inducible_hazard_per_s": distribution(finite_values(subset, "inducible_hazard_per_s")),
            "termination_time_s": distribution(finite_values(subset, "termination_time_s")),
            "gpu_wall_clock_hours": distribution(finite_values(subset, "gpu_wall_clock_hours")),
            "cost_usd_at_g5_2xlarge_spot_table": distribution(finite_values(subset, "cost_usd_at_g5_2xlarge_spot_table")),
            "batch_status_counts": count_values(subset, "batch_status"),
            "termination_causes": causes,
            "lopez_context_class_counts": count_values(subset, "lopez_context_class"),
            "depaepe_mouse_hazard_class_counts": count_values(subset, "depaepe_mouse_hazard_class"),
            "mitc_exvivo_hazard_class_counts": count_values(subset, "mitc_exvivo_hazard_class"),
            "community_rate_integration_abs_error_max": max_finite(subset, "community_rate_integration_abs_error"),
            "inducible_rate_integration_abs_error_max": max_finite(subset, "inducible_rate_integration_abs_error"),
        }
    return by_toxin


def physical_regime(row: dict[str, str]) -> str:
    return row.get("physical_regime", "") or "unknown"


def summarize_by_cell_toxin(rows: list[dict[str, str]]) -> dict[str, Any]:
    regimes = sorted({physical_regime(row) for row in rows})
    return {
        regime: summarize_by_toxin([row for row in rows if physical_regime(row) == regime])
        for regime in regimes
    }


def paired_row_index(rows: list[dict[str, str]]) -> dict[tuple[str, str, int], dict[str, str]]:
    return {
        (physical_regime(row), row.get("toxin_arm", ""), int(float(row.get("seed", "0") or 0))): row
        for row in rows
        if row.get("seed")
    }


def paired_deltas(
    indexed: dict[tuple[str, str, int], dict[str, str]],
    regime: str,
    left: str,
    right: str,
) -> tuple[list[float], list[float]]:
    induction_deltas = []
    rate_deltas = []
    for (row_regime, toxin, seed), row in indexed.items():
        if row_regime != regime or toxin != left or (regime, right, seed) not in indexed:
            continue
        other = indexed[(regime, right, seed)]
        if row.get("analysis_status") != "ok" or other.get("analysis_status") != "ok":
            continue
        induction_deltas.append(float_value(row, "prophage_inductions") - float_value(other, "prophage_inductions"))
        rate_deltas.append(
            float_value(row, "prophage_rate_inducible_per_bacterium_day")
            - float_value(other, "prophage_rate_inducible_per_bacterium_day")
        )
    return induction_deltas, rate_deltas


def contrast_regimes(indexed: dict[tuple[str, str, int], dict[str, str]]) -> list[str]:
    return sorted({regime for regime, _toxin, _seed in indexed})


def paired_contrasts(rows: list[dict[str, str]]) -> dict[str, Any]:
    indexed = paired_row_index(rows)
    by_regime = {}
    for regime in contrast_regimes(indexed):
        contrasts = {}
        for left, right, label in CONTRAST_SPECS:
            induction_deltas, rate_deltas = paired_deltas(indexed, regime, left, right)
            contrasts[label] = {
                "paired_seed_count": len(induction_deltas),
                "induction_delta": distribution(induction_deltas),
                "inducible_rate_delta_per_bacterium_day": distribution(rate_deltas),
            }
        by_regime[regime] = contrasts
    return by_regime


def read_arm_timeseries(run_root: Path, arm_name: str) -> list[dict[str, str]]:
    if not ARM_NAME_RE.fullmatch(arm_name):
        raise ValueError(f"unsafe arm name for timeseries read: {arm_name!r}")
    path = validate_input_path(run_root / arm_name / SUMMARY_CSV)
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def row_at_or_before(rows: list[dict[str, str]], time_s: float) -> dict[str, str] | None:
    eligible = [row for row in rows if float_value(row, "time_s") <= time_s + 1e-6]
    if not eligible:
        return None
    return max(eligible, key=lambda row: float_value(row, "time_s"))


def cumulative_rate_per_day(row: dict[str, str], exposure_key: str) -> float:
    inductions = float_value(row, "prophage_inductions")
    exposure = float_value(row, exposure_key)
    if not math.isfinite(inductions) or not math.isfinite(exposure) or exposure <= 0.0:
        return math.nan
    return inductions / exposure * 86400.0


def common_window_metrics(
    left_rows: list[dict[str, str]],
    right_rows: list[dict[str, str]],
) -> dict[str, float] | None:
    if not left_rows or not right_rows:
        return None
    end_time = min(float_value(left_rows[-1], "time_s"), float_value(right_rows[-1], "time_s"))
    if not math.isfinite(end_time) or end_time <= 0.0:
        return None
    left = row_at_or_before(left_rows, end_time)
    right = row_at_or_before(right_rows, end_time)
    if left is None or right is None:
        return None
    return {
        "time_s": end_time,
        "left_inductions": float_value(left, "prophage_inductions"),
        "right_inductions": float_value(right, "prophage_inductions"),
        "left_inducible_rate": cumulative_rate_per_day(left, "prophage_inducible_bacterium_seconds"),
        "right_inducible_rate": cumulative_rate_per_day(right, "prophage_inducible_bacterium_seconds"),
        "left_community_rate": cumulative_rate_per_day(left, "prophage_bacterium_seconds"),
        "right_community_rate": cumulative_rate_per_day(right, "prophage_bacterium_seconds"),
    }


def complete_pairs(
    indexed: dict[tuple[str, str, int], dict[str, str]],
    regime: str,
    left_name: str,
    right_name: str,
) -> list[tuple[dict[str, str], dict[str, str]]]:
    pairs = []
    for (row_regime, toxin, seed), left in indexed.items():
        if row_regime != regime or toxin != left_name or (regime, right_name, seed) not in indexed:
            continue
        right = indexed[(regime, right_name, seed)]
        if left.get("analysis_status") == "ok" and right.get("analysis_status") == "ok":
            pairs.append((left, right))
    return pairs


def append_finite(values: list[float], value: float) -> None:
    if math.isfinite(value):
        values.append(value)


def metric_deltas(
    pairs: list[tuple[dict[str, str], dict[str, str]]],
    series_for: Any,
) -> dict[str, list[float]]:
    deltas = {
        "inductions": [],
        "inducible_rates": [],
        "community_rates": [],
        "common_times": [],
    }
    for left, right in pairs:
        metrics = common_window_metrics(series_for(left), series_for(right))
        if metrics is None:
            continue
        append_finite(deltas["inductions"], metrics["left_inductions"] - metrics["right_inductions"])
        append_finite(deltas["inducible_rates"], metrics["left_inducible_rate"] - metrics["right_inducible_rate"])
        append_finite(deltas["community_rates"], metrics["left_community_rate"] - metrics["right_community_rate"])
        deltas["common_times"].append(metrics["time_s"])
    return deltas


def paired_common_window_contrasts(rows: list[dict[str, str]], run_root: Path) -> dict[str, Any]:
    indexed = paired_row_index(rows)
    timeseries: dict[str, list[dict[str, str]]] = {}

    def arm_series(row: dict[str, str]) -> list[dict[str, str]]:
        arm = row.get("arm", "")
        if arm not in timeseries:
            timeseries[arm] = read_arm_timeseries(run_root, arm)
        return timeseries[arm]

    by_regime = {}
    for regime in contrast_regimes(indexed):
        contrasts = {}
        for left_name, right_name, label in CONTRAST_SPECS:
            pairs = complete_pairs(indexed, regime, left_name, right_name)
            deltas = metric_deltas(pairs, arm_series)
            contrasts[label] = {
                "paired_seed_count": len(deltas["inductions"]),
                "common_window_time_s": distribution(deltas["common_times"]),
                "induction_delta": distribution(deltas["inductions"]),
                "inducible_rate_delta_per_bacterium_day": distribution(deltas["inducible_rates"]),
                "community_rate_delta_per_bacterium_day": distribution(deltas["community_rates"]),
            }
        by_regime[regime] = contrasts
    return by_regime


def identity_completeness(
    rows: list[dict[str, str]],
    manifest: dict[str, Any],
    aws_record: dict[str, Any] | None = None,
) -> dict[str, Any]:
    expected_sha = str(manifest.get("execution_source_sha", ""))
    binary_provenance = (aws_record or {}).get("binary_payload_provenance") or {}
    binary_sha = str(binary_provenance.get("git_sha", ""))
    accepted_shas = [expected_sha]
    if binary_sha and binary_sha != expected_sha:
        accepted_shas.append(binary_sha)
    ok_rows = [row for row in rows if row.get("analysis_status") == "ok"]
    sha_mismatches = sorted(
        row.get("arm", "")
        for row in ok_rows
        if row.get("git_sha")
        and not any(candidate.startswith(str(row.get("git_sha"))) for candidate in accepted_shas)
    )
    missing_sha = sorted(row.get("arm", "") for row in ok_rows if not row.get("git_sha"))
    expected_names = {str(arm.get("arm")) for arm in manifest.get("arms", [])}
    ok_analyzed = {row.get("arm") for row in ok_rows}
    incomplete_arms = sorted(
        str(arm.get("arm")) for arm in manifest.get("arms", []) if str(arm.get("arm")) not in ok_analyzed
    )
    return {
        "observed_execution_git_shas": sorted({str(row.get("git_sha")) for row in ok_rows if row.get("git_sha")}),
        "binary_payload_git_sha": binary_sha or None,
        "execution_sha_mismatch_count": len(sha_mismatches),
        "execution_sha_mismatch_arms": sha_mismatches,
        "execution_sha_missing_arms": missing_sha,
        "incomplete_analysis_count": len(incomplete_arms),
        "incomplete_analysis_arms": incomplete_arms,
        "expected_arm_count": len(expected_names),
    }


def runtime_hours_by_regime(rows: list[dict[str, str]]) -> dict[str, list[float]]:
    return {
        regime: [
            value
            for value in finite_values(
                [row for row in rows if physical_regime(row) == regime],
                "gpu_wall_clock_hours",
            )
            if value > 0.0
        ]
        for regime in sorted({physical_regime(row) for row in rows})
    }


def termination_causes_by_regime(rows: list[dict[str, str]]) -> dict[str, dict[str, int]]:
    causes: dict[str, dict[str, int]] = {}
    for row in rows:
        regime = str(row.get("physical_regime") or "unknown")
        cause = str(row.get("termination_cause") or "unknown")
        regime_counts = causes.setdefault(regime, {})
        regime_counts[cause] = regime_counts.get(cause, 0) + 1
    return causes


def campaign_sizing(
    rows: list[dict[str, str]],
    reference_runtime_hours: dict[str, float] | None = None,
) -> dict[str, Any]:
    by_regime = runtime_hours_by_regime(rows)
    medians = {
        regime: distribution(values).get("median")
        for regime, values in by_regime.items()
    }
    references = reference_runtime_hours or {}
    runtime_sources = {}
    projection_medians = dict(medians)
    for regime in ("vitro", "vivo"):
        if projection_medians.get(regime) is not None:
            runtime_sources[regime] = "measured_in_this_collection"
        elif regime in references:
            projection_medians[regime] = references[regime]
            runtime_sources[regime] = "settled_prior_canary_reference"
        else:
            runtime_sources[regime] = "unmeasured_zero_in_projection"
    cells_per_regime = CORE_FACTORIAL_CELLS // 2
    regime_factorial_hours = {
        regime: cells_per_regime * float(projection_medians.get(regime) or 0.0)
        for regime in ("vitro", "vivo")
    }
    estimated_full_hours = sum(
        CORE_FACTORIAL_SEEDS * hours for hours in regime_factorial_hours.values()
    )
    estimated_core_hours = sum(
        PRIORITIZED_FACTORIAL_SEEDS * hours for hours in regime_factorial_hours.values()
    )
    measured_hours = sum(float_value(row, "gpu_wall_clock_hours") for row in rows if math.isfinite(float_value(row, "gpu_wall_clock_hours")))
    return {
        "measured_canary_gpu_hours": measured_hours,
        "measured_canary_cost_usd_at_g5_2xlarge_spot_table": measured_hours * CANONICAL_SPOT_USD_PER_HOUR,
        "median_gpu_hours_per_arm_by_regime": medians,
        "projection_runtime_hours_per_arm_by_regime": projection_medians,
        "projection_runtime_sources_by_regime": runtime_sources,
        "termination_causes_by_regime": termination_causes_by_regime(rows),
        "canonical_cost_assumption": {
            "instance_type": CANONICAL_INSTANCE_TYPE,
            "spot_usd_per_hour": CANONICAL_SPOT_USD_PER_HOUR,
            "basis": "approximate us-east-1 table price; placement pool may mix single-GPU instance types",
        },
        "full_288_cell_10_seed_projection": {
            "arm_count": CORE_FACTORIAL_CELLS * CORE_FACTORIAL_SEEDS,
            "assumption": "144 vitro and 144 vivo matched cells; median measured canary arm runtime scales linearly",
            "estimated_gpu_hours": estimated_full_hours,
            "estimated_cost_usd_at_g5_2xlarge_spot_table": estimated_full_hours * CANONICAL_SPOT_USD_PER_HOUR,
        },
        "prioritized_20_seed_core_factorial": {
            "preferred_over_288_cell_10_seed": True,
            "seed_count": PRIORITIZED_FACTORIAL_SEEDS,
            "cell_count": CORE_FACTORIAL_CELLS,
            "reduced_cell_subset": False,
            "arm_count": CORE_FACTORIAL_CELLS * PRIORITIZED_FACTORIAL_SEEDS,
            "estimated_gpu_hours": estimated_core_hours,
            "estimated_cost_usd_at_g5_2xlarge_spot_table": estimated_core_hours * CANONICAL_SPOT_USD_PER_HOUR,
            "assumption": "144 vitro and 144 vivo core cells at 20 seeds; absent regime runtimes are zero unless a settled reference is supplied",
            "rationale": (
                "The stated statistical gate is >=20 paired seeds, while 288x10 spends most GPU time on breadth "
                "without meeting that gate. This projection is the full 288-cell core at 20 seeds, not a "
                "reduced-cell subset; it is preferable statistically unless the 10-seed breadth is explicitly "
                "re-justified."
            ),
        },
    }


def summarize_rows(
    rows: list[dict[str, str]],
    download_rows: list[dict[str, Any]],
    manifest: dict[str, Any],
    run_root: Path,
    aws_record: dict[str, Any] | None = None,
    runtime_rows: list[dict[str, Any]] | None = None,
    reference_runtime_hours: dict[str, float] | None = None,
) -> dict[str, Any]:
    return {
        "package": manifest.get("package"),
        "execution_source_sha": manifest.get("execution_source_sha"),
        **identity_completeness(rows, manifest, aws_record),
        "array_size": manifest.get("array_size"),
        "paired_seed_count": manifest.get("paired_seed_count"),
        "canary_cells": manifest.get("canary_cells", ([manifest["canary_cell"]] if manifest.get("canary_cell") else [])),
        "download_success_count": sum(1 for row in download_rows if row.get("download_rc") == 0),
        "download_failure_count": sum(1 for row in download_rows if row.get("download_rc") != 0),
        "output_bytes": distribution(finite_values(download_rows, "output_bytes")),
        "analysis_ok_count": sum(1 for row in rows if row.get("analysis_status") == "ok"),
        "false_zero_violation_count": sum(1 for row in rows if truthy(row, "false_zero_rate_violation")),
        "scope_metadata_violation_count": sum(1 for row in rows if truthy(row, "scope_metadata_violation")),
        "by_toxin_arm": summarize_by_toxin(rows),
        "by_cell_toxin_arm": summarize_by_cell_toxin(rows),
        "paired_contrasts_final_window_descriptive": paired_contrasts(rows),
        "paired_contrasts_common_window": paired_common_window_contrasts(rows, run_root),
        "batch_runtime_row_count": len(runtime_rows or []),
        "batch_status_counts": count_values(runtime_rows or [], "status"),
        "batch_attempt_count": distribution(finite_zero_preserving_values(runtime_rows or [], "attempt_count")),
        "batch_gpu_wall_clock_hours": distribution(finite_values(runtime_rows or [], "gpu_wall_clock_hours")),
        "censor_class_counts": count_values(rows, "censor_class"),
        "campaign_sizing": campaign_sizing(rows, reference_runtime_hours),
        "aws_record": aws_record or {},
        "full_factorial_authorized": False,
    }


def termination_interpretation(summary: dict[str, Any]) -> str:
    expected = int(summary.get("expected_arm_count") or 0)
    guard_count = 0
    terminal_rows = 0
    for values in summary.get("by_toxin_arm", {}).values():
        causes = values.get("termination_causes", {})
        guard_count += int(causes.get("dysbiosis_guard", 0))
        terminal_rows += sum(int(count) for count in causes.values())
    if expected > 0 and terminal_rows == expected and guard_count == expected:
        return (
            "Every arm in this canary terminated through the dysbiosis-density guard before its configured horizon; "
            "common-window truncation is therefore required for paired interpretation."
        )
    if expected > 0 and terminal_rows == expected and guard_count == 0:
        return "No analyzed arm terminated through the dysbiosis-density guard."
    return (
        "Termination causes are heterogeneous or incomplete; inspect per-arm termination provenance and use "
        "common-window truncation rather than final-count comparisons."
    )


def measured_arm_lines(by_cell: dict[str, Any]) -> list[str]:
    lines = []
    for regime, by_toxin in sorted(by_cell.items()):
        lines += [
            f"### `{regime}` measured arm distributions",
            "",
            "| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | GPU h median | causes |",
            "|---|---:|---:|---:|---:|---:|---|",
        ]
        for toxin, values in sorted(by_toxin.items()):
            inductions = values["inductions"]
            rates = values["inducible_rate_per_bacterium_day"]
            lines.append(
                f"| {toxin} | {inductions.get('n', 0)} | {inductions.get('median', math.nan):.6g} "
                f"[{inductions.get('minimum', math.nan):.6g},{inductions.get('maximum', math.nan):.6g}] | "
                f"{rates.get('median', math.nan):.6g} | "
                f"{values.get('termination_time_s', {}).get('median', math.nan):.6g} | "
                f"{values.get('gpu_wall_clock_hours', {}).get('median', math.nan):.6g} | "
                f"{json.dumps(values.get('termination_causes', {}), sort_keys=True)} |"
            )
        lines.append("")
    return lines


def literature_lines(by_cell: dict[str, Any]) -> list[str]:
    lines = [
        "| regime | arm | inducible hazard median /s | Lopez context | De Paepe mouse | MitC ex vivo | max rate-integration error |",
        "|---|---|---:|---|---|---|---:|",
    ]
    for regime, by_toxin in sorted(by_cell.items()):
        for toxin, values in sorted(by_toxin.items()):
            hazard = values.get("inducible_hazard_per_s", {})
            max_error = max(
                values.get("community_rate_integration_abs_error_max", math.nan),
                values.get("inducible_rate_integration_abs_error_max", math.nan),
            )
            lines.append(
                f"| {regime} | {toxin} | {hazard.get('median', math.nan):.6g} | "
                f"{json.dumps(values.get('lopez_context_class_counts', {}), sort_keys=True)} | "
                f"{json.dumps(values.get('depaepe_mouse_hazard_class_counts', {}), sort_keys=True)} | "
                f"{json.dumps(values.get('mitc_exvivo_hazard_class_counts', {}), sort_keys=True)} | "
                f"{max_error:.6g} |"
            )
    return lines


def format_optional(value: Any, digits: str = ".6g") -> str:
    if value is None:
        return "unmeasured"
    try:
        return format(float(value), digits)
    except (TypeError, ValueError):
        return "unmeasured"


def sizing_lines(summary: dict[str, Any]) -> list[str]:
    sizing = summary.get("campaign_sizing", {})
    medians = sizing.get("median_gpu_hours_per_arm_by_regime", {})
    projection = sizing.get("full_288_cell_10_seed_projection", {})
    core = sizing.get("prioritized_20_seed_core_factorial", {})
    lines = [
        "## Runtime and campaign sizing",
        "",
        (f"- Measured canary GPU time: {sizing.get('measured_canary_gpu_hours', math.nan):.6g} GPU-hours "
         f"(${sizing.get('measured_canary_cost_usd_at_g5_2xlarge_spot_table', math.nan):.2f} at the declared g5.2xlarge Spot table price)."),
        f"- Median measured runtime per started arm: vitro {format_optional(medians.get('vitro'))} h; vivo {format_optional(medians.get('vivo'))} h.",
        (f"- 288-cell x 10-seed projection: {projection.get('estimated_gpu_hours', math.nan):.6g} GPU-hours "
         f"(${projection.get('estimated_cost_usd_at_g5_2xlarge_spot_table', math.nan):.2f}), assuming linear scaling and 144 vitro + 144 vivo cells."),
        (
            "- Prioritized 20-seed core factorial projection: "
            f"{format_optional(core.get('estimated_gpu_hours'))} GPU-hours "
            f"(${core.get('estimated_cost_usd_at_g5_2xlarge_spot_table', math.nan):.2f}) "
            f"for {core.get('arm_count', 'unmeasured')} arms; preferable to 288x10: "
            f"`{core.get('preferred_over_288_cell_10_seed')}`. {core.get('rationale', '')}"
        ),
        "- Cost is a scaling estimate, not a measured bill: Batch placements may mix single-GPU instance types and Spot price varies.",
    ]
    causes = sizing.get("termination_causes_by_regime", {})
    censored = {
        regime: counts
        for regime, counts in causes.items()
        if any(cause != "horizon_reached" for cause in counts)
    }
    if censored:
        lines.append(
            "- Runtime projections are censored by early termination in "
            f"`{json.dumps(censored, sort_keys=True)}`; they describe this harness's halted arms, not proven full-horizon cost."
        )
    return lines


def render_ledger(summary: dict[str, Any]) -> str:
    title = (
        "Spec 14 prophage vivo verification ledger"
        if summary.get("package") == "spec14_prophage_biocontainment_vivo_verification"
        else "Spec 14 prophage two-cell canary ledger"
    )
    lines = [
        f"# {title}",
        "",
        "Scope: bounded operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.",
        "",
        f"Execution SHA: `{summary.get('execution_source_sha')}`",
        f"Cells: `{json.dumps(summary.get('canary_cells'), sort_keys=True)}`",
        "",
        "## AWS identity",
        "",
    ]
    aws_record = summary.get("aws_record", {})
    for key, label in [
        ("array_job_id", "Array job"),
        ("job_definition", "Job definition"),
        ("image", "Digest-pinned image"),
        ("input_s3_prefix", "Input prefix"),
        ("output_s3_prefix", "Output prefix"),
    ]:
        if aws_record.get(key):
            lines.append(f"- {label}: `{aws_record[key]}`")
    lines += [
        "",
        "## Measured completion and guardrails",
        "",
        f"- Array size: {summary.get('array_size')} arms across {summary.get('paired_seed_count')} paired seeds per cell.",
        f"- Downloads succeeded: {summary.get('download_success_count')}; failed: {summary.get('download_failure_count')}.",
        (
            "- Compressed output HDF5 bytes per downloaded arm: median "
            f"{format_optional(summary.get('output_bytes', {}).get('median'))}, "
            f"max {format_optional(summary.get('output_bytes', {}).get('maximum'))}."
        ),
        f"- Analyzer-ok rows: {summary.get('analysis_ok_count')}/{summary.get('expected_arm_count')}.",
        f"- Incomplete analyses: {summary.get('incomplete_analysis_count')}.",
        f"- Execution-SHA mismatches: {summary.get('execution_sha_mismatch_count')}; missing SHA rows: {len(summary.get('execution_sha_missing_arms', []))}.",
        f"- False-zero violations: {summary.get('false_zero_violation_count')}.",
        f"- Scope-metadata violations: {summary.get('scope_metadata_violation_count')}.",
        f"- Batch runtime rows measured: {summary.get('batch_runtime_row_count')}.",
        f"- Batch child statuses: `{json.dumps(summary.get('batch_status_counts', {}), sort_keys=True)}`.",
        (
            "- Batch attempts per arm: median "
            f"{format_optional(summary.get('batch_attempt_count', {}).get('median'))}, "
            f"max {format_optional(summary.get('batch_attempt_count', {}).get('maximum'))}."
        ),
        (
            "- GPU runtime per measured arm: median "
            f"{format_optional(summary.get('batch_gpu_wall_clock_hours', {}).get('median'))} h, "
            f"max {format_optional(summary.get('batch_gpu_wall_clock_hours', {}).get('maximum'))} h."
        ),
        f"- Censored row classes: `{json.dumps(summary.get('censor_class_counts', {}), sort_keys=True)}`.",
        (
            "- Lightweight snapshot: "
            f"{summary.get('lightweight_snapshot', {}).get('arm_count', 0)} arms, "
            f"{summary.get('lightweight_snapshot', {}).get('copied_file_count', 0)} files, "
            f"{summary.get('lightweight_snapshot', {}).get('retained_summary_row_count', 0)}/"
            f"{summary.get('lightweight_snapshot', {}).get('source_summary_row_count', 0)} summary rows retained."
        ),
        (
            "- Checkpoint inventory: "
            f"{summary.get('checkpoint_storage', {}).get('object_count', 0)} objects, "
            f"{summary.get('checkpoint_storage', {}).get('gib', 0.0):.3f} GiB, "
            f"{summary.get('checkpoint_storage', {}).get('inventory_error_count', 0)} inventory errors."
        ),
        "",
    ]
    binary_provenance = aws_record.get("binary_payload_provenance") or {}
    if summary.get("binary_payload_git_sha"):
        evidence = binary_provenance.get("equivalence_evidence")
        provenance_line = (
            "- Binary payload provenance: embedded HDF5 git SHA "
            f"`{summary.get('binary_payload_git_sha')}` is explicitly accepted by the AWS-record audit."
        )
        if evidence:
            provenance_line += f" {evidence}"
        lines += [provenance_line, ""]
    for regime, checkpoint in sorted(summary.get("checkpoint_storage", {}).get("by_regime", {}).items()):
        lines.append(
            f"- `{regime}` checkpoints: {checkpoint.get('object_count', 0)} objects, "
            f"{checkpoint.get('gib', 0.0):.3f} GiB total, max arm {checkpoint.get('max_arm_gib', 0.0):.3f} GiB."
        )
    if summary.get("checkpoint_storage", {}).get("by_regime"):
        lines.append("")
    lines += measured_arm_lines(summary.get("by_cell_toxin_arm", {}))
    lines += [
        "## Literature-bound classifications",
        "",
        *literature_lines(summary.get("by_cell_toxin_arm", {})),
        "",
        "## Paired-seed common-window contrasts",
        "",
        "Contrasts are paired within physical regime and seed, then truncated at `min(t_end_treatment, t_end_control)`. Final-window values in the machine-readable summary are descriptive only and are not count-comparable across unequal durations.",
        "",
        "```json",
        json.dumps(summary.get("paired_contrasts_common_window", {}), indent=1, sort_keys=True),
        "```",
        "",
        *sizing_lines(summary),
        "",
        "## Interpretation boundaries",
        "",
        "- Measured: completion counts, termination causes, paired distributions/contrasts, Batch GPU wall-clock runtime, and cost scaling at the execution SHA above.",
        "- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.",
        "- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.",
        "- `cole2_kill_null` is now the carriage-matched damage-negative control: receptor mortality, bacteriocin SOS cross-induction, and prophage nuclease damage are all zeroed.",
        "- `cole2_sublethal_dnase` is the distinctly named sublethal-DNase probe: receptor mortality and cross-induction are zeroed while prophage nuclease damage is retained.",
        f"- {termination_interpretation(summary)}",
        "- The full factorial remains unauthorized pending user review of this canary.",
    ]
    return "\n".join(lines) + "\n"


def validate_run_root_species_conservation(run_root: Path) -> None:
    if not run_root.exists():
        return
    for arm_dir in sorted(path for path in run_root.iterdir() if path.is_dir() and path.name != "analysis"):
        h5_path = arm_dir / OUTPUT_H5
        if h5_path.exists():
            validate_hdf5_species_conservation(h5_path)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = load_manifest(args.package_dir)
    prefix = checked_s3_prefix(args.s3_output_prefix)
    run_root = prepare_output_directory(args.run_root)
    reject_unexpected_arm_dirs(run_root, expected_arm_names(manifest))
    if args.skip_download:
        download_rows = []
        validate_run_root_species_conservation(run_root)
        analysis_rows = analyze_run_root(run_root)
    else:
        download_rows, analysis_rows = download_analyze_outputs(manifest, prefix, run_root)
    aws_record = load_optional_json(args.aws_record)
    validate_aws_record(aws_record, prefix, manifest)
    runtime_rows = [] if args.skip_runtime_query else collect_batch_runtimes(manifest, aws_record, run_root)
    checkpoint_rows = [] if args.skip_storage_query else collect_checkpoint_inventory(manifest, aws_record, run_root)
    violations, scope_violations = write_bounded_analysis(analysis_rows, run_root / "analysis")
    analysis_rc = 1 if violations or scope_violations else 0
    rows = read_analysis_rows(run_root)
    attach_runtime_metrics(rows, runtime_rows)
    write_analysis_rows(run_root, rows)
    reference_runtime_hours = parse_reference_runtime_hours(args.reference_runtime_hours)
    summary = summarize_rows(
        rows,
        download_rows,
        manifest,
        run_root,
        aws_record,
        runtime_rows,
        reference_runtime_hours,
    )
    summary["checkpoint_storage"] = checkpoint_storage_summary(checkpoint_rows)
    snapshot_top_level_files = (DOWNLOAD_ROWS_JSON,)
    if not args.skip_runtime_query:
        snapshot_top_level_files += (BATCH_RUNTIME_ROWS_JSON,)
    if not args.skip_storage_query:
        snapshot_top_level_files += (CHECKPOINT_STORAGE_ROWS_JSON,)
    summary["lightweight_snapshot"] = export_lightweight_snapshot(
        run_root,
        args.snapshot_dir,
        top_level_files=snapshot_top_level_files,
    )
    write_text_file(
        args.summary_json,
        json.dumps(json_safe(summary), indent=1, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    write_text_file(args.ledger, render_ledger(summary), allow_external=True)
    print(
        f"canary summary: downloads={summary['download_success_count']}/{summary['array_size']} "
        f"false_zero={summary['false_zero_violation_count']} scope={summary['scope_metadata_violation_count']}"
    )
    failed = (
        analysis_rc
        or summary["download_failure_count"]
        or summary["incomplete_analysis_count"]
        or summary["execution_sha_mismatch_count"]
        or summary["execution_sha_missing_arms"]
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
