#!/usr/bin/env python3
"""Collect and index Wave F1 CPU-Spot Batch outputs for fail-closed evaluation."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import time
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.aws_batch_estimate import fetch_live_spot_price
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

from wave_f1.evaluators import inspect_arm_hdf5

REGION = "us-east-1"
EXPECTED_QUEUE = "gutibm-cpu-spot"
STATUS_ORDER = ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING", "SUCCEEDED", "FAILED")
SPOT_INSTANCE_TYPE = "c6i.large"
FALLBACK_SPOT_USD_PER_HOUR = 0.034


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", required=True, help="Wave F1 CPU Spot launch record JSON")
    parser.add_argument("--manifest", action="append", required=True, help="Signed sub-wave manifest JSON; repeat for each sub-wave")
    parser.add_argument("--repair-record", action="append", default=[], help="Targeted repair record JSON; repeat when split across files")
    parser.add_argument("--output-dir", required=True, help="Local collection directory for decompressed HDF5 and indexes")
    parser.add_argument("--status-only", action="store_true", help="Only summarize Batch/S3 completion; do not download HDF5 outputs")
    parser.add_argument("--require-complete", action="store_true", help="Exit nonzero unless every arm succeeded and produced output")
    parser.add_argument("--download-workers", type=int, default=8)
    return parser.parse_args(argv)


def clients() -> tuple[Any, Any]:
    import boto3

    return boto3.client("batch", region_name=REGION), boto3.client("s3", region_name=REGION)


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def parse_s3_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://"):
        raise ValueError(f"not an S3 URI: {uri}")
    bucket, separator, key = uri.removeprefix("s3://").partition("/")
    if not bucket or not separator or not key:
        raise ValueError(f"bad S3 URI: {uri}")
    return bucket, key


def list_array_children(batch: Any, parent_job_id: str) -> list[str]:
    # AWS Batch requires a status filter for useful array-child listing; without
    # one the API can return an empty page even when children exist.
    children: set[str] = set()
    for status in STATUS_ORDER:
        token: str | None = None
        while True:
            kwargs: dict[str, Any] = {
                "arrayJobId": parent_job_id,
                "jobStatus": status,
                "maxResults": 100,
            }
            if token:
                kwargs["nextToken"] = token
            response = batch.list_jobs(**kwargs)
            children.update(str(item["jobId"]) for item in response.get("jobSummaryList", []))
            token = response.get("nextToken")
            if not token:
                break
    return sorted(children, key=lambda job_id: int(job_id.rsplit(":", 1)[-1]))


def describe_jobs(batch: Any, job_ids: list[str]) -> dict[str, dict[str, Any]]:
    described: dict[str, dict[str, Any]] = {}
    for start in range(0, len(job_ids), 100):
        chunk = job_ids[start:start + 100]
        if not chunk:
            continue
        for job in batch.describe_jobs(jobs=chunk).get("jobs", []):
            described[str(job["jobId"])] = job
    return described


def s3_exists(s3: Any, uri: str) -> tuple[bool, dict[str, Any]]:
    bucket, key = parse_s3_uri(uri)
    try:
        head = s3.head_object(Bucket=bucket, Key=key)
    except Exception:  # noqa: BLE001  # missing output is evidence, not a collector crash
        return False, {}
    return True, {
        "size_bytes": int(head.get("ContentLength", 0)),
        "etag": str(head.get("ETag", "")).strip('"'),
        "last_modified": head.get("LastModified").isoformat() if head.get("LastModified") else None,
    }


def s3_prefix_inventory(s3: Any, prefix: str) -> dict[str, Any]:
    bucket, key = parse_s3_uri(prefix)
    object_count = 0
    total_bytes = 0
    paginator = s3.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=f"{key}/"):
        for item in page.get("Contents", []):
            object_count += 1
            total_bytes += int(item.get("Size", 0))
    return {
        "object_count": object_count,
        "bytes": total_bytes,
        "gib": total_bytes / (1024**3),
    }


def job_run_ms(job: dict[str, Any]) -> int | None:
    attempt_ms = [
        int(attempt["stoppedAt"]) - int(attempt["startedAt"])
        for attempt in job.get("attempts", [])
        if attempt.get("startedAt") is not None and attempt.get("stoppedAt") is not None
    ]
    if attempt_ms:
        return sum(attempt_ms)
    if job.get("startedAt") is None or job.get("stoppedAt") is None:
        return None
    return int(job["stoppedAt"]) - int(job["startedAt"])


def runtime_inventory(records: list[dict[str, Any]]) -> dict[str, Any]:
    run_ms = [int(r["batch_run_ms"]) for r in records if r.get("batch_run_ms") is not None]
    for record in records:
        run_ms.extend(int(value) for value in record.get("superseded_batch_run_ms", []) if value is not None)
    if not run_ms:
        return {"measured_jobs": 0, "runtime_hours_total": 0.0}
    return {
        "measured_jobs": len(run_ms),
        "runtime_hours_total": sum(run_ms) / 3_600_000.0,
        "runtime_hours_mean": (sum(run_ms) / len(run_ms)) / 3_600_000.0,
        "runtime_hours_max": max(run_ms) / 3_600_000.0,
    }


def spot_price_quote(price_lookup: Callable[[str], float | None] | None = None) -> dict[str, Any]:
    lookup = price_lookup or (
        lambda instance_type: fetch_live_spot_price(instance_type, region=REGION)
    )
    live_price = lookup(SPOT_INSTANCE_TYPE)
    if live_price is None:
        return {
            "instance_type": SPOT_INSTANCE_TYPE,
            "usd_per_instance_hour": FALLBACK_SPOT_USD_PER_HOUR,
            "cost_basis": "repo-documented conservative c6i.large Spot planning bound; live EC2 price query unavailable",
            "live_price_available": False,
        }
    return {
        "instance_type": SPOT_INSTANCE_TYPE,
        "usd_per_instance_hour": float(live_price),
        "cost_basis": "latest Spot quote times measured Batch child wall-hours; final invoice can differ",
        "live_price_available": True,
    }


def spot_cost_estimate(runtime_hours: float, quote: dict[str, Any]) -> dict[str, Any]:
    return {
        "estimated_spot_cost_usd": runtime_hours * float(quote["usd_per_instance_hour"]),
        "spot_price": quote,
    }


def gunzip_file(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(source, "rb") as src, target.open("wb") as dst:
        while chunk := src.read(1024 * 1024):
            dst.write(chunk)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def download_output(s3: Any, uri: str, h5_path: Path) -> dict[str, Any]:
    bucket, key = parse_s3_uri(uri)
    gz_path = h5_path.with_suffix(h5_path.suffix + ".gz")
    tmp_h5_path = h5_path.with_suffix(h5_path.suffix + ".tmp")
    h5_path.parent.mkdir(parents=True, exist_ok=True)
    s3.download_file(bucket, key, str(gz_path))
    output_s3_sha256 = sha256_file(gz_path)
    gunzip_file(gz_path, tmp_h5_path)
    os.replace(tmp_h5_path, h5_path)
    output_h5_sha256 = sha256_file(h5_path)
    gz_path.unlink()
    return {
        "h5_path": str(h5_path),
        "downloaded": True,
        "output_s3_sha256": output_s3_sha256,
        "output_h5_sha256": output_h5_sha256,
    }


def sha256_s3_object(s3: Any, uri: str) -> str:
    bucket, key = parse_s3_uri(uri)
    response = s3.get_object(Bucket=bucket, Key=key)
    digest = hashlib.sha256()
    for chunk in response["Body"].iter_chunks(1024 * 1024):
        digest.update(chunk)
    return digest.hexdigest()


def read_execution_metadata(h5_path: Path) -> dict[str, Any]:
    try:
        with h5py.File(h5_path, "r") as handle:
            raw = handle["run_provenance"]["execution_metadata"][()]
        if isinstance(raw, bytes):
            raw = raw.decode("utf-8")
        value = json.loads(str(raw))
        return value if isinstance(value, dict) else {}
    except Exception as exc:  # noqa: BLE001  # preserve malformed metadata as evidence
        return {"metadata_error": f"{type(exc).__name__}: {exc}"}


def cached_output_matches_job(h5_path: Path, batch_job_id: str) -> bool:
    if not h5_path.is_file() or h5_path.stat().st_size <= 0:
        return False
    return read_execution_metadata(h5_path).get("batch_job_id") == batch_job_id


def execution_metadata_failures(metadata: dict[str, Any], job_definition: str, batch_job_id: str) -> list[str]:
    failures: list[str] = []
    expected = {
        "backend": "host",
        "delivery_mode": "delivery",
        "gpu_enabled": False,
        "omp_threads": "1",
        "mpi_ranks": "1",
        "hardware_queue": EXPECTED_QUEUE,
        "job_definition": job_definition,
        "batch_job_id": batch_job_id,
    }
    for key, want in expected.items():
        if metadata.get(key) != want:
            failures.append(f"execution_metadata/{key}={metadata.get(key)!r} != {want!r}")
    return failures


def readout_valid_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        record
        for record in records
        if record.get("downloaded")
        and not record.get("execution_metadata_failures")
        and not record.get("scientific_integrity_failures")
    ]


def repair_entries_by_index(paths: list[str]) -> dict[tuple[str, int], list[dict[str, Any]]]:
    entries: dict[tuple[str, int], list[dict[str, Any]]] = {}
    for path in paths:
        record = load_json(path)
        if record.get("schema_version") != "wave_f1_cpu_spot_repair_record.v1":
            raise ValueError(f"{path}: unsupported repair record schema")
        for repair in record.get("repairs", []):
            if not repair.get("submitted") or not repair.get("job_id"):
                continue
            key = (str(repair["sub_wave"]), int(repair["index"]))
            entries.setdefault(key, []).append(repair)
    for repairs in entries.values():
        repairs.sort(key=lambda item: int(item.get("repair_iteration", 0)))
    return entries


def flatten_record(
    *,
    sub_wave: str,
    arm: dict[str, Any],
    job: dict[str, Any],
    output_uri: str,
    output_head: dict[str, Any],
    download: dict[str, Any],
) -> dict[str, Any]:
    attempts = job.get("attempts", [])
    record = {
        "sub_wave": sub_wave,
        "index": int(arm["index"]),
        "arm_id": str(arm["arm_id"]),
        "benchmark_id": str(arm["benchmark_id"]),
        "treatment": str(arm["treatment"]),
        "seed": int(arm["seed"]),
        "tier": str(arm.get("tier", "tier1")),
        "batch_job_id": job.get("jobId"),
        "batch_status": job.get("status"),
        "batch_status_reason": job.get("statusReason"),
        "attempt_count": len(attempts),
        "attempt_exit_codes": [a.get("container", {}).get("exitCode") for a in attempts],
        "batch_created_at": job.get("createdAt"),
        "batch_started_at": job.get("startedAt"),
        "batch_stopped_at": job.get("stoppedAt"),
        "batch_run_ms": job_run_ms(job),
        "output_uri": output_uri,
        "output_object": output_head,
        **download,
    }
    metadata = arm.get("metadata", {})
    if isinstance(metadata, dict):
        record.update(metadata)
    return record


def collect(args: argparse.Namespace) -> dict[str, Any]:
    batch, s3 = clients()
    launch = load_json(args.record)
    manifests = {str(m["sub_wave"]): m for m in (load_json(path) for path in args.manifest)}
    repair_entries = repair_entries_by_index(list(args.repair_record or []))
    repair_overlay = {key: entries[-1] for key, entries in repair_entries.items()}
    output_dir = prepare_output_directory(args.output_dir)

    all_records: list[dict[str, Any]] = []
    failures: list[str] = []
    sub_wave_summaries: dict[str, Any] = {}
    downloads: list[tuple[int, str, Path]] = []

    for sub_record in launch.get("sub_waves", []):
        sub_wave = str(sub_record["sub_wave"])
        manifest = manifests.get(sub_wave)
        if manifest is None:
            failures.append(f"missing manifest for {sub_wave}")
            continue
        parent = str(sub_record["parent_job_id"])
        children = list_array_children(batch, parent)
        subwave_repair_entries = [
            repair
            for (repair_wave, _index), entries in repair_entries.items()
            if repair_wave == sub_wave
            for repair in entries
        ]
        repair_job_ids = [str(repair["job_id"]) for repair in subwave_repair_entries]
        jobs = describe_jobs(batch, children + repair_job_ids)
        status_counts = {name: 0 for name in STATUS_ORDER}
        rows: list[tuple[dict[str, Any], dict[str, Any], str, dict[str, Any]]] = []
        for arm in manifest.get("arms", []):
            index = int(arm["index"])
            repair = repair_overlay.get((sub_wave, index))
            child_id = str(repair["job_id"]) if repair else f"{parent}:{index}"
            job = jobs.get(child_id, {"jobId": child_id, "status": "MISSING"})
            status = str(job.get("status"))
            status_counts[status] = status_counts.get(status, 0) + 1
            output_uri = (
                str(repair["output_uri"])
                if repair
                else f"{str(sub_record['output_prefix']).rstrip('/')}/{index}/output.h5.gz"
            )
            exists, output_head = s3_exists(s3, output_uri)
            if status != "SUCCEEDED":
                failures.append(f"{sub_wave}/{index} {arm['arm_id']}: Batch status {status}")
            if not exists:
                failures.append(f"{sub_wave}/{index} {arm['arm_id']}: missing output.h5.gz")
            rows.append((arm, job, output_uri, output_head))

        subwave_records: list[dict[str, Any]] = []
        for arm, job, output_uri, output_head in rows:
            h5_path = output_dir / "h5" / sub_wave.lower() / f"{int(arm['index']):03d}_{arm['arm_id']}.h5"
            output_ready = bool(output_head) and job.get("status") == "SUCCEEDED"
            local_present = output_ready and h5_path.is_file() and h5_path.stat().st_size > 0
            cached_job_matches = local_present and cached_output_matches_job(h5_path, str(job.get("jobId")))
            already_local = cached_job_matches
            should_download = output_ready and not already_local and not args.status_only
            download = (
                {"downloaded": True, "h5_path": str(h5_path), "cached_local": True}
                if already_local
                else {
                    "downloaded": False,
                    "h5_path": str(h5_path) if should_download else None,
                    "replaced_stale_cache": local_present and not cached_job_matches,
                }
            )
            record = flatten_record(
                sub_wave=sub_wave,
                arm=arm,
                job=job,
                output_uri=output_uri,
                output_head=output_head,
                download=download,
            )
            index = int(arm["index"])
            repairs = repair_entries.get((sub_wave, index), [])
            if repairs:
                original_child_id = f"{parent}:{index}"
                original_job = jobs.get(original_child_id, {"jobId": original_child_id, "status": "MISSING"})
                superseded_jobs = [original_job]
                superseded_jobs.extend(
                    jobs.get(str(old_repair["job_id"]), {"jobId": str(old_repair["job_id"]), "status": "MISSING"})
                    for old_repair in repairs[:-1]
                )
                record["repair_job"] = repairs[-1]
                record["superseded_jobs"] = [
                    {
                        "job_id": superseded.get("jobId"),
                        "status": superseded.get("status"),
                        "status_reason": superseded.get("statusReason"),
                        "run_ms": job_run_ms(superseded),
                    }
                    for superseded in superseded_jobs
                ]
                record["superseded_batch_run_ms"] = [
                    value
                    for value in (job_run_ms(superseded) for superseded in superseded_jobs)
                    if value is not None
                ]
            record_position = len(all_records)
            all_records.append(record)
            subwave_records.append(record)
            if should_download:
                downloads.append((record_position, output_uri, h5_path))

        sub_wave_summaries[sub_wave] = {
            "parent_job_id": parent,
            "array_size": len(manifest.get("arms", [])),
            "child_count": len(children),
            "status_counts": status_counts,
            "outputs_present": sum(1 for row in rows if row[3]),
            "runtime": runtime_inventory(subwave_records),
            "checkpoints": (
                s3_prefix_inventory(s3, str(sub_record["checkpoint_prefix"]))
                if sub_record.get("checkpoint_prefix")
                else {"object_count": 0, "bytes": 0, "gib": 0.0}
            ),
        }

    quote = spot_price_quote()
    for summary in sub_wave_summaries.values():
        summary["spot_cost"] = spot_cost_estimate(
            float(summary["runtime"].get("runtime_hours_total", 0.0)), quote
        )

    if downloads and not args.status_only:
        with ThreadPoolExecutor(max_workers=max(1, int(args.download_workers))) as pool:
            future_map = {
                pool.submit(download_output, s3, uri, h5_path): position
                for position, uri, h5_path in downloads
            }
            for future in as_completed(future_map):
                position = future_map[future]
                try:
                    all_records[position].update(future.result())
                except Exception as exc:  # noqa: BLE001  # preserve per-arm download evidence
                    failures.append(f"{all_records[position]['arm_id']}: download failed: {type(exc).__name__}: {exc}")

    for record in all_records:
        if not record.get("downloaded") or not record.get("h5_path"):
            continue
        h5_path = Path(str(record["h5_path"]))
        if not record.get("output_h5_sha256"):
            record["output_h5_sha256"] = sha256_file(h5_path)
        if not record.get("output_s3_sha256"):
            try:
                record["output_s3_sha256"] = sha256_s3_object(s3, str(record["output_uri"]))
            except Exception as exc:  # noqa: BLE001  # preserve per-arm evidence rather than hiding output
                failures.append(f"{record['arm_id']}: output S3 SHA-256 failed: {type(exc).__name__}: {exc}")
        metadata = read_execution_metadata(h5_path)
        record["execution_metadata"] = metadata
        meta_failures = execution_metadata_failures(
            metadata,
            str(launch["sub_waves"][0]["job_definition"]),
            str(record["batch_job_id"]),
        )
        if meta_failures:
            record["execution_metadata_failures"] = meta_failures
            failures.extend(f"{record['arm_id']}: {failure}" for failure in meta_failures)
        integrity = inspect_arm_hdf5(Path(str(record["h5_path"])))
        record["conservation_ok"] = bool(integrity["conservation_ok"])
        record["termination_reason_code"] = int(integrity["termination_reason_code"])
        if integrity["failures"]:
            record["scientific_integrity_failures"] = list(integrity["failures"])
            failures.extend(f"{record['arm_id']}: {failure}" for failure in integrity["failures"])

    wrong_job_mismatch_count = sum(
        1
        for record in all_records
        if any("execution_metadata/batch_job_id" in failure for failure in record.get("execution_metadata_failures", []))
    )
    readout_valid = readout_valid_records(all_records)
    f1a_records = [r for r in readout_valid if str(r.get("sub_wave", "")).startswith("F1a")]
    f1b_records = [r for r in readout_valid if str(r.get("sub_wave", "")) == "F1b"]
    calibration_records = [
        r
        for r in readout_valid
        if r.get("calibration_role") and r.get("treatment") == "cole2_producer"
    ]

    complete = not failures and sum(int(s["array_size"]) for s in sub_wave_summaries.values()) == len(all_records)
    checkpoint_bytes_total = sum(int(s["checkpoints"]["bytes"]) for s in sub_wave_summaries.values())
    collection = {
        "schema": "wave_f1_cpu_spot_collection.v2",
        "created_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "launch_id": launch.get("launch_id"),
        "execution_sha": launch.get("execution_sha"),
        "ecr_image": launch.get("ecr_image"),
        "complete": complete,
        "status_only": bool(args.status_only),
        "runtime": runtime_inventory(all_records),
        "spot_cost": spot_cost_estimate(float(runtime_inventory(all_records).get("runtime_hours_total", 0.0)), quote),
        "checkpoint_bytes_total": checkpoint_bytes_total,
        "checkpoint_gib_total": checkpoint_bytes_total / (1024**3),
        "wrong_job_mismatch_count": wrong_job_mismatch_count,
        "readout_valid_arm_count": len(readout_valid),
        "sub_waves": sub_wave_summaries,
        "arms": all_records,
        "failures": failures,
    }
    write_text_file(output_dir / "wave_f1_collection.json", json.dumps(collection, indent=2, sort_keys=True) + "\n", allow_external=True)
    write_text_file(output_dir / "f1a_outputs.json", json.dumps({"arms": f1a_records}, indent=2, sort_keys=True) + "\n", allow_external=True)
    write_text_file(output_dir / "f1b_outputs.json", json.dumps({"arms": f1b_records}, indent=2, sort_keys=True) + "\n", allow_external=True)
    write_text_file(output_dir / "f1a_calibration_index.json", json.dumps({"arms": calibration_records}, indent=2, sort_keys=True) + "\n", allow_external=True)
    sha256_entries = [
        {
            "sub_wave": record.get("sub_wave"),
            "index": record.get("index"),
            "arm_id": record.get("arm_id"),
            "output_uri": record.get("output_uri"),
            "output_s3_gzip_sha256": record.get("output_s3_sha256"),
            "output_h5_sha256": record.get("output_h5_sha256"),
        }
        for record in all_records
        if record.get("output_s3_sha256") and record.get("output_h5_sha256")
    ]
    write_text_file(
        output_dir / "wave_f1_output_sha256_manifest.json",
        json.dumps(
            {
                "schema": "wave_f1_output_sha256_manifest.v1",
                "hash_algorithm": "sha256",
                "output_count": len(sha256_entries),
                "outputs": sha256_entries,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        allow_external=True,
    )
    return collection


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    started = time.time()
    collection = collect(args)
    summary = {
        "complete": collection["complete"],
        "failure_count": len(collection["failures"]),
        "elapsed_s": round(time.time() - started, 3),
        "runtime": collection["runtime"],
        "estimated_spot_cost_usd": collection["spot_cost"]["estimated_spot_cost_usd"],
        "spot_cost_basis": collection["spot_cost"]["spot_price"]["cost_basis"],
        "checkpoint_gib_total": collection["checkpoint_gib_total"],
        "wrong_job_mismatch_count": collection["wrong_job_mismatch_count"],
        "readout_valid_arm_count": collection["readout_valid_arm_count"],
        "status_counts": {
            wave: data["status_counts"] for wave, data in collection["sub_waves"].items()
        },
    }
    print(json.dumps(summary, indent=2, sort_keys=True))
    if args.require_complete and not collection["complete"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
