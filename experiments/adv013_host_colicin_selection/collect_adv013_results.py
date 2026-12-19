#!/usr/bin/env python3
"""Collect ADV-013 Batch outputs, job provenance, runtime, and Spot cost estimate."""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
from gut_ibm_tools.path_utils import (
    prepare_output_file,
    validate_input_path,
    write_text_file,
)

INSTANCE_TYPE = "c6i.large"
FINAL_STATES = {"SUCCEEDED", "FAILED"}


def campaign_region() -> str:
    # Campaign queues and images live in us-east-1. Honor AWS_REGION, which the
    # runbooks set explicitly, and ignore AWS_DEFAULT_REGION from unrelated work.
    return os.environ.get("AWS_REGION") or "us-east-1"


REGION = campaign_region()


def region_from_queue_arn(arn: str) -> str | None:
    parts = arn.split(":")
    if len(parts) >= 6 and parts[0] == "arn" and parts[2] == "batch" and parts[3]:
        return parts[3]
    return None


def collection_region(record: dict[str, Any]) -> str:
    evidence = record.get("queue_evidence") or {}
    queue = evidence.get("queue") if isinstance(evidence, dict) else None
    arn = ""
    if isinstance(queue, dict):
        arn = str(queue.get("jobQueueArn") or "")
    if not arn and isinstance(evidence, dict):
        arn = str(evidence.get("jobQueueArn") or "")
    return region_from_queue_arn(arn) or campaign_region()


def clients(region: str | None = None) -> tuple[Any, Any, Any]:
    import boto3

    resolved = region or REGION
    return (
        boto3.client("batch", region_name=resolved),
        boto3.client("s3"),
        boto3.client("ec2", region_name=resolved),
    )


def parse_s3(uri: str) -> tuple[str, str]:
    without = uri.removeprefix("s3://")
    bucket, key = without.split("/", 1)
    return bucket, key.rstrip("/")


def list_array_children(batch: Any, parent_job_id: str) -> list[dict[str, Any]]:
    job_ids = []
    token = None
    while True:
        kwargs = {"arrayJobId": parent_job_id, "maxResults": 100}
        if token:
            kwargs["nextToken"] = token
        response = batch.list_jobs(**kwargs)
        job_ids.extend(item["jobId"] for item in response.get("jobSummaryList", []))
        token = response.get("nextToken")
        if not token:
            break
    jobs = []
    for i in range(0, len(job_ids), 100):
        jobs.extend(batch.describe_jobs(jobs=job_ids[i:i + 100]).get("jobs", []))
    return jobs


def child_index(job: dict[str, Any]) -> int:
    return int(job.get("arrayProperties", {}).get("index", -1))


def job_wall_seconds(job: dict[str, Any]) -> float:
    started = int(job.get("startedAt", 0) or 0)
    stopped = int(job.get("stoppedAt", 0) or 0)
    if started and stopped:
        return max(0.0, (stopped - started) / 1000.0)
    return 0.0


def prepare_results_directory(results_dir: Path) -> Path:
    """Validate/create an external result directory without committing a probe file."""
    anchor = prepare_output_file(results_dir / ".adv013-results-dir.anchor")
    return anchor.parent


def download_outputs(s3: Any, output_prefix: str, results_dir: Path, expected_indices: set[int]) -> dict[str, Any]:
    bucket, base_key = parse_s3(output_prefix)
    results_dir = prepare_results_directory(results_dir)
    downloaded = []
    missing = []
    bytes_total = 0
    for index in sorted(expected_indices):
        key = f"{base_key}/{index}/output.h5.gz"
        target = results_dir / f"{index}.h5"
        try:
            obj = s3.get_object(Bucket=bucket, Key=key)
        except s3.exceptions.NoSuchKey:
            missing.append(index)
            continue
        compressed = obj["Body"].read()
        bytes_total += len(compressed)
        trusted_target = prepare_output_file(target)
        trusted_target.write_bytes(gzip.decompress(compressed))
        downloaded.append(index)
    return {"downloaded": downloaded, "missing": missing, "compressed_bytes": bytes_total}


def current_spot_price(ec2: Any) -> dict[str, Any]:
    from botocore.exceptions import ClientError

    try:
        response = ec2.describe_spot_price_history(
            InstanceTypes=[INSTANCE_TYPE],
            ProductDescriptions=["Linux/UNIX"],
            MaxResults=100,
        )
    except ClientError as exc:
        return {
            "instance_type": INSTANCE_TYPE,
            "usd_per_instance_hour": 0.034,
            "cost_basis": "conservative repo-documented c6i.large Spot planning bound; EC2 price query denied",
            "price_query_error": type(exc).__name__,
        }
    prices = response.get("SpotPriceHistory", [])
    if not prices:
        return {"instance_type": INSTANCE_TYPE, "usd_per_instance_hour": None}
    newest = max(prices, key=lambda row: str(row.get("Timestamp")))
    return {
        "instance_type": INSTANCE_TYPE,
        "usd_per_instance_hour": float(newest["SpotPrice"]),
        "availability_zone": newest.get("AvailabilityZone"),
        "timestamp": str(newest.get("Timestamp")),
        "cost_basis": "current Spot price quote times measured child-job wall-hours; final invoice can differ",
    }


def collect(record_path: Path, results_dir: Path, *, wait: bool) -> dict[str, Any]:
    record = json.loads(validate_input_path(record_path).read_text(encoding="utf-8"))
    region = collection_region(record)
    batch, s3, ec2 = clients(region)
    parent = record.get("parent_job_id")
    if not parent:
        raise ValueError("record has no parent_job_id")
    while True:
        jobs = list_array_children(batch, parent)
        if not jobs:
            raise RuntimeError(
                f"no child jobs found for parent {parent} in {region}; "
                "refusing to overwrite existing collection evidence"
            )
        counts = Counter(job.get("status", "UNKNOWN") for job in jobs)
        if not wait or not (set(counts) - FINAL_STATES):
            break
        time.sleep(60)
    child_rows = []
    for job in jobs:
        child_rows.append({
            "index": child_index(job), "job_id": job.get("jobId"), "status": job.get("status"),
            "status_reason": job.get("statusReason", ""), "attempts": len(job.get("attempts", [])),
            "wall_seconds": job_wall_seconds(job), "created_at": job.get("createdAt"), "started_at": job.get("startedAt"), "stopped_at": job.get("stoppedAt"),
        })
    expected = set(range(int(record.get("array_size", 0))))
    download = {"downloaded": [], "missing": sorted(expected), "compressed_bytes": 0}
    if counts.get("SUCCEEDED", 0) == len(expected) and len(expected) > 0:
        download = download_outputs(s3, record["output_s3_prefix"], results_dir, expected)
    instance_hours = sum(row["wall_seconds"] for row in child_rows) / 3600.0
    price = current_spot_price(ec2)
    cost = None if price["usd_per_instance_hour"] is None else instance_hours * float(price["usd_per_instance_hour"])
    record.update({
        "child_jobs": sorted(child_rows, key=lambda row: row["index"]),
        "batch_status_counts": dict(counts),
        "n_child_jobs": len(child_rows),
        "instance_hours_measured": instance_hours,
        "spot_price": price,
        "estimated_spot_cost_usd": cost,
        "gpu_hours": 0.0,
        "download": {key: (len(value) if isinstance(value, list) else value) for key, value in download.items()},
        "collected_at_epoch": int(time.time()),
    })
    write_text_file(record_path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
    return {"status_counts": dict(counts), "instance_hours": instance_hours, "estimated_spot_cost_usd": cost, "downloaded": len(download["downloaded"]), "missing": len(download["missing"])}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, default=ROOT / "ADV013_CPU_SPOT_AWS_RECORD.json")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "out/results_h5")
    parser.add_argument("--wait", action="store_true")
    args = parser.parse_args(argv)
    result = collect(args.record, args.results_dir, wait=args.wait)
    print(json.dumps(result, sort_keys=True))
    return 0 if result["missing"] == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
