"""Cancel the six bug-affected release-v2.1.3 Wave F3/F3d arrays only."""

from __future__ import annotations

import json
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import boto3
from botocore.exceptions import BotoCoreError, ClientError

REPO = Path(__file__).resolve().parents[4]
LAUNCH_RECORD = Path(__file__).with_name("f3_launch_record.json")
REPORT = Path(__file__).with_name("f3_cancellation_record.json")
REASON = "User-directed cancellation: newly merged Layer-3 bug repair invalidates this launch"
ACTIVE = {"SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"}
CANCELABLE = {"SUBMITTED", "PENDING", "RUNNABLE"}
TERMINATABLE = {"STARTING", "RUNNING"}
STATUS_ORDER = ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING", "SUCCEEDED", "FAILED")


def utc_now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def list_array_children(batch: Any, parent_job_id: str) -> list[str]:
    children: set[str] = set()
    for status in STATUS_ORDER:
        token = None
        while True:
            kwargs = {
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
        chunk = job_ids[start : start + 100]
        if not chunk:
            continue
        for job in batch.describe_jobs(jobs=chunk).get("jobs", []):
            described[str(job["jobId"])] = job
    return described


def status_counts(jobs: dict[str, dict[str, Any]], expected_size: int, parent: str) -> dict[str, int]:
    if not 0 < expected_size <= 150:
        raise ValueError(f"{parent}: invalid array size {expected_size}")
    counts = dict.fromkeys(STATUS_ORDER, 0)
    for index in range(expected_size):
        job = jobs.get(f"{parent}:{index}")
        status = str(job.get("status")) if job else "MISSING"
        counts[status] = counts.get(status, 0) + 1
    return counts


def main() -> None:
    batch = boto3.client("batch", region_name="us-east-1")
    launch = json.loads(LAUNCH_RECORD.read_text(encoding="utf-8"))
    record: dict[str, Any] = {
        "schema": "release_v213_f3_cancellation.v1",
        "created_at_utc": utc_now(),
        "reason": REASON,
        "launch_id": launch.get("launch_id"),
        "arrays": [],
    }
    for sub in launch["sub_waves"]:
        parent = str(sub["parent_job_id"])
        entry: dict[str, Any] = {
            "sub_wave": sub["sub_wave"],
            "parent_job_id": parent,
            "array_size": int(sub["array_size"]),
            "parent_cancel_requested": False,
            "child_cancel_requests": [],
            "child_terminate_requests": [],
            "errors": [],
        }
        try:
            batch.cancel_job(jobId=parent, reason=REASON)
            entry["parent_cancel_requested"] = True
        except (BotoCoreError, ClientError) as exc:  # record and continue with child-level cancellation
            entry["errors"].append(f"parent cancel_job: {type(exc).__name__}: {exc}")

        deadline = time.time() + 600
        final_counts: dict[str, int] = {}
        while time.time() < deadline:
            children = list_array_children(batch, parent)
            jobs = describe_jobs(batch, children)
            final_counts = status_counts(jobs, int(sub["array_size"]), parent)
            active = [
                job
                for job in jobs.values()
                if str(job.get("status")) in ACTIVE
            ]
            if not active:
                break
            for job in active:
                job_id = str(job["jobId"])
                status = str(job.get("status"))
                try:
                    if status in CANCELABLE and job_id not in entry["child_cancel_requests"]:
                        batch.cancel_job(jobId=job_id, reason=REASON)
                        entry["child_cancel_requests"].append(job_id)
                    elif status in TERMINATABLE and job_id not in entry["child_terminate_requests"]:
                        batch.terminate_job(jobId=job_id, reason=REASON)
                        entry["child_terminate_requests"].append(job_id)
                except (BotoCoreError, ClientError) as exc:
                    message = f"{job_id} {status}: {type(exc).__name__}: {exc}"
                    if message not in entry["errors"]:
                        entry["errors"].append(message)
            time.sleep(10)
        entry["final_status_counts"] = final_counts
        entry["active_remaining"] = sum(final_counts.get(s, 0) for s in ACTIVE)
        record["arrays"].append(entry)
    record["total_active_remaining"] = sum(int(item["active_remaining"]) for item in record["arrays"])
    record["completed_at_utc"] = utc_now()
    REPORT.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"report": str(REPORT), "total_active_remaining": record["total_active_remaining"], "arrays": {item["sub_wave"]: item["final_status_counts"] for item in record["arrays"]}}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
