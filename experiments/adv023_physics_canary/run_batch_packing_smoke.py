#!/usr/bin/env python3
"""Run and collect the two-job g5.2xlarge Batch packing smoke."""
from __future__ import annotations

import argparse
import json
import sys
import time
import uuid
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments/prophage_biocontainment"))

import boto3
import submit_canary

INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
JOB_DEFINITION_NAME = "gutibm-g52-packing-smoke"
JOB_QUEUE = "gutibm-gpu-campaign"
SMOKE_TIME_S = 600.0
TERMINAL = {"SUCCEEDED", "FAILED"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, help="immutable ECR image digest reference")
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--run-id", default=None)
    parser.add_argument("--output-json", type=Path, default=ROOT / "BATCH_PACKING_SMOKE.json")
    parser.add_argument("--submit-only", action="store_true")
    parser.add_argument("--array-job-id", default=None, help="collect an existing array instead of submitting")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def aws_clients() -> tuple[Any, Any, Any, Any]:
    return boto3.client("batch"), boto3.client("s3"), boto3.client("ecs"), boto3.client("ec2")


def smoke_input(index: int) -> dict[str, Any]:
    base = json.loads((REPO / "experiments/smoke_gpu.json").read_text())
    base["total_time"] = SMOKE_TIME_S
    base["seed"] = 4092 + index
    base["metabolism.yield_carbon"] = 3.18
    base["metabolism.acid_inhibition_enabled"] = False
    base["metabolism.acid_inhibition_Ki"] = 2.0
    base["layer3.reattach_p0"] = 5.0e-4
    base["layer2.bloom_factor"] = 100.0
    base["oxygen.preset"] = "o2_off"
    return base


def upload_inputs(s3: Any, input_prefix: str) -> None:
    bucket, base = submit_canary.parse_s3_prefix(input_prefix)
    for index in range(2):
        s3.put_object(
            Bucket=bucket,
            Key=f"{base}/{index}/input.json",
            Body=(json.dumps(smoke_input(index), indent=1, sort_keys=True) + "\n").encode(),
        )


def ensure_job_definition(batch: Any, image: str, dry_run: bool) -> str:
    existing = submit_canary.active_job_definitions(batch, JOB_DEFINITION_NAME)
    for definition in existing:
        if definition.get("containerProperties", {}).get("image") == image:
            return str(definition["jobDefinitionArn"])
    if dry_run:
        return f"dry-run-new-revision-of:{JOB_DEFINITION_NAME}"
    response = batch.register_job_definition(
        jobDefinitionName=JOB_DEFINITION_NAME,
        type="container",
        platformCapabilities=["EC2"],
        containerProperties={
            "image": image,
            "vcpus": 8,
            "memory": 28000,
            "resourceRequirements": [{"type": "GPU", "value": "1"}],
            "jobRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-job-role",
            "executionRoleArn": "arn:aws:iam::994254241749:role/gutibm-batch-execution-role",
            "privileged": True,
            "linuxParameters": {"sharedMemorySize": 2048},
        },
        retryStrategy={"attempts": 1},
        timeout={"attemptDurationSeconds": 3600},
    )
    return str(response["jobDefinitionArn"])


def submit_smoke(batch: Any, s3: Any, args: argparse.Namespace, run_id: str, input_prefix: str, output_prefix: str, checkpoint_prefix: str) -> tuple[str, str]:
    job_definition = ensure_job_definition(batch, args.image, args.dry_run)
    if args.dry_run:
        return "dry-run-array", job_definition
    upload_inputs(s3, input_prefix)
    job_id = submit_canary.submit_array(
        batch,
        job_name=f"adv023-g52-packing-{run_id}",
        job_queue=args.job_queue,
        job_definition=job_definition,
        array_size=2,
        environment=submit_canary.container_environment(input_prefix, output_prefix, checkpoint_prefix),
    )
    return job_id, job_definition


def array_children(batch: Any, array_job_id: str) -> list[dict[str, Any]]:
    jobs = []
    token = None
    while True:
        kwargs: dict[str, Any] = {"arrayJobId": array_job_id}
        if token:
            kwargs["nextToken"] = token
        response = batch.list_jobs(**kwargs)
        summaries = response.get("jobSummaryList", [])
        if summaries:
            detail = batch.describe_jobs(jobs=[item["jobId"] for item in summaries]).get("jobs", [])
            jobs.extend(detail)
        token = response.get("nextToken")
        if not token:
            return sorted(jobs, key=lambda item: int(item.get("arrayProperties", {}).get("index", 0)))


def epoch_ms(value: Any) -> float | None:
    if value in (None, 0):
        return None
    return float(value) / 1000.0


def cluster_from_arn(arn: str) -> str | None:
    parts = arn.split("/")
    if len(parts) >= 3 and parts[-2].isalnum():
        return parts[-2]
    if len(parts) >= 3:
        return parts[-3] if parts[-3] != "container-instance" else parts[-2]
    return None


def instance_type_for_job(job: dict[str, Any], ecs: Any, ec2: Any, cache: dict[str, str]) -> tuple[str | None, str | None]:
    try:
        attempts = job.get("attempts", [])
        container = (attempts[-1] if attempts else job).get("container", {})
        container_instance_arn = container.get("containerInstanceArn")
        if not container_instance_arn:
            return None, "containerInstanceArn not yet present"
        cluster = container_instance_arn.split("/")[-2]
        if container_instance_arn in cache:
            return cache[container_instance_arn], None
        described = ecs.describe_container_instances(
            cluster=cluster,
            containerInstances=[container_instance_arn],
        ).get("containerInstances", [])
        if len(described) != 1:
            return None, "container instance was not found uniquely"
        instance_id = described[0].get("ec2InstanceId")
        instances = ec2.describe_instances(InstanceIds=[instance_id]).get("Reservations", [])
        instance_type = instances[0]["Instances"][0].get("InstanceType") if instances else None
        if instance_type:
            cache[container_instance_arn] = instance_type
        return instance_type, None
    except Exception as exc:  # noqa: BLE001  # evidence collection must not erase Batch facts
        return None, f"{type(exc).__name__}: {exc}"


def overlap_seconds(intervals: list[tuple[float, float]]) -> float:
    if len(intervals) < 2:
        return 0.0
    starts = [item[0] for item in intervals]
    stops = [item[1] for item in intervals]
    return max(0.0, min(stops) - max(starts))


def collect(batch: Any, ecs: Any, ec2: Any, array_job_id: str) -> dict[str, Any]:
    children = array_children(batch, array_job_id)
    cache: dict[str, str] = {}
    rows = []
    intervals = []
    now = time.time()
    for job in children:
        started = epoch_ms(job.get("startedAt"))
        stopped = epoch_ms(job.get("stoppedAt"))
        end = stopped if stopped is not None else (now if job.get("status") == "RUNNING" else None)
        if started is not None and end is not None:
            intervals.append((started, end))
        instance_type, instance_error = instance_type_for_job(job, ecs, ec2, cache)
        rows.append({
            "job_id": job.get("jobId"),
            "array_index": job.get("arrayProperties", {}).get("index"),
            "status": job.get("status"),
            "status_reason": job.get("statusReason"),
            "created_at_epoch": epoch_ms(job.get("createdAt")),
            "started_at_epoch": started,
            "stopped_at_epoch": stopped,
            "wall_seconds": (end - started) if started is not None and end is not None else None,
            "instance_type": instance_type,
            "instance_type_error": instance_error,
            "attempts": len(job.get("attempts", [])) or (1 if job.get("status") not in {"SUBMITTED", "PENDING", "RUNNABLE"} else 0),
        })
    statuses = sorted({row["status"] for row in rows})
    instance_types = sorted({row["instance_type"] for row in rows if row["instance_type"]})
    overlap = overlap_seconds(intervals)
    return {
        "array_job_id": array_job_id,
        "child_jobs": rows,
        "statuses": statuses,
        "observed_instance_types": instance_types,
        "concurrent_overlap_seconds": overlap,
        "packing_pass": bool(
            len(rows) == 2
            and all(row["status"] == "SUCCEEDED" for row in rows)
            and overlap > 0.0
            and instance_types == ["g5.2xlarge"]
        ),
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not submit_canary.SHA256_IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be an immutable image@sha256:<64 lowercase hex> reference")
    batch, s3, ecs, ec2 = aws_clients()
    queue_shape = submit_canary.validate_g52x_packing_queue(batch, args.job_queue)
    run_id = args.run_id or uuid.uuid4().hex[:12]
    base = f"adv023_batch_packing_smoke/{run_id}"
    input_prefix = f"s3://{INPUT_BUCKET}/{base}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{base}/outputs"
    checkpoint_prefix = f"s3://{OUTPUT_BUCKET}/{base}/checkpoints"
    array_job_id = args.array_job_id
    job_definition = None
    if array_job_id is None:
        array_job_id, job_definition = submit_smoke(
            batch, s3, args, run_id, input_prefix, output_prefix, checkpoint_prefix,
        )
    record = {
        "purpose": "verify two 8-vCPU/1-GPU jobs run concurrently inside the 16-vCPU L-3819A6DF quota on g5.2xlarge",
        "job_queue": args.job_queue,
        "queue_shape": queue_shape,
        "job_definition": job_definition,
        "image": args.image,
        "input_s3_prefix": input_prefix,
        "output_s3_prefix": output_prefix,
        "run_id": run_id,
        "submitted_at_epoch": int(time.time()),
        "smoke_total_time_s": SMOKE_TIME_S,
    }
    if args.dry_run or args.submit_only:
        record["collection"] = "not_requested"
    else:
        while True:
            collection = collect(batch, ecs, ec2, array_job_id)
            if collection["child_jobs"] and all(row["status"] in TERMINAL for row in collection["child_jobs"]):
                break
            time.sleep(20)
        record.update(collection)
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"array_job_id": array_job_id, "output_json": str(args.output_json)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
