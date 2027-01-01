#!/usr/bin/env python3
"""Targeted repair submissions for Cycle 8 Batch arrays.

This command mutates AWS only when invoked without ``--dry-run``. Repair
authorization is external to the tool; the tool refuses duplicate repair output
paths and never resubmits succeeded array children implicitly.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from cycle8_ops.batch_ops import (
    ACTIVE_BATCH_STATUSES,
    ARCHIVAL_IMAGE,
    COMPLETION_RECEIPT_NAME,
    MIN_CPU_JOB_TIMEOUT_SECONDS,
    OUTPUT_BUCKET,
    TERMINAL_BATCH_STATUSES,
    clients,
    completion_receipt_uri,
    expected_arm_seed,
    layer2_stem,
    load_json,
    resolve_timeout_seconds,
    strict_json,
    validate_job_definition,
    validate_queue,
    validate_wrapper_image,
    wave_spec,
)
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import validate_path_syntax, write_text_file
from wave_f1.collect_cpu_spot import describe_jobs
from wave_f1.submit_cpu_spot import sanitize_job_fragment


def utc_now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wave", choices=("f2", "f3", "f4"), required=True)
    parser.add_argument("--launch-record", required=True)
    parser.add_argument("--repair-record", required=True)
    parser.add_argument("--sub-wave", required=True)
    parser.add_argument("--index", action="append", type=int, default=[])
    parser.add_argument(
        "--from-collection",
        default=None,
        help="CYCLE8_COLLECTION.json path; automatically queues arms needing recovery (including SUCCEEDED arms with missing/invalid receipts)",
    )
    parser.add_argument("--job-definition", required=True)
    parser.add_argument("--retry-attempts", type=int)
    parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=None,
        help=f"Batch attempt timeout override in seconds (CPU waves default to and require >= {MIN_CPU_JOB_TIMEOUT_SECONDS}s)",
    )
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--no-aws-validation", action="store_true")
    return parser.parse_args(argv)


def write_json(path: str | Path, payload: dict[str, Any]) -> None:
    write_text_file(path, strict_json(payload), allow_external=True)



def _record_needs_terminal_recovery(record: dict[str, Any]) -> bool:
    status = str(record.get("batch_status") or "")
    if status not in TERMINAL_BATCH_STATUSES:
        return False
    if status == "FAILED":
        return True
    receipt_required = record.get("completion_receipt_required") is not False
    if record.get("needs_recovery") is True:
        return True
    if not (record.get("output_object") or record.get("layer2_final_manifest_object")):
        return True
    if receipt_required and record.get("completion_receipt_valid") is not True:
        return True
    if record.get("completion_receipt_failures"):
        return True
    if record.get("execution_metadata_failures"):
        return True
    if record.get("layer2_provenance_failures"):
        return True
    return bool((record.get("scientific_integrity") or {}).get("failures"))


def recovery_indices_from_collection(collection: dict[str, Any], sub_wave: str) -> list[int]:
    indices: set[int] = set()
    candidates = collection.get("recovery_candidates")
    if isinstance(candidates, list):
        for item in candidates:
            if not isinstance(item, dict) or str(item.get("sub_wave")) != sub_wave:
                continue
            status = str(item.get("batch_status") or "")
            if status not in TERMINAL_BATCH_STATUSES:
                continue
            if status == "SUCCEEDED" and not item.get("reasons") and item.get("completion_receipt_valid") is True:
                continue
            indices.add(int(item["index"]))
        return sorted(indices)
    for record in collection.get("records", []):
        if not isinstance(record, dict) or str(record.get("sub_wave")) != sub_wave:
            continue
        if _record_needs_terminal_recovery(record):
            indices.add(int(record["index"]))
    return sorted(indices)


def _candidate_jobs_for_index(
    sub_record: dict[str, Any],
    prior_repairs: list[dict[str, Any]],
    sub_wave: str,
    index: int,
) -> list[tuple[str, str]]:
    jobs: list[tuple[str, str]] = []
    parent = str(sub_record.get("parent_job_id") or "")
    if parent:
        jobs.append((f"{parent}:{index}", "array_child"))
    for repair in prior_repairs:
        if not isinstance(repair, dict):
            continue
        if not repair.get("submitted") or not repair.get("job_id"):
            continue
        if str(repair.get("sub_wave")) != sub_wave or int(repair.get("index", -1)) != index:
            continue
        jobs.append((str(repair["job_id"]), "prior_repair"))
    return jobs


def find_active_batch_jobs(
    batch: Any,
    sub_record: dict[str, Any],
    prior_repairs: list[dict[str, Any]],
    sub_wave: str,
    indices: list[int],
) -> dict[int, list[dict[str, str]]]:
    per_index_candidates: dict[int, list[tuple[str, str]]] = {}
    all_job_ids: list[str] = []
    seen_ids: set[str] = set()
    for index in indices:
        candidates = _candidate_jobs_for_index(sub_record, prior_repairs, sub_wave, index)
        per_index_candidates[index] = candidates
        for job_id, _kind in candidates:
            if job_id not in seen_ids:
                seen_ids.add(job_id)
                all_job_ids.append(job_id)
    if not all_job_ids:
        return {}
    described = describe_jobs(batch, all_job_ids)
    active: dict[int, list[dict[str, str]]] = {}
    for index, candidates in per_index_candidates.items():
        active_for_index = []
        for job_id, kind in candidates:
            job = described.get(job_id)
            if not isinstance(job, dict):
                continue
            status = str(job.get("status") or "")
            if status in ACTIVE_BATCH_STATUSES:
                active_for_index.append({"job_id": job_id, "status": status, "kind": kind})
        if active_for_index:
            active[index] = active_for_index
    return active


def s3_object_exists(s3: Any, uri: str) -> bool:
    from botocore.exceptions import ClientError

    bucket, key = uri.removeprefix("s3://").split("/", 1)
    try:
        s3.head_object(Bucket=bucket, Key=key)
    except ClientError:
        return False
    return True


def load_repair_record(path: Path, launch: dict[str, Any], job_definition: str) -> dict[str, Any]:
    path = Path(validate_path_syntax(path))
    if path.is_file():
        record = load_json(path)
        if record.get("schema_version") != "cycle8_batch_repair_record.v1":
            raise ValueError(f"unsupported repair record schema in {path}")
        return record
    return {
        "schema_version": "cycle8_batch_repair_record.v1",
        "created_at_utc": utc_now(),
        "launch_id": launch.get("launch_id"),
        "wave": launch.get("wave"),
        "execution_sha": launch.get("execution_sha"),
        "ecr_image": launch.get("ecr_image"),
        "job_definition": job_definition,
        "checkpointing_enabled": False,
        "repairs": [],
    }


def repair_environment(
    spec: dict[str, Any],
    input_uri: str,
    output_uri: str,
    job_definition: str,
    *,
    extra_environment: list[dict[str, str]] | None = None,
) -> list[dict[str, str]]:
    environment = [
        {"name": "INPUT_S3_URI", "value": input_uri},
        {"name": "OUTPUT_S3_URI", "value": output_uri},
        {"name": "MPI_RANKS", "value": str(spec["mpi_ranks"])},
        {"name": "OMP_NUM_THREADS", "value": str(spec["omp_threads"])},
        {"name": "REQUIRE_GPU", "value": str(spec["require_gpu"])},
        {"name": "BATCH_JOB_QUEUE", "value": str(spec["queue"])},
        {"name": "BATCH_JOB_DEFINITION", "value": job_definition},
    ]
    environment.extend(extra_environment or [])
    return environment


def layer2_repair_contract(
    launch: dict[str, Any], sub_record: dict[str, Any], job_definition: str
) -> tuple[str | None, list[dict[str, str]]]:
    if sub_record.get("artifact_contract") != "gutibm_layer2_artifact_manifest.v1":
        return None, []
    image = validate_wrapper_image(sub_record.get("wrapper_image"), job_definition)
    original_job_definition = str(sub_record.get("job_definition") or "")
    if job_definition != original_job_definition:
        raise ValueError(
            f"Layer-2/3 repair job definition {job_definition} != original {original_job_definition}"
        )
    _repository, image_digest = parse_canonical_ecr_image(image)
    environment = [
        {"name": "GUTIBM_IMAGE_DIGEST", "value": image_digest},
        {
            "name": "GUTIBM_EXECUTION_SHA",
            "value": str(sub_record.get("execution_sha") or launch.get("execution_sha")),
        },
    ]
    patch = sub_record.get("patch_table_v2")
    if patch is not None:
        if not isinstance(patch, dict) or not patch.get("source_uri") or not patch.get("sha256"):
            raise ValueError("Layer-2/3 repair launch record has incomplete PatchTableV2 provenance")
        environment.extend(
            [
                {"name": "PATCH_TABLE_V2_S3_URI", "value": str(patch["source_uri"])},
                {"name": "PATCH_TABLE_V2_SHA256", "value": str(patch["sha256"])},
            ]
        )
    return image, environment


def submit_repair(
    batch: Any,
    s3: Any,
    *,
    launch: dict[str, Any],
    sub_record: dict[str, Any],
    index: int,
    repair_iteration: int,
    spec: dict[str, Any],
    job_definition: str,
    retry_attempts: int | None,
    dry_run: bool,
    timeout_seconds: int | None = None,
    prior_repairs: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    sub_wave = str(sub_record["sub_wave"])
    effective_timeout = resolve_timeout_seconds(spec, timeout_seconds)
    if not dry_run and batch is not None and hasattr(batch, "describe_jobs"):
        active = find_active_batch_jobs(
            batch, sub_record, list(prior_repairs or []), sub_wave, [index]
        )
        if index in active:
            details = ", ".join(
                f"{item['job_id']} ({item['kind']}={item['status']})" for item in active[index]
            )
            raise ValueError(
                f"{sub_wave}/{index}: refusing to submit repair while active Batch job(s) remain in progress: {details}"
            )
    input_uri = f"{str(sub_record['input_prefix']).rstrip('/')}/{index}/input.json"
    if not dry_run and not s3_object_exists(s3, input_uri):
        raise ValueError(f"missing original input object: {input_uri}")
    root = (
        f"{spec['prefix']}/{str(launch.get('execution_sha'))[:8]}/"
        f"{launch.get('launch_id')}/repairs/{sub_wave.lower()}"
    )
    output_uri = f"s3://{OUTPUT_BUCKET}/{root}/{index:03d}/r{repair_iteration:02d}/output.h5.gz"
    wrapper_image, extra_environment = layer2_repair_contract(launch, sub_record, job_definition)
    receipt_uri = completion_receipt_uri(output_uri)
    if not dry_run and s3_object_exists(s3, output_uri):
        raise ValueError(f"repair output already exists: {output_uri}")
    if not dry_run and s3_object_exists(s3, receipt_uri):
        raise ValueError(f"repair {COMPLETION_RECEIPT_NAME} already exists: {receipt_uri}")
    if wrapper_image is not None and not dry_run:
        final_manifest_uri = f"{layer2_stem(output_uri)}.layer2_manifest.json"
        if s3_object_exists(s3, final_manifest_uri):
            raise ValueError(f"Layer-2/3 repair final manifest already exists: {final_manifest_uri}")
    # The immutable entrypoint reconstructs pre-restart trajectory rows only from
    # earlier attempts of the same Batch job. A standalone repair job cannot merge
    # a checkpointed suffix into a step-0 trajectory, so repairs always restart
    # cleanly from step 0 rather than publishing a scientifically invalid suffix.
    job_name = (
        f"{spec['prefix']}-repair-{sanitize_job_fragment(sub_wave)}-i{index}-"
        f"r{repair_iteration}-{sanitize_job_fragment(str(launch.get('launch_id')))}"
    )[:128]
    arm_ids = sub_record.get("arm_ids", [])
    arm_id = arm_ids[index] if index < len(arm_ids) else None
    arm_seed = expected_arm_seed(sub_record, None, index)
    if arm_id is not None:
        extra_environment = [*extra_environment, {"name": "GUTIBM_ARM_ID", "value": str(arm_id)}]
    submitted_input_sha256 = (sub_record.get("input_sha256") or {}).get(str(index))
    record = {
        "sub_wave": sub_wave,
        "index": index,
        "arm_id": arm_id,
        "seed": arm_seed,
        "execution_mode": "standalone_repair",
        "repair_iteration": repair_iteration,
        "job_name": job_name,
        "job_queue": spec["queue"],
        "job_definition": job_definition,
        "input_uri": input_uri,
        "input_sha256": submitted_input_sha256,
        "output_uri": output_uri,
        "completion_receipt_uri": receipt_uri,
        "timeout_seconds": effective_timeout,
        "checkpointing_enabled": False,
        "checkpoint_prefix": None,
        "checkpoint_options": {},
        "checkpoint_policy": "disabled_restart_from_step0_cross_job_checkpoint_merge_unsupported",
        "retry_attempts": retry_attempts,
    }
    if wrapper_image is not None:
        record["artifact_contract"] = "gutibm_layer2_artifact_manifest.v1"
        record["wrapper_image"] = wrapper_image
    if dry_run:
        record["submitted"] = False
        record["dry_run"] = True
        return record
    submit_kwargs: dict[str, Any] = {
        "jobName": job_name,
        "jobQueue": spec["queue"],
        "jobDefinition": job_definition,
        "containerOverrides": {
            "environment": repair_environment(
                spec, input_uri, output_uri, job_definition, extra_environment=extra_environment
            )
        },
    }
    if retry_attempts is not None:
        submit_kwargs["retryStrategy"] = {"attempts": retry_attempts}
    if effective_timeout is not None:
        submit_kwargs["timeout"] = {"attemptDurationSeconds": effective_timeout}
    response = batch.submit_job(**submit_kwargs)
    record.update(
        {
            "submitted": True,
            "dry_run": False,
            "job_id": response["jobId"],
            "submitted_at_epoch": int(time.time()),
        }
    )
    return record


def validate_repair_request(args: argparse.Namespace, launch: dict[str, Any]) -> dict[str, Any]:
    spec = wave_spec(args.wave)
    if launch.get("wave") != args.wave:
        raise ValueError("launch record wave mismatch")
    sub_record = next(
        (s for s in launch.get("sub_waves", []) if str(s.get("sub_wave")) == args.sub_wave),
        None,
    )
    if sub_record is None:
        raise ValueError(f"launch record missing {args.sub_wave}")
    indices = list(args.index or [])
    from_collection = getattr(args, "from_collection", None)
    if from_collection:
        collection = load_json(from_collection)
        if collection.get("launch_id") and collection.get("launch_id") != launch.get("launch_id"):
            raise ValueError("collection launch_id does not match launch record")
        indices.extend(recovery_indices_from_collection(collection, args.sub_wave))
    resolved_indices = sorted(set(indices))
    if not resolved_indices:
        raise ValueError("no repair indices specified or found in collection")
    for index in resolved_indices:
        if index < 0 or index >= int(sub_record["array_size"]):
            raise ValueError(f"{args.sub_wave}: index {index} outside array bounds")
    if args.retry_attempts is not None and args.retry_attempts < 1:
        raise ValueError("--retry-attempts must be >= 1")
    resolve_timeout_seconds(spec, getattr(args, "timeout_seconds", None))
    wrapper_image, _environment = layer2_repair_contract(launch, sub_record, getattr(args, "job_definition", None))
    return spec | {
        "sub_record": sub_record,
        "repair_image": wrapper_image or str(launch.get("ecr_image") or ARCHIVAL_IMAGE),
        "resolved_indices": resolved_indices,
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.no_aws_validation and not args.dry_run:
        raise ValueError("--no-aws-validation is only permitted with --dry-run")
    launch = load_json(args.launch_record)
    context = validate_repair_request(args, launch)
    spec = {key: context[key] for key in context if key not in {"sub_record", "resolved_indices"}}
    sub_record = context["sub_record"]
    resolved_indices = context["resolved_indices"]
    batch = s3 = None
    effective_timeout = resolve_timeout_seconds(spec, args.timeout_seconds)
    if not args.no_aws_validation:
        batch, s3, _ecr_client = clients()
        repair_image = str(context.get("repair_image") or ARCHIVAL_IMAGE)
        verify_archival_ecr_image(_ecr_client, repair_image)
        validate_queue(batch, args.wave)
        validate_job_definition(
            batch,
            args.wave,
            args.job_definition,
            repair_image,
            submitted_timeout_seconds=effective_timeout,
        )
    repair_path = Path(args.repair_record)
    repair_record = load_repair_record(repair_path, launch, args.job_definition)
    explicit_indices = set(args.index or [])
    skipped_active: list[dict[str, Any]] = []
    if batch is not None and hasattr(batch, "describe_jobs"):
        active_by_index = find_active_batch_jobs(
            batch, sub_record, repair_record.get("repairs", []), args.sub_wave, resolved_indices
        )
        blocked_explicit = sorted(explicit_indices.intersection(active_by_index))
        if blocked_explicit:
            details = "; ".join(
                f"{args.sub_wave}/{idx}: "
                + ", ".join(
                    f"{item['job_id']} ({item['kind']}={item['status']})"
                    for item in active_by_index[idx]
                )
                for idx in blocked_explicit
            )
            raise ValueError(
                f"refusing to submit repair for active Batch job(s): {details}"
            )
        if active_by_index:
            for idx in sorted(active_by_index):
                skipped_active.append({"index": idx, "active_jobs": active_by_index[idx]})
            resolved_indices = [idx for idx in resolved_indices if idx not in active_by_index]
    submitted = []
    for index in resolved_indices:
        prior_iterations = [
            int(r.get("repair_iteration", 0))
            for r in repair_record.get("repairs", [])
            if str(r.get("sub_wave")) == args.sub_wave and int(r.get("index", -1)) == index
        ]
        iteration = max(prior_iterations, default=0) + 1
        result = submit_repair(
            batch,
            s3,
            launch=launch,
            sub_record=sub_record,
            index=index,
            repair_iteration=iteration,
            spec=spec,
            job_definition=args.job_definition,
            retry_attempts=args.retry_attempts,
            dry_run=args.dry_run,
            timeout_seconds=args.timeout_seconds,
            prior_repairs=repair_record.get("repairs", []),
        )
        submitted.append(result)
        if not args.dry_run:
            repair_record["repairs"].append(result)
            write_json(repair_path, repair_record)
    result = {
        "repairs": submitted,
        "count": len(submitted),
        "skipped_active": skipped_active,
        "skipped_active_count": len(skipped_active),
        "dry_run": args.dry_run,
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
