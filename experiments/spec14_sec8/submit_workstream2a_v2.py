#!/usr/bin/env python3
"""Upload and submit the investigator-authorized WS2A Confirmation v2 array."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
import uuid
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.append(str(REPO / "experiments" / "prophage_biocontainment"))

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare_workstream2a_v2 import PACKAGE
from submit_canary import (
    SHA256_IMAGE_RE,
    aws_clients,
    aws_record_write_path,
    checked_prefix,
    container_environment,
    count_inputs,
    ensure_job_definition,
    parse_s3_prefix,
    submit_array,
    validate_g52x_packing_queue,
    validated_array_size,
    verify_image_revision,
)

JOB_DEFINITION_NAME = "gutibm-ws2a-confirmation-v2"
JOB_QUEUE = "gutibm-gpu-campaign"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
PACKAGE_PREFIX = "spec14_workstream2a_confirmation_v2"
EXPECTED_ARRAY_SIZE = 280
AWS_RECORD = ROOT / "WORKSTREAM2A_V2_AWS_RECORD.json"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "workstream2a_v2_package")
    parser.add_argument("--image", required=True, help="immutable ECR image digest reference")
    parser.add_argument("--aws-record", type=Path, default=AWS_RECORD)
    parser.add_argument("--job-queue", default=JOB_QUEUE)
    parser.add_argument("--job-definition-name", default=JOB_DEFINITION_NAME)
    parser.add_argument("--input-s3-prefix", default=None)
    parser.add_argument("--output-s3-prefix", default=None)
    parser.add_argument("--checkpoint-s3-prefix", default=None)
    parser.add_argument("--investigator-authorized", action="store_true", required=True)
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def write_record(path: Path, record: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)


def git_output(args: list[str]) -> str:
    import subprocess
    return subprocess.check_output(["git", *args], cwd=REPO, text=True).strip()


def verify_clean_execution_sha(manifest: dict[str, Any]) -> str:
    head = git_output(["rev-parse", "HEAD"])
    if git_output(["status", "--porcelain", "--untracked-files=no"]):
        raise RuntimeError("tracked working tree is dirty; commit the WS2A harness before submission")
    if manifest.get("execution_source_sha") != head:
        raise ValueError(f"manifest execution_source_sha {manifest.get('execution_source_sha')} != clean HEAD {head}")
    return head


def validate_manifest(manifest: dict[str, Any]) -> None:
    if manifest.get("package") != PACKAGE:
        raise ValueError("submit_workstream2a_v2 only accepts the WS2A Confirmation v2 package")
    if int(manifest.get("array_size") or 0) != EXPECTED_ARRAY_SIZE:
        raise ValueError(f"WS2A v2 array size drifted from {EXPECTED_ARRAY_SIZE}")
    if len(manifest.get("arms", [])) != EXPECTED_ARRAY_SIZE:
        raise ValueError("WS2A v2 manifest rows do not match array size")
    blocks = manifest.get("blocks", {})
    lowiron = blocks.get("lowiron_receptor_specificity", {})
    if lowiron.get("release_coupling") != "explicit_fixprophage_phage_lysis":
        raise ValueError("low-iron block lacks explicit FixProphage release coupling")
    burst_size = float(lowiron.get("burst_size_molecules_per_lysis") or 0.0)
    if not math.isclose(burst_size, 5.0e4, rel_tol=0.0, abs_tol=1.0e-12):
        raise ValueError("low-iron block lacks GB-1 burst_size=5.0e4")
    sos_probe = float(lowiron.get("exogenous_sos_probe_rate_per_s", 1.0))
    if not math.isclose(sos_probe, 0.0, rel_tol=0.0, abs_tol=1.0e-15):
        raise ValueError("low-iron block does not pin exogenous SOS probe to zero")


def upload_inputs(s3: Any, package_dir: Path, input_prefix: str, manifest: dict[str, Any]) -> int:
    bucket, base_key = parse_s3_prefix(input_prefix)
    uploaded = 0
    array_size = validated_array_size(manifest)
    arms = sorted(manifest["arms"], key=lambda row: int(row["array_index"]))
    for index in range(array_size):
        arm = arms[index]
        if int(arm["array_index"]) != index:
            raise ValueError(f"manifest array indexes are not contiguous at {index}")
        local = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
        content = local.read_bytes()
        if hashlib.sha256(content).hexdigest() != arm["input_sha256"]:
            raise ValueError(f"input hash changed after packaging at array index {index}")
        s3.put_object(Bucket=bucket, Key=f"{base_key}/{index}/input.json", Body=content)
        uploaded += 1
    return uploaded


def run(args: argparse.Namespace) -> dict[str, Any]:
    manifest = read_json(args.package_dir / "manifest.json")
    validate_manifest(manifest)
    if not SHA256_IMAGE_RE.fullmatch(args.image):
        raise ValueError("--image must be an immutable @sha256 digest reference")
    sha = verify_clean_execution_sha(manifest)
    short_sha = sha[:8]
    run_id = uuid.uuid4().hex[:12]
    base = f"{PACKAGE_PREFIX}/{short_sha}/{run_id}"
    input_prefix = checked_prefix(args.input_s3_prefix or f"s3://{INPUT_BUCKET}/{base}/inputs", "input prefix")
    output_prefix = checked_prefix(args.output_s3_prefix or f"s3://{OUTPUT_BUCKET}/{base}/outputs", "output prefix")
    checkpoint_prefix = checked_prefix(args.checkpoint_s3_prefix or f"s3://{OUTPUT_BUCKET}/{base}/checkpoints", "checkpoint prefix")
    batch, s3, ecr = aws_clients()
    queue_shape = validate_g52x_packing_queue(batch, args.job_queue)
    array_size = EXPECTED_ARRAY_SIZE
    job_definition = ensure_job_definition(batch, args.job_definition_name, args.image, args.dry_run)
    manifest_hash = hashlib.sha256(validate_input_path(args.package_dir / "manifest.json").read_bytes()).hexdigest()
    record = {
        "array_job_id": None,
        "array_size": array_size,
        "authorization": "investigator_authorized_ws2a_confirmation_v2_full_280_arm_array",
        "checkpoint_s3_prefix": checkpoint_prefix,
        "execution_source_sha": sha,
        "image": args.image,
        "job_definition": job_definition,
        "job_name": f"spec14-ws2a-confirmation-v2-{short_sha}",
        "job_queue": args.job_queue,
        "manifest_sha256": manifest_hash,
        "output_s3_prefix": output_prefix,
        "input_s3_prefix": input_prefix,
        "package": manifest["package"],
        "paired_seed_count": manifest["paired_seed_count"],
        "queue_shape": queue_shape,
        "run_id": run_id,
        "submitted_at_epoch": None,
    }
    if not args.dry_run:
        verify_image_revision(ecr, args.image, sha)
        uploaded = upload_inputs(s3, args.package_dir, input_prefix, manifest)
        verified = count_inputs(s3, input_prefix)
        if uploaded != array_size or verified != array_size:
            raise RuntimeError(f"input upload incomplete or contaminated: uploaded={uploaded} visible={verified} expected={array_size}")
        record["array_job_id"] = submit_array(
            batch,
            job_name=record["job_name"],
            job_queue=args.job_queue,
            job_definition=job_definition,
            array_size=array_size,
            environment=container_environment(input_prefix, output_prefix, checkpoint_prefix),
        )
        record["submitted_at_epoch"] = int(time.time())
    record_path = aws_record_write_path(args.aws_record, AWS_RECORD, args.dry_run)
    if record_path is not None:
        write_record(record_path, record)
    return record


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    record = run(args)
    print(json.dumps({"array_job_id": record["array_job_id"], "job_definition": record["job_definition"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
