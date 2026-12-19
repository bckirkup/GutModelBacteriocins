#!/usr/bin/env python3
"""Collect bounded bridge outputs from S3 into lightweight per-arm rows.

Raw HDF5 is decompressed only in a local run cache for metric extraction and is
deleted by default.  Committed outputs are CSV/JSON summaries.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

import h5py  # noqa: F401  # fail early if the analysis dependency is absent
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_path_syntax,
    write_text_file,
)

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
INPUT_JSON = "input.json"
OUTPUT_H5 = "output.h5"
sys.path.insert(0, str(REPO / "experiments" / "spec14_sec8"))
sys.path.insert(0, str(REPO / "experiments" / "prophage_biocontainment"))

import analyze as prophage_analyze
import analyze_workstream2_diagnostic as ws2_analyze


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path)
    parser.add_argument("--local-jobs-root", type=Path, help="Analyze existing local job directories instead of downloading from S3")
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument("--kind", choices=("ws2a", "prophage"), required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    parser.add_argument("--aws-profile", default="gutibm")
    parser.add_argument("--keep-hdf5", action="store_true")
    return parser.parse_args(argv)


def parse_s3_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://") or ".." in uri or uri.endswith("/"):
        raise ValueError(f"unsafe S3 URI: {uri}")
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    return bucket, key


def list_output_keys(s3: Any, root: str) -> list[str]:
    bucket, prefix = parse_s3_uri(root)
    keys: list[str] = []
    token = None
    while True:
        kwargs: dict[str, Any] = {"Bucket": bucket, "Prefix": f"{prefix}/"}
        if token:
            kwargs["ContinuationToken"] = token
        response = s3.list_objects_v2(**kwargs)
        keys.extend(item["Key"] for item in response.get("Contents", []) if item.get("Key", "").endswith("output.h5.gz"))
        token = response.get("NextContinuationToken")
        if not token:
            return sorted(keys)


def output_index(key: str) -> int:
    parts = key.split("/")
    for part in reversed(parts[:-1]):
        if part.isdigit():
            return int(part)
    raise ValueError(f"cannot infer array index from output key: {key}")


def copy_job_metadata(package_dir: Path, index: int, arm_dir: Path, metadata_name: str) -> None:
    source = validate_input_path(package_dir / "jobs" / str(index) / INPUT_JSON)
    shutil.copyfile(source, arm_dir / INPUT_JSON)
    metadata = package_dir / "jobs" / str(index) / "arm_metadata.json"
    if metadata.exists():
        shutil.copyfile(metadata, arm_dir / metadata_name)


def collect_one(s3: Any, bucket: str, key: str, arm_dir: Path) -> None:
    with tempfile.NamedTemporaryFile(suffix=".h5.gz", delete=False) as compressed:
        compressed_path = Path(compressed.name)
    try:
        s3.download_file(bucket, key, str(compressed_path))
        with gzip.open(compressed_path, "rb") as source, (arm_dir / OUTPUT_H5).open("wb") as target:
            shutil.copyfileobj(source, target)
    finally:
        compressed_path.unlink(missing_ok=True)


def write_rows(rows: list[dict[str, Any]], output_csv: Path) -> None:
    import csv
    import io

    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    handle = io.StringIO()
    writer = csv.DictWriter(handle, keys, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(output_csv, handle.getvalue(), allow_external=True)


def analyze_output_dir(arm_dir: Path, kind: str) -> dict[str, Any] | None:
    if kind == "ws2a":
        row = ws2_analyze.summarize_run(arm_dir)
    else:
        row, _series = prophage_analyze.analyze_arm(arm_dir)
    if row is not None:
        input_json = arm_dir / INPUT_JSON
        if input_json.exists():
            cfg = json.loads(input_json.read_text())
            if row.get("seed") in (None, "") and cfg.get("seed") is not None:
                row["seed"] = cfg["seed"]
    return row


def collect_local(args: argparse.Namespace, rows: list[dict[str, Any]]) -> None:
    jobs_root = validate_path_syntax(args.local_jobs_root).resolve()
    if not jobs_root.is_dir():
        raise ValueError(f"local jobs root is not a directory: {jobs_root}")
    for arm_dir in sorted((p for p in jobs_root.iterdir() if p.is_dir() and p.name.isdigit()), key=lambda p: int(p.name)):
        if not (arm_dir / OUTPUT_H5).exists():
            continue
        row = analyze_output_dir(arm_dir, args.kind)
        if row is not None:
            rows.append(row)
        # Local job directories are the primary execution artifacts, not a
        # temporary download cache; collection must never destroy them.


def collect_s3(args: argparse.Namespace, rows: list[dict[str, Any]]) -> None:
    if args.record is None:
        raise ValueError("--record is required unless --local-jobs-root is used")
    record = json.loads(validate_input_path(args.record).read_text())
    package_dir = args.package_dir.resolve()
    work_root = prepare_output_directory(args.work_root)
    import boto3

    # Campaign buckets live in us-east-1. Honor AWS_REGION, which the runbooks
    # set explicitly, and ignore AWS_DEFAULT_REGION from unrelated work.
    region = os.environ.get("AWS_REGION") or "us-east-1"
    aws = boto3.session.Session(profile_name=args.aws_profile, region_name=region)
    s3 = aws.client("s3")
    bucket, _ = parse_s3_uri(str(record["output_s3_root"]))
    mode = str(record.get("mode", ""))
    if mode not in {"smoke", "array"}:
        raise ValueError(f"run record has unsupported mode for output collection: {mode!r}")
    namespace = f"/{mode}/"
    keys = [key for key in list_output_keys(s3, str(record["output_s3_root"])) if namespace in key]
    for key in keys:
        index = output_index(key)
        arm_dir = prepare_output_directory(work_root / f"{index:04d}")
        copy_job_metadata(package_dir, index, arm_dir, "arm_metadata.json")
        collect_one(s3, bucket, key, arm_dir)
        row = analyze_output_dir(arm_dir, args.kind)
        if row is not None:
            rows.append(row)
        if not args.keep_hdf5:
            (arm_dir / OUTPUT_H5).unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    validate_input_path(args.package_dir / "manifest.json")
    rows: list[dict[str, Any]] = []
    if args.local_jobs_root is not None:
        collect_local(args, rows)
    else:
        collect_s3(args, rows)
    write_rows(rows, args.output_csv)
    print(json.dumps({"rows": len(rows), "output_csv": str(args.output_csv), "hdf5_retained": bool(args.keep_hdf5)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
