#!/usr/bin/env python3
"""Collect bounded bridge outputs from S3 into lightweight per-arm rows.

Raw HDF5 is decompressed only in a local run cache for metric extraction and is
deleted by default.  Committed outputs are CSV/JSON summaries.
"""
from __future__ import annotations

import argparse
import gzip
import json
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

import h5py  # noqa: F401  # fail early if the analysis dependency is absent
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "spec14_sec8"))
sys.path.insert(0, str(REPO / "experiments" / "prophage_biocontainment"))

import analyze as prophage_analyze
import analyze_workstream2_diagnostic as ws2_analyze


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, required=True)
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
    source = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
    shutil.copyfile(source, arm_dir / "input.json")
    metadata = package_dir / "jobs" / str(index) / "arm_metadata.json"
    if metadata.exists():
        shutil.copyfile(metadata, arm_dir / metadata_name)


def collect_one(s3: Any, bucket: str, key: str, arm_dir: Path) -> None:
    with tempfile.NamedTemporaryFile(suffix=".h5.gz", delete=False) as compressed:
        compressed_path = Path(compressed.name)
    try:
        s3.download_file(bucket, key, str(compressed_path))
        with gzip.open(compressed_path, "rb") as source, (arm_dir / "output.h5").open("wb") as target:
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


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    record = json.loads(validate_input_path(args.record).read_text())
    validate_input_path(args.package_dir / "manifest.json")
    package_dir = args.package_dir.resolve()
    work_root = prepare_output_directory(args.work_root)
    import boto3

    aws = boto3.session.Session(profile_name=args.aws_profile, region_name="us-east-1")
    s3 = aws.client("s3")
    bucket, _ = parse_s3_uri(str(record["output_s3_root"]))
    rows: list[dict[str, Any]] = []
    for key in list_output_keys(s3, str(record["output_s3_root"])):
        index = output_index(key)
        metadata_name = "arm_metadata.json"
        if args.kind == "ws2a":
            metadata_name = "arm_metadata.json"
        arm_dir = prepare_output_directory(work_root / f"{index:04d}")
        copy_job_metadata(package_dir, index, arm_dir, metadata_name)
        collect_one(s3, bucket, key, arm_dir)
        if args.kind == "ws2a":
            row = ws2_analyze.summarize_run(arm_dir)
        else:
            row, _series = prophage_analyze.analyze_arm(arm_dir)
        if row is not None:
            cfg = json.loads((arm_dir / "input.json").read_text())
            if row.get("seed") in (None, "") and cfg.get("seed") is not None:
                row["seed"] = cfg["seed"]
            rows.append(row)
        if not args.keep_hdf5:
            (arm_dir / "output.h5").unlink(missing_ok=True)
    write_rows(rows, args.output_csv)
    print(json.dumps({"rows": len(rows), "output_csv": str(args.output_csv), "hdf5_retained": bool(args.keep_hdf5)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
