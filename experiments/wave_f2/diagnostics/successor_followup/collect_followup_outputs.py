#!/usr/bin/env python3
"""Collect completed successor-followup AWS Batch array artifacts.

This downloader is diagnostic-only: it never mutates S3 objects or job state.  Array
indices are the manifest row order used by the successor verification submitter.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[4]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.path_utils import (
    prepare_output_file,
    validate_path_syntax,
    write_text_file,
)

REGION = "us-east-1"


def load_json(path: Path) -> Any:
    return json.loads(validate_path_syntax(path).read_text(encoding="utf-8"))


def s3_exists(uri: str) -> bool:
    proc = subprocess.run(
        ["aws", "s3", "ls", uri, "--region", REGION],
        env={**os.environ, "AWS_PROFILE": os.environ.get("AWS_PROFILE", "gutibm")},
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return proc.returncode == 0


def download_one(uri: str, dest: Path) -> dict[str, Any]:
    trusted_dest = prepare_output_file(dest)
    gz_path = prepare_output_file(trusted_dest.with_suffix(trusted_dest.suffix + ".gz"))
    env = {**os.environ, "AWS_PROFILE": os.environ.get("AWS_PROFILE", "gutibm")}
    if not trusted_dest.exists():
        if not s3_exists(uri):
            return {"uri": uri, "path": None, "downloaded": False, "error": "absent"}
        subprocess.run(
            ["aws", "s3", "cp", uri, str(gz_path), "--region", REGION],
            env=env, check=True, stdout=subprocess.DEVNULL,
        )
        with gzip.open(gz_path, "rb") as src, trusted_dest.open("wb") as out:
            out.write(src.read())
        gz_path.unlink()
    return {
        "uri": uri,
        "path": str(trusted_dest),
        "downloaded": True,
        "size_bytes": trusted_dest.stat().st_size,
        "sha256": hashlib.sha256(trusted_dest.read_bytes()).hexdigest(),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", action="append", required=True, type=Path)
    ap.add_argument("--launch-record", required=True, type=Path)
    ap.add_argument("--output-dir", required=True, type=Path)
    ap.add_argument("--ledger", required=True, type=Path)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    launch = load_json(args.launch_record)
    jobs = launch.get("array_jobs")
    if not isinstance(jobs, list):
        jobs = [launch]
    by_batch = {str(j.get("batch_id")): j for j in jobs}
    rows: list[dict[str, Any]] = []
    work: list[tuple[dict[str, Any], str, Path]] = []
    for manifest_path in args.manifest:
        manifest = load_json(manifest_path)
        batch_id = str(manifest["batch_id"])
        job = by_batch.get(batch_id)
        if job is None:
            raise ValueError(f"{batch_id} missing from launch record")
        prefix = str(job["output_prefix"]).rstrip("/")
        launch_key = hashlib.sha256(prefix.encode()).hexdigest()[:12]
        for index, arm in enumerate(manifest["arms"]):
            uri = f"{prefix}/{index}/output.h5.gz"
            dest = args.output_dir / f"{arm['arm_id']}.{launch_key}.h5"
            row = {
                **arm,
                "array_index": index,
                "output_uri": uri,
                "collected_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            }
            rows.append(row)
            work.append((row, uri, dest))

    def one(item: tuple[dict[str, Any], str, Path]) -> None:
        row, uri, dest = item
        try:
            row["download"] = download_one(uri, dest)
        except Exception as exc:  # noqa: BLE001 - evidence ledger must preserve partial failures
            row["download"] = {"uri": uri, "path": None, "downloaded": False, "error": str(exc)}

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(one, work))
    payload = {
        "schema": "wave_f2_successor_followup_collection_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "rows": rows,
        "n_rows": len(rows),
        "n_downloaded": sum(1 for r in rows if r["download"].get("downloaded")),
    }
    write_text_file(args.ledger, json.dumps(payload, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({"rows": len(rows), "downloaded": payload["n_downloaded"]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
