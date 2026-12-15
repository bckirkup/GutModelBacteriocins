#!/usr/bin/env python3
"""Build, push, and identity-verify the derived B4 Layer-2 CPU runtime image."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments/prophage_biocontainment"))

import submit_canary
from gut_ibm_tools.path_utils import write_text_file

ECR_REPO = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
BASE_IMAGE = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:30c94a2254ebd5795b6d63a7ce1240f9cbe3f5181c52601adcd6e34b7c3ed3c9"
BASE_DIGEST = "sha256:30c94a2254ebd5795b6d63a7ce1240f9cbe3f5181c52601adcd6e34b7c3ed3c9"
RECORD_JSON = "B4_CPU_IMAGE_RECORD.json"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, default=ROOT / RECORD_JSON)
    parser.add_argument("--no-push", action="store_true", help="build locally and write the record only after inspection, without pushing")
    return parser.parse_args(argv)


def run_cmd(args: list[str], *, input_text: str | None = None) -> str:
    result = subprocess.run(args, cwd=REPO, input=input_text, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"command failed ({' '.join(args[:3])} ...): {result.stderr.strip()}")
    return result.stdout.strip()


def git_output(args: list[str]) -> str:
    return run_cmd(["git", *args])


def execution_sha() -> str:
    if git_output(["status", "--porcelain", "--untracked-files=no"]):
        raise RuntimeError("tracked working tree is dirty; commit the B4 runtime files before building the image")
    return git_output(["rev-parse", "HEAD"])


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ecr_login() -> None:
    password = run_cmd(["aws", "ecr", "get-login-password", "--region", "us-east-1"])
    run_cmd([
        "docker", "login", "--username", "AWS", "--password-stdin",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com",
    ], input_text=password + "\n")


def remote_digest(tag: str) -> str:
    output = ""
    for attempt in range(6):
        output = run_cmd([
            "aws", "ecr", "describe-images", "--region", "us-east-1",
            "--repository-name", "gutibm", "--image-ids", f"imageTag={tag}",
            "--query", "imageDetails[0].imageDigest", "--output", "text",
        ])
        if output.startswith("sha256:"):
            return output
        if attempt < 5:
            time.sleep(5)
    raise RuntimeError(f"ECR returned no immutable digest for {tag}: {output}")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    sha = execution_sha()
    short_sha = sha[:8]
    tag = f"layer2-cpu-{short_sha}"
    image_tag = f"{ECR_REPO}:{tag}"
    dockerfile = ROOT / "Dockerfile.cpu"
    wrapper = ROOT / "layer2_batch_entry.sh"
    build_args = [
        "docker", "build",
        "--file", str(dockerfile),
        "--build-arg", f"EXECUTION_SHA={sha}",
        "--build-arg", f"BASE_IMAGE_DIGEST={BASE_DIGEST}",
        "--build-arg", f"BASE_IMAGE={BASE_IMAGE}",
        "--tag", image_tag,
        ".",
    ]
    print(json.dumps({"building": image_tag, "execution_sha": sha}, sort_keys=True))
    if not args.no_push:
        ecr_login()
    run_cmd(build_args)
    record: dict[str, Any] = {
        "base_image": BASE_IMAGE,
        "base_image_digest": BASE_DIGEST,
        "dockerfile_sha256": sha256_file(dockerfile),
        "wrapper_sha256": sha256_file(wrapper),
        "execution_source_sha": sha,
        "image_tag": image_tag,
        "image_digest": None,
        "image_digest_reference": None,
        "image_revision": None,
        "pushed": False,
        "built_at_epoch": int(time.time()),
    }
    if not args.no_push:
        ecr_login()
        run_cmd(["docker", "push", image_tag])
        digest = remote_digest(tag)
        digest_ref = f"{ECR_REPO}@{digest}"
        try:
            import boto3
        except ModuleNotFoundError as exc:
            raise RuntimeError("build_push_cpu_image requires boto3; install the python aws extra") from exc
        revision = submit_canary.image_revision(boto3.client("ecr"), digest_ref)
        if revision != sha:
            raise RuntimeError(f"pushed image revision {revision or 'missing'} != execution SHA {sha}")
        record.update({
            "image_digest": digest,
            "image_digest_reference": digest_ref,
            "image_revision": revision,
            "pushed": True,
        })
    write_text_file(args.record, json.dumps(record, indent=1, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({
        "image_digest_reference": record["image_digest_reference"],
        "pushed": record["pushed"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
