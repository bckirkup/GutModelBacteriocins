#!/usr/bin/env python3
"""Operational helper for the live Wave F0-2 same-hardware restart-parity gate."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import boto3
from botocore.exceptions import ClientError

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
WORK = Path.home() / ".cache" / "gutibm" / "wavef0launch" / "f02r5"
WORK.mkdir(parents=True, mode=0o700, exist_ok=True)
os.chmod(WORK, 0o700)
STATE_PATH = WORK / "f02r5_state.json"
REGION = "us-east-1"
PROFILE = "gutibm"
SHORT_SHA = "5cef4d36"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
ROOT_PREFIX = f"wavef0/{SHORT_SHA}/f02r5"
CONTROL_INPUT = f"s3://{INPUT_BUCKET}/{ROOT_PREFIX}/inputs/f0_2_control/jobs"
CONTROL_OUTPUT = f"s3://{OUTPUT_BUCKET}/{ROOT_PREFIX}/outputs/f0_2_control/jobs"
SIGTERM_INPUT = f"s3://{INPUT_BUCKET}/{ROOT_PREFIX}/inputs/f0_2_sigterm/jobs"
SIGTERM_OUTPUT = f"s3://{OUTPUT_BUCKET}/{ROOT_PREFIX}/outputs/f0_2_sigterm/jobs"
SIGTERM_CHECKPOINT = f"s3://{OUTPUT_BUCKET}/{ROOT_PREFIX}/checkpoints/f0_2_sigterm/jobs"
QUEUE = "gutibm-cpu-spot"
SEEDS = [20261201, 20261202]

os.environ["AWS_PROFILE"] = PROFILE
os.environ["AWS_REGION"] = REGION
os.environ["AWS_DEFAULT_REGION"] = REGION
sys.path.insert(0, str(REPO / "python"))

from gut_ibm_tools.aws_batch_export import _default_submit, export_array


def session() -> boto3.Session:
    return boto3.Session(profile_name=PROFILE, region_name=REGION)


def clients() -> tuple[Any, Any, Any]:
    s = session()
    return s.client("batch"), s.client("s3"), s.client("ecs")


def load_state() -> dict[str, Any]:
    if STATE_PATH.is_file():
        return json.loads(STATE_PATH.read_text())
    return {"created_at": time.time(), "events": []}


def save_state(state: dict[str, Any]) -> None:
    STATE_PATH.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n")


def event(state: dict[str, Any], name: str, **fields: Any) -> None:
    state.setdefault("events", []).append({"event": name, "time": time.time(), **fields})
    save_state(state)


def s3_parts(uri: str) -> tuple[str, str]:
    assert uri.startswith("s3://")
    bucket_key = uri[5:]
    bucket, key = bucket_key.split("/", 1)
    return bucket, key.rstrip("/")


def _submit_fast_checkpoint_scan(argv: list[str]) -> str:
    idx = argv.index("--container-overrides")
    overrides = json.loads(argv[idx + 1])
    env = overrides.setdefault("environment", [])
    if not any(e.get("name") == "CHECKPOINT_INTERVAL_SECONDS" for e in env):
        env.append({"name": "CHECKPOINT_INTERVAL_SECONDS", "value": "1"})
    argv[idx + 1] = json.dumps(overrides)
    return _default_submit(argv)


def submit(job_definition: str) -> None:
    state = load_state()
    if "control_parent" in state or "sigterm_parent" in state:
        raise SystemExit("submission already recorded; refusing duplicate submission")
    control = export_array(
        HERE / "batch_f0_2_control_r5.json",
        input_prefix=CONTROL_INPUT,
        output_prefix=CONTROL_OUTPUT,
        checkpoint_prefix=None,
        job_queue=QUEUE,
        job_definition=job_definition,
        omp_threads=1,
        dry_run=False,
        repo_root=REPO,
        submit=_submit_fast_checkpoint_scan,
    )
    sigterm = export_array(
        HERE / "batch_f0_2_sigterm_extended_horizon_r5.json",
        input_prefix=SIGTERM_INPUT,
        output_prefix=SIGTERM_OUTPUT,
        checkpoint_prefix=SIGTERM_CHECKPOINT,
        job_queue=QUEUE,
        job_definition=job_definition,
        omp_threads=1,
        dry_run=False,
        repo_root=REPO,
        submit=_submit_fast_checkpoint_scan,
    )
    canonical_dir = WORK / "canonical_inputs"
    canonical_dir.mkdir(parents=True, exist_ok=True)
    canonical_files = []
    for index, cfg in enumerate(sigterm.configs):
        canonical = json.loads(json.dumps(cfg))
        canonical["total_time"] = 21600.0
        path = canonical_dir / f"{index}.json"
        path.write_text(json.dumps(canonical, indent=2) + "\n")
        canonical_files.append(str(path))

    state.update(
        {
            "job_definition": job_definition,
            "control_parent": control.job_id,
            "sigterm_parent": sigterm.job_id,
            "control_children": [f"{control.job_id}:{i}" for i in range(control.array_size)],
            "sigterm_children": [f"{sigterm.job_id}:{i}" for i in range(sigterm.array_size)],
            "control_input_prefix": CONTROL_INPUT,
            "control_output_prefix": CONTROL_OUTPUT,
            "sigterm_input_prefix": SIGTERM_INPUT,
            "sigterm_output_prefix": SIGTERM_OUTPUT,
            "sigterm_checkpoint_prefix": SIGTERM_CHECKPOINT,
            "seeds": SEEDS,
            "canonical_input_files": canonical_files,
        }
    )
    event(state, "submitted", job_definition=job_definition)
    print(json.dumps({k: state[k] for k in ("control_parent", "sigterm_parent", "control_children", "sigterm_children")}, indent=2))


def checkpoint_steps(s3: Any, index: int) -> list[int]:
    bucket, prefix = s3_parts(SIGTERM_CHECKPOINT)
    prefix = f"{prefix}/{index}/"
    steps: list[int] = []
    paginator = s3.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []):
            name = obj["Key"].rsplit("/", 1)[-1]
            if name.startswith("step_") and name.endswith(".h5"):
                try:
                    steps.append(int(name[5:-3]))
                except ValueError:
                    pass
    return sorted(steps)


def object_exists(s3: Any, uri: str) -> bool:
    bucket, key = s3_parts(uri)
    try:
        s3.head_object(Bucket=bucket, Key=key)
        return True
    except ClientError:
        return False


def describe(batch: Any, job_ids: list[str]) -> dict[str, Any]:
    if not job_ids:
        return {}
    return {j["jobId"]: j for j in batch.describe_jobs(jobs=job_ids)["jobs"]}


def status() -> None:
    state = load_state()
    batch, s3, _ = clients()
    ids = state.get("control_children", []) + state.get("sigterm_children", [])
    jobs = describe(batch, ids)
    rows = []
    for idx, seed in enumerate(SEEDS):
        row: dict[str, Any] = {"index": idx, "seed": seed}
        for kind in ("control", "sigterm"):
            jid = state.get(f"{kind}_children", [None, None])[idx]
            job = jobs.get(jid, {})
            row[kind] = {
                "job_id": jid,
                "status": job.get("status"),
                "statusReason": job.get("statusReason"),
                "attempts": len(job.get("attempts", [])),
                "attempt_details": [
                    {
                        "exitCode": a.get("container", {}).get("exitCode"),
                        "reason": a.get("container", {}).get("reason"),
                        "startedAt": a.get("startedAt"),
                        "stoppedAt": a.get("stoppedAt"),
                        "taskArn": a.get("container", {}).get("taskArn"),
                    }
                    for a in job.get("attempts", [])
                ],
            }
        steps = checkpoint_steps(s3, idx)
        row["checkpoint_steps"] = steps
        row["max_checkpoint_step"] = max(steps) if steps else None
        rows.append(row)
    print(json.dumps({"rows": rows}, indent=2, sort_keys=True))


def latest_task(batch: Any, job_id: str) -> tuple[str, str]:
    job = batch.describe_jobs(jobs=[job_id])["jobs"][0]
    if job.get("status") != "RUNNING":
        raise RuntimeError(f"{job_id} is {job.get('status')}, not RUNNING")
    attempts = job.get("attempts", [])
    if not attempts:
        raise RuntimeError(f"{job_id} has no task attempt yet")
    task_arn = attempts[-1].get("container", {}).get("taskArn")
    log_stream = attempts[-1].get("container", {}).get("logStreamName", "")
    if not task_arn:
        raise RuntimeError(f"{job_id} has no taskArn")
    container = "default"
    parts = log_stream.split("/")
    if len(parts) >= 2 and parts[-2]:
        container = parts[-2]
    return task_arn, container


def ecs_exec(cluster: str, task: str, container: str, command: str) -> subprocess.CompletedProcess[str]:
    argv = [
        "aws",
        "ecs",
        "execute-command",
        "--region",
        REGION,
        "--cluster",
        cluster,
        "--task",
        task,
        "--container",
        container,
        "--interactive",
        "--command",
        command,
    ]
    env = dict(os.environ)
    env["AWS_PROFILE"] = PROFILE
    return subprocess.run(argv, check=False, text=True, capture_output=True, timeout=90, env=env)


def cluster_arn() -> str:
    batch, _, _ = clients()
    ce = batch.describe_compute_environments(computeEnvironments=["gutibm-cpu-spot-ce"])["computeEnvironments"][0]
    return ce["ecsClusterArn"]


def probe() -> None:
    state = load_state()
    batch, _, _ = clients()
    cluster = cluster_arn()
    results = []
    for idx, jid in enumerate(state["sigterm_children"]):
        task, container = latest_task(batch, jid)
        cp = ecs_exec(cluster, task, container, "/bin/bash -c 'echo f02-exec-ok'")
        results.append({"index": idx, "job_id": jid, "task": task, "container": container, "returncode": cp.returncode, "stdout": cp.stdout[-1000:], "stderr": cp.stderr[-1000:]})
    print(json.dumps({"cluster": cluster, "results": results}, indent=2))
    if all(r["returncode"] == 0 and "f02-exec-ok" in r["stdout"] for r in results):
        event(state, "ecs_exec_probe_passed", results=results)
    else:
        event(state, "ecs_exec_probe_failed", results=results)
        raise SystemExit(1)


def signal_ready() -> None:
    state = load_state()
    batch, s3, _ = clients()
    cluster = cluster_arn()
    signaled = state.setdefault("signaled_indices", [])
    results = []
    for idx, jid in enumerate(state["sigterm_children"]):
        if idx in signaled:
            results.append({"index": idx, "already_signaled": True})
            continue
        steps = checkpoint_steps(s3, idx)
        if not steps or max(steps) < 180:
            results.append({"index": idx, "ready": False, "max_checkpoint_step": max(steps) if steps else None})
            continue
        task, container = latest_task(batch, jid)
        cmd = (
            "/bin/bash -c 'for p in /proc/[0-9]*; do "
            "comm=$(cat \"$p/comm\" 2>/dev/null); [ \"$comm\" = mpirun ] || continue; "
            "c=$(tr \"\\0\" \" \" < \"$p/cmdline\" 2>/dev/null); "
            "case \"$c\" in *gut_ibm*) pid=${p#/proc/}; echo sigterm-mpirun-$pid; kill -TERM $pid; exit 0;; esac; done; "
            "echo mpirun-not-found >&2; exit 1'"
        )
        time.sleep(10)  # protocol mid-step delay after a >=180 closed checkpoint is durable
        cp = ecs_exec(cluster, task, container, cmd)
        row = {"index": idx, "job_id": jid, "task": task, "trigger_step": max(steps), "returncode": cp.returncode, "stdout": cp.stdout[-1000:], "stderr": cp.stderr[-1000:]}
        results.append(row)
        if cp.returncode == 0:
            signaled.append(idx)
            event(state, "sigterm_delivered", **row)
        else:
            event(state, "sigterm_failed", **row)
    print(json.dumps({"results": results, "signaled_indices": signaled}, indent=2))
    if len(signaled) != len(SEEDS):
        raise SystemExit(1)


def download_s3(s3: Any, uri: str, target: Path) -> bool:
    bucket, key = s3_parts(uri)
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        s3.download_file(bucket, key, str(target))
        return True
    except ClientError:
        return False


def gunzip(path_gz: Path, path_out: Path) -> None:
    with gzip.open(path_gz, "rb") as src, path_out.open("wb") as dst:
        while True:
            chunk = src.read(1024 * 1024)
            if not chunk:
                break
            dst.write(chunk)


def collect() -> None:
    load_state()
    _, s3, _ = clients()
    outroot = WORK / "h5"
    records = []
    for idx, seed in enumerate(SEEDS):
        row: dict[str, Any] = {"index": idx, "seed": seed}
        for kind, prefix in (("control", CONTROL_OUTPUT), ("resumed", SIGTERM_OUTPUT)):
            gz = outroot / f"{kind}_{seed}.h5.gz"
            h5 = outroot / f"{kind}_{seed}.h5"
            uri = f"{prefix}/{idx}/output.h5.gz"
            ok = download_s3(s3, uri, gz)
            row[f"{kind}_uri"] = uri
            row[f"{kind}_downloaded"] = ok
            if ok:
                gunzip(gz, h5)
                row[f"{kind}_h5"] = str(h5)
        phase_gz = outroot / f"phase1_{seed}.h5.gz"
        phase_h5 = outroot / f"phase1_{seed}.h5"
        phase_uri = f"{SIGTERM_OUTPUT}/{idx}/output.attempt_1.h5.gz"
        ok = download_s3(s3, phase_uri, phase_gz)
        row["phase1_uri"] = phase_uri
        row["phase1_downloaded"] = ok
        if ok:
            gunzip(phase_gz, phase_h5)
            row["phase1_h5"] = str(phase_h5)
        records.append(row)
    (WORK / "collected_outputs.json").write_text(json.dumps({"arms": records}, indent=2) + "\n")
    print(json.dumps({"arms": records}, indent=2))
    if not all(r.get("control_downloaded") and r.get("resumed_downloaded") and r.get("phase1_downloaded") for r in records):
        raise SystemExit(1)


def evaluate() -> None:
    sys.path.insert(0, str(REPO / "experiments"))
    from wave_f0.evaluators import evaluate_f0_2

    rows = json.loads((WORK / "collected_outputs.json").read_text())["arms"]
    pairs = [(r["seed"], r["control_h5"], r["resumed_h5"], r["phase1_h5"]) for r in rows]
    result = evaluate_f0_2(pairs)
    out = WORK / "f0_2_evaluation.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "passed": result["passed"],
        "pair_count": result["pair_count"],
        "failures": result["failures"],
        "pairs": [
            {
                "seed": p["seed"],
                "passed": p["passed"],
                "execution_mode": p["execution_mode"],
                "integer_diff_count": p["integer_diff_count"],
                "restart_truncation_rows": p["restart_truncation_rows"],
                "overall_max_rel_l2": p["overall_max_rel_l2"],
                "failure_count": len(p["failures"]),
            }
            for p in result["pairs"]
        ],
    }, indent=2))
    if not result["passed"]:
        raise SystemExit(1)


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    s = sub.add_parser("submit")
    s.add_argument("--job-definition", required=True)
    sub.add_parser("status")
    sub.add_parser("probe")
    sub.add_parser("signal-ready")
    sub.add_parser("collect")
    sub.add_parser("evaluate")
    args = parser.parse_args()
    if args.command == "submit":
        submit(args.job_definition)
    elif args.command == "status":
        status()
    elif args.command == "probe":
        probe()
    elif args.command == "signal-ready":
        signal_ready()
    elif args.command == "collect":
        collect()
    elif args.command == "evaluate":
        evaluate()


if __name__ == "__main__":
    main()
