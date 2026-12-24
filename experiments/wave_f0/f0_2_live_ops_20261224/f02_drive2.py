#!/usr/bin/env python3
"""Independent per-child controller for live F0-2 forced-SIGTERM Batch attempts."""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import f02_ops

DRIVE_LOG = f02_ops.WORK / "f02_drive2_events.jsonl"
SIGNAL_CMD = (
    "/bin/bash -c 'for p in /proc/[0-9]*; do "
    "comm=$(cat \"$p/comm\" 2>/dev/null); [ \"$comm\" = mpirun ] || continue; "
    "c=$(tr \"\\0\" \" \" < \"$p/cmdline\" 2>/dev/null); "
    "case \"$c\" in *gut_ibm*) "
    "pid=${p#/proc/}; echo sigterm-mpirun-$pid; kill -TERM $pid; exit 0;; esac; done; "
    "echo mpirun-not-found >&2; exit 1'"
)

PROBE_CMD = "/bin/bash -c 'echo f02-exec-ok'"


def log(event: str, **fields: Any) -> None:
    row = {"time": time.time(), "event": event, **fields}
    with DRIVE_LOG.open("a") as fh:
        fh.write(json.dumps(row, sort_keys=True) + "\n")
    print(json.dumps(row, sort_keys=True), flush=True)


def chunks(items: list[str], size: int) -> list[list[str]]:
    return [items[i:i + size] for i in range(0, len(items), size)]


def list_cluster_tasks(ecs: Any, cluster: str) -> list[str]:
    arns: list[str] = []
    paginator = ecs.get_paginator("list_tasks")
    for page in paginator.paginate(cluster=cluster, desiredStatus="RUNNING"):
        arns.extend(page.get("taskArns", []))
    return arns


def describe_task_map(ecs: Any, cluster: str, wanted_job_ids: set[str]) -> dict[str, dict[str, Any]]:
    try:
        arns = list_cluster_tasks(ecs, cluster)
    except Exception as exc:  # noqa: BLE001  # controller must keep polling transient AWS errors
        log("list_tasks_failed", error=type(exc).__name__, detail=str(exc)[:500])
        return {}
    found: dict[str, dict[str, Any]] = {}
    for group in chunks(arns, 100):
        if not group:
            continue
        try:
            response = ecs.describe_tasks(cluster=cluster, tasks=group)
        except Exception as exc:  # noqa: BLE001  # controller must keep polling transient AWS errors
            log("describe_tasks_failed", error=type(exc).__name__, detail=str(exc)[:500])
            continue
        for task in response.get("tasks", []):
            job_id = None
            for override in task.get("overrides", {}).get("containerOverrides", []):
                for env in override.get("environment", []):
                    if env.get("name") == "AWS_BATCH_JOB_ID":
                        job_id = env.get("value")
                        break
            if job_id in wanted_job_ids:
                found[str(job_id)] = task
    return found


def batch_task_map(batch: Any, wanted_job_ids: set[str]) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    try:
        response = batch.describe_jobs(jobs=sorted(wanted_job_ids))
    except Exception as exc:  # noqa: BLE001  # controller must keep polling transient AWS errors
        log("describe_jobs_failed", error=type(exc).__name__, detail=str(exc)[:500])
        return out
    for job in response.get("jobs", []):
        attempts = job.get("attempts", [])
        if not attempts:
            continue
        cont = attempts[-1].get("container", {})
        task = cont.get("taskArn")
        stream = cont.get("logStreamName", "")
        if task:
            parts = stream.split("/")
            container = parts[-2] if len(parts) >= 2 and parts[-2] else "default"
            out[job["jobId"]] = {"taskArn": task, "container": container}
    return out


def restore_canonical_input(s3: Any, state: dict[str, Any], index: int) -> None:
    files = state.get("canonical_input_files") or []
    if index < 0 or index >= len(files):
        raise RuntimeError(f"missing canonical input file for index {index}")
    canonical_path = f02_ops.WORK / "canonical_inputs" / f"{index}.json"
    if Path(str(files[index])) != canonical_path:
        raise RuntimeError(f"canonical input path mismatch for index {index}")
    uri = f"{f02_ops.SIGTERM_INPUT}/{index}/input.json"
    bucket, key = f02_ops.s3_parts(uri)
    body = canonical_path.read_bytes()
    s3.put_object(Bucket=bucket, Key=key, Body=body)
    log("canonical_input_restored", index=index, uri=uri, bytes=len(body))


def exec_async(cluster: str, task: str, container: str, command: str, label: str, index: int) -> subprocess.Popen[str]:
    argv = [
        "aws", "ecs", "execute-command",
        "--region", f02_ops.REGION,
        "--cluster", cluster,
        "--task", task,
        "--container", container,
        "--interactive",
        "--command", command,
    ]
    proc = subprocess.Popen(
        argv,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    log("exec_started", label=label, index=index, task=task)
    return proc


def finish_exec(proc: subprocess.Popen[str], label: str, index: int, timeout: float = 30.0) -> dict[str, Any]:
    try:
        out, err = proc.communicate(timeout=timeout)
        row = {"returncode": proc.returncode, "stdout": out[-1500:], "stderr": err[-1500:], "timeout": False}
    except subprocess.TimeoutExpired:
        proc.kill()
        out, err = proc.communicate()
        row = {"returncode": -999, "stdout": out[-1500:], "stderr": err[-1500:], "timeout": True}
    log("exec_finished", label=label, index=index, **row)
    return row


def task_container(task: dict[str, Any]) -> str:
    containers = task.get("containers", [])
    if containers:
        return str(containers[0].get("name") or "default")
    return "default"


def exec_agent_status(task: dict[str, Any]) -> str | None:
    for cont in task.get("containers", []):
        for agent in cont.get("managedAgents", []):
            if agent.get("name") == "ExecuteCommandAgent":
                return agent.get("lastStatus")
    return None


def child_statuses(batch: Any, job_ids: list[str]) -> dict[str, dict[str, Any]]:
    try:
        return {j["jobId"]: j for j in batch.describe_jobs(jobs=job_ids)["jobs"]}
    except Exception as exc:  # noqa: BLE001  # controller must keep polling transient AWS errors
        log("status_describe_failed", error=type(exc).__name__, detail=str(exc)[:500])
        return {}


def main() -> None:
    state = f02_ops.load_state()
    batch, s3, ecs = f02_ops.clients()
    cluster = f02_ops.cluster_arn()
    sigterm_ids = list(state["sigterm_children"])
    wanted = set(sigterm_ids)
    tracking = {
        idx: {
            "job_id": jid,
            "task": None,
            "container": "default",
            "probe_proc": None,
            "probe_result": None,
            "signal_proc": None,
            "signal_result": None,
            "trigger_step": None,
            "missed": False,
        }
        for idx, jid in enumerate(sigterm_ids)
    }

    deadline = time.time() + 1200
    next_discovery = 0.0
    ecs_tasks: dict[str, dict[str, Any]] = {}
    log("controller_started", cluster=cluster, sigterm_children=sigterm_ids)

    while time.time() < deadline:
        now = time.time()
        if now >= next_discovery:
            ecs_tasks = describe_task_map(ecs, cluster, wanted)
            batch_map = batch_task_map(batch, wanted)
            for idx, row in tracking.items():
                jid = row["job_id"]
                if row["task"] is None:
                    if jid in ecs_tasks:
                        task = ecs_tasks[jid]
                        row["task"] = task["taskArn"]
                        row["container"] = task_container(task)
                        row["ecs_task"] = task
                        log("task_discovered_ecs", index=idx, job_id=jid, task=row["task"], lastStatus=task.get("lastStatus"), execAgent=exec_agent_status(task))
                    elif jid in batch_map:
                        row["task"] = batch_map[jid]["taskArn"]
                        row["container"] = batch_map[jid]["container"]
                        log("task_discovered_batch", index=idx, job_id=jid, task=row["task"])
            next_discovery = now + 1.0

        jobs = child_statuses(batch, sigterm_ids)
        for idx, row in tracking.items():
            jid = row["job_id"]
            if row["signal_proc"] is not None or row["missed"]:
                continue
            job = jobs.get(jid, {})
            status = job.get("status")
            if status in {"SUCCEEDED", "FAILED"}:
                row["missed"] = True
                log("child_exited_before_sigterm", index=idx, job_id=jid, status=status)
                continue

            task_doc = ecs_tasks.get(jid)
            if row["task"] and task_doc is not None:
                agent = exec_agent_status(task_doc)
                if agent == "RUNNING" and row["probe_proc"] is None and row["probe_result"] is None:
                    row["probe_proc"] = exec_async(cluster, row["task"], row["container"], PROBE_CMD, "probe", idx)

            if row["probe_proc"] is not None and row["probe_result"] is None and row["probe_proc"].poll() is not None:
                row["probe_result"] = finish_exec(row["probe_proc"], "probe", idx, timeout=1)

            steps = f02_ops.checkpoint_steps(s3, idx)
            maxstep = max(steps) if steps else None
            if maxstep is not None and maxstep >= 180 and row["task"] is not None:
                row["trigger_step"] = maxstep
                row["signal_proc"] = exec_async(cluster, row["task"], row["container"], SIGNAL_CMD, "sigterm", idx)
                log("sigterm_triggered", index=idx, job_id=jid, trigger_step=maxstep, task=row["task"])

        # Reap completed signal commands promptly.
        for idx, row in tracking.items():
            if row["signal_proc"] is not None and row["signal_result"] is None and row["signal_proc"].poll() is not None:
                row["signal_result"] = finish_exec(row["signal_proc"], "sigterm", idx, timeout=1)
                row["signal_result"]["trigger_step"] = row["trigger_step"]
                row["signal_result"]["job_id"] = row["job_id"]
                if row["signal_result"].get("returncode") == 0 and not row.get("canonical_restored"):
                    restore_canonical_input(s3, state, idx)
                    row["canonical_restored"] = True

        if all((r["signal_proc"] is not None or r["missed"]) for r in tracking.values()) and all(
            r["signal_result"] is not None or r["missed"] for r in tracking.values()
        ):
            break
        time.sleep(0.25)

    # Finish any still-open exec commands.
    for idx, row in tracking.items():
        if row["probe_proc"] is not None and row["probe_result"] is None:
            row["probe_result"] = finish_exec(row["probe_proc"], "probe", idx)
        if row["signal_proc"] is not None and row["signal_result"] is None:
            row["signal_result"] = finish_exec(row["signal_proc"], "sigterm", idx)
            row["signal_result"]["trigger_step"] = row["trigger_step"]
            row["signal_result"]["job_id"] = row["job_id"]
            if row["signal_result"].get("returncode") == 0 and not row.get("canonical_restored"):
                restore_canonical_input(s3, state, idx)
                row["canonical_restored"] = True

    delivery = {
        str(idx): {
            "job_id": row["job_id"],
            "task": row["task"],
            "trigger_step": row["trigger_step"],
            "missed": row["missed"],
            "probe": row["probe_result"],
            "sigterm": row["signal_result"],
            "canonical_restored": bool(row.get("canonical_restored")),
        }
        for idx, row in tracking.items()
    }
    state["sigterm_delivery"] = delivery
    f02_ops.event(state, "sigterm_delivery_finished", results=delivery)

    bad = {
        idx: row
        for idx, row in delivery.items()
        if row["missed"] or not row["sigterm"] or row["sigterm"].get("returncode") != 0
    }
    if bad:
        log("sigterm_delivery_incomplete", bad=bad)
        raise RuntimeError(f"SIGTERM delivery incomplete: {bad}")

    # Watch Batch through retry and completion. Do not terminate anything here.
    all_ids = state["control_children"] + sigterm_ids
    final: dict[str, dict[str, Any]] = {}
    final_deadline = time.time() + 3600
    while time.time() < final_deadline:
        final = child_statuses(batch, all_ids)
        complete = True
        for jid in sigterm_ids:
            job = final.get(jid, {})
            if job.get("status") not in {"SUCCEEDED", "FAILED"} or len(job.get("attempts", [])) < 2:
                complete = False
        for jid in state["control_children"]:
            if final.get(jid, {}).get("status") not in {"SUCCEEDED", "FAILED"}:
                complete = False
        if complete:
            break
        time.sleep(10)

    summary = {
        jid: {
            "status": job.get("status"),
            "attempt_count": len(job.get("attempts", [])),
            "attempts": [
                {
                    "exitCode": a.get("container", {}).get("exitCode"),
                    "reason": a.get("container", {}).get("reason"),
                    "startedAt": a.get("startedAt"),
                    "stoppedAt": a.get("stoppedAt"),
                }
                for a in job.get("attempts", [])
            ],
            "statusReason": job.get("statusReason"),
        }
        for jid, job in final.items()
    }
    f02_ops.event(state, "batch_final_observed", jobs=summary)
    print(json.dumps(summary, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
