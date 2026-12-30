#!/usr/bin/env python3
"""Collect and evaluate Wave F2 successor-physics verification Batch outputs.

Downloads per-arm artifacts for the 248-arm successor verification campaign
submitted by ``submit_successor_spot.py``, extracts metrics with the committed
harness evaluators (``run_successor_verification.py``), and emits the stage-gate
verification ledger consumed by the GO/NO-GO readout.

Artifact contracts:
  - Layer-1 demographic arms: immutable ``output.h5.gz`` entrypoint contract.
  - F2b/F2c arms: layer2 wrapper contract (``<stem>.layer2/attempt_N/`` plus
    ``<stem>.layer2_manifest.json``).
  - ``L4_f2c_dead_key_rejection``: the job is EXPECTED to fail with container exit
    code 2; evidence is the CloudWatch log stream naming all three retired/dead
    Layer-1 key families.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = Path(__file__).resolve().parent
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import amended_successor_verification as amended
import crypt_motility_diagnostic as cryptdiag
import postfix_motility_verification as postfix
import run_successor_verification as succ
import spd010_successor_verification as spd010
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)
from wave_f1.collect_cpu_spot import (
    describe_jobs,
    parse_s3_uri,
    s3_exists,
    sha256_file,
)

REGION = "us-east-1"
STATUS_ORDER = ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING", "SUCCEEDED", "FAILED")
L4_F2B_EXPECTED_SNAPSHOTS = 24  # hourly over the 24 h horizon


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", required=True, help="Successor CPU Spot launch record JSON")
    parser.add_argument("--batch-manifest", action="append", required=True,
                        help="Per-batch manifest JSON; repeat per batch in the launch record")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--ledger", required=True, help="Output verification ledger JSON")
    parser.add_argument("--status-only", action="store_true")
    parser.add_argument("--download-workers", type=int, default=8)
    return parser.parse_args(argv)


def clients() -> tuple[Any, Any, Any]:
    import boto3

    return (
        boto3.client("batch", region_name=REGION),
        boto3.client("s3", region_name=REGION),
        boto3.client("logs", region_name=REGION),
    )


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(Path(path)).read_text(encoding="utf-8"))


def s3_download(s3: Any, uri: str, dest: Path) -> dict[str, Any]:
    bucket, key = parse_s3_uri(uri)
    dest.parent.mkdir(parents=True, exist_ok=True)
    s3.download_file(bucket, key, str(dest))
    return {"path": str(dest), "sha256": sha256_file(dest), "size_bytes": dest.stat().st_size}


def download_output_h5(s3: Any, uri: str, h5_path: Path) -> dict[str, Any]:
    gz_path = h5_path.with_suffix(h5_path.suffix + ".gz")
    tmp_path = h5_path.with_suffix(h5_path.suffix + ".tmp")
    info = s3_download(s3, uri, gz_path)
    with gzip.open(gz_path, "rb") as src, tmp_path.open("wb") as dst:
        while chunk := src.read(1024 * 1024):
            dst.write(chunk)
    os.replace(tmp_path, h5_path)
    gz_path.unlink()
    info["h5_path"] = str(h5_path)
    info["h5_sha256"] = sha256_file(h5_path)
    return info


def fetch_cloudwatch_text(logs: Any, job: dict[str, Any], max_events: int = 200) -> dict[str, Any]:
    container = job.get("container", {})
    stream = container.get("logStreamName")
    if not stream:
        return {"available": False, "reason": "no logStreamName", "text": ""}
    log_group = "/aws/batch/job"
    try:
        events: list[dict[str, Any]] = []
        token = None
        while len(events) < max_events:
            kwargs: dict[str, Any] = {
                "logGroupName": log_group,
                "logStreamName": stream,
                "limit": min(100, max_events - len(events)),
                "startFromHead": True,
            }
            if token:
                kwargs["nextToken"] = token
            response = logs.get_log_events(**kwargs)
            events.extend(response.get("events", []))
            new_token = response.get("nextForwardToken")
            if not new_token or new_token == token or not response.get("events"):
                break
            token = new_token
        text = "\n".join(str(event.get("message", "")) for event in events)
        return {"available": True, "log_stream": stream, "events": len(events), "text": text}
    except Exception as exc:  # noqa: BLE001  # missing logs are evidence, reported not raised
        return {"available": False, "reason": f"{type(exc).__name__}: {exc}", "text": ""}


def job_exit_code(job: dict[str, Any]) -> int | None:
    container = job.get("container", {})
    if "exitCode" in container:
        return int(container["exitCode"])
    attempts = job.get("attempts", [])
    if attempts:
        last = attempts[-1].get("container", {})
        if "exitCode" in last:
            return int(last["exitCode"])
    return None


def wrapper_stem(output_prefix: str, index: int) -> str:
    return f"{output_prefix.rstrip('/')}/{index}/output"


def collect_f2b_arm(
    s3: Any,
    output_prefix: str,
    index: int,
    work: Path,
    *,
    status_only: bool,
    expected_snapshots: int = L4_F2B_EXPECTED_SNAPSHOTS,
    require_spd010_motility: bool = False,
) -> dict[str, Any]:
    """Download wrapper artifacts and evaluate the RFC Section 6.6 F2b gates."""
    stem = wrapper_stem(output_prefix, index)
    result: dict[str, Any] = {"artifacts": {}}
    failures: list[str] = []
    manifest_uri = f"{stem}.layer2_manifest.json"
    exists, _head = s3_exists(s3, manifest_uri)
    if not exists:
        failures.append("missing output.layer2_manifest.json (wrapper success marker)")
        result["failures"] = failures
        result["pass"] = False
        return result
    if status_only:
        result["failures"] = failures
        result["pass"] = not failures
        result["status_only"] = True
        return result

    manifest_download = s3_download(s3, manifest_uri, work / "layer2_manifest.json")
    try:
        layer2_manifest = json.loads((work / "layer2_manifest.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        failures.append(f"layer2_manifest.json unreadable: {exc}")
        result["failures"] = failures
        result["pass"] = False
        return result
    attempt_number = str(layer2_manifest.get("attempt", "")).strip()
    if not attempt_number.isdigit():
        failures.append(f"layer2_manifest attempt field missing/non-numeric: {attempt_number!r}")
        result["failures"] = failures
        result["pass"] = False
        return result
    attempt = f"{stem}.layer2/attempt_{int(attempt_number)}"
    result["graded_attempt"] = int(attempt_number)
    downloads = {"layer2_manifest": {**manifest_download, "present": True}}
    for label, uri in (
        ("attempt_manifest", f"{attempt}/attempt_manifest.json"),
        ("provenance", f"{attempt}/provenance.json"),
        ("execution_metadata", f"{attempt}/execution_metadata.json"),
        ("lean_snapshots", f"{attempt}/lean_snapshots.h5"),
    ):
        exists, _ = s3_exists(s3, uri)
        if not exists:
            # Artifact filenames inside the attempt dir follow the config-declared
            # basenames; lean/provenance names are resolved against the attempt
            # manifest below when absent here.
            downloads[label] = {"present": False, "uri": uri}
            continue
        suffix = ".h5" if uri.endswith(".h5") else ".json"
        dest = work / f"{label}{suffix}"
        downloads[label] = s3_download(s3, uri, dest)
        downloads[label]["present"] = True
    result["artifacts"] = downloads

    if not downloads.get("provenance", {}).get("present") or not downloads.get("attempt_manifest", {}).get("present"):
        # Resolve declared filenames from the attempt manifest when the defaults miss.
        attempt_manifest_path = downloads.get("attempt_manifest", {}).get("path")
        if attempt_manifest_path and Path(attempt_manifest_path).exists():
            attempt_manifest = json.loads(Path(attempt_manifest_path).read_text(encoding="utf-8"))
            for row in attempt_manifest.get("artifacts", []):
                key = str(row.get("config_key", ""))
                uri = str(row.get("uri", ""))
                if key.endswith("provenance_file") and not downloads.get("provenance", {}).get("present") and uri:
                    downloads["provenance"] = s3_download(s3, uri, work / "provenance.json")
                    downloads["provenance"]["present"] = True
                if key.endswith("lean_snapshot_file") and not downloads.get("lean_snapshots", {}).get("present") and uri:
                    downloads["lean_snapshots"] = s3_download(s3, uri, work / "lean_snapshots.h5")
                    downloads["lean_snapshots"]["present"] = True

    prov_path = downloads.get("provenance", {}).get("path")
    if not prov_path or not Path(prov_path).exists():
        failures.append("missing provenance.json in wrapper artifacts")
    else:
        prov = json.loads(Path(prov_path).read_text(encoding="utf-8"))
        result["termination_cause"] = prov.get("termination_cause")
        cause = str(prov.get("termination_cause", ""))
        if "horizon" not in cause:
            failures.append(f"termination_cause={cause!r} is not horizon_reached")
        patches = prov.get("audit_live_patches", [])
        if not patches:
            failures.append("no audit_live_patches in provenance")
        for patch in patches:
            adh = patch.get("mucosal_adhesion", {})
            slg = patch.get("space_limited_growth", {})
            name = patch.get("patch")
            if not adh.get("enabled"):
                failures.append(f"patch {name}: mucosal_adhesion not inherited")
            depth = float(adh.get("effective_binding_zone_depth_m", 0.0) or 0.0)
            if depth <= 0.0:
                failures.append(f"patch {name}: effective_binding_zone_depth_m missing/nonpositive")
            elif abs(depth - 30.0e-6) < 1e-9 or abs(depth - 100.0e-6) < 1e-9:
                pass
            else:
                failures.append(f"patch {name}: effective_binding_zone_depth_m={depth} not stratum-resolved (30/100 um)")
            if not slg.get("enabled") or slg.get("mode") != "projected_2d":
                failures.append(f"patch {name}: space_limited_growth not inherited as projected_2d")
            mot = patch.get("motility")
            if require_spd010_motility:
                if not isinstance(mot, dict):
                    failures.append(f"patch {name}: motility provenance missing")
                else:
                    swim = float(mot.get("swim_speed_m_per_s", 0.0) or 0.0)
                    if not mot.get("enabled") or not math.isclose(
                        swim, spd010.MOTILITY_SWIM_SPEED_M_PER_S, rel_tol=1e-9, abs_tol=0.0
                    ):
                        failures.append(f"patch {name}: SPD010 motility swim_speed not inherited")
                    if mot.get("surface_sensing_enabled") is not False:
                        failures.append(f"patch {name}: SPD010 surface sensing must remain false")
        cfu_ml = prov.get("segment_mean_cfu_ml")
        cfu_cm2 = prov.get("segment_cfu_cm2")
        if cfu_ml is None and cfu_cm2 is None:
            failures.append("provenance carries no segment survival fields (segment_mean_cfu_ml/segment_cfu_cm2)")
        else:
            result["segment_mean_cfu_ml"] = cfu_ml
            result["segment_cfu_cm2"] = cfu_cm2
            if (cfu_ml is not None and float(cfu_ml) <= 0) or (cfu_cm2 is not None and float(cfu_cm2) <= 0):
                failures.append("live-patch extinction (zero final segment density)")

    lean_path = downloads.get("lean_snapshots", {}).get("path")
    if not lean_path or not Path(lean_path).exists():
        failures.append("missing lean_snapshots.h5 in wrapper artifacts")
    else:
        try:
            with h5py.File(lean_path, "r") as handle:
                groups = sorted(handle["snapshots"].keys()) if "snapshots" in handle else []
            result["lean_snapshot_count"] = len(groups)
            if len(groups) < expected_snapshots:
                failures.append(f"lean snapshots incomplete: {len(groups)} < {expected_snapshots} hourly")
        except Exception as exc:  # noqa: BLE001
            failures.append(f"lean_snapshots.h5 unreadable: {exc}")

    result["failures"] = failures
    result["pass"] = not failures
    return result


def attribution_refusal_row(
    arm: dict[str, Any],
    *,
    batch_id: str,
    env_class: str,
    index: int,
    parent: str,
    manifest_hash: str,
    recorded_hash: str,
) -> dict[str, Any]:
    """Fail-closed row for a substituted/regenerated manifest arm.

    The row must count against the stage gates — dropping the arm would shrink
    the denominator and let a doctored manifest pass with fewer rows.
    """
    return {
        "arm_id": str(arm.get("arm_id")),
        "batch_id": batch_id,
        "env_class": env_class,
        "array_index": index,
        "stage": arm.get("stage"),
        "kind": arm.get("kind"),
        "metadata": arm.get("metadata", {}),
        "job_id": f"{parent}:{index}",
        "job_status": "ATTRIBUTION_REFUSED",
        "exit_code": None,
        "config_sha256": manifest_hash,
        "pass": False,
        "failures": [
            (f"config hash mismatch — manifest {manifest_hash} vs launch record "
             f"{recorded_hash} (substituted/regenerated manifest refuses attribution)")
        ],
    }

def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    batch, s3, logs = clients()
    launch = load_json(args.record)
    manifests: dict[str, dict[str, Any]] = {}
    for path in args.batch_manifest:
        manifest = load_json(path)
        manifests[str(manifest["batch_id"])] = manifest
    output_dir = prepare_output_directory(Path(args.output_dir))
    is_amended = any(
        manifest.get("schema") == amended.AMENDED_SCHEMA_VERSION
        for manifest in manifests.values()
    )
    is_postfix = any(
        manifest.get("schema") == postfix.POSTFIX_SCHEMA_VERSION
        for manifest in manifests.values()
    )
    is_cryptdiag = any(
        manifest.get("schema") == cryptdiag.SCHEMA_VERSION
        for manifest in manifests.values()
    )
    is_spd010 = any(
        manifest.get("schema") == spd010.SCHEMA_VERSION
        for manifest in manifests.values()
    )

    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    downloads_pending: list[tuple[dict[str, Any], str, Path]] = []

    for array_job in launch.get("array_jobs", []):
        batch_id = str(array_job["batch_id"])
        env_class = str(array_job["env_class"])
        parent = str(array_job.get("parent_job_id", ""))
        output_prefix = str(array_job["output_prefix"])
        arm_ids = [str(a) for a in array_job.get("arm_ids", [])]
        manifest = manifests.get(batch_id)
        if manifest is None:
            failures.append(f"missing batch manifest for {batch_id}")
            continue
        arms_by_id = {str(a["arm_id"]): a for a in manifest.get("arms", [])}
        recorded_cfg_hashes = {str(k): str(v) for k, v in (array_job.get("arm_config_sha256") or {}).items()}
        child_ids = [f"{parent}:{index}" for index in range(len(arm_ids))]
        jobs = describe_jobs(batch, child_ids) if parent else {}
        status_counts: dict[str, int] = {}

        for index, arm_id in enumerate(arm_ids):
            arm = arms_by_id.get(arm_id)
            if arm is None:
                failures.append(f"{batch_id}/{index}: arm_id {arm_id} absent from batch manifest")
                continue
            recorded_hash = recorded_cfg_hashes.get(arm_id)
            manifest_hash = arm.get("config_sha256")
            if recorded_hash and manifest_hash and recorded_hash != str(manifest_hash):
                rows.append(attribution_refusal_row(
                    arm, batch_id=batch_id, env_class=env_class, index=index, parent=parent,
                    manifest_hash=str(manifest_hash), recorded_hash=recorded_hash,
                ))
                failures.append(f"{batch_id}/{index}: config hash mismatch — arm graded as failure")
                continue
            child_id = f"{parent}:{index}"
            job = jobs.get(child_id, {"jobId": child_id, "status": "MISSING"})
            status = str(job.get("status"))
            status_counts[status] = status_counts.get(status, 0) + 1
            row: dict[str, Any] = {
                "arm_id": arm_id,
                "batch_id": batch_id,
                "env_class": env_class,
                "array_index": index,
                "stage": arm.get("stage"),
                "kind": arm.get("kind"),
                "metadata": arm.get("metadata", {}),
                "job_id": child_id,
                "job_status": status,
                "exit_code": job_exit_code(job),
                "config_sha256": arm.get("config_sha256"),
            }
            kind = str(arm.get("kind"))
            if kind == "layer1":
                output_uri = f"{output_prefix.rstrip('/')}/{index}/output.h5.gz"
                exists, head = s3_exists(s3, output_uri)
                row["output_uri"] = output_uri
                row["output_present"] = exists
                row["output_head"] = head
                if status != "SUCCEEDED":
                    row["gate"] = {"pass": False, "failure_reasons": [f"batch_status_{status.lower()}"]}
                    row["pass"] = False
                elif not exists:
                    row["gate"] = {"pass": False, "failure_reasons": ["missing_output_h5"]}
                    row["pass"] = False
                elif args.status_only:
                    row["gate"] = {"pass": None, "failure_reasons": ["status_only_not_evaluated"]}
                    row["pass"] = None
                else:
                    h5_path = output_dir / "h5" / batch_id.lower() / f"{index:03d}_{arm_id}.h5"
                    downloads_pending.append((row, output_uri, h5_path))
            elif kind == "f2b":
                if status != "SUCCEEDED":
                    row["pass"] = False
                    row["failures"] = [f"batch_status_{status.lower()}"]
                else:
                    work = output_dir / "f2b" / f"{index:03d}_{arm_id}"
                    expected_snapshots = int((arm.get("metadata") or {}).get("simulation_horizon_h") or L4_F2B_EXPECTED_SNAPSHOTS)
                    row.update(collect_f2b_arm(
                        s3, output_prefix, index, work,
                        status_only=args.status_only,
                        expected_snapshots=expected_snapshots,
                        require_spd010_motility=is_spd010,
                    ))
            elif kind == "f2c_smoke":
                stem = wrapper_stem(output_prefix, index)
                manifest_uri = f"{stem}.layer2_manifest.json"
                exists, _ = s3_exists(s3, manifest_uri)
                row["wrapper_success_manifest"] = exists
                row["pass"] = bool(status == "SUCCEEDED" and exists)
                if not row["pass"]:
                    row["failures"] = [f"batch_status_{status.lower()}" if status != "SUCCEEDED" else "missing_layer2_manifest"]
            elif kind == "f2c_dead_key_rejection":
                exit_code = row["exit_code"]
                tokens = list(arm.get("metadata", {}).get("required_stderr_tokens", []))
                log_info = fetch_cloudwatch_text(logs, job)
                row["cloudwatch"] = {k: v for k, v in log_info.items() if k != "text"}
                found = {tok: (tok in log_info.get("text", "")) for tok in tokens}
                row["stderr_token_evidence"] = found
                expect_rc = int(arm.get("metadata", {}).get("expect_returncode", 2))
                row["pass"] = bool(
                    exit_code == expect_rc and tokens and all(found.values())
                )
                if not row["pass"]:
                    row["failures"] = [
                        part
                        for part in (
                            None if exit_code == expect_rc else f"exit_code={exit_code} expected {expect_rc}",
                            None if all(found.values()) else f"missing tokens {[t for t, ok in found.items() if not ok]}",
                            None if log_info.get("available") else "cloudwatch log unavailable",
                        )
                        if part
                    ]
            rows.append(row)
        array_job["status_counts"] = status_counts

    # Parallel download + evaluate of Layer-1 outputs.
    def download_and_evaluate(item: tuple[dict[str, Any], str, Path]) -> None:
        row, uri, h5_path = item
        try:
            info = download_output_h5(s3, uri, h5_path)
        except Exception as exc:  # noqa: BLE001
            row["gate"] = {"pass": False, "failure_reasons": [f"download_error:{type(exc).__name__}"]}
            row["pass"] = False
            return
        row["download"] = info
        try:
            if is_spd010:
                metadata = row.get("metadata") or {}
                metrics = spd010.extract_spd010_hdf5_metrics(
                    h5_path,
                    evaluation_horizon_h=float(metadata.get("evaluation_horizon_h") or spd010.SCAN_EVALUATION_HORIZON_H),
                    simulation_horizon_h=float(metadata.get("simulation_horizon_h") or spd010.SCAN_SIMULATION_HORIZON_H),
                    include_scan_windows=(row.get("stage") == "L1"),
                )
                row["metrics"] = metrics
                require_oxygen = bool(
                    metadata.get("regime") != "anoxic" or metrics.get("oxygen_species_present")
                )
                row["gate"] = spd010.evaluate_spd010_layer1_arm(
                    metrics,
                    require_oxygen=require_oxygen,
                )
            elif is_cryptdiag:
                metadata = row.get("metadata") or {}
                metrics = cryptdiag.extract_diagnostic_hdf5_metrics(
                    h5_path,
                    evaluation_horizon_h=float(metadata.get("evaluation_horizon_h") or cryptdiag.EVALUATION_HORIZON_H),
                    simulation_horizon_h=float(metadata.get("simulation_horizon_h") or cryptdiag.SIMULATION_HORIZON_H),
                    include_scan_windows=(row.get("stage") == "diagnostic"),
                )
                row["metrics"] = metrics
                require_oxygen = bool(
                    metadata.get("regime") != "anoxic" or metrics.get("oxygen_species_present")
                )
                row["gate"] = cryptdiag.evaluate_diagnostic_layer1_arm(
                    metrics,
                    require_oxygen=require_oxygen,
                )
            elif is_postfix:
                metadata = row.get("metadata") or {}
                metrics = postfix.extract_postfix_hdf5_metrics(
                    h5_path,
                    evaluation_horizon_h=float(metadata.get("evaluation_horizon_h") or amended.EVALUATION_HORIZON_H),
                    simulation_horizon_h=float(metadata.get("simulation_horizon_h") or amended.SIMULATION_HORIZON_H),
                    include_scan_windows=(row.get("stage") == "L1"),
                )
                tier = str(metadata.get("evaluation_tier", "fixed_seed"))
                row["metrics"] = metrics
                require_oxygen = bool(
                    metadata.get("regime") != "anoxic" or metrics.get("oxygen_species_present")
                )
                row["gate"] = amended.evaluate_amended_layer1_arm(
                    metrics,
                    include_slope=(tier == "fixed_seed"),
                    require_oxygen=require_oxygen,
                )
            elif is_amended:
                metrics = amended.extract_amended_hdf5_metrics(h5_path)
                tier = str((row.get("metadata") or {}).get("evaluation_tier", "fixed_seed"))
                row["metrics"] = metrics
                metadata = row.get("metadata") or {}
                require_oxygen = bool(
                    metadata.get("regime") != "anoxic" or metrics.get("oxygen_species_present")
                )
                row["gate"] = amended.evaluate_amended_layer1_arm(
                    metrics,
                    include_slope=(tier == "fixed_seed"),
                    require_oxygen=require_oxygen,
                )
            else:
                metrics = succ.extract_successor_hdf5_metrics(h5_path)
                row["metrics"] = metrics
                row["gate"] = succ.evaluate_layer1_arm(metrics)
            row["pass"] = row["gate"]["pass"]
        except Exception as exc:  # noqa: BLE001
            row["gate"] = {"pass": False, "failure_reasons": [f"metrics_error:{type(exc).__name__}:{exc}"]}
            row["pass"] = False

    if downloads_pending:
        with ThreadPoolExecutor(max_workers=int(args.download_workers)) as pool:
            list(pool.map(download_and_evaluate, downloads_pending))

    for row in rows:
        if row.get("pass") is False:
            failures.append(f"{row['batch_id']}/{row['array_index']} {row['arm_id']}: {row.get('failures') or row.get('gate', {}).get('failure_reasons')}")

    # Stage-gate evaluation via the committed harness evaluators.  Status-only
    # collections (including operational canaries and incomplete parent arrays)
    # must not invent partial-campaign gate verdicts.
    stage_eval: dict[str, Any] = {}
    if args.status_only:
        pass
    elif is_spd010:
        if any(r.get("stage") == "canary" for r in rows):
            stage_eval["canary"] = spd010.evaluate_canary(rows)
        elif any(r.get("stage") == "L2" for r in rows):
            stage_eval = spd010.evaluate_confirmation_campaign(rows)["stages"]
        else:
            stage_eval = spd010.evaluate_scan_campaign(rows)["stages"]
    elif is_cryptdiag:
        if any(r.get("stage") == "canary" for r in rows):
            stage_eval["canary"] = cryptdiag.evaluate_canary(rows)
        else:
            stage_eval["diagnostic"] = cryptdiag.evaluate_diagnostic_campaign(rows)
    elif is_postfix:
        if any(r.get("stage") == "canary" for r in rows):
            stage_eval["canary"] = postfix.evaluate_canary(rows)
        elif any(r.get("stage") == "L2" for r in rows):
            stage_eval = postfix.evaluate_confirmation_campaign(rows)["stages"]
        else:
            stage_eval = postfix.evaluate_scan_campaign(rows)["stages"]
    elif is_amended:
        stage_eval = amended.evaluate_amended_campaign(rows)["stages"]
    else:
        l1_rows = [r for r in rows if r.get("stage") == "L1" and r.get("pass") is not None]
        if l1_rows:
            stage_eval["L1"] = succ._evaluate_l1_stage(l1_rows)  # committed harness evaluator
        l2_rows = [r for r in rows if r.get("stage") == "L2"]
        if l2_rows:
            stage_eval["L2"] = succ._evaluate_l2_stage(l2_rows)
        l2a_rows = [r for r in rows if r.get("stage") == "L2a"]
        if l2a_rows:
            stage_eval["L2a"] = {"arms": len(l2a_rows), "passing": sum(1 for r in l2a_rows if r.get("pass") is True)}
        l3_rows = [r for r in rows if r.get("stage") == "L3"]
        if l3_rows:
            stage_eval["L3"] = succ._evaluate_l3_stage(l3_rows)
        l4_rows = [r for r in rows if r.get("stage") == "L4"]
        if l4_rows:
            stage_eval["L4"] = {
                "arms": len(l4_rows),
                "passing": sum(1 for r in l4_rows if r.get("pass") is True),
                "pass": all(r.get("pass") is True for r in l4_rows),
            }

    postfix_overall = None
    cryptdiag_overall = None
    amended_overall = None
    spd010_overall = None
    if is_spd010 and not args.status_only:
        spd010_overall = (
            {"overall_pass": spd010.evaluate_canary(rows)["pass"], "stages": {"canary": spd010.evaluate_canary(rows)}}
            if any(r.get("stage") == "canary" for r in rows)
            else (
                spd010.evaluate_confirmation_campaign(rows)
                if any(r.get("stage") == "L2" for r in rows)
                else spd010.evaluate_scan_campaign(rows)
            )
        )
        if not spd010_overall["overall_pass"]:
            failures.append("SPD010_SURF0 campaign stage/overall gate failure")
    elif is_cryptdiag and not args.status_only:
        cryptdiag_overall = (
            {"overall_pass": cryptdiag.evaluate_canary(rows)["pass"], "stages": {"canary": cryptdiag.evaluate_canary(rows)}}
            if any(r.get("stage") == "canary" for r in rows)
            else cryptdiag.evaluate_diagnostic_campaign(rows)
        )
        if not cryptdiag_overall["overall_pass"]:
            failures.append("crypt motility diagnostic gate failure")
    elif is_postfix and not args.status_only:
        postfix_overall = (
            {"overall_pass": postfix.evaluate_canary(rows)["pass"], "stages": {"canary": postfix.evaluate_canary(rows)}}
            if any(r.get("stage") == "canary" for r in rows)
            else (
                postfix.evaluate_confirmation_campaign(rows)
                if any(r.get("stage") == "L2" for r in rows)
                else postfix.evaluate_scan_campaign(rows)
            )
        )
        if not postfix_overall["overall_pass"]:
            failures.append("post-fix campaign stage/overall gate failure")
    elif is_amended and not args.status_only:
        amended_overall = amended.evaluate_amended_campaign(rows)
        if not amended_overall["overall_pass"]:
            failures.append("amended campaign stage/overall gate failure")

    ledger = {
        "schema": (
            spd010.COLLECTION_SCHEMA_VERSION
            if is_spd010
            else cryptdiag.COLLECTION_SCHEMA_VERSION
            if is_cryptdiag
            else postfix.POSTFIX_COLLECTION_SCHEMA_VERSION
            if is_postfix
            else amended.AMENDED_COLLECTION_SCHEMA_VERSION if is_amended else "wave_f2_successor_collection_v1"
        ),
        "launch_record": str(args.record),
        "execution_sha": launch.get("execution_sha"),
        "candidate_image": launch.get("candidate_image"),
        "collected_utc": __import__("time").strftime("%Y-%m-%dT%H:%M:%SZ", __import__("time").gmtime()),
        "status_only": bool(args.status_only),
        "total_rows": len(rows),
        "passing_rows": sum(1 for r in rows if r.get("pass") is True),
        "failed_rows": sum(1 for r in rows if r.get("pass") is False),
        "stage_evaluation": stage_eval,
        "overall_pass": (
            spd010_overall["overall_pass"] if spd010_overall is not None
            else cryptdiag_overall["overall_pass"] if cryptdiag_overall is not None
            else postfix_overall["overall_pass"] if postfix_overall is not None
            else amended_overall["overall_pass"] if amended_overall is not None else None
        ),
        "failures": failures,
        "array_jobs": [
            {k: v for k, v in aj.items() if k in ("batch_id", "env_class", "parent_job_id", "status_counts", "array_size")}
            for aj in launch.get("array_jobs", [])
        ],
        "rows": rows,
    }
    write_text_file(Path(args.ledger), json.dumps(ledger, indent=2, sort_keys=True) + "\n", allow_external=True)
    print(json.dumps({
        "rows": len(rows),
        "passing": ledger["passing_rows"],
        "failed": ledger["failed_rows"],
        "failures": len(failures),
        "ledger": str(args.ledger),
    }, indent=2, sort_keys=True))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
