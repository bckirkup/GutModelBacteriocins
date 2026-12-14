#!/usr/bin/env python3
"""Collect and analyze the B4 Layer-2 CPU Batch artifact bundle fail-closed.

Layer-2 live-audit runs do not produce a Simulation ``output.h5`` and cannot
checkpoint their embedded live patches. The authoritative outputs are therefore
the Layer-2 timeseries/provenance/lineage artifacts uploaded by the CPU wrapper.
This analyzer verifies every artifact hash, requires all 40 Batch jobs to have
SUCCEEDED, applies the PR #531 truncation checks to the authoritative series,
and emits only lightweight committed summaries.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import math
import re
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments/prophage_biocontainment"))

import submit_canary
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

_LAYER2_ANALYZE_SPEC = importlib.util.spec_from_file_location("layer2_48h_analyze", ROOT / "analyze.py")
if _LAYER2_ANALYZE_SPEC is None or _LAYER2_ANALYZE_SPEC.loader is None:
    raise ImportError(f"cannot load Layer-2 analyzer from {ROOT / 'analyze.py'}")
layer2_analyze = importlib.util.module_from_spec(_LAYER2_ANALYZE_SPEC)
_LAYER2_ANALYZE_SPEC.loader.exec_module(layer2_analyze)
_read_cell_metrics = layer2_analyze._read_cell_metrics
analyze_sweep_directory = layer2_analyze.analyze_sweep_directory

HORIZON_S = 172800.0
EXPECTED_CELLS = 40
REQUIRED_ARTIFACTS = ("layer2_timeseries.csv", "layer2_provenance.json", "layer2_lineage.csv")
SAFE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
SUMMARY_CSV = "B4_LAYER2_CELL_SUMMARY.csv"
ANALYSIS_JSON = "B4_LAYER2_ANALYSIS.json"
RESULTS_MD = "B4_LAYER2_RESULTS.md"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aws-record", type=Path, default=ROOT / "B4_CPU_SPOT_AWS_RECORD.json")
    parser.add_argument("--manifest", type=Path, default=ROOT / "out" / "manifest.full.json")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    parser.add_argument("--allow-incomplete", action="store_true", help="diagnose partial/failed artifacts without passing gates")
    return parser.parse_args(argv)


def aws_clients() -> tuple[Any, Any]:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("analyze_batch requires boto3; install the python aws extra") from exc
    return boto3.client("batch"), boto3.client("s3")


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    if not prefix.startswith("s3://") or ".." in prefix:
        raise ValueError(f"unsafe S3 prefix: {prefix}")
    without_scheme = prefix.removeprefix("s3://")
    bucket, _separator, key = without_scheme.partition("/")
    return bucket, key.rstrip("/")


def download_gzip_json(s3: Any, prefix: str, tag: str, artifact: str) -> dict[str, Any]:
    payload = download_gzip_bytes(s3, prefix, tag, artifact)
    return json.loads(payload.decode("utf-8"))


def download_gzip_bytes(s3: Any, prefix: str, tag: str, artifact: str) -> bytes:
    bucket, base = parse_s3_prefix(prefix)
    key = f"{base}/{tag}/{artifact}.gz"
    buffer = io.BytesIO()
    s3.download_fileobj(bucket, key, buffer)
    return gzip.decompress(buffer.getvalue())


def sha256_hex(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def batch_job_statuses(batch: Any, job_ids: list[str]) -> dict[str, dict[str, Any]]:
    jobs = submit_canary.describe_jobs_in_batches(batch, job_ids)
    return {str(job["jobId"]): job for job in jobs}


def verify_batch_jobs(batch: Any, record: dict[str, Any]) -> dict[str, dict[str, Any]]:
    jobs = record.get("jobs", [])
    job_ids = [str(job.get("job_id") or "") for job in jobs]
    if len(jobs) != EXPECTED_CELLS or any(not job_id for job_id in job_ids):
        raise ValueError(f"AWS record must contain {EXPECTED_CELLS} submitted job IDs")
    statuses = batch_job_statuses(batch, job_ids)
    missing = [job_id for job_id in job_ids if job_id not in statuses]
    if missing:
        raise ValueError(f"Batch jobs missing from describe-jobs: {missing}")
    return statuses


def verify_status_artifacts(status: dict[str, Any], payloads: dict[str, bytes], tag: str) -> list[str]:
    failures = []
    artifacts = status.get("artifacts", {})
    for name in REQUIRED_ARTIFACTS:
        if name not in payloads:
            failures.append(f"{tag}:{name}:missing_download")
            continue
        expected = artifacts.get(name, {})
        actual_hash = sha256_hex(payloads[name])
        if expected.get("sha256") != actual_hash:
            failures.append(f"{tag}:{name}:sha256_mismatch")
        if int(expected.get("bytes", -1)) != len(payloads[name]):
            failures.append(f"{tag}:{name}:byte_count_mismatch")
    return failures


def status_failures(status: dict[str, Any], tag: str) -> list[str]:
    failures = []
    if int(status.get("exit_code", 1)) != 0:
        failures.append(f"{tag}:nonzero_exit")
    if status.get("termination_cause") != "horizon_reached":
        failures.append(f"{tag}:termination_{status.get('termination_cause', 'missing')}")
    if abs(float(status.get("time_s") or 0.0) - HORIZON_S) > 1.0e-3:
        failures.append(f"{tag}:non_horizon_time")
    if status.get("ledger_closed") is not True:
        failures.append(f"{tag}:ledger_not_closed")
    return failures


def scan_run_log(payload: bytes) -> dict[str, int]:
    text = payload.decode("utf-8", errors="replace")
    return {
        "run_log_delivery_infeasible_lines": sum("Delivery infeasible" in line for line in text.splitlines()),
        "run_log_closure_violation_lines": sum("ClosureViolation" in line or "closure violation" in line.lower() for line in text.splitlines()),
        "run_log_dysbiosis_lines": sum("DYSBIOSIS" in line for line in text.splitlines()),
    }


def collect_cell(s3: Any, record: dict[str, Any], job: dict[str, Any], cell_dir: Path) -> tuple[dict[str, Any], list[str]]:
    tag = str(job["tag"])
    prefix = str(record["artifact_s3_prefix"])
    failures = []
    status = download_gzip_json(s3, prefix, tag, "status.json")
    run_log = download_gzip_bytes(s3, prefix, tag, "run.log")
    payloads = {}
    for name in REQUIRED_ARTIFACTS:
        payloads[name] = download_gzip_bytes(s3, prefix, tag, name)
    failures.extend(verify_status_artifacts(status, payloads, tag))
    failures.extend(status_failures(status, tag))
    cell_dir.mkdir(parents=True)
    for name, payload in payloads.items():
        (cell_dir / name).write_bytes(payload)
    metrics = _read_cell_metrics(cell_dir, expected_horizon_s=HORIZON_S)
    result = {
        "tag": tag,
        "arm": job["arm"],
        "seed": int(job["seed"]),
        "job_id": job["job_id"],
        "input_sha256": job["input_sha256"],
        "exit_code": status.get("exit_code"),
        "termination_cause": status.get("termination_cause"),
        "ledger_closed": status.get("ledger_closed"),
        "artifact_wall_seconds": status.get("wall_seconds"),
        "steps": status.get("steps"),
        "time_s": status.get("time_s"),
        **scan_run_log(run_log),
        **metrics,
    }
    return result, failures


def failed_paired_summary(error: Exception) -> dict[str, Any]:
    return {
        "error": str(error),
        "n_paired_seeds": 0,
        "estimator_scope": "segment_wide_paired_drift_no_single_crypt_ratios",
        "paired_delta_mean": math.nan,
        "paired_delta_ci95": [math.nan, math.nan],
        "null_drift_sd": math.nan,
        "signal_to_null_sd_ratio": None,
        "bloom_halted_frac_mean": math.nan,
        "bloom_halted_frac_max": math.nan,
        "null_false_exclusions": EXPECTED_CELLS // 2,
        "gates": {
            "bloom_halted_lt_5pct": False,
            "false_exclusion_pass": False,
            "treatment_delta_gt_2sd_null": False,
            "all_passed": False,
        },
    }


def csv_text(rows: list[dict[str, Any]]) -> str:
    if not rows:
        return ""
    keys = sorted({key for row in rows for key in row})
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=keys, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def markdown_report(analysis: dict[str, Any]) -> str:
    gates = analysis["paired_summary"]["gates"]
    lines = [
        "# B4 48 h Layer-2 CPU Spot sweep results",
        "",
        f"Cells analyzed: {analysis['cell_count']} ({analysis['paired_seed_count']} paired seeds).",
        f"All Batch jobs succeeded: {analysis['all_batch_succeeded']}.",
        f"All artifact/status/truncation checks passed: {analysis['artifact_checks_passed']}.",
        "",
        "| gate | value | pass |",
        "|---|---:|---|",
        f"| BloomHalted max fraction | {analysis['paired_summary']['bloom_halted_frac_max']} | {gates['bloom_halted_lt_5pct']} |",
        f"| null false exclusions | {analysis['paired_summary']['null_false_exclusions']} | {gates['false_exclusion_pass']} |",
        f"| paired treatment-null drift | {analysis['paired_summary']['paired_delta_mean']} | {gates['treatment_delta_gt_2sd_null']} |",
        f"| null drift SD | {analysis['paired_summary']['null_drift_sd']} | — |",
        f"| signal/null-SD ratio | {analysis['paired_summary']['signal_to_null_sd_ratio']} | — |",
        "",
        "Estimator scope: segment-wide paired drift only; no single-crypt demographic ratios.",
        "Layer-2 live-audit runs produced no Simulation HDF5 output; no fake HDF5 was created.",
        "The PR #531 first-step/horizon truncation checks were applied to the authoritative Layer-2 timeseries.",
        (f"Run-log scan totals: {analysis['run_log_delivery_infeasible_lines']} `Delivery infeasible` lines, "
         f"{analysis['run_log_closure_violation_lines']} closure-violation lines, "
         f"{analysis['run_log_dysbiosis_lines']} dysbiosis lines."),
        "Delivery-infeasible lines are reported as numerics provenance, not treated as a separate pass/fail gate;",
        "nonzero exits and closure failures remain fail-closed through status/Batch checks.",
        "Raw artifact bundles remain in immutable S3; committed outputs are lightweight CSV/JSON/Markdown only.",
    ]
    return "\n".join(lines) + "\n"


def failure_markdown(analysis: dict[str, Any]) -> str:
    lines = [
        "# B4 48 h Layer-2 CPU Spot sweep diagnostics",
        "",
        "The sweep did not satisfy fail-closed artifact gates. Failures:",
        "",
    ]
    lines.extend(f"- `{failure}`" for failure in analysis["artifact_failures"])
    return "\n".join(lines) + "\n"


def canonical_cell_name(index: int) -> str:
    return f"cell_{index:02d}"


def require_safe_tag(tag: str) -> str:
    if not SAFE_TAG_RE.fullmatch(tag):
        raise ValueError(f"unsafe cell tag: {tag!r}")
    return tag


def validated_cell_job_pairs(record: dict[str, Any], manifest: dict[str, Any]) -> list[tuple[int, dict[str, Any], dict[str, Any]]]:
    cells = list(manifest.get("cells", []))
    jobs = list(record.get("jobs", []))
    if len(cells) != EXPECTED_CELLS or len(jobs) != EXPECTED_CELLS:
        raise ValueError(f"manifest/record must each contain {EXPECTED_CELLS} cells")
    cell_tags = [require_safe_tag(str(cell.get("tag") or "")) for cell in cells]
    job_tags = [require_safe_tag(str(job.get("tag") or "")) for job in jobs]
    if len(set(cell_tags)) != len(cell_tags) or len(set(job_tags)) != len(job_tags):
        raise ValueError("duplicate cell tags in manifest or AWS record")
    if set(cell_tags) != set(job_tags):
        raise ValueError("AWS record cell tags do not match the B4 manifest")
    jobs_by_tag = {str(job["tag"]): job for job in jobs}
    pairs = []
    for index, cell in enumerate(cells):
        tag = str(cell["tag"])
        job = jobs_by_tag[tag]
        if str(job.get("arm")) != str(cell.get("arm")) or int(job.get("seed")) != int(cell.get("seed")):
            raise ValueError(f"AWS record metadata diverges from manifest for {tag}")
        pairs.append((index, cell, job))
    return pairs


def write_canonical_manifest(manifest: dict[str, Any], path: Path) -> None:
    remapped = {key: value for key, value in manifest.items() if key != "cells"}
    remapped_cells = []
    for index, cell in enumerate(manifest.get("cells", [])):
        copied = dict(cell)
        copied["tag"] = canonical_cell_name(index)
        copied["cell_id"] = canonical_cell_name(index)
        remapped_cells.append(copied)
    remapped["cells"] = remapped_cells
    path.write_text(json.dumps(remapped, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def add_batch_metadata(row: dict[str, Any], batch_status: dict[str, Any]) -> None:
    row["batch_status"] = batch_status.get("status", "UNKNOWN")
    row["batch_status_reason"] = batch_status.get("statusReason", "")
    row["batch_attempts"] = len(batch_status.get("attempts", []))
    started = int(batch_status.get("startedAt") or 0)
    stopped = int(batch_status.get("stoppedAt") or 0)
    row["batch_wall_seconds"] = max(0, stopped - started) / 1000.0 if started and stopped else math.nan


def collect_all_cells(
    s3: Any,
    record: dict[str, Any],
    statuses: dict[str, dict[str, Any]],
    pairs: list[tuple[int, dict[str, Any], dict[str, Any]]],
    tmp: Path,
) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    artifact_failures: list[str] = []
    for index, _cell, job in pairs:
        tag = str(job["tag"])
        batch_status = statuses[str(job["job_id"])]
        try:
            row, failures = collect_cell(s3, record, job, tmp / canonical_cell_name(index))
        except (OSError, ValueError, KeyError) as exc:
            row = {"tag": tag, "arm": job["arm"], "seed": int(job["seed"]), "job_id": job["job_id"], "truncation_ok": False}
            failures = [f"{tag}:artifact_collection_error:{exc}"]
        add_batch_metadata(row, batch_status)
        rows.append(row)
        artifact_failures.extend(failures)
    artifact_failures.extend(
        f"{row['tag']}:truncation_check_failed" for row in rows if row.get("truncation_ok") is not True
    )
    return rows, artifact_failures


def paired_summary_or_failure(tmp: Path, manifest_path: Path, artifact_failures: list[str]) -> dict[str, Any]:
    try:
        return analyze_sweep_directory(tmp, manifest_path=manifest_path, expected_horizon_s=HORIZON_S)
    except (OSError, ValueError, KeyError) as exc:
        artifact_failures.append(f"paired_summary_error:{exc}")
        return failed_paired_summary(exc)


def run(args: argparse.Namespace) -> dict[str, Any]:
    record = read_json(args.aws_record)
    manifest = read_json(args.manifest)
    pairs = validated_cell_job_pairs(record, manifest)
    batch, s3 = aws_clients()
    statuses = verify_batch_jobs(batch, record)
    all_batch_succeeded = all(str(status.get("status")) == "SUCCEEDED" for status in statuses.values())
    if not all_batch_succeeded and not args.allow_incomplete:
        counts: dict[str, int] = {}
        for status in statuses.values():
            state = str(status.get("status", "UNKNOWN"))
            counts[state] = counts.get(state, 0) + 1
        raise RuntimeError(f"B4 Batch jobs are not all SUCCEEDED: {counts}")

    with tempfile.TemporaryDirectory(prefix="b4-layer2-analysis-") as tmp_name:
        tmp = Path(tmp_name)
        canonical_manifest = tmp / "manifest.canonical.json"
        write_canonical_manifest(manifest, canonical_manifest)
        rows, artifact_failures = collect_all_cells(s3, record, statuses, pairs, tmp)
        paired_summary = paired_summary_or_failure(tmp, canonical_manifest, artifact_failures)

    artifact_checks_passed = not artifact_failures and all_batch_succeeded
    analysis = {
        "analysis_epoch": int(time.time()),
        "cell_count": len(rows),
        "paired_seed_count": len({int(row["seed"]) for row in rows if "seed" in row}),
        "all_batch_succeeded": all_batch_succeeded,
        "artifact_checks_passed": artifact_checks_passed,
        "artifact_failures": sorted(artifact_failures),
        "hdf5_outputs_present": 0,
        "hdf5_note": "Layer-2 live-audit runs produce authoritative CSV/JSON sidecars, not Simulation output.h5; no fake HDF5 created.",
        "paired_summary": paired_summary,
        "raw_hdf5_committed": False,
        "raw_artifact_bundles_committed": False,
        "run_log_delivery_infeasible_lines": sum(int(row.get("run_log_delivery_infeasible_lines") or 0) for row in rows),
        "run_log_closure_violation_lines": sum(int(row.get("run_log_closure_violation_lines") or 0) for row in rows),
        "run_log_dysbiosis_lines": sum(int(row.get("run_log_dysbiosis_lines") or 0) for row in rows),
        "total_batch_wall_seconds": sum(float(row.get("batch_wall_seconds") or 0.0) for row in rows if math.isfinite(float(row.get("batch_wall_seconds") or math.nan))),
        "total_retry_attempts": sum(int(row.get("batch_attempts") or 0) for row in rows),
    }
    write_text_file(args.output_dir / SUMMARY_CSV, csv_text(rows), allow_external=True)
    write_text_file(args.output_dir / ANALYSIS_JSON, json.dumps(analysis, indent=1, sort_keys=True) + "\n", allow_external=True)
    report = markdown_report(analysis) if artifact_checks_passed else failure_markdown(analysis)
    write_text_file(args.output_dir / RESULTS_MD, report, allow_external=True)
    if not artifact_checks_passed and not args.allow_incomplete:
        raise RuntimeError(f"B4 artifact/status/truncation checks failed: {sorted(artifact_failures)}")
    return analysis


def main(argv: list[str] | None = None) -> int:
    analysis = run(parse_args(argv))
    gates = analysis["paired_summary"]["gates"]
    print(json.dumps({
        "cells": analysis["cell_count"],
        "artifact_checks_passed": analysis["artifact_checks_passed"],
        "gates": gates,
    }, sort_keys=True))
    return 0 if gates["all_passed"] and analysis["artifact_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
