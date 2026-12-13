#!/usr/bin/env python3
"""Download, summarize, and aggregate the bounded locked-physics canary.

Raw output.h5 payloads are decompressed only in a temporary directory and are
never written into the repository or committed.  The durable outputs are the
lightweight CSV/JSON/Markdown summaries in this directory.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import math
import statistics
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments/prophage_biocontainment"))

import boto3
import submit_canary

SUMMARY_CSV = ROOT / "LOCKED_CANARY_SUMMARY.csv"
ANALYSIS_JSON = ROOT / "LOCKED_CANARY_ANALYSIS.json"
RESULTS_MD = ROOT / "LOCKED_CANARY_RESULTS.md"
TERMINAL = {"SUCCEEDED", "FAILED"}


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "locked_canary_package")
    parser.add_argument("--aws-record", type=Path, default=ROOT / "LOCKED_CANARY_AWS_RECORD.json")
    parser.add_argument("--summary-csv", type=Path, default=SUMMARY_CSV)
    parser.add_argument("--analysis-json", type=Path, default=ANALYSIS_JSON)
    parser.add_argument("--results-md", type=Path, default=RESULTS_MD)
    parser.add_argument("--wait", action="store_true", help="wait until all array children reach a terminal Batch status")
    parser.add_argument("--poll-seconds", type=int, default=60)
    return parser.parse_args(argv)


def array_children(batch: Any, array_job_id: str) -> list[dict[str, Any]]:
    jobs = []
    token = None
    while True:
        kwargs: dict[str, Any] = {"arrayJobId": array_job_id}
        if token:
            kwargs["nextToken"] = token
        response = batch.list_jobs(**kwargs)
        summaries = response.get("jobSummaryList", [])
        if summaries:
            jobs.extend(batch.describe_jobs(jobs=[item["jobId"] for item in summaries]).get("jobs", []))
        token = response.get("nextToken")
        if not token:
            return sorted(jobs, key=lambda item: int(item.get("arrayProperties", {}).get("index", 0)))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("")
        return
    keys = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def finite_median(rows: list[dict[str, Any]], key: str) -> float | None:
    values = []
    for row in rows:
        try:
            value = float(row.get(key, math.nan))
        except (TypeError, ValueError):
            continue
        if math.isfinite(value):
            values.append(value)
    return float(statistics.median(values)) if values else None


def group_rows(rows: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    groups: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        family = str(row.get("locked_canary_family", ""))
        treatment = str(row.get("toxin_arm") or row.get("treatment") or "")
        point = str(row.get("operating_point", ""))
        groups.setdefault(f"{family}|{treatment}|{point}", []).append(row)
    return groups


def aggregate(rows: list[dict[str, Any]]) -> dict[str, Any]:
    metric_keys = [
        "n_total", "final_producers", "final_sensitives", "divisions", "mortality_lysis",
        "prophage_inductions", "prophage_bacterium_seconds", "inducible_rate_per_bacterium_day",
        "community_rate_per_bacterium_day", "final_log10_producer_sensitive",
        "tail_median_log10_ratio", "termination_wall_seconds", "termination_time_s",
    ]
    grouped = group_rows(rows)
    cells = []
    for key, members in sorted(grouped.items()):
        family, treatment, point = key.split("|")
        row = {
            "family": family,
            "treatment": treatment,
            "operating_point": point,
            "n": len(members),
            "ok": sum(1 for member in members if member.get("analysis_status") == "ok"),
        }
        for metric in metric_keys:
            value = finite_median(members, metric)
            if value is not None:
                row[f"median_{metric}"] = value
        cells.append(row)

    comparisons = []
    by_cell = {(cell["family"], cell["treatment"], cell["operating_point"]): cell for cell in cells}
    for (family, treatment, point), unadjusted in list(by_cell.items()):
        if point != "unadjusted":
            continue
        reanchored = by_cell.get((family, treatment, "reanchored_y6p36x"))
        if not reanchored:
            continue
        comparison = {"family": family, "treatment": treatment}
        for metric in metric_keys:
            before = unadjusted.get(f"median_{metric}")
            after = reanchored.get(f"median_{metric}")
            if before is not None and after not in (None, 0):
                comparison[f"{metric}_reanchored_over_unadjusted"] = after / before if before else None
                comparison[f"{metric}_delta"] = after - before
        comparisons.append(comparison)

    status_counts: dict[str, int] = {}
    for row in rows:
        status = str(row.get("analysis_status", "missing"))
        status_counts[status] = status_counts.get(status, 0) + 1
    return {"cells": cells, "unadjusted_to_reanchored_comparisons": comparisons, "analysis_status_counts": status_counts}


def write_results_md(path: Path, aggregate_result: dict[str, Any]) -> None:
    lines = [
        "# ADV-023 locked-physics canary aggregate results",
        "",
        "## Analysis status",
        "",
    ]
    for status, count in sorted(aggregate_result["analysis_status_counts"].items()):
        lines.append(f"- `{status}`: {count}")
    lines.extend(["", "## Median unadjusted → reanchored movement", "", "| family | arm | quantity | unadjusted | reanchored | ratio |", "|---|---|---:|---:|---:|---:|"])
    comparisons = aggregate_result["unadjusted_to_reanchored_comparisons"]
    by_cell = {
        (cell["family"], cell["treatment"], cell["operating_point"]): cell
        for cell in aggregate_result["cells"]
    }
    quantities = [
        ("final producers", "final_producers"),
        ("final sensitives", "final_sensitives"),
        ("divisions", "divisions"),
        ("prophage inductions", "prophage_inductions"),
        ("prophage bacterium-seconds", "prophage_bacterium_seconds"),
        ("inducible hazard / bacterium-day", "inducible_rate_per_bacterium_day"),
        ("tail log10 producer/sensitive", "tail_median_log10_ratio"),
    ]
    for comparison in comparisons:
        family = comparison["family"]
        treatment = comparison["treatment"]
        before_cell = by_cell[(family, treatment, "unadjusted")]
        after_cell = by_cell[(family, treatment, "reanchored_y6p36x")]
        for label, metric in quantities:
            before = before_cell.get(f"median_{metric}")
            after = after_cell.get(f"median_{metric}")
            ratio = comparison.get(f"{metric}_reanchored_over_unadjusted")
            if before is None or after is None:
                continue
            ratio_text = "n/a" if ratio is None else f"{ratio:.3g}x"
            lines.append(f"| {family} | {treatment} | {label} | {before:.5g} | {after:.5g} | {ratio_text} |")
    lines.append("")
    path.write_text("\n".join(lines))


def summarize_objects(args: argparse.Namespace, batch: Any, s3: Any) -> dict[str, Any]:
    manifest = json.loads((args.package_dir / "manifest.json").read_text())
    aws_record = json.loads(args.aws_record.read_text())
    input_bucket, input_base = submit_canary.parse_s3_prefix(aws_record["input_s3_prefix"])
    output_bucket, output_base = submit_canary.parse_s3_prefix(aws_record["output_s3_prefix"])
    prophage_analyze = load_module("adv023_prophage_analyze", REPO / "experiments/prophage_biocontainment/analyze.py")
    ws2a_analyze = load_module("adv023_ws2a_analyze", REPO / "experiments/spec14_sec8/analyze_workstream2.py")
    rows = []
    with tempfile.TemporaryDirectory(prefix="adv023_canary_") as temp_name:
        temp_root = Path(temp_name)
        for arm in manifest["arms"]:
            index = int(arm["array_index"])
            family = str(arm["locked_canary_family"])
            arm_dir = temp_root / str(index)
            arm_dir.mkdir()
            row: dict[str, Any] = {
                "array_index": index,
                "arm": arm["arm"],
                **{key: value for key, value in arm.items() if key not in {"input_sha256"}},
            }
            input_key = f"{input_base}/{index}/input.json"
            output_key = f"{output_base}/{index}/output.h5.gz"
            try:
                input_obj = s3.get_object(Bucket=input_bucket, Key=input_key)
                (arm_dir / "input.json").write_bytes(input_obj["Body"].read())
                (arm_dir / "arm_metadata.json").write_text(json.dumps(arm, indent=1, sort_keys=True) + "\n")
            except Exception as exc:  # noqa: BLE001
                row["analysis_status"] = f"missing_input:{type(exc).__name__}"
                rows.append(row)
                continue
            try:
                compressed = arm_dir / "output.h5.gz"
                s3.download_file(output_bucket, output_key, str(compressed))
                with gzip.open(compressed, "rb") as source, (arm_dir / "output.h5").open("wb") as dest:
                    while True:
                        chunk = source.read(8 * 1024 * 1024)
                        if not chunk:
                            break
                        dest.write(chunk)
                compressed.unlink()
            except Exception as exc:  # noqa: BLE001
                row["analysis_status"] = f"missing_output:{type(exc).__name__}"
                rows.append(row)
                continue
            if family.startswith("prophage_"):
                analyzed, _ = prophage_analyze.analyze_arm(arm_dir)
                analyzed.pop("arm", None)
                row.update(analyzed)
                row["community_rate_per_bacterium_day"] = analyzed.get("prophage_rate_community_per_bacterium_day")
                row["inducible_rate_per_bacterium_day"] = analyzed.get("prophage_rate_inducible_per_bacterium_day")
            else:
                analyzed = ws2a_analyze.summarize_run(arm_dir) or {"analysis_status": "missing_output"}
                analyzed.pop("arm", None)
                analyzed["analysis_status"] = "ok" if analyzed.get("final_producers") is not None else analyzed.get("status", "no_summary")
                row.update(analyzed)
            output_path = arm_dir / "output.h5"
            if output_path.exists():
                output_path.unlink()
            rows.append(row)
    aggregate_result = aggregate(rows)
    batch_statuses = []
    if aws_record.get("array_job_id"):
        for job in array_children(batch, str(aws_record["array_job_id"])):
            batch_statuses.append({
                "array_index": job.get("arrayProperties", {}).get("index"),
                "job_id": job.get("jobId"),
                "status": job.get("status"),
                "status_reason": job.get("statusReason"),
                "started_at_epoch": job.get("startedAt", 0) / 1000.0 if job.get("startedAt") else None,
                "stopped_at_epoch": job.get("stoppedAt", 0) / 1000.0 if job.get("stoppedAt") else None,
            })
    result = {
        "array_job_id": aws_record.get("array_job_id"),
        "execution_source_sha": aws_record.get("execution_source_sha"),
        "image": aws_record.get("image"),
        "input_s3_prefix": aws_record.get("input_s3_prefix"),
        "output_s3_prefix": aws_record.get("output_s3_prefix"),
        "batch_statuses": batch_statuses,
        "aggregate": aggregate_result,
    }
    write_csv(args.summary_csv, rows)
    args.analysis_json.write_text(json.dumps(result, indent=1, sort_keys=True) + "\n")
    write_results_md(args.results_md, aggregate_result)
    return result


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    batch = boto3.client("batch")
    s3 = boto3.client("s3")
    aws_record = json.loads(args.aws_record.read_text())
    array_job_id = aws_record.get("array_job_id")
    if args.wait and array_job_id:
        while True:
            jobs = array_children(batch, str(array_job_id))
            if jobs and all(job.get("status") in TERMINAL for job in jobs):
                break
            time.sleep(args.poll_seconds)
    result = summarize_objects(args, batch, s3)
    print(json.dumps({
        "rows": sum(result["aggregate"]["analysis_status_counts"].values()),
        "status_counts": result["aggregate"]["analysis_status_counts"],
        "summary_csv": str(args.summary_csv),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
