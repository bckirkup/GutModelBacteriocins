#!/usr/bin/env python3
"""Analyze bounded ADV-023 vitro-calibration arrays without retaining raw HDF5.

Every expected Batch child must be SUCCEEDED and every output must pass the
PR #531-style restart/truncation checks before an operating point can pass.
Raw outputs are downloaded one child at a time into a temporary directory,
converted to lightweight rows, and deleted with the temporary directory.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import shutil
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

import analyze as prophage_analyze
import submit_canary
from boto3.exceptions import S3TransferFailedError
from botocore.exceptions import BotoCoreError, ClientError
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

HORIZON_S = 86400.0
GUARD_DENSITY_CELLS_PER_ML = 1.0e10
DOMAIN_VOLUME_ML = (1.0e-4 ** 3) * 1.0e6
GUARD_AGENT_CAPACITY = GUARD_DENSITY_CELLS_PER_ML * DOMAIN_VOLUME_ML
UPPER_DENSITY_MARGIN_FRACTION = 0.8
LOWER_VIABILITY_FRACTION = 0.1
TOXIN_ARMS = ("null", "cole2", "cole2_kill_null")
SUMMARY_CSV = "VITRO_CALIBRATION_SUMMARY.csv"
ANALYSIS_JSON = "VITRO_CALIBRATION_ANALYSIS.json"
RESULTS_MD = "VITRO_CALIBRATION_RESULTS.md"
BATCH_TERMINAL = {"SUCCEEDED", "FAILED"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen-record", type=Path, default=ROOT / "VITRO_CALIBRATION_SCREEN_AWS_RECORD.json")
    parser.add_argument("--validation-record", type=Path, default=ROOT / "VITRO_CALIBRATION_VALIDATION_AWS_RECORD.json")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    parser.add_argument("--allow-incomplete", action="store_true", help="write diagnostic output for incomplete/failed arrays without passing gates")
    return parser.parse_args(argv)


def aws_clients() -> tuple[Any, Any]:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("analyze_vitro_calibration requires boto3; install the python aws extra") from exc
    return boto3.client("batch"), boto3.client("s3")


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def read_optional_record(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return read_json(path)


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    if not prefix.startswith("s3://") or ".." in prefix:
        raise ValueError(f"unsafe S3 prefix: {prefix}")
    without_scheme = prefix.removeprefix("s3://")
    bucket, _separator, key = without_scheme.partition("/")
    return bucket, key.rstrip("/")


def output_key(prefix: str, index: int) -> tuple[str, str]:
    bucket, base = parse_s3_prefix(prefix)
    return bucket, f"{base}/{index}/output.h5.gz"


def stage_manifest(stage: str) -> dict[str, Any]:
    return read_json(ROOT / f"{stage}_package" / "manifest.json")


def child_rows(batch: Any, record: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, int]]:
    array_job_id = str(record.get("array_job_id") or "")
    if not array_job_id:
        raise ValueError("AWS record has no array_job_id; use a submitted record, not a dry-run record")
    children = submit_canary.list_array_children(batch, array_job_id)
    counts: dict[str, int] = {}
    for child in children:
        status = str(child.get("status", "UNKNOWN"))
        counts[status] = counts.get(status, 0) + 1
    return children, counts


def array_terminal_state(children: list[dict[str, Any]], expected: int) -> str:
    if len(children) != expected:
        return "incomplete"
    statuses = [str(child.get("status", "")) for child in children]
    if any(status not in BATCH_TERMINAL for status in statuses):
        return "incomplete"
    if all(status == "SUCCEEDED" for status in statuses):
        return "succeeded"
    return "failed"


def download_one_output(s3: Any, prefix: str, index: int, target: Path) -> bool:
    bucket, key = output_key(prefix, index)
    gz_path = target.with_suffix(".h5.gz")
    try:
        s3.download_file(bucket, key, str(gz_path))
    except (BotoCoreError, ClientError, S3TransferFailedError) as exc:
        print(f"missing or unreadable output for index {index}: {exc}", file=sys.stderr)
        return False
    try:
        with gzip.open(gz_path, "rb") as source, target.open("wb") as destination:
            shutil.copyfileobj(source, destination)
    finally:
        gz_path.unlink(missing_ok=True)
    return True


def batch_child_metrics(child: dict[str, Any]) -> dict[str, Any]:
    started = child.get("startedAt") or 0
    stopped = child.get("stoppedAt") or 0
    wall_ms = max(0, int(stopped) - int(started)) if started and stopped else 0
    return {
        "batch_job_id": child.get("jobId", ""),
        "batch_status": child.get("status", "UNKNOWN"),
        "batch_status_reason": child.get("statusReason", ""),
        "batch_attempts": len(child.get("attempts", [])),
        "batch_wall_seconds": wall_ms / 1000.0,
        "array_index": int(child.get("arrayProperties", {}).get("index", -1)),
    }


def analyze_stage(batch: Any, s3: Any, record: dict[str, Any], tmp: Path, allow_incomplete: bool) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    stage = str(record["bounded_calibration_stage"])
    manifest = stage_manifest(stage)
    arms = {int(row["array_index"]): row for row in manifest["arms"]}
    expected = int(record["array_size"])
    children, status_counts = child_rows(batch, record)
    terminal = array_terminal_state(children, expected)
    if terminal != "succeeded" and not allow_incomplete:
        raise RuntimeError(f"{stage} array is {terminal}, status_counts={status_counts}; rerun with --allow-incomplete only for diagnostics")
    rows: list[dict[str, Any]] = []
    for child in sorted(children, key=lambda item: int(item.get("arrayProperties", {}).get("index", -1))):
        index = int(child.get("arrayProperties", {}).get("index", -1))
        meta = dict(arms.get(index, {}))
        arm_name = str(meta.get("arm", f"{stage}_{index}"))
        arm_dir = tmp / f"{stage}_{index:02d}_{arm_name}"
        arm_dir.mkdir(parents=True)
        (arm_dir / "arm_metadata.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n")
        has_output = download_one_output(s3, str(record["output_s3_prefix"]), index, arm_dir / "output.h5")
        row, _timeseries = prophage_analyze.analyze_arm(arm_dir)
        if not has_output:
            row["analysis_status"] = "missing_output"
        row.update(batch_child_metrics(child))
        row["calibration_stage"] = stage
        row["array_index"] = index
        rows.append(row)
        shutil.rmtree(arm_dir, ignore_errors=True)
    stage_status = {
        "stage": stage,
        "array_job_id": record["array_job_id"],
        "expected_children": expected,
        "observed_children": len(children),
        "terminal_state": terminal,
        "batch_status_counts": status_counts,
        "total_child_wall_seconds": sum(float(row.get("batch_wall_seconds", 0.0)) for row in rows),
        "max_child_wall_seconds": max([float(row.get("batch_wall_seconds", 0.0)) for row in rows] or [0.0]),
        "total_retry_attempts": sum(int(row.get("batch_attempts", 0)) for row in rows),
    }
    return rows, stage_status


def finite_float(value: Any, default: float = 0.0) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return default
    return number if math.isfinite(number) else default


def median(values: list[float]) -> float:
    finite = [value for value in values if math.isfinite(value)]
    return statistics.median(finite) if finite else math.nan


def row_horizon_reached(row: dict[str, Any]) -> bool:
    return (
        row.get("termination_cause") == "horizon_reached"
        and finite_float(row.get("termination_time_s")) >= HORIZON_S - 1.0e-6
    )


def row_guard(row: dict[str, Any]) -> bool:
    return row.get("termination_cause") == "dysbiosis_guard"


def point_arm_stats(rows: list[dict[str, Any]], point: str, toxin_arm: str) -> dict[str, Any]:
    subset = [row for row in rows if row.get("operating_point") == point and row.get("toxin_arm") == toxin_arm]
    ok = [row for row in subset if row.get("analysis_status") == "ok"]
    guard_count = sum(1 for row in subset if row_guard(row))
    horizon_count = sum(1 for row in subset if row_horizon_reached(row))
    return {
        "rows": len(subset),
        "analysis_ok": len(ok),
        "horizon_reached": horizon_count,
        "dysbiosis_guard": guard_count,
        "dysbiosis_guard_fraction": guard_count / len(subset) if subset else math.nan,
        "median_final_n_total": median([finite_float(row.get("n_total"), math.nan) for row in ok]),
        "max_final_n_total": max([finite_float(row.get("n_total"), 0.0) for row in ok] or [math.nan]),
        "median_divisions": median([finite_float(row.get("divisions"), math.nan) for row in ok]),
        "median_mortality_colicin": median([finite_float(row.get("mortality_colicin"), math.nan) for row in ok]),
        "median_mortality_lysis": median([finite_float(row.get("mortality_lysis"), math.nan) for row in ok]),
        "median_prophage_inductions": median([finite_float(row.get("prophage_inductions"), math.nan) for row in ok]),
        "median_inducible_rate_per_day": median([finite_float(row.get("prophage_rate_inducible_per_bacterium_day"), math.nan) for row in ok]),
        "median_batch_wall_seconds": median([finite_float(row.get("batch_wall_seconds"), math.nan) for row in subset]),
    }


def point_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    points = sorted({str(row.get("operating_point")) for row in rows if row.get("operating_point")})
    summary: dict[str, Any] = {}
    for point in points:
        point_rows = [row for row in rows if row.get("operating_point") == point]
        by_arm = {arm: point_arm_stats(rows, point, arm) for arm in TOXIN_ARMS}
        false_zero = [str(row.get("arm")) for row in point_rows if row.get("false_zero_rate_violation")]
        scope = [str(row.get("arm")) for row in point_rows if row.get("scope_metadata_violation")]
        series_bad = [str(row.get("arm")) for row in point_rows if row.get("output_series_status") != "ok"]
        summary[point] = {
            "carbon_feed_mol_m3": max(finite_float(row.get("carbon_feed_mol_m3")) for row in point_rows),
            "dilution_per_h": max(finite_float(row.get("dilution_per_h")) for row in point_rows),
            "rows": len(point_rows),
            "by_arm": by_arm,
            "false_zero_rate_violations": false_zero,
            "scope_metadata_violations": scope,
            "output_series_failures": series_bad,
        }
    return summary


def gates_for_point(point: dict[str, Any]) -> dict[str, Any]:
    by_arm = point["by_arm"]
    all_arms_present = all(stats["rows"] > 0 for stats in by_arm.values())
    complete_rows = all(stats["rows"] == stats["analysis_ok"] for stats in by_arm.values())
    per_arm_horizon = all(stats["rows"] == stats["horizon_reached"] for stats in by_arm.values())
    per_arm_guard = all(stats["dysbiosis_guard_fraction"] < 0.05 for stats in by_arm.values())
    density_upper = finite_float(by_arm["null"]["median_final_n_total"], math.inf) <= UPPER_DENSITY_MARGIN_FRACTION * GUARD_AGENT_CAPACITY
    density_lower = all(
        finite_float(stats["median_final_n_total"], 0.0) >= LOWER_VIABILITY_FRACTION * GUARD_AGENT_CAPACITY
        for stats in by_arm.values()
    )
    active_colicin = finite_float(by_arm["cole2"]["median_mortality_colicin"]) > 0.0
    inductions_positive = all(finite_float(stats["median_prophage_inductions"]) > 0.0 for stats in by_arm.values())
    no_invariant_violations = not point["false_zero_rate_violations"] and not point["scope_metadata_violations"] and not point["output_series_failures"]
    gates = {
        "all_three_toxin_arms_present": all_arms_present,
        "all_rows_analysis_ok": complete_rows,
        "all_rows_reached_24h_horizon": per_arm_horizon,
        "per_arm_dysbiosis_guard_fraction_lt_5pct": per_arm_guard,
        "null_median_density_at_most_80pct_guard": density_upper,
        "each_arm_median_density_at_least_10pct_guard": density_lower,
        "active_colicin_killing": active_colicin,
        "prophage_inductions_positive_each_arm": inductions_positive,
        "no_false_zero_scope_or_series_violations": no_invariant_violations,
    }
    gates["pass"] = all(gates.values())
    return gates


def paired_contrasts(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    contrasts = []
    keys = sorted({(str(row.get("operating_point")), int(row.get("seed", 0))) for row in rows if row.get("operating_point")})
    for point, seed in keys:
        subset = [row for row in rows if row.get("operating_point") == point and int(row.get("seed", -1)) == seed]
        by_arm = {str(row.get("toxin_arm")): row for row in subset}
        if not all(arm in by_arm for arm in TOXIN_ARMS):
            continue
        contrasts.append({
            "operating_point": point,
            "seed": seed,
            "cole2_mortality_colicin": finite_float(by_arm["cole2"].get("mortality_colicin")),
            "cole2_minus_null_inductions": finite_float(by_arm["cole2"].get("prophage_inductions")) - finite_float(by_arm["null"].get("prophage_inductions")),
            "cole2_minus_kill_null_inductions": finite_float(by_arm["cole2"].get("prophage_inductions")) - finite_float(by_arm["cole2_kill_null"].get("prophage_inductions")),
            "cole2_minus_kill_null_inducible_rate_per_day": (
                finite_float(by_arm["cole2"].get("prophage_rate_inducible_per_bacterium_day"))
                - finite_float(by_arm["cole2_kill_null"].get("prophage_rate_inducible_per_bacterium_day"))
            ),
        })
    return contrasts


def select_operating_point(summary: dict[str, Any], *, batch_arrays_complete: bool) -> dict[str, Any]:
    evaluations = {}
    passing = []
    for point, stats in summary.items():
        gates = gates_for_point(stats)
        gates["batch_arrays_complete_succeeded"] = batch_arrays_complete
        gates["pass"] = all(gates.values())
        evaluations[point] = gates
        if gates["pass"]:
            passing.append(point)
    passing.sort(key=lambda point: (-finite_float(summary[point]["carbon_feed_mol_m3"]), finite_float(summary[point]["dilution_per_h"])))
    selected = passing[0] if passing else None
    return {
        "selected_point": selected,
        "passing_points": passing,
        "evaluations": evaluations,
        "ranking_rule": "among hard-gate-passing points, highest carbon feed then lowest dilution",
        "density_guard_agent_capacity": GUARD_AGENT_CAPACITY,
        "density_upper_fraction": UPPER_DENSITY_MARGIN_FRACTION,
        "density_lower_viability_fraction": LOWER_VIABILITY_FRACTION,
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


def md_number(value: Any, digits: int = 3) -> str:
    number = finite_float(value, math.nan)
    if not math.isfinite(number):
        return "nan"
    return f"{number:.{digits}g}"


def markdown_report(analysis: dict[str, Any]) -> str:
    lines = [
        "# ADV-023 vitro calibration results",
        "",
        f"Rows analyzed: {analysis['row_count']} across stages: {', '.join(analysis['stages_analyzed'])}.",
        f"Selected operating point: `{analysis['selection']['selected_point'] or 'none-passed'}`.",
        "",
        "| point | feed mol/m^3 | dilution /h | rows | guard rows | null median final agents | cole2 colicin kills | median inductions by arm (null/cole2/kill-null) | pass |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for point, stats in sorted(analysis["point_summary"].items()):
        by_arm = stats["by_arm"]
        guards = sum(int(arm["dysbiosis_guard"]) for arm in by_arm.values())
        inductions = "/".join(md_number(by_arm[arm]["median_prophage_inductions"], 2) for arm in TOXIN_ARMS)
        lines.append(
            f"| `{point}` | {md_number(stats['carbon_feed_mol_m3'], 3)} | {md_number(stats['dilution_per_h'], 2)} | "
            f"{stats['rows']} | {guards} | {md_number(by_arm['null']['median_final_n_total'], 4)} | "
            f"{md_number(by_arm['cole2']['median_mortality_colicin'], 3)} | {inductions} | "
            f"{analysis['selection']['evaluations'][point]['pass']} |"
        )
    lines.extend([
        "",
        "Hard gates are fail-closed: complete Batch success, complete HDF5 summary series from step 0,",
        "24 h horizon reached in every selected-evidence row, zero observed dysbiosis guards at these",
        "replication counts, median null density no more than 80% of the guard capacity, median density",
        "at least 10% of guard capacity in every arm, positive median colicin mortality in `cole2`,",
        "positive median prophage inductions in every arm, and zero false-zero/scope violations.",
        "",
        "Raw HDF5 outputs were analyzed in temporary storage and were not committed.",
    ])
    return "\n".join(lines) + "\n"


def run(args: argparse.Namespace) -> dict[str, Any]:
    batch, s3 = aws_clients()
    records = []
    for path in (args.screen_record, args.validation_record):
        record = read_optional_record(path)
        if record is not None:
            records.append(record)
    if not records:
        raise ValueError("no submitted calibration AWS records found")
    rows: list[dict[str, Any]] = []
    stage_statuses = []
    with tempfile.TemporaryDirectory(prefix="adv023-vitcal-analysis-") as tmp_name:
        tmp = Path(tmp_name)
        for record in records:
            stage_rows, stage_status = analyze_stage(batch, s3, record, tmp, args.allow_incomplete)
            rows.extend(stage_rows)
            stage_statuses.append(stage_status)
    summary = point_summary(rows)
    batch_arrays_complete = all(status.get("terminal_state") == "succeeded" for status in stage_statuses)
    selection = select_operating_point(summary, batch_arrays_complete=batch_arrays_complete)
    analysis = {
        "analysis_epoch": int(time.time()),
        "row_count": len(rows),
        "stages_analyzed": [str(record["bounded_calibration_stage"]) for record in records],
        "stage_statuses": stage_statuses,
        "point_summary": summary,
        "paired_contrasts": paired_contrasts(rows),
        "selection": selection,
        "raw_hdf5_retained": False,
    }
    output_dir = args.output_dir
    write_text_file(output_dir / SUMMARY_CSV, csv_text(rows), allow_external=True)
    write_text_file(output_dir / ANALYSIS_JSON, json.dumps(analysis, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(output_dir / RESULTS_MD, markdown_report(analysis), allow_external=True)
    return analysis


def main(argv: list[str] | None = None) -> int:
    analysis = run(parse_args(argv))
    print(json.dumps({
        "rows": analysis["row_count"],
        "selected_point": analysis["selection"]["selected_point"],
        "passing_points": analysis["selection"]["passing_points"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
