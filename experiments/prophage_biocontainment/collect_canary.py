#!/usr/bin/env python3
"""Collect and summarize the one-cell Spec 14 prophage canary.

Downloads array-child `output.h5.gz` objects, reconstructs per-arm analysis
directories from the committed package manifest, runs the standard analyzer,
and writes a bounded canary ledger.  This script never submits or resubmits
Batch jobs and never authorizes the full factorial array.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import math
import re
import statistics
import sys
from pathlib import Path
from typing import Any

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

ROOT = Path(__file__).resolve().parent


def load_sibling_module(filename: str, alias: str) -> Any:
    path = ROOT / filename
    spec = importlib.util.spec_from_file_location(alias, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load sibling module: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[alias] = module
    spec.loader.exec_module(module)
    return module


_analyze_module = load_sibling_module("analyze.py", "spec14_prophage_canary_analyze")
_prepare_module = load_sibling_module("prepare.py", "spec14_prophage_canary_prepare")
analyze_main = _analyze_module.main
OUTPUT_H5 = _prepare_module.OUTPUT_H5
render_json = _prepare_module.render_json
write_rendered_json = _prepare_module.write_rendered_json

ARM_METADATA_JSON = "arm_metadata.json"
S3_PREFIX_RE = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._-]*(?:/[A-Za-z0-9][A-Za-z0-9._/-]*)?$")
ARM_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--s3-output-prefix", required=True)
    parser.add_argument("--run-root", type=Path, default=ROOT / "canary_run")
    parser.add_argument("--ledger", type=Path, default=ROOT / "CANARY_LEDGER.md")
    parser.add_argument("--summary-json", type=Path, default=ROOT / "CANARY_SUMMARY.json")
    parser.add_argument("--aws-record", type=Path, default=ROOT / "CANARY_AWS_RECORD.json")
    parser.add_argument("--skip-download", action="store_true")
    return parser.parse_args(argv)


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def checked_s3_prefix(prefix: str) -> str:
    if not S3_PREFIX_RE.fullmatch(prefix):
        raise ValueError(f"unsafe S3 output prefix: {prefix!r}")
    return prefix.rstrip("/")


def validated_array_index(arm: dict[str, Any], array_size: int) -> int:
    raw = arm.get("array_index")
    if isinstance(raw, bool) or not isinstance(raw, int) or not 0 <= raw < array_size:
        raise ValueError(f"invalid array index in canary manifest for arm {arm.get('arm')!r}: {raw!r}")
    return raw


def validated_arm_name(arm: dict[str, Any]) -> str:
    name = arm.get("arm")
    if not isinstance(name, str) or not ARM_NAME_RE.fullmatch(name):
        raise ValueError(f"unsafe arm name in canary manifest: {name!r}")
    return name


def expected_arm_names(manifest: dict[str, Any]) -> set[str]:
    names = [validated_arm_name(arm) for arm in manifest["arms"]]
    if len(set(names)) != len(names):
        raise ValueError("duplicate arm names in canary manifest would overwrite per-arm outputs")
    return set(names)


def reject_unexpected_arm_dirs(run_root: Path, expected: set[str]) -> None:
    present = {path.name for path in run_root.iterdir() if path.is_dir() and path.name != "analysis"}
    unexpected = sorted(present - expected)
    if unexpected:
        raise FileExistsError(
            f"run directory contains outputs outside this canary package: {unexpected[0]}; "
            "use a fresh run directory instead of mixing canary results"
        )


def s3_client_and_errors() -> tuple[Any, tuple[type[Exception], ...]]:
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ModuleNotFoundError as exc:
        raise RuntimeError("collect_canary downloads require boto3; install the python aws extra") from exc
    return boto3.client("s3"), (BotoCoreError, ClientError)


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    without_scheme = prefix.removeprefix("s3://")
    bucket, separator, base_key = without_scheme.partition("/")
    if not separator:
        base_key = ""
    return bucket, base_key.strip("/")


def download_one(
    client: Any,
    download_errors: tuple[type[Exception], ...],
    bucket: str,
    base_key: str,
    arm: dict[str, Any],
    arm_dir: Path,
    array_size: int,
) -> dict[str, Any]:
    index = validated_array_index(arm, array_size)
    validated_arm_name(arm)
    key = f"{base_key}/{index}/output.h5.gz" if base_key else f"{index}/output.h5.gz"
    uri = f"s3://{bucket}/{key}"
    gz_path = arm_dir / "output.h5.gz"
    row = {"arm": arm["arm"], "array_index": index, "uri": uri, "download_rc": 0}
    try:
        client.download_file(bucket, key, str(gz_path))
    except download_errors as exc:
        row["download_rc"] = 1
        row["download_error"] = f"{type(exc).__name__}: {exc}"[-500:]
        return row
    gz_bytes = gz_path.read_bytes()
    (arm_dir / OUTPUT_H5).write_bytes(gzip.decompress(gz_bytes))
    row["output_bytes"] = len(gz_bytes)
    return row


def download_outputs(manifest: dict[str, Any], prefix: str, run_root: Path) -> list[dict[str, Any]]:
    rows = []
    array_size = int(manifest["array_size"])
    client, download_errors = s3_client_and_errors()
    bucket, base_key = parse_s3_prefix(prefix)
    for arm in manifest["arms"]:
        arm_dir = prepare_output_directory(run_root / validated_arm_name(arm))
        write_rendered_json(arm_dir / ARM_METADATA_JSON, render_json(metadata_row(arm)))
        rows.append(download_one(client, download_errors, bucket, base_key, arm, arm_dir, array_size))
    write_rendered_json(run_root / "download_rows.json", render_json({"rows": rows}))
    return rows


def metadata_row(arm: dict[str, Any]) -> dict[str, Any]:
    excluded = {"array_index", "arm", "kind", "input_sha256"}
    return {key: value for key, value in arm.items() if key not in excluded}


def read_analysis_rows(run_root: Path) -> list[dict[str, str]]:
    path = run_root / "analysis" / "summary_by_arm.csv"
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def float_value(row: dict[str, Any], key: str) -> float:
    try:
        return float(row.get(key, math.nan) or math.nan)
    except (TypeError, ValueError):
        return math.nan


def finite_values(rows: list[dict[str, Any]], key: str) -> list[float]:
    return [value for value in (float_value(row, key) for row in rows) if math.isfinite(value)]


def distribution(values: list[float]) -> dict[str, float | int]:
    if not values:
        return {"n": 0}
    return {
        "n": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "minimum": min(values),
        "maximum": max(values),
    }


def truthy(row: dict[str, Any], key: str) -> bool:
    return str(row.get(key, "")).lower() == "true"


def count_values(rows: list[dict[str, str]], key: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in rows:
        value = row.get(key, "missing") or "missing"
        counts[value] = counts.get(value, 0) + 1
    return dict(sorted(counts.items()))


def max_finite(rows: list[dict[str, str]], key: str) -> float:
    values = finite_values(rows, key)
    return max(values) if values else math.nan


def json_safe(value: Any) -> Any:
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    return value


def load_optional_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(validate_input_path(path).read_text())


def validate_aws_record(record: dict[str, Any], output_prefix: str, manifest: dict[str, Any]) -> None:
    if not record:
        return
    mismatches = []
    if record.get("output_s3_prefix") != output_prefix:
        mismatches.append("output_s3_prefix")
    if record.get("execution_source_sha") != manifest.get("execution_source_sha"):
        mismatches.append("execution_source_sha")
    if record.get("array_size") != manifest.get("array_size"):
        mismatches.append("array_size")
    if mismatches:
        raise ValueError(
            "AWS record does not match this canary collection; refusing to attribute results: "
            + ",".join(mismatches)
        )


def summarize_by_toxin(rows: list[dict[str, str]]) -> dict[str, Any]:
    toxins = sorted({row.get("toxin_arm", "") for row in rows if row.get("toxin_arm")})
    by_toxin = {}
    for toxin in toxins:
        subset = [row for row in rows if row.get("toxin_arm") == toxin and row.get("analysis_status") == "ok"]
        causes: dict[str, int] = {}
        for row in subset:
            cause = row.get("termination_cause", "unknown") or "unknown"
            causes[cause] = causes.get(cause, 0) + 1
        by_toxin[toxin] = {
            "completed_analysis_rows": len(subset),
            "inductions": distribution(finite_values(subset, "prophage_inductions")),
            "inducible_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_inducible_per_bacterium_day")
            ),
            "community_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_community_per_bacterium_day")
            ),
            "inducible_hazard_per_s": distribution(finite_values(subset, "inducible_hazard_per_s")),
            "termination_time_s": distribution(finite_values(subset, "termination_time_s")),
            "termination_causes": causes,
            "lopez_context_class_counts": count_values(subset, "lopez_context_class"),
            "depaepe_mouse_hazard_class_counts": count_values(subset, "depaepe_mouse_hazard_class"),
            "mitc_exvivo_hazard_class_counts": count_values(subset, "mitc_exvivo_hazard_class"),
            "community_rate_integration_abs_error_max": max_finite(subset, "community_rate_integration_abs_error"),
            "inducible_rate_integration_abs_error_max": max_finite(subset, "inducible_rate_integration_abs_error"),
        }
    return by_toxin


def paired_row_index(rows: list[dict[str, str]]) -> dict[tuple[str, int], dict[str, str]]:
    return {
        (row.get("toxin_arm", ""), int(float(row.get("seed", "0") or 0))): row
        for row in rows
        if row.get("seed")
    }


def paired_deltas(
    indexed: dict[tuple[str, int], dict[str, str]],
    left: str,
    right: str,
) -> tuple[list[float], list[float]]:
    induction_deltas = []
    rate_deltas = []
    for (toxin, seed), row in indexed.items():
        if toxin != left or (right, seed) not in indexed:
            continue
        other = indexed[(right, seed)]
        if row.get("analysis_status") != "ok" or other.get("analysis_status") != "ok":
            continue
        induction_deltas.append(float_value(row, "prophage_inductions") - float_value(other, "prophage_inductions"))
        rate_deltas.append(
            float_value(row, "prophage_rate_inducible_per_bacterium_day")
            - float_value(other, "prophage_rate_inducible_per_bacterium_day")
        )
    return induction_deltas, rate_deltas


def paired_contrasts(rows: list[dict[str, str]]) -> dict[str, Any]:
    indexed = paired_row_index(rows)
    contrasts = {}
    for left, right, label in [
        ("cole2", "null", "cole2_minus_null"),
        ("cole2", "cole2_kill_null", "cole2_minus_kill_null"),
    ]:
        induction_deltas, rate_deltas = paired_deltas(indexed, left, right)
        contrasts[label] = {
            "paired_seed_count": len(induction_deltas),
            "induction_delta": distribution(induction_deltas),
            "inducible_rate_delta_per_bacterium_day": distribution(rate_deltas),
        }
    return contrasts


def read_arm_timeseries(run_root: Path, arm_name: str) -> list[dict[str, str]]:
    if not ARM_NAME_RE.fullmatch(arm_name):
        raise ValueError(f"unsafe arm name for timeseries read: {arm_name!r}")
    path = validate_input_path(run_root / arm_name / "summary.csv")
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def row_at_or_before(rows: list[dict[str, str]], time_s: float) -> dict[str, str] | None:
    eligible = [row for row in rows if float_value(row, "time_s") <= time_s + 1e-6]
    if not eligible:
        return None
    return max(eligible, key=lambda row: float_value(row, "time_s"))


def cumulative_rate_per_day(row: dict[str, str], exposure_key: str) -> float:
    inductions = float_value(row, "prophage_inductions")
    exposure = float_value(row, exposure_key)
    if not math.isfinite(inductions) or not math.isfinite(exposure) or exposure <= 0.0:
        return math.nan
    return inductions / exposure * 86400.0


def common_window_metrics(
    left_rows: list[dict[str, str]],
    right_rows: list[dict[str, str]],
) -> dict[str, float] | None:
    if not left_rows or not right_rows:
        return None
    end_time = min(float_value(left_rows[-1], "time_s"), float_value(right_rows[-1], "time_s"))
    if not math.isfinite(end_time) or end_time <= 0.0:
        return None
    left = row_at_or_before(left_rows, end_time)
    right = row_at_or_before(right_rows, end_time)
    if left is None or right is None:
        return None
    return {
        "time_s": end_time,
        "left_inductions": float_value(left, "prophage_inductions"),
        "right_inductions": float_value(right, "prophage_inductions"),
        "left_inducible_rate": cumulative_rate_per_day(left, "prophage_inducible_bacterium_seconds"),
        "right_inducible_rate": cumulative_rate_per_day(right, "prophage_inducible_bacterium_seconds"),
        "left_community_rate": cumulative_rate_per_day(left, "prophage_bacterium_seconds"),
        "right_community_rate": cumulative_rate_per_day(right, "prophage_bacterium_seconds"),
    }


def complete_pairs(
    indexed: dict[tuple[str, int], dict[str, str]],
    left_name: str,
    right_name: str,
) -> list[tuple[dict[str, str], dict[str, str]]]:
    pairs = []
    for (toxin, seed), left in indexed.items():
        if toxin != left_name or (right_name, seed) not in indexed:
            continue
        right = indexed[(right_name, seed)]
        if left.get("analysis_status") == "ok" and right.get("analysis_status") == "ok":
            pairs.append((left, right))
    return pairs


def append_finite(values: list[float], value: float) -> None:
    if math.isfinite(value):
        values.append(value)


def metric_deltas(
    pairs: list[tuple[dict[str, str], dict[str, str]]],
    series_for: Any,
) -> dict[str, list[float]]:
    deltas = {
        "inductions": [],
        "inducible_rates": [],
        "community_rates": [],
        "common_times": [],
    }
    for left, right in pairs:
        metrics = common_window_metrics(series_for(left), series_for(right))
        if metrics is None:
            continue
        append_finite(deltas["inductions"], metrics["left_inductions"] - metrics["right_inductions"])
        append_finite(deltas["inducible_rates"], metrics["left_inducible_rate"] - metrics["right_inducible_rate"])
        append_finite(deltas["community_rates"], metrics["left_community_rate"] - metrics["right_community_rate"])
        deltas["common_times"].append(metrics["time_s"])
    return deltas


def paired_common_window_contrasts(rows: list[dict[str, str]], run_root: Path) -> dict[str, Any]:
    indexed = paired_row_index(rows)
    timeseries: dict[str, list[dict[str, str]]] = {}

    def arm_series(row: dict[str, str]) -> list[dict[str, str]]:
        arm = row.get("arm", "")
        if arm not in timeseries:
            timeseries[arm] = read_arm_timeseries(run_root, arm)
        return timeseries[arm]

    contrasts = {}
    for left_name, right_name, label in [
        ("cole2", "null", "cole2_minus_null"),
        ("cole2", "cole2_kill_null", "cole2_minus_kill_null"),
    ]:
        pairs = complete_pairs(indexed, left_name, right_name)
        deltas = metric_deltas(pairs, arm_series)
        contrasts[label] = {
            "paired_seed_count": len(deltas["inductions"]),
            "common_window_time_s": distribution(deltas["common_times"]),
            "induction_delta": distribution(deltas["inductions"]),
            "inducible_rate_delta_per_bacterium_day": distribution(deltas["inducible_rates"]),
            "community_rate_delta_per_bacterium_day": distribution(deltas["community_rates"]),
        }
    return contrasts


def identity_completeness(rows: list[dict[str, str]], manifest: dict[str, Any]) -> dict[str, Any]:
    expected_sha = str(manifest.get("execution_source_sha", ""))
    ok_rows = [row for row in rows if row.get("analysis_status") == "ok"]
    sha_mismatches = sorted(
        row.get("arm", "")
        for row in ok_rows
        if row.get("git_sha") and not expected_sha.startswith(str(row.get("git_sha")))
    )
    missing_sha = sorted(row.get("arm", "") for row in ok_rows if not row.get("git_sha"))
    expected_names = {str(arm.get("arm")) for arm in manifest.get("arms", [])}
    ok_analyzed = {row.get("arm") for row in ok_rows}
    incomplete_arms = sorted(
        str(arm.get("arm")) for arm in manifest.get("arms", []) if str(arm.get("arm")) not in ok_analyzed
    )
    return {
        "observed_execution_git_shas": sorted({str(row.get("git_sha")) for row in ok_rows if row.get("git_sha")}),
        "execution_sha_mismatch_count": len(sha_mismatches),
        "execution_sha_mismatch_arms": sha_mismatches,
        "execution_sha_missing_arms": missing_sha,
        "incomplete_analysis_count": len(incomplete_arms),
        "incomplete_analysis_arms": incomplete_arms,
        "expected_arm_count": len(expected_names),
    }


def summarize_rows(
    rows: list[dict[str, str]],
    download_rows: list[dict[str, Any]],
    manifest: dict[str, Any],
    run_root: Path,
    aws_record: dict[str, Any] | None = None,
) -> dict[str, Any]:
    return {
        "package": manifest.get("package"),
        "execution_source_sha": manifest.get("execution_source_sha"),
        **identity_completeness(rows, manifest),
        "array_size": manifest.get("array_size"),
        "paired_seed_count": manifest.get("paired_seed_count"),
        "canary_cell": manifest.get("canary_cell"),
        "download_success_count": sum(1 for row in download_rows if row.get("download_rc") == 0),
        "download_failure_count": sum(1 for row in download_rows if row.get("download_rc") != 0),
        "analysis_ok_count": sum(1 for row in rows if row.get("analysis_status") == "ok"),
        "false_zero_violation_count": sum(1 for row in rows if truthy(row, "false_zero_rate_violation")),
        "scope_metadata_violation_count": sum(1 for row in rows if truthy(row, "scope_metadata_violation")),
        "by_toxin_arm": summarize_by_toxin(rows),
        "paired_contrasts_final_window_descriptive": paired_contrasts(rows),
        "paired_contrasts_common_window": paired_common_window_contrasts(rows, run_root),
        "aws_record": aws_record or {},
        "full_factorial_authorized": False,
    }


def termination_interpretation(summary: dict[str, Any]) -> str:
    expected = int(summary.get("expected_arm_count") or 0)
    guard_count = 0
    terminal_rows = 0
    for values in summary.get("by_toxin_arm", {}).values():
        causes = values.get("termination_causes", {})
        guard_count += int(causes.get("dysbiosis_guard", 0))
        terminal_rows += sum(int(count) for count in causes.values())
    if expected > 0 and terminal_rows == expected and guard_count == expected:
        return (
            "Every arm in this canary terminated through the dysbiosis-density guard before its configured horizon; "
            "common-window truncation is therefore required for paired interpretation."
        )
    return (
        "Termination causes are heterogeneous or incomplete; inspect per-arm termination provenance and use "
        "common-window truncation rather than final-count comparisons."
    )


def render_ledger(summary: dict[str, Any]) -> str:
    lines = [
        "# Spec 14 prophage one-cell canary ledger",
        "",
        "Scope: operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.",
        "",
        f"Execution SHA: `{summary.get('execution_source_sha')}`",
        f"Cell: `{json.dumps(summary.get('canary_cell'), sort_keys=True)}`",
        "",
        "## AWS identity",
        "",
    ]
    aws_record = summary.get("aws_record", {})
    for key, label in [
        ("array_job_id", "Array job"),
        ("job_definition", "Job definition"),
        ("image", "Digest-pinned image"),
        ("input_s3_prefix", "Input prefix"),
        ("output_s3_prefix", "Output prefix"),
    ]:
        if aws_record.get(key):
            lines.append(f"- {label}: `{aws_record[key]}`")
    lines += [
        "",
        "## Measured completion and guardrails",
        "",
        f"- Array size: {summary.get('array_size')} arms across {summary.get('paired_seed_count')} paired seeds.",
        f"- Downloads succeeded: {summary.get('download_success_count')}; failed: {summary.get('download_failure_count')}.",
        f"- Analyzer-ok rows: {summary.get('analysis_ok_count')}/{summary.get('expected_arm_count')}.",
        f"- Incomplete analyses: {summary.get('incomplete_analysis_count')}.",
        f"- Execution-SHA mismatches: {summary.get('execution_sha_mismatch_count')}; missing SHA rows: {len(summary.get('execution_sha_missing_arms', []))}.",
        f"- False-zero violations: {summary.get('false_zero_violation_count')}.",
        f"- Scope-metadata violations: {summary.get('scope_metadata_violation_count')}.",
        "",
        "## Measured toxin-arm distributions",
        "",
        "| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | causes |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for toxin, values in sorted(summary.get("by_toxin_arm", {}).items()):
        inductions = values["inductions"]
        rates = values["inducible_rate_per_bacterium_day"]
        lines.append(
            f"| {toxin} | {inductions.get('n', 0)} | {inductions.get('median', math.nan):.6g} "
            f"[{inductions.get('minimum', math.nan):.6g},{inductions.get('maximum', math.nan):.6g}] | "
            f"{rates.get('median', math.nan):.6g} | "
            f"{values.get('termination_time_s', {}).get('median', math.nan):.6g} | "
            f"{json.dumps(values.get('termination_causes', {}), sort_keys=True)} |"
        )
    lines += [
        "",
        "## Literature-bound classifications",
        "",
        "| arm | inducible hazard median /s | Lopez context | De Paepe mouse | MitC ex vivo | max rate-integration error |",
        "|---|---:|---|---|---|---:|",
    ]
    for toxin, values in sorted(summary.get("by_toxin_arm", {}).items()):
        hazard = values.get("inducible_hazard_per_s", {})
        max_error = max(
            values.get("community_rate_integration_abs_error_max", math.nan),
            values.get("inducible_rate_integration_abs_error_max", math.nan),
        )
        lines.append(
            f"| {toxin} | {hazard.get('median', math.nan):.6g} | "
            f"{json.dumps(values.get('lopez_context_class_counts', {}), sort_keys=True)} | "
            f"{json.dumps(values.get('depaepe_mouse_hazard_class_counts', {}), sort_keys=True)} | "
            f"{json.dumps(values.get('mitc_exvivo_hazard_class_counts', {}), sort_keys=True)} | "
            f"{max_error:.6g} |"
        )
    lines += [
        "",
        "## Paired-seed common-window contrasts",
        "",
        "These inferential contrasts truncate each pair at `min(t_end_treatment, t_end_control)` because dysbiosis-guard termination times differ across arms. Final-window values in the machine-readable summary are descriptive only and are not count-comparable across unequal durations.",
        "",
        "```json",
        json.dumps(summary.get("paired_contrasts_common_window", {}), indent=1, sort_keys=True),
        "```",
        "",
        "## Interpretation boundaries",
        "",
        "- Measured: completion counts, guardrail violations, paired distributions, and contrasts at the execution SHA above.",
        "- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.",
        "- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.",
        "- Kill-null zeroes receptor mortality and bacteriocin SOS cross-induction while retaining nuclease exposure in the prophage DNA-damage Hill term; it is a sublethal-damage probe, not a prophage-damage-negative control.",
        f"- {termination_interpretation(summary)}",
        "- The full factorial remains unauthorized pending user review of this canary.",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = load_manifest(args.package_dir)
    prefix = checked_s3_prefix(args.s3_output_prefix)
    run_root = prepare_output_directory(args.run_root)
    reject_unexpected_arm_dirs(run_root, expected_arm_names(manifest))
    if args.skip_download:
        download_rows = []
    else:
        download_rows = download_outputs(manifest, prefix, run_root)
    aws_record = load_optional_json(args.aws_record)
    validate_aws_record(aws_record, prefix, manifest)
    analysis_rc = analyze_main(["--run-root", str(run_root)])
    rows = read_analysis_rows(run_root)
    summary = summarize_rows(rows, download_rows, manifest, run_root, aws_record)
    write_text_file(
        args.summary_json,
        json.dumps(json_safe(summary), indent=1, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    write_text_file(args.ledger, render_ledger(summary), allow_external=True)
    print(
        f"canary summary: downloads={summary['download_success_count']}/{summary['array_size']} "
        f"false_zero={summary['false_zero_violation_count']} scope={summary['scope_metadata_violation_count']}"
    )
    failed = (
        analysis_rc
        or summary["download_failure_count"]
        or summary["incomplete_analysis_count"]
        or summary["execution_sha_mismatch_count"]
        or summary["execution_sha_missing_arms"]
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
