#!/usr/bin/env python3
"""Summarize the bounded human-vivo runtime canary from its committed snapshot.

This readout is offline and deterministic: it reads the lightweight committed
snapshot, AWS identity record, and prioritized-core prelaunch manifest.  It
never downloads raw HDF5, submits Batch jobs, or authorizes the 4,200-arm core.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from validate_core_v2_prelaunch import (
    PR528_HUMAN_VIVO_MAX_BATCH_S,
    PR528_HUMAN_VIVO_MEAN_BATCH_S,
)

ROOT = Path(__file__).resolve().parent
SNAPSHOT = ROOT / "human_vivo_runtime_canary_snapshot"
AWS_RECORD = ROOT / "HUMAN_VIVO_RUNTIME_CANARY_AWS_RECORD.json"
CORE_PRELAUNCH = ROOT / "PROPHAGE_CORE_V2_PRELAUNCH_MANIFEST.json"
OUTPUT_MD = ROOT / "HUMAN_VIVO_RUNTIME_CANARY_READOUT.md"
OUTPUT_JSON = ROOT / "HUMAN_VIVO_RUNTIME_CANARY_READOUT.json"
SPOT_USD_PER_G5_2XLARGE_HOUR = 0.42
COMMUNITY_COUNT_IN_CORE = 2
CONCURRENT_GPU_SLOTS = 2
TOXIN_ORDER = ("null", "cole2", "cole1")
B12_ORDER = ("1pM", "1uM")
ARM_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot-dir", type=Path, default=SNAPSHOT)
    parser.add_argument("--aws-record", type=Path, default=AWS_RECORD)
    parser.add_argument("--core-prelaunch", type=Path, default=CORE_PRELAUNCH)
    parser.add_argument("--output-md", type=Path, default=OUTPUT_MD)
    parser.add_argument("--output-json", type=Path, default=OUTPUT_JSON)
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def read_rows(path: Path) -> list[dict[str, str]]:
    with validate_input_path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def optional_float(row: dict[str, Any], key: str) -> float:
    try:
        value = float(row.get(key, math.nan))
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


def finite_values(rows: Iterable[dict[str, Any]], key: str) -> list[float]:
    return [value for row in rows if math.isfinite(value := optional_float(row, key))]


def distribution(values: Iterable[float]) -> dict[str, float | int]:
    ordered = sorted(value for value in values if math.isfinite(value))
    if not ordered:
        return {"n": 0}
    return {
        "n": len(ordered),
        "minimum": min(ordered),
        "median": statistics.median(ordered),
        "mean": statistics.fmean(ordered),
        "maximum": max(ordered),
    }


def ratio_or_none(numerator: float | None, denominator: float) -> float | None:
    if numerator is None or math.isclose(denominator, 0.0, rel_tol=0.0, abs_tol=1e-15):
        return None
    return numerator / denominator


def format_optional(value: Any, digits: str) -> str:
    if value is None:
        return "unmeasured"
    try:
        return format(float(value), digits)
    except (TypeError, ValueError):
        return "unmeasured"


def merge_analysis_rows(
    analysis_rows: list[dict[str, str]],
    runtime_rows: list[dict[str, Any]],
    snapshot_dir: Path,
) -> tuple[list[dict[str, Any]], set[str]]:
    runtime_by_arm = {row["arm"]: row for row in runtime_rows}
    rows = []
    provenance_shas = set()
    for row in analysis_rows:
        arm = row["arm"]
        if not ARM_NAME_RE.fullmatch(arm):
            raise ValueError(f"unsafe arm name in analysis snapshot: {arm!r}")
        runtime = runtime_by_arm.get(arm, {})
        provenance_path = snapshot_dir / arm / "provenance.json"
        provenance = read_json(provenance_path) if provenance_path.exists() else {}
        merged = dict(row)
        merged["batch_status"] = str(runtime.get("status", "missing_batch_runtime"))
        merged["batch_gpu_wall_clock_s"] = optional_float(runtime, "gpu_wall_clock_s")
        merged["batch_gpu_wall_clock_hours"] = optional_float(runtime, "gpu_wall_clock_hours")
        merged["termination_wall_seconds"] = optional_float(provenance, "termination_wall_seconds")
        if math.isfinite(merged["batch_gpu_wall_clock_s"]) and math.isfinite(merged["termination_wall_seconds"]):
            merged["batch_overhead_s"] = merged["batch_gpu_wall_clock_s"] - merged["termination_wall_seconds"]
        else:
            merged["batch_overhead_s"] = math.nan
        merged["git_sha_full"] = str(provenance.get("git_sha", ""))
        if merged["git_sha_full"]:
            provenance_shas.add(merged["git_sha_full"])
        rows.append(merged)
    return rows, provenance_shas


def completion_checks(
    rows: list[dict[str, Any]],
    download_rows: list[dict[str, Any]],
    expected_sha: str,
    provenance_shas: set[str],
) -> dict[str, Any]:
    checks = {
        "analysis_rows": len(rows),
        "all_analyses_ok": all(row.get("analysis_status") == "ok" for row in rows),
        "all_batches_succeeded": all(row.get("batch_status") == "SUCCEEDED" for row in rows),
        "all_downloads_succeeded": all(int(row["download_rc"]) == 0 for row in download_rows),
        "single_clean_execution_sha": (
            sum(1 for row in rows if row.get("git_sha_full")) == len(rows) and provenance_shas == {expected_sha}
        ),
        "all_horizon_reached": all(row.get("termination_cause") == "horizon_reached" for row in rows),
        "all_full_10_day_horizon": all(
            math.isclose(optional_float(row, "termination_time_s"), 864000.0, rel_tol=0.0, abs_tol=1e-9) for row in rows
        ),
        "all_explicit_prophage_inductions_nonzero": all(optional_float(row, "prophage_inductions") > 0.0 for row in rows),
        "all_locked_transfer_coeff": all(
            math.isclose(optional_float(row, "carbon_epithelial_transfer_coeff_m_per_s"), 8.55102e-7, rel_tol=0.0, abs_tol=1e-15)
            for row in rows
        ),
        "all_v2_locked_operating_point": all(row.get("operating_point_version") == "v2_locked" for row in rows),
        "all_human_commensal_vivo": all(
            row.get("community_context") == "human_commensal" and row.get("physical_regime") == "vivo" for row in rows
        ),
    }
    checks["all_gates_passed"] = len(rows) == 12 and all(
        value for key, value in checks.items() if key != "analysis_rows"
    )
    return checks


def build_summary(snapshot_dir: Path, aws_record_path: Path, core_prelaunch_path: Path) -> dict[str, Any]:
    analysis_rows = read_rows(snapshot_dir / "analysis" / "summary_by_arm.csv")
    runtime_rows = read_json(snapshot_dir / "batch_runtime_rows.json")["rows"]
    download_rows = read_json(snapshot_dir / "download_rows.json")["rows"]
    checkpoint_rows = read_json(snapshot_dir / "checkpoint_storage_rows.json")["rows"]
    aws_record = read_json(aws_record_path)
    core_prelaunch = read_json(core_prelaunch_path)

    rows, provenance_shas = merge_analysis_rows(analysis_rows, runtime_rows, snapshot_dir)

    expected_sha = str(aws_record["execution_source_sha"])
    checks = completion_checks(rows, download_rows, expected_sha, provenance_shas)

    batch_hours = finite_values(rows, "batch_gpu_wall_clock_hours")
    batch_seconds = finite_values(rows, "batch_gpu_wall_clock_s")
    internal_seconds = finite_values(rows, "termination_wall_seconds")
    overhead_seconds = finite_values(rows, "batch_overhead_s")
    measured_median_h = statistics.median(batch_hours) if batch_hours else None
    measured_median_s = statistics.median(batch_seconds) if batch_seconds else None
    measured_median_internal_s = statistics.median(internal_seconds) if internal_seconds else None
    total_batch_hours = sum(batch_hours) if batch_hours else None
    total_batch_cost = total_batch_hours * SPOT_USD_PER_G5_2XLARGE_HOUR if total_batch_hours is not None else None
    measured_batch_runtime_rows = len(batch_hours)
    missing_batch_runtime_rows = len(rows) - measured_batch_runtime_rows

    estimate = core_prelaunch["runtime_estimate"]
    vivo_shard = estimate["shards"]["vivo_core"]
    targeted_shard = estimate["shards"]["vivo_targeted_sublethal"]
    prior_blended_central_h = float(vivo_shard["central_runtime_s_per_arm"]) / 3600.0
    prior_blended_high_h = float(vivo_shard["high_runtime_s_per_arm"]) / 3600.0
    prior_human_central_h = PR528_HUMAN_VIVO_MEAN_BATCH_S / 3600.0
    prior_human_high_h = PR528_HUMAN_VIVO_MAX_BATCH_S / 3600.0
    human_vivo_core_arms = int(vivo_shard["array_size"]) // COMMUNITY_COUNT_IN_CORE
    human_targeted_arms = int(targeted_shard["array_size"]) // COMMUNITY_COUNT_IN_CORE
    human_vivo_arms = human_vivo_core_arms + human_targeted_arms
    prior_human_central_gpu_h = human_vivo_arms * prior_human_central_h
    core_substitution: dict[str, Any] = {
        "assumption": (
            "Human-community vivo_core and vivo_targeted_sublethal arms scale like the sampled "
            "inducible-lysogen null/cole2/cole1 arms; murine vivo, vitro, and acute-SOS shards remain "
            "at their prelaunch central scenario values."
        ),
        "basis": "inferred planning substitution, not a measurement of unsampled cells and not a bound",
        "human_vivo_core_arms": human_vivo_core_arms,
        "human_targeted_sublethal_arms": human_targeted_arms,
        "prior_human_central_gpu_hours": prior_human_central_gpu_h,
    }
    if measured_median_h is not None:
        measured_human_gpu_h = human_vivo_arms * measured_median_h
        substituted_total_gpu_h = (
            float(estimate["total_central_gpu_hours"]) - prior_human_central_gpu_h + measured_human_gpu_h
        )
        core_substitution.update(
            {
                "measured_substituted_human_gpu_hours": measured_human_gpu_h,
                "delta_gpu_hours_vs_prelaunch_central": measured_human_gpu_h - prior_human_central_gpu_h,
                "total_gpu_hours": substituted_total_gpu_h,
                "cost_usd_at_spot_table": substituted_total_gpu_h * SPOT_USD_PER_G5_2XLARGE_HOUR,
                "wall_hours_at_two_concurrent_gpus": substituted_total_gpu_h / CONCURRENT_GPU_SLOTS,
                "wall_days_at_two_concurrent_gpus": substituted_total_gpu_h / CONCURRENT_GPU_SLOTS / 24.0,
            }
        )

    by_condition = []
    for b12 in B12_ORDER:
        for toxin in TOXIN_ORDER:
            selected = [row for row in rows if row["b12_label"] == b12 and row["toxin_arm"] == toxin]
            by_condition.append(
                {
                    "b12_label": b12,
                    "toxin_arm": toxin,
                    "n": len(selected),
                    "batch_gpu_hours": distribution(row["batch_gpu_wall_clock_hours"] for row in selected),
                    "internal_wall_seconds": distribution(row["termination_wall_seconds"] for row in selected),
                    "prophage_inductions": distribution(optional_float(row, "prophage_inductions") for row in selected),
                    "mortality_lysis": distribution(optional_float(row, "mortality_lysis") for row in selected),
                    "mortality_colicin": distribution(optional_float(row, "mortality_colicin") for row in selected),
                    "virions_released": distribution(optional_float(row, "virions_released") for row in selected),
                }
            )

    return {
        "package": aws_record["package"],
        "array_job_id": aws_record["array_job_id"],
        "run_id": aws_record["run_id"],
        "execution_source_sha": expected_sha,
        "image": aws_record["image"],
        "input_s3_prefix": aws_record["input_s3_prefix"],
        "output_s3_prefix": aws_record["output_s3_prefix"],
        "aws_identity": {
            "job_definition": aws_record["job_definition"],
            "job_queue": aws_record["job_queue"],
            "job_name": aws_record["job_name"],
        },
        "checks": checks,
        "runtime": {
            "batch_gpu_hours_per_arm": distribution(batch_hours),
            "batch_gpu_hours_total": total_batch_hours,
            "batch_cost_usd_at_spot_table": total_batch_cost,
            "batch_runtime_measured_row_count": measured_batch_runtime_rows,
            "batch_runtime_missing_row_count": missing_batch_runtime_rows,
            "batch_gpu_hours_total_is_partial": missing_batch_runtime_rows > 0,
            "internal_simulation_wall_seconds_per_arm": distribution(internal_seconds),
            "batch_overhead_seconds_per_arm": distribution(overhead_seconds),
            "median_batch_seconds_per_arm": measured_median_s,
            "median_internal_seconds_per_arm": measured_median_internal_s,
            "simulated_horizon_s": 864000.0,
        },
        "core_v2_runtime_comparison": {
            "prelaunch_blended_central_runtime_s_per_vivo_arm": float(vivo_shard["central_runtime_s_per_arm"]),
            "prelaunch_blended_high_runtime_s_per_vivo_arm": float(vivo_shard["high_runtime_s_per_arm"]),
            "prelaunch_human_central_runtime_s_per_vivo_arm": PR528_HUMAN_VIVO_MEAN_BATCH_S,
            "prelaunch_human_high_runtime_s_per_vivo_arm": PR528_HUMAN_VIVO_MAX_BATCH_S,
            "measured_median_batch_runtime_s_per_arm": measured_median_s,
            "measured_over_prelaunch_blended_central_ratio": ratio_or_none(measured_median_h, prior_blended_central_h),
            "measured_over_prelaunch_blended_high_ratio": ratio_or_none(measured_median_h, prior_blended_high_h),
            "measured_over_prelaunch_human_central_ratio": ratio_or_none(measured_median_h, prior_human_central_h),
            "measured_over_prelaunch_human_high_ratio": ratio_or_none(measured_median_h, prior_human_high_h),
            "prelaunch_total_central_gpu_hours": float(estimate["total_central_gpu_hours"]),
            "prelaunch_total_central_cost_usd": float(estimate["cost_usd_central"]),
            "prelaunch_total_high_gpu_hours": float(estimate["total_high_gpu_hours"]),
            "prelaunch_total_high_cost_usd": float(estimate["cost_usd_high_scenario"]),
            "measured_substitution": core_substitution,
        },
        "by_condition": by_condition,
        "checkpoint_storage": {
            "object_count": sum(int(row["object_count"]) for row in checkpoint_rows),
            "bytes": sum(int(row["bytes"]) for row in checkpoint_rows),
            "inventory_error_count": sum(int(row["inventory_rc"]) != 0 for row in checkpoint_rows),
        },
        "raw_hdf5_committed": False,
        "full_4200_arm_core_authorized": False,
        "full_4200_arm_core_submitted": False,
    }


def render_markdown(summary: dict[str, Any]) -> str:
    runtime = summary["runtime"]
    comparison = summary["core_v2_runtime_comparison"]
    substitution = comparison["measured_substitution"]
    batch = runtime["batch_gpu_hours_per_arm"]
    overhead = runtime["batch_overhead_seconds_per_arm"]
    if runtime["batch_gpu_hours_total_is_partial"]:
        batch_total_line = (
            f"- Partial measured Batch total across {runtime['batch_runtime_measured_row_count']}/{summary['checks']['analysis_rows']} arms: "
            f"{format_optional(runtime['batch_gpu_hours_total'], '.6f')} GPU-h "
            f"(${format_optional(runtime['batch_cost_usd_at_spot_table'], '.2f')} table price); "
            f"missing usable Batch timing rows: {runtime['batch_runtime_missing_row_count']}."
        )
    else:
        batch_total_line = (
            f"- Canary total: {format_optional(runtime['batch_gpu_hours_total'], '.6f')} GPU-h "
            f"(${format_optional(runtime['batch_cost_usd_at_spot_table'], '.2f')} at the declared $0.42/g5.2xlarge-h Spot table price)."
        )
    lines = [
        "# Human-vivo runtime canary readout",
        "",
        "Scope: bounded 12-arm locked-physics runtime canary only. This artifact does not authorize or launch the 4,200-arm Prophage Core v2.",
        "",
        "## Identity and completion",
        "",
        f"- Execution SHA: `{summary['execution_source_sha']}`",
        f"- Array job: `{summary['array_job_id']}`; run ID `{summary['run_id']}`",
        f"- Image: `{summary['image']}`",
        f"- Output prefix: `{summary['output_s3_prefix']}`",
        "- Arms: 12 = 2 B12 levels x 3 treatments x 2 seeds; community `human_commensal`, regime `vivo`, producer state `inducible_lysogen`.",
        f"- Completion gates: `{json.dumps(summary['checks'], sort_keys=True)}`",
        "- Raw HDF5 is not committed; the committed snapshot retains lightweight per-arm metadata, provenance, and time-series CSVs.",
        "",
        "## Measured runtime",
        "",
        f"- Batch occupancy: median {format_optional(runtime['median_batch_seconds_per_arm'], '.1f')} s/arm ({format_optional(batch.get('median'), '.6f')} GPU-h/arm), mean {format_optional(batch.get('mean'), '.6f')}, range [{format_optional(batch.get('minimum'), '.6f')}, {format_optional(batch.get('maximum'), '.6f')}] GPU-h/arm.",
        batch_total_line,
        f"- In-container simulation wall: median {format_optional(runtime['median_internal_seconds_per_arm'], '.1f')} s/arm; Batch overhead outside the solver median {format_optional(overhead.get('median'), '.1f')} s/arm.",
        (
            "- Every arm reached the full 864000 s (10 day) horizon; no arm terminated through the dysbiosis-density guard."
            if summary["checks"].get("all_full_10_day_horizon") and summary["checks"].get("all_horizon_reached")
            else "- Horizon completion is incomplete or unproven; inspect the completion gates before using runtime projections."
        ),
        "",
        "| B12 | treatment | n | median Batch GPU-h/arm | median solver s/arm | median prophage inductions | median lysis deaths | median colicin kills |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in summary["by_condition"]:
        lines.append(
            f"| {row['b12_label']} | {row['toxin_arm']} | {row['n']} | "
            f"{format_optional(row['batch_gpu_hours'].get('median'), '.6f')} | {format_optional(row['internal_wall_seconds'].get('median'), '.1f')} | "
            f"{format_optional(row['prophage_inductions'].get('median'), '.6g')} | {format_optional(row['mortality_lysis'].get('median'), '.6g')} | "
            f"{format_optional(row['mortality_colicin'].get('median'), '.6g')} |"
        )
    lines += [
        "",
        "## Prophage Core v2 planning comparison",
        "",
        f"- Prelaunch human-vivo central input: {comparison['prelaunch_human_central_runtime_s_per_vivo_arm']:.1f} s/arm; measured median is {format_optional(comparison['measured_over_prelaunch_human_central_ratio'], '.3f')}x that value.",
        f"- Prelaunch human-vivo maximum input: {comparison['prelaunch_human_high_runtime_s_per_vivo_arm']:.1f} s/arm; measured median is {format_optional(comparison['measured_over_prelaunch_human_high_ratio'], '.3f')}x that value.",
        f"- For context, the blended human+murine shard scenarios are {comparison['prelaunch_blended_central_runtime_s_per_vivo_arm']:.1f} s/arm central and {comparison['prelaunch_blended_high_runtime_s_per_vivo_arm']:.1f} s/arm high; they are not the human-only inputs used for substitution.",
        "",
        "| planning case | total GPU-h | cost at table price | wall at 2 concurrent GPUs |",
        "|---|---:|---:|---:|",
        (
            f"| prelaunch central | {comparison['prelaunch_total_central_gpu_hours']:.3f} | "
            f"${comparison['prelaunch_total_central_cost_usd']:.2f} | "
            f"{comparison['prelaunch_total_central_gpu_hours'] / 2:.1f} h ({comparison['prelaunch_total_central_gpu_hours'] / 48:.2f} d) |"
        ),
        (
            f"| measured human-vivo substitution | {format_optional(substitution.get('total_gpu_hours'), '.3f')} | "
            f"${format_optional(substitution.get('cost_usd_at_spot_table'), '.2f')} | "
            f"{format_optional(substitution.get('wall_hours_at_two_concurrent_gpus'), '.1f')} h ({format_optional(substitution.get('wall_days_at_two_concurrent_gpus'), '.2f')} d) |"
        ),
        (
            f"| prelaunch high scenario | {comparison['prelaunch_total_high_gpu_hours']:.3f} | "
            f"${comparison['prelaunch_total_high_cost_usd']:.2f} | "
            f"{comparison['prelaunch_total_high_gpu_hours'] / 2:.1f} h ({comparison['prelaunch_total_high_gpu_hours'] / 48:.2f} d) |"
        ),
        "",
        "The substitution case assumes the measured median applies to the human half of `vivo_core` (600 arms) and `vivo_targeted_sublethal` (20 arms), while murine vivo, vitro, and acute-SOS shards stay at their prelaunch central scenario values. It is an inferred planning update, not a measurement of unsampled cells and not a bound.",
        "",
        "## Interpretation boundaries",
        "",
        "- Measured: completion, clean execution provenance, locked operating-point metadata, prophage event activity, Batch occupancy runtime, in-container wall time, output/checkpoint inventory, and canary cost at the declared table price.",
        "- Inferred: the human-vivo substitution projection above, because the canary sampled inducible lysogens for null/cole2/cole1 only.",
        "- Hypothesis: any ecological or containment interpretation of the event counts; this canary was a runtime measurement, not a powered effect-size readout.",
        "- The full 4,200-arm Prophage Core v2 remains unauthorized and unsubmitted pending user review.",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = build_summary(args.snapshot_dir, args.aws_record, args.core_prelaunch)
    write_text_file(args.output_json, json.dumps(summary, indent=1, sort_keys=True) + "\n")
    write_text_file(args.output_md, render_markdown(summary))
    print(f"wrote {args.output_md} and {args.output_json}")
    return 0 if summary["checks"]["all_gates_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
