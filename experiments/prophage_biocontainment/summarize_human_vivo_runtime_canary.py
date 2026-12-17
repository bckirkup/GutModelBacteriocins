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
import statistics
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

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


def finite_float(row: dict[str, Any], key: str) -> float:
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f"{key} is not finite for {row.get('arm')}")
    return value


def distribution(values: Iterable[float]) -> dict[str, float | int]:
    ordered = sorted(values)
    if not ordered:
        return {"n": 0}
    return {
        "n": len(ordered),
        "minimum": min(ordered),
        "median": statistics.median(ordered),
        "mean": statistics.fmean(ordered),
        "maximum": max(ordered),
    }


def fmt_hours(value: float) -> str:
    return f"{value:.6g}"


def build_summary(snapshot_dir: Path, aws_record_path: Path, core_prelaunch_path: Path) -> dict[str, Any]:
    analysis_rows = read_rows(snapshot_dir / "analysis" / "summary_by_arm.csv")
    runtime_rows = read_json(snapshot_dir / "batch_runtime_rows.json")["rows"]
    download_rows = read_json(snapshot_dir / "download_rows.json")["rows"]
    checkpoint_rows = read_json(snapshot_dir / "checkpoint_storage_rows.json")["rows"]
    aws_record = read_json(aws_record_path)
    core_prelaunch = read_json(core_prelaunch_path)

    runtime_by_arm = {row["arm"]: row for row in runtime_rows}
    rows = []
    provenance_shas = set()
    for row in analysis_rows:
        arm = row["arm"]
        runtime = runtime_by_arm.get(arm)
        if runtime is None:
            raise ValueError(f"missing Batch runtime row for {arm}")
        provenance = read_json(snapshot_dir / arm / "provenance.json")
        merged = dict(row)
        merged["batch_status"] = str(runtime["status"])
        merged["batch_gpu_wall_clock_s"] = finite_float(runtime, "gpu_wall_clock_s")
        merged["batch_gpu_wall_clock_hours"] = finite_float(runtime, "gpu_wall_clock_hours")
        merged["termination_wall_seconds"] = finite_float(provenance, "termination_wall_seconds")
        merged["batch_overhead_s"] = merged["batch_gpu_wall_clock_s"] - merged["termination_wall_seconds"]
        merged["git_sha_full"] = str(provenance["git_sha"])
        provenance_shas.add(merged["git_sha_full"])
        rows.append(merged)

    expected_sha = str(aws_record["execution_source_sha"])
    checks = {
        "analysis_rows": len(rows),
        "all_analyses_ok": all(row.get("analysis_status") == "ok" for row in rows),
        "all_batches_succeeded": all(row.get("batch_status") == "SUCCEEDED" for row in rows),
        "all_downloads_succeeded": all(int(row["download_rc"]) == 0 for row in download_rows),
        "single_clean_execution_sha": provenance_shas == {expected_sha},
        "all_horizon_reached": all(row.get("termination_cause") == "horizon_reached" for row in rows),
        "all_full_10_day_horizon": all(
            math.isclose(finite_float(row, "termination_time_s"), 864000.0, rel_tol=0.0, abs_tol=1e-9) for row in rows
        ),
        "all_explicit_prophage_inductions_nonzero": all(finite_float(row, "prophage_inductions") > 0.0 for row in rows),
        "all_locked_transfer_coeff": all(
            math.isclose(finite_float(row, "carbon_epithelial_transfer_coeff_m_per_s"), 8.55102e-7, rel_tol=0.0, abs_tol=1e-15)
            for row in rows
        ),
        "all_v2_locked_operating_point": all(row.get("operating_point_version") == "v2_locked" for row in rows),
        "all_human_commensal_vivo": all(
            row.get("community_context") == "human_commensal" and row.get("physical_regime") == "vivo" for row in rows
        ),
    }
    boolean_gates = [value for key, value in checks.items() if key != "analysis_rows"]
    checks["all_gates_passed"] = len(rows) == 12 and all(boolean_gates)

    batch_hours = [row["batch_gpu_wall_clock_hours"] for row in rows]
    internal_seconds = [row["termination_wall_seconds"] for row in rows]
    overhead_seconds = [row["batch_overhead_s"] for row in rows]
    measured_median_h = statistics.median(batch_hours)

    estimate = core_prelaunch["runtime_estimate"]
    vivo_shard = estimate["shards"]["vivo_core"]
    targeted_shard = estimate["shards"]["vivo_targeted_sublethal"]
    prior_vivo_central_h = float(vivo_shard["central_runtime_s_per_arm"]) / 3600.0
    prior_targeted_central_h = float(targeted_shard["central_runtime_s_per_arm"]) / 3600.0
    prior_vivo_high_h = float(vivo_shard["high_runtime_s_per_arm"]) / 3600.0
    human_vivo_core_arms = int(vivo_shard["array_size"]) // COMMUNITY_COUNT_IN_CORE
    human_targeted_arms = int(targeted_shard["array_size"]) // COMMUNITY_COUNT_IN_CORE
    prior_human_central_gpu_h = (
        human_vivo_core_arms * prior_vivo_central_h + human_targeted_arms * prior_targeted_central_h
    )
    measured_human_gpu_h = (human_vivo_core_arms + human_targeted_arms) * measured_median_h
    substituted_total_gpu_h = (
        float(estimate["total_central_gpu_hours"]) - prior_human_central_gpu_h + measured_human_gpu_h
    )
    core_substitution = {
        "assumption": (
            "Human-community vivo_core and vivo_targeted_sublethal arms scale like the sampled "
            "inducible-lysogen null/cole2/cole1 arms; murine vivo, vitro, and acute-SOS shards remain "
            "at their prelaunch central scenario values."
        ),
        "basis": "inferred planning substitution, not a measurement of unsampled cells and not a bound",
        "human_vivo_core_arms": human_vivo_core_arms,
        "human_targeted_sublethal_arms": human_targeted_arms,
        "prior_human_central_gpu_hours": prior_human_central_gpu_h,
        "measured_substituted_human_gpu_hours": measured_human_gpu_h,
        "delta_gpu_hours_vs_prelaunch_central": measured_human_gpu_h - prior_human_central_gpu_h,
        "total_gpu_hours": substituted_total_gpu_h,
        "cost_usd_at_spot_table": substituted_total_gpu_h * SPOT_USD_PER_G5_2XLARGE_HOUR,
        "wall_hours_at_two_concurrent_gpus": substituted_total_gpu_h / CONCURRENT_GPU_SLOTS,
        "wall_days_at_two_concurrent_gpus": substituted_total_gpu_h / CONCURRENT_GPU_SLOTS / 24.0,
    }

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
                    "prophage_inductions": distribution(finite_float(row, "prophage_inductions") for row in selected),
                    "mortality_lysis": distribution(finite_float(row, "mortality_lysis") for row in selected),
                    "mortality_colicin": distribution(finite_float(row, "mortality_colicin") for row in selected),
                    "virions_released": distribution(finite_float(row, "virions_released") for row in selected),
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
            "batch_gpu_hours_total": sum(batch_hours),
            "batch_cost_usd_at_spot_table": sum(batch_hours) * SPOT_USD_PER_G5_2XLARGE_HOUR,
            "internal_simulation_wall_seconds_per_arm": distribution(internal_seconds),
            "batch_overhead_seconds_per_arm": distribution(overhead_seconds),
            "median_batch_seconds_per_arm": statistics.median(row["batch_gpu_wall_clock_s"] for row in rows),
            "median_internal_seconds_per_arm": statistics.median(internal_seconds),
            "simulated_horizon_s": 864000.0,
        },
        "core_v2_runtime_comparison": {
            "prelaunch_central_runtime_s_per_vivo_arm": float(vivo_shard["central_runtime_s_per_arm"]),
            "prelaunch_high_runtime_s_per_vivo_arm": float(vivo_shard["high_runtime_s_per_arm"]),
            "measured_median_batch_runtime_s_per_arm": statistics.median(row["batch_gpu_wall_clock_s"] for row in rows),
            "measured_over_prelaunch_central_ratio": measured_median_h / prior_vivo_central_h,
            "measured_over_prelaunch_high_ratio": measured_median_h / prior_vivo_high_h,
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
        f"- Batch occupancy: median {runtime['median_batch_seconds_per_arm']:.1f} s/arm ({batch['median']:.6f} GPU-h/arm), mean {batch['mean']:.6f}, range [{batch['minimum']:.6f}, {batch['maximum']:.6f}] GPU-h/arm.",
        f"- Canary total: {runtime['batch_gpu_hours_total']:.6f} GPU-h (${runtime['batch_cost_usd_at_spot_table']:.2f} at the declared $0.42/g5.2xlarge-h Spot table price).",
        f"- In-container simulation wall: median {runtime['median_internal_seconds_per_arm']:.1f} s/arm; Batch overhead outside the solver median {overhead['median']:.1f} s/arm.",
        "- Every arm reached the full 864000 s (10 day) horizon; no arm terminated through the dysbiosis-density guard.",
        "",
        "| B12 | treatment | n | median Batch GPU-h/arm | median solver s/arm | median prophage inductions | median lysis deaths | median colicin kills |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in summary["by_condition"]:
        lines.append(
            f"| {row['b12_label']} | {row['toxin_arm']} | {row['n']} | "
            f"{row['batch_gpu_hours']['median']:.6f} | {row['internal_wall_seconds']['median']:.1f} | "
            f"{row['prophage_inductions']['median']:.6g} | {row['mortality_lysis']['median']:.6g} | "
            f"{row['mortality_colicin']['median']:.6g} |"
        )
    lines += [
        "",
        "## Prophage Core v2 planning comparison",
        "",
        f"- Prelaunch central vivo runtime assumption: {comparison['prelaunch_central_runtime_s_per_vivo_arm']:.1f} s/arm; measured median is {comparison['measured_over_prelaunch_central_ratio']:.3f}x that value.",
        f"- Prelaunch high vivo runtime scenario: {comparison['prelaunch_high_runtime_s_per_vivo_arm']:.1f} s/arm; measured median is {comparison['measured_over_prelaunch_high_ratio']:.3f}x that value.",
        "",
        "| planning case | total GPU-h | cost at table price | wall at 2 concurrent GPUs |",
        "|---|---:|---:|---:|",
        (
            f"| prelaunch central | {comparison['prelaunch_total_central_gpu_hours']:.3f} | "
            f"${comparison['prelaunch_total_central_cost_usd']:.2f} | "
            f"{comparison['prelaunch_total_central_gpu_hours'] / 2:.1f} h ({comparison['prelaunch_total_central_gpu_hours'] / 48:.2f} d) |"
        ),
        (
            f"| measured human-vivo substitution | {substitution['total_gpu_hours']:.3f} | "
            f"${substitution['cost_usd_at_spot_table']:.2f} | "
            f"{substitution['wall_hours_at_two_concurrent_gpus']:.1f} h ({substitution['wall_days_at_two_concurrent_gpus']:.2f} d) |"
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
