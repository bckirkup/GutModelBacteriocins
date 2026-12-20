#!/usr/bin/env python3
"""Collect and summarize the prioritized 20-seed prophage core factorial.

Raw HDF5 payloads are downloaded one arm at a time, analyzed, and deleted
immediately.  The committed evidence is limited to lightweight CSV/JSON/text
readouts; raw `output.h5.gz` objects remain in S3.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

_EXPERIMENTS_DIR = str(Path(__file__).resolve().parents[1])
if _EXPERIMENTS_DIR not in sys.path:
    sys.path.insert(0, _EXPERIMENTS_DIR)
import collect_canary as canary
from campaign_numerics import validate_hdf5_species_conservation
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)
from prepare import render_json, write_rendered_json
from prepare_core_factorial import PACKAGE

ROOT = Path(__file__).resolve().parent
ARM_METADATA_JSON = "arm_metadata.json"
CORE_TOXINS = ["cole2", "cole1", "colia", "colb"]
SUMMARY_CSV = "summary_by_arm.csv"
PAIRED_CSV = "paired_common_window_contrasts.csv"
DOWNLOAD_ROWS_JSON = "download_rows.json"
BATCH_RUNTIME_ROWS_JSON = "batch_runtime_rows.json"
CHECKPOINT_STORAGE_ROWS_JSON = "checkpoint_storage_rows.json"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "core_factorial_package")
    parser.add_argument("--aws-record", type=Path, default=ROOT / "CORE_FACTORIAL_AWS_RECORD.json")
    parser.add_argument("--run-root", type=Path, default=ROOT / "core_factorial_run")
    parser.add_argument("--snapshot-dir", type=Path, default=ROOT / "core_factorial_snapshot")
    parser.add_argument("--ledger", type=Path, default=ROOT / "CORE_FACTORIAL_LEDGER.md")
    parser.add_argument("--summary-json", type=Path, default=ROOT / "CORE_FACTORIAL_SUMMARY.json")
    parser.add_argument("--runtime-cost-json", type=Path, default=ROOT / "CORE_FACTORIAL_RUNTIME_COST.json")
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument("--skip-runtime-query", action="store_true")
    parser.add_argument("--skip-storage-query", action="store_true")
    return parser.parse_args(argv)


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def shard_names(manifest: dict[str, Any]) -> list[str]:
    return list(manifest.get("shards", {}))


def all_arms(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    return [arm for shard in manifest.get("shards", {}).values() for arm in shard.get("arms", [])]


def expected_arm_names(manifest: dict[str, Any]) -> set[str]:
    names = [str(arm["arm"]) for arm in all_arms(manifest)]
    if len(set(names)) != len(names):
        raise ValueError("duplicate arm names across core package shards")
    return set(names)


def manifest_file_sha256(package_dir: Path) -> str:
    return hashlib.sha256(validate_input_path(package_dir / "manifest.json").read_bytes()).hexdigest()


def validate_identity(manifest: dict[str, Any], aws_record: dict[str, Any], package_dir: Path) -> None:
    if manifest.get("package") != PACKAGE:
        raise ValueError("not a prioritized core package manifest")
    if aws_record.get("package") != manifest.get("package"):
        raise ValueError("AWS record/package mismatch")
    if aws_record.get("execution_source_sha") != manifest.get("execution_source_sha"):
        raise ValueError("AWS record execution SHA does not match package")
    if aws_record.get("manifest_sha256") != manifest_file_sha256(package_dir):
        raise ValueError("AWS record manifest hash does not match package")
    submitted = set(aws_record.get("shards", {}))
    if not submitted or not submitted.issubset(set(shard_names(manifest))):
        raise ValueError("AWS record shard set is not a submitted subset of the package")


def submitted_manifest(manifest: dict[str, Any], aws_record: dict[str, Any]) -> dict[str, Any]:
    submitted = set(aws_record.get("shards", {}))
    selected = {
        name: manifest["shards"][name]
        for name in shard_names(manifest)
        if name in submitted
    }
    narrowed = dict(manifest)
    narrowed["shards"] = selected
    narrowed["array_size"] = sum(int(shard["array_size"]) for shard in selected.values())
    return narrowed


def download_analyze_core(
    manifest: dict[str, Any],
    aws_record: dict[str, Any],
    run_root: Path,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    client, download_errors = canary.s3_client_and_errors()
    download_rows: list[dict[str, Any]] = []
    analysis_rows: list[dict[str, Any]] = []
    total = int(manifest["array_size"])
    completed = 0
    for shard_name in shard_names(manifest):
        shard = manifest["shards"][shard_name]
        prefix = aws_record["shards"][shard_name]["output_s3_prefix"]
        bucket, base_key = canary.parse_s3_prefix(canary.checked_s3_prefix(prefix))
        for arm in shard["arms"]:
            arm_dir = prepare_output_directory(run_root / canary.validated_arm_name(arm))
            metadata = canary.metadata_row(arm)
            metadata["shard"] = shard_name
            write_rendered_json(arm_dir / ARM_METADATA_JSON, render_json(metadata))
            row = canary.download_one(
                client,
                download_errors,
                bucket,
                base_key,
                arm,
                arm_dir,
                int(shard["array_size"]),
            )
            row["shard"] = shard_name
            download_rows.append(row)
            h5_path = arm_dir / canary.OUTPUT_H5
            if h5_path.exists():
                validate_hdf5_species_conservation(h5_path)
            analysis_row, _ = canary.analyze_arm(arm_dir)
            analysis_row["shard"] = shard_name
            analysis_rows.append(analysis_row)
            canary.cleanup_raw_output(arm_dir)
            completed += 1
            if completed % 25 == 0 or completed == total:
                print(f"downloaded/analyzed {completed}/{total}")
    write_rendered_json(run_root / DOWNLOAD_ROWS_JSON, render_json({"rows": download_rows}))
    return download_rows, analysis_rows


def analyze_existing(run_root: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    canary.validate_run_root_species_conservation(run_root)
    rows = canary.analyze_run_root(run_root)
    download_rows = []
    path = run_root / DOWNLOAD_ROWS_JSON
    if path.exists():
        download_rows = json.loads(path.read_text()).get("rows", [])
    return download_rows, rows


def validate_cached_download_rows(
    download_rows: list[dict[str, Any]],
    manifest: dict[str, Any],
    aws_record: dict[str, Any],
) -> None:
    expected: dict[str, str] = {}
    for shard_name in shard_names(manifest):
        prefix = str(aws_record["shards"][shard_name]["output_s3_prefix"]).rstrip("/")
        for arm in manifest["shards"][shard_name]["arms"]:
            expected[str(arm["arm"])] = f"{prefix}/{int(arm['array_index'])}/output.h5.gz"
    actual = {str(row.get("arm")): str(row.get("uri")) for row in download_rows}
    if len(actual) != len(download_rows) or set(actual) != set(expected):
        raise ValueError("cached download rows do not cover exactly this submission's arm set")
    mismatched = sorted(arm for arm, uri in expected.items() if actual.get(arm) != uri)
    if mismatched:
        raise ValueError(f"cached outputs belong to a different submission prefix: {mismatched[0]}")


def ensure_expected_analysis_rows(rows: list[dict[str, Any]], manifest: dict[str, Any]) -> list[dict[str, Any]]:
    present = {str(row.get("arm")) for row in rows}
    completed = list(rows)
    for shard_name in shard_names(manifest):
        for arm in manifest["shards"][shard_name]["arms"]:
            arm_name = str(arm["arm"])
            if arm_name in present:
                continue
            row = canary.metadata_row(arm)
            row["arm"] = arm_name
            row["shard"] = shard_name
            row["analysis_status"] = "missing_output"
            completed.append(row)
    return completed


def collect_batch_runtimes_core(
    manifest: dict[str, Any],
    aws_record: dict[str, Any],
    run_root: Path,
) -> list[dict[str, Any]]:
    client = canary.batch_client()
    rows: list[dict[str, Any]] = []
    for shard_name in shard_names(manifest):
        shard = manifest["shards"][shard_name]
        shard_record = aws_record["shards"][shard_name]
        array_job_id = str(shard_record.get("array_job_id") or "")
        if not array_job_id:
            raise ValueError(f"{shard_name} AWS record lacks array_job_id")
        array_size = int(shard["array_size"])
        jobs = canary.describe_array_children(client, array_job_id, array_size)
        by_id = {str(job.get("jobId")): job for job in jobs}
        missing = []
        for arm in shard["arms"]:
            index = canary.validated_array_index(arm, array_size)
            child_id = f"{array_job_id}:{index}"
            job = by_id.get(child_id)
            if job is None:
                missing.append(child_id)
                continue
            row = canary.runtime_row(job, index, str(arm["arm"]))
            row["shard"] = shard_name
            rows.append(row)
        if missing:
            raise ValueError(f"{shard_name}: missing Batch child runtime records: {missing[:3]} ({len(missing)} missing)")
    write_rendered_json(run_root / BATCH_RUNTIME_ROWS_JSON, render_json({"rows": rows}))
    return rows


def empty_checkpoint_rows(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    rows = []
    for shard_name in shard_names(manifest):
        for arm in manifest["shards"][shard_name]["arms"]:
            rows.append({
                "arm": arm["arm"],
                "array_index": arm["array_index"],
                "shard": shard_name,
                "physical_regime": arm.get("physical_regime", ""),
                "object_count": 0,
                "bytes": 0,
                "inventory_rc": 0,
            })
    return rows


def _tally_checkpoint_object(
    obj: dict[str, Any],
    list_prefix: str,
    shard_name: str,
    by_shard_index: dict[tuple[str, int], dict[str, Any]],
) -> None:
    key = str(obj.get("Key", ""))
    remainder = key.removeprefix(list_prefix)
    first = remainder.split("/", 1)[0]
    if not first.isdigit():
        return
    row = by_shard_index.get((shard_name, int(first)))
    if row is None:
        return
    row["object_count"] += 1
    row["bytes"] += int(obj.get("Size") or 0)


def _mark_checkpoint_inventory_error(rows: list[dict[str, Any]], shard_name: str, exc: BaseException) -> None:
    for row in rows:
        if row["shard"] == shard_name:
            row["inventory_rc"] = 1
            row["inventory_error"] = f"{type(exc).__name__}: {exc}"[-500:]


def collect_checkpoint_inventory_core(
    manifest: dict[str, Any],
    aws_record: dict[str, Any],
    run_root: Path,
) -> list[dict[str, Any]]:
    client, download_errors = canary.s3_client_and_errors()
    rows = empty_checkpoint_rows(manifest)
    by_shard_index = {
        (row["shard"], int(row["array_index"])): row
        for row in rows
    }
    for shard_name in shard_names(manifest):
        prefix = aws_record["shards"][shard_name].get("checkpoint_s3_prefix", "")
        if not prefix:
            continue
        bucket, base_key = canary.parse_s3_prefix(canary.checked_s3_prefix(prefix))
        list_prefix = f"{base_key}/" if base_key else ""
        try:
            paginator = client.get_paginator("list_objects_v2")
            for page in paginator.paginate(Bucket=bucket, Prefix=list_prefix):
                for obj in page.get("Contents", []):
                    _tally_checkpoint_object(obj, list_prefix, shard_name, by_shard_index)
        except download_errors as exc:
            _mark_checkpoint_inventory_error(rows, shard_name, exc)
    write_rendered_json(run_root / CHECKPOINT_STORAGE_ROWS_JSON, render_json({"rows": rows}))
    return rows


def core_cell_key(row: dict[str, Any]) -> tuple[str, str, str, str] | None:
    if row.get("kind") == "stress_probe" or row.get("stress_name"):
        return None
    values = (
        str(row.get("physical_regime") or ""),
        str(row.get("community_context") or ""),
        str(row.get("b12_label") or ""),
        str(row.get("producer_state") or ""),
    )
    return values if all(values) else None


def _append_core_toxin_specs(toxins: set[str], specs: list[tuple[str, str, str]]) -> None:
    for toxin in CORE_TOXINS:
        kill_null = f"{toxin}_kill_null"
        if toxin in toxins and "null" in toxins:
            specs.append((toxin, "null", f"{toxin}_minus_null"))
        if toxin in toxins and kill_null in toxins:
            specs.append((toxin, kill_null, f"{toxin}_minus_kill_null"))
        if kill_null in toxins and "null" in toxins:
            specs.append((kill_null, "null", f"{kill_null}_minus_null"))


def _append_sublethal_specs(toxins: set[str], specs: list[tuple[str, str, str]]) -> None:
    if "cole2_sublethal_dnase" not in toxins:
        return
    for right, label in (
        ("cole2", "sublethal_dnase_minus_cole2"),
        ("cole2_kill_null", "sublethal_dnase_minus_kill_null"),
        ("null", "sublethal_dnase_minus_null"),
    ):
        if right in toxins:
            specs.append(("cole2_sublethal_dnase", right, label))


def core_contrast_specs(rows: list[dict[str, Any]]) -> list[tuple[str, str, str]]:
    toxins = {str(row.get("toxin_arm") or "") for row in rows}
    specs: list[tuple[str, str, str]] = []
    _append_core_toxin_specs(toxins, specs)
    _append_sublethal_specs(toxins, specs)
    return specs


def distribution_or_empty(values: list[float]) -> dict[str, Any]:
    return canary.distribution([value for value in values if math.isfinite(value)])


def _index_core_cells(rows: list[dict[str, Any]]) -> dict[tuple[str, str, str, str], dict[tuple[str, int], dict[str, Any]]]:
    cells: dict[tuple[str, str, str, str], dict[tuple[str, int], dict[str, Any]]] = defaultdict(dict)
    for row in rows:
        key = core_cell_key(row)
        if key is None or row.get("analysis_status") != "ok":
            continue
        toxin = str(row.get("toxin_arm") or "")
        seed = int(float(row.get("seed", 0) or 0))
        cells[key][(toxin, seed)] = row
    return cells


def _paired_window_row(
    key: tuple[str, str, str, str],
    label: str,
    left_name: str,
    right_name: str,
    seed: int,
    metrics: dict[str, Any],
) -> dict[str, Any]:
    physical, community, b12_label, producer_state = key
    return {
        "physical_regime": physical,
        "community_context": community,
        "b12_label": b12_label,
        "producer_state": producer_state,
        "contrast": label,
        "left_toxin_arm": left_name,
        "right_toxin_arm": right_name,
        "seed": seed,
        "common_window_time_s": metrics["time_s"],
        "left_inductions": metrics["left_inductions"],
        "right_inductions": metrics["right_inductions"],
        "induction_delta": metrics["left_inductions"] - metrics["right_inductions"],
        "left_community_rate_per_bacterium_day": metrics["left_community_rate"],
        "right_community_rate_per_bacterium_day": metrics["right_community_rate"],
        "community_rate_delta_per_bacterium_day": metrics["left_community_rate"] - metrics["right_community_rate"],
        "left_inducible_rate_per_bacterium_day": metrics["left_inducible_rate"],
        "right_inducible_rate_per_bacterium_day": metrics["right_inducible_rate"],
        "inducible_rate_delta_per_bacterium_day": metrics["left_inducible_rate"] - metrics["right_inducible_rate"],
    }


def compute_paired_common_window_rows(rows: list[dict[str, Any]], run_root: Path) -> list[dict[str, Any]]:
    cells = _index_core_cells(rows)
    series_cache: dict[str, list[dict[str, str]]] = {}

    def series_for(row: dict[str, Any]) -> list[dict[str, str]]:
        arm = str(row.get("arm") or "")
        if arm not in series_cache:
            series_cache[arm] = canary.read_arm_timeseries(run_root, arm)
        return series_cache[arm]

    paired_rows: list[dict[str, Any]] = []
    for key in sorted(cells):
        paired_rows.extend(_paired_rows_for_cell(key, cells[key], rows, series_for))
    return paired_rows


def _paired_rows_for_cell(
    key: tuple[str, str, str, str],
    indexed: dict[tuple[str, int], dict[str, Any]],
    rows: list[dict[str, Any]],
    series_for: Any,
) -> list[dict[str, Any]]:
    toxins = {toxin for toxin, _seed in indexed}
    present_rows = [row for row in rows if core_cell_key(row) == key]
    paired_rows: list[dict[str, Any]] = []
    for left_name, right_name, label in core_contrast_specs(present_rows):
        if left_name not in toxins or right_name not in toxins:
            continue
        seeds = sorted(
            seed for toxin, seed in indexed
            if toxin == left_name and (right_name, seed) in indexed
        )
        for seed in seeds:
            left = indexed[(left_name, seed)]
            right = indexed[(right_name, seed)]
            metrics = canary.common_window_metrics(series_for(left), series_for(right))
            if metrics is None:
                continue
            paired_rows.append(_paired_window_row(key, label, left_name, right_name, seed, metrics))
    return paired_rows


def write_paired_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = [
        "physical_regime", "community_context", "b12_label", "producer_state", "contrast",
        "left_toxin_arm", "right_toxin_arm", "seed", "common_window_time_s",
        "left_inductions", "right_inductions", "induction_delta",
        "left_community_rate_per_bacterium_day", "right_community_rate_per_bacterium_day",
        "community_rate_delta_per_bacterium_day",
        "left_inducible_rate_per_bacterium_day", "right_inducible_rate_per_bacterium_day",
        "inducible_rate_delta_per_bacterium_day",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cell_label(row: dict[str, Any]) -> str:
    return "|".join(str(row[key]) for key in ("physical_regime", "community_context", "b12_label", "producer_state"))


def aggregate_paired_contrasts(rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_cell_contrast: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        by_cell_contrast[(cell_label(row), str(row["contrast"]))].append(row)
    cell_summaries: dict[str, Any] = {}
    rollup_values: dict[tuple[str, str], dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    for (cell, contrast), subset in sorted(by_cell_contrast.items()):
        physical = cell.split("|", 1)[0]
        summary = {
            "paired_seed_count": len(subset),
            "common_window_time_s": distribution_or_empty([canary.float_value(row, "common_window_time_s") for row in subset]),
            "induction_delta": distribution_or_empty([canary.float_value(row, "induction_delta") for row in subset]),
            "community_rate_delta_per_bacterium_day": distribution_or_empty([
                canary.float_value(row, "community_rate_delta_per_bacterium_day") for row in subset
            ]),
            "inducible_rate_delta_per_bacterium_day": distribution_or_empty([
                canary.float_value(row, "inducible_rate_delta_per_bacterium_day") for row in subset
            ]),
        }
        cell_summaries[f"{cell}|{contrast}"] = summary
        for metric in ("induction_delta", "community_rate_delta_per_bacterium_day", "inducible_rate_delta_per_bacterium_day"):
            median = summary[metric].get("median")
            if median is not None:
                rollup_values[(physical, contrast)][metric].append(float(median))
        count = summary["paired_seed_count"]
        if isinstance(count, int):
            rollup_values[(physical, contrast)]["cell_count"].append(1.0)
    rollup = {}
    for (physical, contrast), metrics in sorted(rollup_values.items()):
        rollup[f"{physical}|{contrast}"] = {
            "cell_count": int(sum(metrics.get("cell_count", []))),
            "induction_delta_cell_median_distribution": canary.distribution(metrics.get("induction_delta", [])),
            "community_rate_delta_cell_median_distribution": canary.distribution(metrics.get("community_rate_delta_per_bacterium_day", [])),
            "inducible_rate_delta_cell_median_distribution": canary.distribution(metrics.get("inducible_rate_delta_per_bacterium_day", [])),
        }
    return {"by_cell_and_contrast": cell_summaries, "physical_contrast_rollup": rollup}


def grouped_metric_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        if row.get("kind") == "stress_probe" or row.get("stress_name"):
            key = f"stress|{row.get('stress_name', 'unknown')}"
        else:
            key = "|".join(str(row.get(part, "")) for part in (
                "physical_regime", "community_context", "b12_label", "producer_state", "toxin_arm"
            ))
        groups[key].append(row)
    return {
        key: {
            "completed_analysis_rows": sum(1 for row in subset if row.get("analysis_status") == "ok"),
            "inductions": canary.distribution(canary.finite_values(subset, "prophage_inductions")),
            "community_rate_per_bacterium_day": canary.distribution(canary.finite_values(subset, "prophage_rate_community_per_bacterium_day")),
            "inducible_rate_per_bacterium_day": canary.distribution(canary.finite_values(subset, "prophage_rate_inducible_per_bacterium_day")),
            "termination_time_s": canary.distribution(canary.finite_values(subset, "termination_time_s")),
            "gpu_wall_clock_hours": canary.distribution(canary.finite_values(subset, "gpu_wall_clock_hours")),
            "termination_causes": canary.count_values(subset, "termination_cause"),
            "lopez_context_class_counts": canary.count_values(subset, "lopez_context_class"),
            "depaepe_mouse_hazard_class_counts": canary.count_values(subset, "depaepe_mouse_hazard_class"),
            "mitc_exvivo_hazard_class_counts": canary.count_values(subset, "mitc_exvivo_hazard_class"),
        }
        for key, subset in sorted(groups.items())
    }


def classification_totals(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "lopez_context_class_counts": canary.count_values(rows, "lopez_context_class"),
        "depaepe_mouse_hazard_class_counts": canary.count_values(rows, "depaepe_mouse_hazard_class"),
        "mitc_exvivo_hazard_class_counts": canary.count_values(rows, "mitc_exvivo_hazard_class"),
    }


def shard_runtime_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    result = {}
    for shard in sorted({str(row.get("shard") or "unknown") for row in rows}):
        subset = [row for row in rows if str(row.get("shard") or "unknown") == shard]
        hours = [float(row.get("gpu_wall_clock_hours") or 0.0) for row in subset]
        cost = [float(row.get("cost_usd_at_g5_2xlarge_spot_table") or 0.0) for row in subset]
        result[shard] = {
            "array_size": len(subset),
            "gpu_hours": sum(hours),
            "cost_usd_at_g5_2xlarge_spot_table": sum(cost),
            "runtime_hours_per_arm": canary.distribution([value for value in hours if value > 0.0]),
            "batch_status_counts": canary.count_values(subset, "status"),
            "attempt_count": canary.distribution([float(row.get("attempt_count") or 0.0) for row in subset]),
        }
    return result


def checkpoint_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "row_count": len(rows),
        "inventory_error_count": sum(1 for row in rows if int(row.get("inventory_rc") or 0)),
        "object_count": sum(int(row.get("object_count") or 0) for row in rows),
        "bytes": sum(int(row.get("bytes") or 0) for row in rows),
        "gib": sum(int(row.get("bytes") or 0) for row in rows) / float(1024**3),
        "max_arm_bytes": max((int(row.get("bytes") or 0) for row in rows), default=0),
    }


def integrity_summary(rows: list[dict[str, Any]], manifest: dict[str, Any]) -> dict[str, Any]:
    expected = str(manifest.get("execution_source_sha") or "")
    ok = [row for row in rows if row.get("analysis_status") == "ok"]
    observed = sorted({str(row.get("git_sha_full") or row.get("git_sha") or "") for row in ok})
    mismatches = sorted(
        str(row.get("arm")) for row in ok
        if str(row.get("git_sha_full") or row.get("git_sha") or "") != expected
    )
    dirty = sorted(
        str(row.get("arm")) for row in ok
        if "-dirty" in str(row.get("git_sha_full") or row.get("git_sha") or "")
    )
    missing = sorted(str(row.get("arm")) for row in ok if not str(row.get("git_sha_full") or row.get("git_sha") or ""))
    return {
        "expected_execution_sha": expected,
        "observed_execution_git_shas": observed,
        "execution_sha_exact_match": not mismatches and not missing and bool(ok),
        "execution_sha_mismatch_count": len(mismatches),
        "execution_sha_mismatch_arms": mismatches[:50],
        "execution_sha_missing_count": len(missing),
        "dirty_suffix_count": len(dirty),
        "dirty_suffix_arms": dirty[:50],
        "false_zero_violation_count": sum(1 for row in rows if canary.truthy(row, "false_zero_rate_violation") or row.get("false_zero_rate_violation") is True),
        "false_zero_violation_arms": [str(row.get("arm")) for row in rows if canary.truthy(row, "false_zero_rate_violation") or row.get("false_zero_rate_violation") is True][:50],
        "scope_metadata_violation_count": sum(1 for row in rows if canary.truthy(row, "scope_metadata_violation") or row.get("scope_metadata_violation") is True),
        "scope_metadata_violation_arms": [str(row.get("arm")) for row in rows if canary.truthy(row, "scope_metadata_violation") or row.get("scope_metadata_violation") is True][:50],
        "termination_cause_counts": canary.count_values(rows, "termination_cause"),
        "analysis_status_counts": canary.count_values(rows, "analysis_status"),
        "truncated_restart_output_count": sum(
            1 for row in rows
            if row.get("output_series_status") == "truncated_restart_output"
            or row.get("analysis_status") == "truncated_restart_output"
        ),
        "truncated_restart_output_arms": [
            str(row.get("arm")) for row in rows
            if row.get("output_series_status") == "truncated_restart_output"
            or row.get("analysis_status") == "truncated_restart_output"
        ][:50],
        "batch_retried_count": sum(1 for row in rows if int(float(row.get("batch_attempt_count") or 0)) > 1),
        "batch_retried_arms": [str(row.get("arm")) for row in rows if int(float(row.get("batch_attempt_count") or 0)) > 1][:50],
        "incomplete_analysis_count": sum(1 for row in rows if row.get("analysis_status") != "ok"),
        "incomplete_analysis_arms": [str(row.get("arm")) for row in rows if row.get("analysis_status") != "ok"][:50],
    }


def integrity_failure_count(integrity: dict[str, Any]) -> int:
    return sum(
        int(integrity.get(key) or 0)
        for key in (
            "incomplete_analysis_count",
            "execution_sha_mismatch_count",
            "execution_sha_missing_count",
            "dirty_suffix_count",
            "false_zero_violation_count",
            "scope_metadata_violation_count",
            "truncated_restart_output_count",
        )
    )


def export_core_snapshot(run_root: Path, snapshot_root: Path, paired_rows: list[dict[str, Any]]) -> dict[str, Any]:
    snapshot_root = prepare_output_directory(snapshot_root)
    analysis_dir = prepare_output_directory(snapshot_root / "analysis")
    copied = 0
    for source, target in (
        (run_root / "analysis" / SUMMARY_CSV, analysis_dir / SUMMARY_CSV),
        (run_root / "analysis" / "bounded_diagnostic_summary.json", analysis_dir / "bounded_diagnostic_summary.json"),
        (run_root / "analysis" / PAIRED_CSV, analysis_dir / PAIRED_CSV),
        (run_root / DOWNLOAD_ROWS_JSON, snapshot_root / DOWNLOAD_ROWS_JSON),
        (run_root / BATCH_RUNTIME_ROWS_JSON, snapshot_root / BATCH_RUNTIME_ROWS_JSON),
        (run_root / CHECKPOINT_STORAGE_ROWS_JSON, snapshot_root / CHECKPOINT_STORAGE_ROWS_JSON),
    ):
        if source.exists():
            write_text_file(target, source.read_text())
            copied += 1
    provenance = {
        "raw_hdf5_retention": "raw output.h5.gz objects remain in S3 and are not committed",
        "timeseries_retention": "per-arm timeseries are not committed; paired common-window contrasts retain the analysis quantities needed for the core ledger",
        "paired_row_count": len(paired_rows),
    }
    write_rendered_json(snapshot_root / "snapshot_provenance.json", render_json(provenance))
    return {"copied_file_count": copied + 1, "paired_row_count": len(paired_rows)}


def fmt(value: Any, digits: int = 4) -> str:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return "n/a"
    if not math.isfinite(number):
        return "n/a"
    if number != 0 and (abs(number) < 1e-3 or abs(number) >= 1e5):
        return f"{number:.{digits-1}e}"
    return f"{number:.{digits}g}"


def write_snapshot_text(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "Spec 14 prioritized 20-seed core factorial lightweight snapshot",
        f"execution_sha={summary['execution_source_sha']}",
        f"array_size={summary['array_size']}",
        f"analysis_ok={summary['analysis_ok_count']}",
        f"gpu_hours={summary['runtime_cost']['gpu_hours']:.6f}",
        f"cost_usd_at_g5_2xlarge_spot_table={summary['runtime_cost']['cost_usd_at_g5_2xlarge_spot_table']:.2f}",
        f"false_zero_violations={summary['integrity']['false_zero_violation_count']}",
        f"truncated_restart_outputs={summary['integrity']['truncated_restart_output_count']}",
        f"batch_retried_arms={summary['integrity']['batch_retried_count']}",
        f"scope_metadata_violations={summary['integrity']['scope_metadata_violation_count']}",
        f"execution_sha_exact_match={summary['integrity']['execution_sha_exact_match']}",
        "raw_hdf5=retained_in_s3_not_committed",
    ]
    write_text_file(path, "\n".join(lines) + "\n", allow_external=True)


def render_ledger(summary: dict[str, Any], aws_record: dict[str, Any]) -> str:
    lines = [
        "# Spec 14 prioritized 20-seed prophage core factorial ledger",
        "",
        "Scope: investigator-authorized prioritized core only; this is not the full 288-cell x 20-seed factorial.",
        "",
        f"Execution SHA: `{summary['execution_source_sha']}`",
        f"Digest-pinned image: `{aws_record.get('image', '')}`",
        "",
        "## Authorized scope and completion",
        "",
        f"- Total arms: {summary['array_size']} across shards {json.dumps(summary['shard_array_sizes'], sort_keys=True)}.",
        f"- Paired seeds per matched cell: {summary['paired_seed_count']}.",
        f"- Downloads succeeded: {summary['download_success_count']}; failed: {summary['download_failure_count']}.",
        f"- Analyzer-ok rows: {summary['analysis_ok_count']}/{summary['array_size']}; incomplete analyses: {summary['integrity']['incomplete_analysis_count']}.",
        f"- Truncated checkpoint-restart outputs: {summary['integrity']['truncated_restart_output_count']}; Batch-retried arms: {summary['integrity']['batch_retried_count']}.",
        f"- Batch child statuses: `{json.dumps(summary['batch_status_counts'], sort_keys=True)}`.",
        "",
        "## Runtime, cost, and capacity",
        "",
        f"- Measured GPU time: {summary['runtime_cost']['gpu_hours']:.3f} GPU-hours (${summary['runtime_cost']['cost_usd_at_g5_2xlarge_spot_table']:.2f} at the declared g5.2xlarge Spot table price).",
        f"- Capacity observation at submission: maxvCpus `{summary['capacity_observation'].get('maxvcpus')}`, G/VT Spot quota `{summary['capacity_observation'].get('spot_g_vt_quota_vcpus')}` vCPUs, single-GPU concurrency bound `{summary['capacity_observation'].get('single_gpu_concurrency_bound_at_job_vcpus')}`.",
        "",
        "| shard | arms | GPU h | cost | median arm h | statuses |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for shard, row in sorted(summary["runtime_cost"]["by_shard"].items()):
        lines.append(
            f"| {shard} | {row['array_size']} | {row['gpu_hours']:.3f} | "
            f"${row['cost_usd_at_g5_2xlarge_spot_table']:.2f} | {fmt(row['runtime_hours_per_arm'].get('median'))} | "
            f"`{json.dumps(row['batch_status_counts'], sort_keys=True)}` |"
        )
    lines.extend([
        "",
        "## Integrity, termination, and scope checks",
        "",
        f"- Embedded HDF5 execution SHA exact match: `{summary['integrity']['execution_sha_exact_match']}`; mismatches: {summary['integrity']['execution_sha_mismatch_count']}; missing: {summary['integrity']['execution_sha_missing_count']}; `-dirty` rows: {summary['integrity']['dirty_suffix_count']}.",
        f"- False-zero violations: {summary['integrity']['false_zero_violation_count']}.",
        f"- Scope-metadata violations: {summary['integrity']['scope_metadata_violation_count']}.",
        f"- Termination causes: `{json.dumps(summary['integrity']['termination_cause_counts'], sort_keys=True)}`.",
        f"- Checkpoint inventory: {summary['checkpoint_inventory']['object_count']} objects, {summary['checkpoint_inventory']['gib']:.3f} GiB, {summary['checkpoint_inventory']['inventory_error_count']} inventory errors.",
        "",
        "## Literature-bound classifications",
        "",
        "| classification | counts |",
        "|---|---|",
        f"| Lopez 2025 contextual community band | `{json.dumps(summary['classifications']['lopez_context_class_counts'], sort_keys=True)}` |",
        f"| De Paepe 2016 monoxenic mouse hazard band | `{json.dumps(summary['classifications']['depaepe_mouse_hazard_class_counts'], sort_keys=True)}` |",
        f"| MitC ex vivo hazard band | `{json.dumps(summary['classifications']['mitc_exvivo_hazard_class_counts'], sort_keys=True)}` |",
        "",
        "## Paired-seed common-window contrasts",
        "",
        "Contrasts are paired within the full matched cell (`community x regime x B12 x producer state`) and seed, then truncated at `min(t_end_treatment, t_end_control)`. The table below is the distribution of per-cell median deltas; `CORE_FACTORIAL_SUMMARY.json` retains every cell-level distribution and `paired_common_window_contrasts.csv` retains every seed-level pair.",
        "",
        "| regime/contrast | cells | induction delta median [min,max] | community rate delta median /bact/day | inducible rate delta median /bact/day |",
        "|---|---:|---:|---:|---:|",
    ])
    rollup = summary["paired_common_window_contrasts"]["physical_contrast_rollup"]
    for key, row in sorted(rollup.items()):
        induction = row["induction_delta_cell_median_distribution"]
        community = row["community_rate_delta_cell_median_distribution"]
        inducible = row["inducible_rate_delta_cell_median_distribution"]
        induction_text = "n/a"
        if induction.get("n"):
            induction_text = f"{fmt(induction.get('median'))} [{fmt(induction.get('minimum'))},{fmt(induction.get('maximum'))}]"
        lines.append(
            f"| {key} | {row['cell_count']} | {induction_text} | "
            f"{fmt(community.get('median'))} | {fmt(inducible.get('median'))} |"
        )
    lines.extend([
        "",
        "## Interpretation boundaries",
        "",
        "- Measured: completion counts, termination causes, paired common-window contrasts, Batch GPU wall-clock runtime, checkpoint inventory, and cost scaling at the execution SHA above.",
        "- Inferred: only mechanisms directly exposed by arm metadata; no ecological effect-size claim is made from any single seed or trace.",
        "- Hypothesis: mechanistic interpretations of novel toxin/community interactions remain hypotheses until independently reviewed.",
        "- `cole2_kill_null` is the carriage-matched damage-negative control; `cole2_sublethal_dnase` is the distinct probe retaining prophage nuclease damage.",
        "- Lopez is a human-community contextual baseline only; De Paepe and MitC bands are classifications, never hard vetoes.",
        "- `prophage_scope_conjugation=0` and `prophage_scope_transduction=unmodeled` are integrity requirements, not model claims outside that scope.",
        "- Raw HDF5 objects remain in S3; committed files are lightweight readouts only.",
    ])
    return "\n".join(lines) + "\n"


def write_csv_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    keys = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect(args: argparse.Namespace) -> dict[str, Any]:
    manifest = load_json(args.package_dir / "manifest.json")
    aws_record = load_json(args.aws_record)
    validate_identity(manifest, aws_record, args.package_dir)
    manifest = submitted_manifest(manifest, aws_record)
    expected = expected_arm_names(manifest)
    run_root = prepare_output_directory(args.run_root)
    if run_root.exists():
        present = {path.name for path in run_root.iterdir() if path.is_dir() and path.name != "analysis"}
        unexpected = sorted(present - expected)
        if unexpected:
            raise FileExistsError(f"run directory contains outputs outside this core package: {unexpected[0]}")
    if args.skip_download:
        download_rows, rows = analyze_existing(run_root)
        validate_cached_download_rows(download_rows, manifest, aws_record)
    else:
        download_rows, rows = download_analyze_core(manifest, aws_record, run_root)
    rows = ensure_expected_analysis_rows(rows, manifest)
    analysis_dir = prepare_output_directory(run_root / "analysis")
    canary.write_bounded_analysis(rows, analysis_dir)
    runtime_rows = [] if args.skip_runtime_query else collect_batch_runtimes_core(manifest, aws_record, run_root)
    canary.attach_runtime_metrics(rows, runtime_rows)
    write_csv_rows(analysis_dir / SUMMARY_CSV, rows)
    checkpoint_rows = [] if args.skip_storage_query else collect_checkpoint_inventory_core(manifest, aws_record, run_root)
    paired_rows = compute_paired_common_window_rows(rows, run_root)
    write_paired_csv(analysis_dir / PAIRED_CSV, paired_rows)
    paired_summary = aggregate_paired_contrasts(paired_rows)
    runtime_by_shard = shard_runtime_summary(runtime_rows)
    gpu_hours = sum(float(row.get("gpu_wall_clock_hours") or 0.0) for row in runtime_rows)
    cost = sum(float(row.get("cost_usd_at_g5_2xlarge_spot_table") or 0.0) for row in runtime_rows)
    integrity = integrity_summary(rows, manifest)
    summary = {
        "package": manifest["package"],
        "execution_source_sha": manifest["execution_source_sha"],
        "array_size": int(manifest["array_size"]),
        "shard_array_sizes": {name: int(manifest["shards"][name]["array_size"]) for name in shard_names(manifest)},
        "paired_seed_count": int(manifest["paired_seed_count"]),
        "download_success_count": sum(1 for row in download_rows if row.get("download_rc") == 0),
        "download_failure_count": sum(1 for row in download_rows if row.get("download_rc") != 0),
        "analysis_ok_count": sum(1 for row in rows if row.get("analysis_status") == "ok"),
        "batch_status_counts": canary.count_values(runtime_rows, "status"),
        "capacity_observation": aws_record.get("capacity_observation", {}),
        "runtime_cost": {
            "gpu_hours": gpu_hours,
            "cost_usd_at_g5_2xlarge_spot_table": cost,
            "by_shard": runtime_by_shard,
            "canonical_cost_assumption": "approximate us-east-1 g5.2xlarge Spot table price; placement pool may mix single-GPU types",
        },
        "checkpoint_inventory": checkpoint_summary(checkpoint_rows),
        "integrity": integrity,
        "classifications": classification_totals(rows),
        "grouped_metrics": grouped_metric_summary(rows),
        "paired_common_window_contrasts": {
            "pair_row_count": len(paired_rows),
            **paired_summary,
        },
        "snapshot": {},
    }
    snapshot = export_core_snapshot(run_root, args.snapshot_dir, paired_rows)
    summary["snapshot"] = snapshot
    write_snapshot_text(args.snapshot_dir / "SNAPSHOT.txt", summary)
    runtime_cost = {
        "execution_source_sha": manifest["execution_source_sha"],
        "image": aws_record.get("image"),
        "job_definition": aws_record.get("job_definition"),
        "job_queue": aws_record.get("job_queue"),
        "run_id": aws_record.get("run_id"),
        "submitted_at_epoch": aws_record.get("submitted_at_epoch"),
        "capacity_observation": aws_record.get("capacity_observation", {}),
        "shards": aws_record.get("shards", {}),
        "measured": summary["runtime_cost"],
        "batch_status_counts": summary["batch_status_counts"],
    }
    write_text_file(args.runtime_cost_json, json.dumps(canary.json_safe(runtime_cost), indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(args.summary_json, json.dumps(canary.json_safe(summary), indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(args.ledger, render_ledger(canary.json_safe(summary), aws_record), allow_external=True)
    return summary


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = collect(args)
    failure_count = integrity_failure_count(summary["integrity"])
    print(json.dumps({
        "analysis_ok_count": summary["analysis_ok_count"],
        "array_size": summary["array_size"],
        "gpu_hours": summary["runtime_cost"]["gpu_hours"],
        "false_zero_violations": summary["integrity"]["false_zero_violation_count"],
        "scope_metadata_violations": summary["integrity"]["scope_metadata_violation_count"],
        "integrity_failure_count": failure_count,
    }, sort_keys=True))
    return 1 if failure_count else 0


if __name__ == "__main__":
    raise SystemExit(main())
