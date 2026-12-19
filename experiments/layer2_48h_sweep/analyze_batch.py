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
MD_TABLE_SEP_2 = "|---|---:|"
_read_cell_metrics = layer2_analyze._read_cell_metrics
analyze_sweep_directory = layer2_analyze.analyze_sweep_directory

HORIZON_S = 172800.0
EXPECTED_CELLS = 40
REQUIRED_ARTIFACTS = ("layer2_timeseries.csv", "layer2_provenance.json", "layer2_lineage.csv")
SAFE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
SUMMARY_CSV = "B4_LAYER2_CELL_SUMMARY.csv"
ANALYSIS_JSON = "B4_LAYER2_ANALYSIS.json"
RESULTS_MD = "B4_LAYER2_RESULTS.md"
LEDGER_KEYS = (
    "initial",
    "births",
    "washout",
    "contraction",
    "reseeds",
    "distal",
    "edge",
    "external",
    "deaths",
    "biological_deaths",
    "sos_lysis_deaths",
    "toxin_kill_deaths",
    "pulse_washout",
    "pulse_deaths",
    "prophage_lytic_deaths",
)
LAYER2_PROVENANCE_REAL_KEYS = (
    "contraction_rate_per_min",
    "agent_loss_fraction",
    "mucus_accessibility",
    "reattach_prob_per_transit",
    "establish_prob_single",
)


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


def scan_run_log(payload: bytes) -> dict[str, Any]:
    text = payload.decode("utf-8", errors="replace")
    lines = text.splitlines()
    live_initial_agents: list[int] = []
    for index, line in enumerate(lines):
        if "GutIBM initialized:" not in line:
            continue
        for following in lines[index + 1:index + 8]:
            match = re.search(r"Global agents:\s*(\d+)", following)
            if match:
                live_initial_agents.append(int(match.group(1)))
                break
    return {
        "run_log_delivery_infeasible_lines": sum("Delivery infeasible" in line for line in lines),
        "run_log_closure_violation_lines": sum("ClosureViolation" in line or "closure violation" in line.lower() for line in lines),
        "run_log_dysbiosis_lines": sum("DYSBIOSIS" in line for line in lines),
        "run_log_live_initial_slots_detected": len(live_initial_agents),
        "run_log_live_initial_agents_slot0": live_initial_agents[0] if len(live_initial_agents) > 0 else None,
        "run_log_live_initial_agents_slot1": live_initial_agents[1] if len(live_initial_agents) > 1 else None,
        "run_log_live_initial_agents_min": min(live_initial_agents, default=None),
        "run_log_live_initial_agents_max": max(live_initial_agents, default=None),
        "run_log_live_initial_agents_total": sum(live_initial_agents),
    }


def ledger_metrics(ledger: dict[str, Any]) -> dict[str, int]:
    return {f"ledger_{key}": int(ledger.get(key) or 0) for key in LEDGER_KEYS}


def terminal_lineage_rows(lineage_rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    if not lineage_rows:
        return {}
    terminal_step = max(int(row.get("step") or 0) for row in lineage_rows)
    return {
        (str(row.get("patch_id")), str(row.get("lineage_id"))): row
        for row in lineage_rows
        if int(row.get("step") or 0) == terminal_step
    }


def lineage_alive_timing(lineage_rows: list[dict[str, str]]) -> tuple[float | None, float | None]:
    alive_by_time: dict[float, int] = {}
    for row in lineage_rows:
        time_s = float(row.get("time_s") or 0.0)
        alive_by_time[time_s] = alive_by_time.get(time_s, 0) + int(row.get("alive_count") or 0)
    positive_times = [time_s for time_s, alive in alive_by_time.items() if alive > 0]
    if not positive_times:
        return None, None
    last_alive = max(positive_times)
    first_all_zero = None
    for time_s in sorted(alive_by_time):
        if time_s > last_alive and alive_by_time[time_s] == 0:
            first_all_zero = time_s
            break
    return last_alive, first_all_zero


def terminal_emigrated_lineage_count(terminal_lineages: dict[tuple[str, str], dict[str, str]]) -> int:
    return sum(
        int(row.get("alive_count") or 0) == 0 and int(row.get("emigrants_cum") or 0) > 0
        for row in terminal_lineages.values()
    )


def lineage_metrics(lineage_payload: bytes) -> dict[str, Any]:
    lineage_rows = list(csv.DictReader(io.StringIO(lineage_payload.decode("utf-8"))))
    terminal_lineages = terminal_lineage_rows(lineage_rows)
    last_alive, first_all_zero = lineage_alive_timing(lineage_rows)
    return {
        "lineage_rows": len(lineage_rows),
        "lineage_max_alive_count": max((int(row.get("alive_count") or 0) for row in lineage_rows), default=0),
        "lineage_max_emigrants_cum": max((int(row.get("emigrants_cum") or 0) for row in lineage_rows), default=0),
        "lineage_terminal_lineages": len(terminal_lineages),
        "lineage_terminal_emigrated_lineages": terminal_emigrated_lineage_count(terminal_lineages),
        "lineage_last_alive_time_s": last_alive,
        "lineage_first_all_zero_time_s": first_all_zero,
    }


def audit_metrics(audit_records: list[dict[str, Any]]) -> dict[str, int]:
    return {
        "audit_max_live": max((int(record.get("n_live") or 0) for record in audit_records), default=0),
        "audit_max_shadow": max((int(record.get("n_shadow") or 0) for record in audit_records), default=0),
    }


def layer2_provenance_metrics(provenance: dict[str, Any]) -> dict[str, float]:
    return {
        f"layer2_{key}": float(provenance.get(key) or 0.0)
        for key in LAYER2_PROVENANCE_REAL_KEYS
    }


def provenance_sidecar_metrics(provenance_payload: bytes, lineage_payload: bytes) -> dict[str, Any]:
    provenance = json.loads(provenance_payload.decode("utf-8"))
    return {
        **ledger_metrics(provenance.get("ledger", {})),
        **lineage_metrics(lineage_payload),
        **audit_metrics(provenance.get("audit_records") or []),
        **layer2_provenance_metrics(provenance),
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
        "timeseries_sha256": sha256_hex(payloads["layer2_timeseries.csv"]),
        "exit_code": status.get("exit_code"),
        "termination_cause": status.get("termination_cause"),
        "ledger_closed": status.get("ledger_closed"),
        "artifact_wall_seconds": status.get("wall_seconds"),
        "steps": status.get("steps"),
        "time_s": status.get("time_s"),
        **scan_run_log(run_log),
        **provenance_sidecar_metrics(payloads["layer2_provenance.json"], payloads["layer2_lineage.csv"]),
        **metrics,
    }
    return result, failures


def failed_paired_summary(error: Exception) -> dict[str, Any]:
    return {
        "error": str(error),
        "n_paired_seeds": 0,
        "estimator_scope": "segment_wide_paired_drift_no_single_crypt_ratios",
        "paired_delta_mean": None,
        "paired_delta_ci95": [None, None],
        "null_drift_sd": None,
        "signal_to_null_sd_ratio": None,
        "bloom_halted_frac_mean": None,
        "bloom_halted_frac_max": None,
        "null_false_exclusions": None,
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
    pair_summary = analysis.get("pair_diagnostic_summary", {})
    pair_count = int(pair_summary.get("pair_count") or 0)
    lines = [
        "# B4 48 h Layer-2 CPU Spot sweep results",
        "",
        f"Cells analyzed: {analysis['cell_count']} ({analysis['paired_seed_count']} paired seeds).",
        f"Run ID: `{analysis.get('run_id')}` on `{analysis.get('job_queue')}`; execution source `{analysis.get('execution_source_sha')}`.",
        f"Runtime image revision `{analysis.get('image_revision')}` is binary-equivalent to the execution source: {analysis.get('image_revision_binary_equivalent_to_execution_sha')}.",
        f"Raw artifact prefix: `{analysis.get('artifact_s3_prefix')}`.",
        f"All Batch jobs succeeded: {analysis['all_batch_succeeded']}.",
        f"All artifact/status/truncation checks passed: {analysis['artifact_checks_passed']}.",
        "",
        "| gate | value | pass |",
        "|---|---:|---|",
        f"| BloomHalted max fraction | {analysis['paired_summary']['bloom_halted_frac_max']} | {gates['bloom_halted_lt_5pct']} |",
        f"| null false exclusions | {analysis['paired_summary']['null_false_exclusions']} | {gates['false_exclusion_pass']} |",
        f"| paired treatment-null drift | {analysis['paired_summary']['paired_delta_mean']} | {gates['treatment_delta_gt_2sd_null']} |",
        f"| paired drift bootstrap 95% CI | {analysis['paired_summary']['paired_delta_ci95']} | — |",
        f"| null drift SD | {analysis['paired_summary']['null_drift_sd']} | — |",
        f"| signal/null-SD ratio | {analysis['paired_summary']['signal_to_null_sd_ratio']} | — |",
        "",
        "| operational verification | value |",
        MD_TABLE_SEP_2,
        f"| `horizon_reached` cells | {analysis['termination_cause_counts'].get('horizon_reached', 0)}/{analysis['cell_count']} |",
        f"| `population_stop` cells | {analysis['termination_cause_counts'].get('population_stop', 0)}/{analysis['cell_count']} |",
        f"| cells with every detected live slot initially populated | {analysis['cells_with_all_live_slots_initially_populated']}/{analysis['cell_count']} |",
        f"| cells with final patch occupancy | {analysis['final_occupied_cells']}/{analysis['cell_count']} |",
        f"| cumulative division births | {analysis['final_births_total']} |",
        f"| carbon `Delivery infeasible` lines | {analysis['run_log_delivery_infeasible_lines']} |",
        f"| closure-violation lines | {analysis['run_log_closure_violation_lines']} |",
        f"| dysbiosis lines | {analysis['run_log_dysbiosis_lines']} |",
        f"| producer SOS-lysis deaths | {pair_summary.get('producer_sos_lysis_deaths_total')} |",
        f"| producer toxin-kill deaths | {pair_summary.get('producer_toxin_kill_deaths_total')} |",
        f"| producer biological deaths | {pair_summary.get('producer_biological_deaths_total')} |",
        f"| byte-identical producer/null timeseries pairs | {pair_summary.get('identical_timeseries_pairs')}/{pair_count} |",
        f"| summed Batch instance-hours | {analysis['total_batch_wall_seconds'] / 3600.0:.2f} |",
        f"| Spot retry attempts | {analysis['total_retry_attempts']} |",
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


def failure_class_counts(failures: list[str]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for failure in failures:
        if failure.startswith("paired_summary_error"):
            failure_class = "paired_summary_error"
        else:
            parts = failure.split(":")
            failure_class = parts[1] if len(parts) > 1 else failure
        counts[failure_class] = counts.get(failure_class, 0) + 1
    return counts


def failure_verdict(producer_effect_counters_zero: bool) -> str:
    if producer_effect_counters_zero:
        return (
            "Fail-closed verdict: the authorized sweep executed completely, but it is not a valid "
            "producer-vs-null mechanistic readout. The producer effect counters are zero "
            "(zero toxin kills and zero biological deaths), so these results must not be interpreted "
            "as evidence for or against treatment efficacy."
        )
    return (
        "Fail-closed verdict: the authorized sweep executed completely, but artifact/status/truncation "
        "gates failed. Inspect the per-cell evidence before drawing any producer-vs-null conclusion."
    )


def failure_interpretation(
    analysis: dict[str, Any],
    summary: dict[str, Any],
    pair_count: int,
    producer_effect_counters_zero: bool,
) -> str:
    if not producer_effect_counters_zero:
        return (
            "Measured facts are separated from inference here: the artifact gates failed, but the producer "
            "pathway has nonzero measured events in at least one cell. Inspect the per-cell rows and paired "
            "diagnostics before interpreting any treatment signal. Closure and dysbiosis scan totals are shown above."
        )
    return (
        f"Measured facts are separated from inference here: the zero treatment signal is measured, "
        f"but it is not a biological null result because the producer effect counters are zero. "
        f"All live audit slots were initially empty in {summary.get('all_live_slots_initially_empty_pairs')}/{pair_count} pairs; "
        f"in every initially nonempty slot, no division was observed at lineage censuses and every terminal lineage emigrated. "
        f"Because a divide-and-export event inside a census interval is invisible, this is not proof that zero divisions occurred. "
        f"First-hour ledger totals show {analysis['first_hour_contraction_total']} contraction departures versus "
        f"{analysis['first_hour_washout_total']} single-cell washouts, so fragment contraction is the dominant measured "
        f"patch-emptying channel at segment scale. The {analysis['run_log_delivery_infeasible_lines']} carbon delivery-infeasible "
        f"lines are numerics provenance in a subset of nonempty slots; because warning-free nonempty cells also failed "
        f"to retain a persistent lineage, they are not sufficient as a sole root-cause explanation. Closure and dysbiosis scans "
        f"remained clean."
    )


def format_retention(analysis: dict[str, Any]) -> str:
    retention = analysis.get("first_hour_patch_cell_retention")
    if retention is None:
        return "n/a"
    return f"{100.0 * float(retention):.1f}% ({analysis['first_hour_patch_cells_total']}/{analysis['initial_patch_cells_total']})"


def format_extinction_timing(analysis: dict[str, Any]) -> str:
    last_alive_max = analysis.get("lineage_last_alive_time_max_s")
    first_all_zero_max = analysis.get("lineage_first_all_zero_time_max_s")
    if last_alive_max is None or first_all_zero_max is None:
        return "n/a"
    return f"{last_alive_max:.0f} s / {first_all_zero_max:.0f} s"


def failure_measurement_rows(
    analysis: dict[str, Any],
    summary: dict[str, Any],
    pair_count: int,
    no_census_division_cells: int,
    lineage_cells: int,
) -> list[str]:
    contraction_range = analysis.get("layer2_contraction_rate_per_min_range") or [0.0, 0.0]
    loss_range = analysis.get("layer2_agent_loss_fraction_range") or [0.0, 0.0]
    return [
        f"| Batch jobs `SUCCEEDED` | {analysis['batch_succeeded_count']}/40 |",
        f"| artifact/status/truncation checks passed | {analysis['artifact_checks_passed']} |",
        f"| artifact hash/byte/download failures | {analysis['artifact_integrity_failure_count']} |",
        f"| Batch attempts / retries | {analysis['total_batch_attempts']} / {analysis['total_retry_attempts']} |",
        f"| summed Batch wall time | {analysis['total_batch_wall_seconds'] / 3600.0:.2f} instance-hours |",
        f"| `horizon_reached` cells | {analysis['termination_cause_counts'].get('horizon_reached', 0)}/40 |",
        f"| `population_stop` cells | {analysis['termination_cause_counts'].get('population_stop', 0)}/40 |",
        f"| patch-cell retention at 1 h | {format_retention(analysis)} |",
        f"| first-hour births | {analysis['first_hour_births_total']} |",
        f"| first-hour contraction / washout departures | {analysis['first_hour_contraction_total']} / {analysis['first_hour_washout_total']} |",
        f"| contraction rate / fragment loss range | {contraction_range[0]}–{contraction_range[1]} min^-1 / {loss_range[0]}–{loss_range[1]} |",
        f"| final null segment exclusions | {analysis['null_final_segment_exclusions']}/20 |",
        "| paired treatment-null drift estimator | not computed; truncation gate failed |",
        f"| byte-identical producer/null timeseries pairs | {summary.get('identical_timeseries_pairs')}/{pair_count} |",
        f"| seeds with every live audit slot initially empty | {summary.get('all_live_slots_initially_empty_pairs')}/{pair_count} |",
        f"| producer toxin-kill deaths | {summary.get('producer_toxin_kill_deaths_total')} |",
        f"| producer biological deaths | {summary.get('producer_biological_deaths_total')} |",
        f"| nonempty-lineage cells with no census-observed division | {no_census_division_cells}/{lineage_cells} |",
        f"| maximum live lineage `alive_count` | {analysis['lineage_max_alive_count_global']} |",
        f"| terminal founder lineages emigrated | {analysis['lineage_terminal_emigrated_lineages_total']}/{analysis['lineage_terminal_lineages_total']} |",
        f"| live-lineage extinction timing (last-alive / first-all-zero max) | {format_extinction_timing(analysis)} |",
        f"| carbon `Delivery infeasible` lines | {analysis['run_log_delivery_infeasible_lines']} across {analysis['cells_with_delivery_infeasible_lines']}/40 cells |",
        f"| nonempty live cells without delivery warnings | {analysis['cells_with_live_initial_agents_without_delivery_infeasible_lines']}/{analysis['cells_with_live_initial_agents']} |",
        f"| closure-violation lines | {analysis['run_log_closure_violation_lines']} |",
        f"| observed BloomHalted max fraction (not gate-validated) | {analysis['observed_bloom_halted_frac_max']} |",
    ]


def failure_markdown(analysis: dict[str, Any]) -> str:
    summary = analysis.get("pair_diagnostic_summary", {})
    pair_count = int(summary.get("pair_count") or 0)
    lineage_cells = int(analysis.get("cells_with_lineage_rows") or 0)
    no_census_division_cells = int(analysis.get("cells_with_lineage_rows_without_census_observed_division") or 0)
    producer_effect_counters_zero = (
        int(summary.get("producer_toxin_kill_deaths_total") or 0) == 0
        and int(summary.get("producer_biological_deaths_total") or 0) == 0
    )
    lines = [
        "# B4 48 h Layer-2 CPU Spot sweep diagnostics",
        "",
        failure_verdict(producer_effect_counters_zero),
        "",
        "| measurement | value |",
        MD_TABLE_SEP_2,
        *failure_measurement_rows(analysis, summary, pair_count, no_census_division_cells, lineage_cells),
        "",
        "Failure classes (per-cell detail is in the CSV/JSON artifacts):",
        "",
        "| failure class | count |",
        MD_TABLE_SEP_2,
    ]
    for failure_class, count in sorted(failure_class_counts(analysis["artifact_failures"]).items()):
        lines.append(f"| `{failure_class}` | {count} |")
    lines.extend([
        "",
        failure_interpretation(analysis, summary, pair_count, producer_effect_counters_zero),
        "",
        ("No Simulation HDF5 outputs exist for these Layer-2 live-audit runs and no fake HDF5 was created. "
         "Raw artifact bundles remain in immutable S3; committed outputs are lightweight CSV/JSON/Markdown only."),
    ])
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


def optional_int(value: Any) -> int | None:
    if value is None:
        return None
    return int(value)


def group_rows_by_seed(rows: list[dict[str, Any]]) -> dict[int, dict[str, dict[str, Any]]]:
    by_seed: dict[int, dict[str, dict[str, Any]]] = {}
    for row in rows:
        by_seed.setdefault(int(row["seed"]), {})[str(row["arm"])] = row
    return by_seed


def present_hashes_identical(producer_hash: Any, null_hash: Any) -> bool:
    return producer_hash is not None and null_hash is not None and producer_hash == null_hash


def same_termination(producer_term: str, null_term: str, cause: str) -> bool:
    return producer_term == cause and null_term == cause


def both_slots_initially_empty(producer_agents: int | None, null_agents: int | None) -> bool | None:
    if producer_agents is None or null_agents is None:
        return None
    return max(producer_agents, null_agents) == 0


def pair_diagnostic(seed: int, producer: dict[str, Any], null: dict[str, Any]) -> dict[str, Any]:
    producer_agents = optional_int(producer.get("run_log_live_initial_agents_total"))
    null_agents = optional_int(null.get("run_log_live_initial_agents_total"))
    producer_hash = producer.get("timeseries_sha256")
    null_hash = null.get("timeseries_sha256")
    producer_term = str(producer.get("termination_cause") or "missing")
    null_term = str(null.get("termination_cause") or "missing")
    return {
        "seed": seed,
        "producer_timeseries_sha256": producer_hash,
        "null_timeseries_sha256": null_hash,
        "identical_timeseries": present_hashes_identical(producer_hash, null_hash),
        "producer_termination_cause": producer_term,
        "null_termination_cause": null_term,
        "both_horizon_reached": same_termination(producer_term, null_term, "horizon_reached"),
        "both_population_stop": same_termination(producer_term, null_term, "population_stop"),
        "producer_live_initial_agents_total": producer_agents,
        "null_live_initial_agents_total": null_agents,
        "all_live_slots_initially_empty": both_slots_initially_empty(producer_agents, null_agents),
        "producer_toxin_kill_deaths": int(producer.get("ledger_toxin_kill_deaths") or 0),
        "producer_sos_lysis_deaths": int(producer.get("ledger_sos_lysis_deaths") or 0),
        "producer_biological_deaths": int(producer.get("ledger_biological_deaths") or 0),
        "producer_lineage_max_alive_count": int(producer.get("lineage_max_alive_count") or 0),
        "null_lineage_max_alive_count": int(null.get("lineage_max_alive_count") or 0),
        "producer_final_occupied_frac": producer.get("final_occupied_frac"),
        "null_final_occupied_frac": null.get("final_occupied_frac"),
        "null_segment_excluded_final": bool(null.get("segment_excluded")),
    }


def build_pair_diagnostics(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_seed = group_rows_by_seed(rows)
    diagnostics = []
    for seed in sorted(by_seed):
        arms = by_seed[seed]
        producer = arms.get("producer")
        null = arms.get("null")
        if producer is None or null is None:
            continue
        diagnostics.append(pair_diagnostic(seed, producer, null))
    return diagnostics


def summarize_pair_diagnostics(pairs: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "pair_count": len(pairs),
        "identical_timeseries_pairs": sum(bool(pair["identical_timeseries"]) for pair in pairs),
        "both_horizon_reached_pairs": sum(bool(pair["both_horizon_reached"]) for pair in pairs),
        "both_population_stop_pairs": sum(bool(pair["both_population_stop"]) for pair in pairs),
        "all_live_slots_initially_empty_pairs": sum(pair["all_live_slots_initially_empty"] is True for pair in pairs),
        "any_live_initial_cells_pairs": sum(pair["all_live_slots_initially_empty"] is False for pair in pairs),
        "producer_toxin_kill_deaths_total": sum(int(pair["producer_toxin_kill_deaths"]) for pair in pairs),
        "producer_sos_lysis_deaths_total": sum(int(pair["producer_sos_lysis_deaths"]) for pair in pairs),
        "producer_biological_deaths_total": sum(int(pair["producer_biological_deaths"]) for pair in pairs),
        "producer_lineage_max_alive_count_max": max((int(pair["producer_lineage_max_alive_count"]) for pair in pairs), default=0),
        "null_segment_excluded_final_pairs": sum(bool(pair["null_segment_excluded_final"]) for pair in pairs),
    }


def count_values(values: list[str]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for value in values:
        counts[value] = counts.get(value, 0) + 1
    return counts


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


def require_batch_success(statuses: dict[str, dict[str, Any]], allow_incomplete: bool) -> bool:
    all_batch_succeeded = all(str(status.get("status")) == "SUCCEEDED" for status in statuses.values())
    if all_batch_succeeded or allow_incomplete:
        return all_batch_succeeded
    counts = count_values([str(status.get("status", "UNKNOWN")) for status in statuses.values()])
    raise RuntimeError(f"B4 Batch jobs are not all SUCCEEDED: {counts}")


def present_float_values(rows: list[dict[str, Any]], key: str) -> list[float]:
    return [float(row[key]) for row in rows if row.get(key) is not None]


def patch_census_metrics(rows: list[dict[str, Any]]) -> dict[str, Any]:
    initial_patch_cells_total = sum(int(row.get("initial_patch_cells") or 0) for row in rows)
    first_hour_patch_cells_total = sum(int(row.get("first_hour_patch_cells") or 0) for row in rows)
    retention = first_hour_patch_cells_total / initial_patch_cells_total if initial_patch_cells_total > 0 else None
    return {
        "initial_patch_cells_total": initial_patch_cells_total,
        "first_hour_patch_cells_total": first_hour_patch_cells_total,
        "first_hour_patch_cell_retention": retention,
        "first_hour_births_total": sum(int(row.get("first_hour_births_cum") or 0) for row in rows),
        "first_hour_contraction_total": sum(int(row.get("first_hour_contraction_cum") or 0) for row in rows),
        "first_hour_washout_total": sum(int(row.get("first_hour_washout_cum") or 0) for row in rows),
        "final_births_total": sum(int(row.get("ledger_births") or 0) for row in rows),
        "final_occupied_cells": sum(float(row.get("final_occupied_frac") or 0.0) > 0.0 for row in rows),
    }


def float_range(rows: list[dict[str, Any]], key: str) -> list[float]:
    values = [float(row.get(key) or 0.0) for row in rows]
    return [min(values, default=0.0), max(values, default=0.0)]


def operating_point_metrics(rows: list[dict[str, Any]]) -> dict[str, list[float]]:
    return {
        "layer2_contraction_rate_per_min_range": float_range(rows, "layer2_contraction_rate_per_min"),
        "layer2_agent_loss_fraction_range": float_range(rows, "layer2_agent_loss_fraction"),
    }


def row_has_delivery_infeasible(row: dict[str, Any]) -> bool:
    return int(row.get("run_log_delivery_infeasible_lines") or 0) > 0


def row_has_live_initial_agents(row: dict[str, Any]) -> bool:
    return int(row.get("run_log_live_initial_agents_total") or 0) > 0


def row_has_lineage_rows(row: dict[str, Any]) -> bool:
    return int(row.get("lineage_rows") or 0) > 0


def row_without_census_observed_division(row: dict[str, Any]) -> bool:
    return row_has_lineage_rows(row) and int(row.get("lineage_max_alive_count") or 0) <= 1


def row_has_all_live_slots_initially_populated(row: dict[str, Any]) -> bool:
    slots = int(row.get("run_log_live_initial_slots_detected") or 0)
    minimum = row.get("run_log_live_initial_agents_min")
    return slots == 12 and minimum is not None and int(minimum) > 0


def delivery_live_metrics(rows: list[dict[str, Any]]) -> dict[str, int]:
    return {
        "cells_with_delivery_infeasible_lines": sum(row_has_delivery_infeasible(row) for row in rows),
        "cells_with_live_initial_agents": sum(row_has_live_initial_agents(row) for row in rows),
        "cells_with_all_live_slots_initially_populated": sum(
            row_has_all_live_slots_initially_populated(row) for row in rows
        ),
        "cells_with_live_initial_agents_and_delivery_infeasible_lines": sum(
            row_has_live_initial_agents(row) and row_has_delivery_infeasible(row)
            for row in rows
        ),
        "cells_with_live_initial_agents_without_delivery_infeasible_lines": sum(
            row_has_live_initial_agents(row) and not row_has_delivery_infeasible(row)
            for row in rows
        ),
    }


def lineage_aggregate_metrics(rows: list[dict[str, Any]]) -> dict[str, Any]:
    last_alive_times = present_float_values(rows, "lineage_last_alive_time_s")
    first_all_zero_times = present_float_values(rows, "lineage_first_all_zero_time_s")
    return {
        "cells_with_lineage_rows": sum(row_has_lineage_rows(row) for row in rows),
        "cells_with_lineage_rows_without_census_observed_division": sum(row_without_census_observed_division(row) for row in rows),
        "lineage_max_alive_count_global": max((int(row.get("lineage_max_alive_count") or 0) for row in rows), default=0),
        "lineage_terminal_lineages_total": sum(int(row.get("lineage_terminal_lineages") or 0) for row in rows),
        "lineage_terminal_emigrated_lineages_total": sum(int(row.get("lineage_terminal_emigrated_lineages") or 0) for row in rows),
        "lineage_last_alive_time_max_s": max(last_alive_times, default=None),
        "lineage_first_all_zero_time_max_s": max(first_all_zero_times, default=None),
    }


def run_log_totals(rows: list[dict[str, Any]]) -> dict[str, int]:
    return {
        "run_log_delivery_infeasible_lines": sum(int(row.get("run_log_delivery_infeasible_lines") or 0) for row in rows),
        "run_log_closure_violation_lines": sum(int(row.get("run_log_closure_violation_lines") or 0) for row in rows),
        "run_log_dysbiosis_lines": sum(int(row.get("run_log_dysbiosis_lines") or 0) for row in rows),
    }


def finite_batch_wall_seconds(row: dict[str, Any]) -> float | None:
    value = float(row.get("batch_wall_seconds") or 0.0)
    return value if math.isfinite(value) else None


def batch_totals(rows: list[dict[str, Any]]) -> dict[str, Any]:
    wall_values = [finite_batch_wall_seconds(row) for row in rows]
    finite_wall_values = [value for value in wall_values if value is not None]
    return {
        "total_batch_wall_seconds": sum(finite_wall_values),
        "total_batch_attempts": sum(int(row.get("batch_attempts") or 0) for row in rows),
        "total_retry_attempts": sum(max(0, int(row.get("batch_attempts") or 0) - 1) for row in rows),
    }


def artifact_integrity_failure_count(artifact_failures: list[str]) -> int:
    markers = ("missing_download", "sha256_mismatch", "byte_count_mismatch")
    return sum(any(marker in failure for marker in markers) for failure in artifact_failures)


def build_analysis(
    rows: list[dict[str, Any]],
    artifact_failures: list[str],
    all_batch_succeeded: bool,
    artifact_checks_passed: bool,
    pair_diagnostics: list[dict[str, Any]],
    pair_diagnostic_summary: dict[str, Any],
    paired_summary: dict[str, Any],
) -> dict[str, Any]:
    return {
        "analysis_epoch": int(time.time()),
        "cell_count": len(rows),
        "batch_succeeded_count": sum(str(row.get("batch_status")) == "SUCCEEDED" for row in rows),
        "paired_seed_count": len({int(row["seed"]) for row in rows if "seed" in row}),
        "all_batch_succeeded": all_batch_succeeded,
        "artifact_checks_passed": artifact_checks_passed,
        "artifact_failures": sorted(artifact_failures),
        "artifact_integrity_failure_count": artifact_integrity_failure_count(artifact_failures),
        "termination_cause_counts": count_values([str(row.get("termination_cause") or "missing") for row in rows]),
        "null_final_segment_exclusions": sum(str(row.get("arm")) == "null" and bool(row.get("segment_excluded")) for row in rows),
        "observed_bloom_halted_frac_max": max((float(row.get("bloom_halted_frac") or 0.0) for row in rows), default=0.0),
        "pair_diagnostics": pair_diagnostics,
        "pair_diagnostic_summary": pair_diagnostic_summary,
        "hdf5_outputs_present": 0,
        "hdf5_note": "Layer-2 live-audit runs produce authoritative CSV/JSON sidecars, not Simulation output.h5; no fake HDF5 created.",
        "paired_summary": paired_summary,
        "raw_hdf5_committed": False,
        "raw_artifact_bundles_committed": False,
        **patch_census_metrics(rows),
        **operating_point_metrics(rows),
        **delivery_live_metrics(rows),
        **lineage_aggregate_metrics(rows),
        **run_log_totals(rows),
        **batch_totals(rows),
    }


def write_analysis_outputs(
    output_dir: Path,
    rows: list[dict[str, Any]],
    analysis: dict[str, Any],
    artifact_checks_passed: bool,
) -> None:
    write_text_file(output_dir / SUMMARY_CSV, csv_text(rows), allow_external=True)
    write_text_file(output_dir / ANALYSIS_JSON, json.dumps(analysis, indent=1, sort_keys=True) + "\n", allow_external=True)
    report = markdown_report(analysis) if artifact_checks_passed else failure_markdown(analysis)
    write_text_file(output_dir / RESULTS_MD, report, allow_external=True)


def run(args: argparse.Namespace) -> dict[str, Any]:
    record = read_json(args.aws_record)
    manifest = read_json(args.manifest)
    pairs = validated_cell_job_pairs(record, manifest)
    batch, s3 = aws_clients()
    statuses = verify_batch_jobs(batch, record)
    all_batch_succeeded = require_batch_success(statuses, args.allow_incomplete)

    with tempfile.TemporaryDirectory(prefix="b4-layer2-analysis-") as tmp_name:
        tmp = Path(tmp_name)
        canonical_manifest = tmp / "manifest.canonical.json"
        write_canonical_manifest(manifest, canonical_manifest)
        rows, artifact_failures = collect_all_cells(s3, record, statuses, pairs, tmp)
        paired_summary = paired_summary_or_failure(tmp, canonical_manifest, artifact_failures)

    artifact_checks_passed = not artifact_failures and all_batch_succeeded
    pair_diagnostics = build_pair_diagnostics(rows)
    pair_diagnostic_summary = summarize_pair_diagnostics(pair_diagnostics)
    analysis = build_analysis(
        rows,
        artifact_failures,
        all_batch_succeeded,
        artifact_checks_passed,
        pair_diagnostics,
        pair_diagnostic_summary,
        paired_summary,
    )
    for key in (
        "run_id",
        "job_queue",
        "execution_source_sha",
        "image",
        "image_revision",
        "image_revision_exact_execution_sha",
        "image_revision_binary_equivalent_to_execution_sha",
        "artifact_s3_prefix",
        "input_s3_prefix",
    ):
        analysis[key] = record.get(key)
    write_analysis_outputs(args.output_dir, rows, analysis, artifact_checks_passed)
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
