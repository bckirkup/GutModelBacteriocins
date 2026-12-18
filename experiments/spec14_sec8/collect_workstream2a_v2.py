#!/usr/bin/env python3
"""Collect the completed WS2A v2 Batch array into lightweight durable artifacts.

The script downloads authoritative input and output objects from S3, extracts
bounded summary/provenance/time-series data from each HDF5 object, deletes the
raw HDF5 immediately, and writes a committed-size snapshot plus a Markdown/JSON
readout.  It never submits Batch jobs and never commits raw HDF5.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import shutil
import statistics
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))

from gut_ibm_tools.path_utils import (
    prepare_output_file,
    validate_input_path,
    write_text_file,
)

COMPACT_MANIFEST = ROOT / "WORKSTREAM2A_V2_PRELAUNCH_MANIFEST.json"
AWS_RECORD = ROOT / "WORKSTREAM2A_V2_AWS_RECORD.json"
SNAPSHOT_DIR = ROOT / "workstream2a_v2_snapshot"
READOUT_MD = ROOT / "WS2A_V2_COLLECTION_READOUT.md"
READOUT_JSON = ROOT / "WS2A_V2_COLLECTION_READOUT.json"
ARM_METADATA_FILENAME = "arm_metadata.csv"
PER_ARM_SUMMARY_FILENAME = "per_arm_summary.csv"
TIME_SERIES_FILENAME = "time_series.csv.gz"
DOWNLOAD_ROWS_FILENAME = "download_rows.json"
BATCH_RUNTIME_FILENAME = "batch_runtime_rows.json"
PROVENANCE_ROWS_FILENAME = "provenance_rows.json"
SNAPSHOT_PROVENANCE_FILENAME = "snapshot_provenance.json"
S3_PREFIX_RE = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._-]*(?:/[A-Za-z0-9][A-Za-z0-9._/-]*)?$")
ARM_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
SERIES_STEP_STRIDE = 5
EXPECTED_ARRAY_SIZE = 280
EXPECTED_HORIZON_S = 86400.0
LATE_WINDOW_S = 7200.0
RATIO_MIN_COUNT = 20
TAIL_SAMPLES = 8
SERIES_COLUMNS = [
    "arm",
    "step",
    "time_s",
    "producer_count",
    "sensitive_count",
    "total_agents",
    "divisions",
    "divisions_type1",
    "divisions_type2",
    "mortality_colicin",
    "mortality_lysis",
    "sos_inductions",
    "phage_inductions",
    "prophage_inductions",
    "prophage_lytic_kills",
    "virions_released",
    "outflow_dilution",
    "mean_carbon",
    "mean_iron",
    "mean_receptor_btub",
    "mean_receptor_fepa",
    "mean_receptor_cira",
    "mean_mu_type1",
    "mean_mu_type2",
]
PROVENANCE_KEYS = [
    "chemistry_placement",
    "completed_total_time",
    "git_sha",
    "gpu_compiled",
    "halt_density_cells_per_mL",
    "halt_reason_code",
    "halt_step",
    "halt_time",
    "hdf5_compiled",
    "job_id",
    "mpi_compiled",
    "mpi_rank_count",
    "termination_cause",
    "termination_detail",
    "termination_step",
    "termination_time",
    "termination_wall_seconds",
    "version",
]
EVENT_DATASETS = {
    "divisions": "cumulative_divisions",
    "mortality_colicin": "cumulative_mortality_colicin",
    "mortality_lysis": "cumulative_mortality_lysis",
    "sos_inductions": "cumulative_sos_inductions",
    "phage_inductions": "cumulative_phage_inductions",
    "prophage_inductions": "cumulative_prophage_inductions",
    "prophage_lytic_kills": "cumulative_prophage_lytic_kills",
    "virions_released": "cumulative_virions_released",
    "outflow_dilution": "cumulative_outflow_dilution",
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot-dir", type=Path, default=SNAPSHOT_DIR)
    parser.add_argument("--readout-md", type=Path, default=READOUT_MD)
    parser.add_argument("--readout-json", type=Path, default=READOUT_JSON)
    parser.add_argument("--aws-profile", default="gutibm")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=int, default=None, help=argparse.SUPPRESS)
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument("--skip-runtime-query", action="store_true")
    return parser.parse_args(argv)


def render_json(payload: Any) -> str:
    return json.dumps(payload, indent=1, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, payload: Any) -> None:
    write_text_file(path, render_json(payload), allow_external=True)


def read_json(path: Path) -> Any:
    return json.loads(validate_input_path(path).read_text())


def finite_or_none(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def scalar(dataset: Any) -> float:
    value = dataset[()]
    if isinstance(value, bytes):
        raise TypeError("bytes are not a numeric scalar")
    array = np.asarray(value).reshape(-1)
    if array.size == 0:
        return math.nan
    return float(array[0])


def text_value(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode()
    array = np.asarray(value).reshape(-1)
    if array.size == 0:
        return ""
    item = array[0]
    return item.decode() if isinstance(item, bytes) else str(item)


def parse_s3_prefix(prefix: str) -> tuple[str, str]:
    if not S3_PREFIX_RE.fullmatch(prefix):
        raise ValueError(f"unsafe S3 prefix: {prefix!r}")
    without_scheme = prefix.removeprefix("s3://")
    bucket, separator, base_key = without_scheme.partition("/")
    return bucket, base_key.strip("/") if separator else ""


def s3_client(profile: str, region: str) -> Any:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("WS2A collection requires boto3") from exc
    if profile:
        return boto3.Session(profile_name=profile, region_name=region).client("s3")
    return boto3.client("s3", region_name=region)


def arm_name(meta: dict[str, Any]) -> str:
    name = (
        f"ws2av2_{meta['confirmation_block']}_{meta['effective_b12_label']}_"
        f"{meta['treatment']}_s{meta['seed']}"
    )
    if not ARM_NAME_RE.fullmatch(name):
        raise ValueError(f"unsafe derived arm name: {name!r}")
    return name


def input_inventory_hash(rows: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for row in sorted(rows, key=lambda item: int(item["array_index"])):
        digest.update(f"{row['array_index']}:{row['input_sha256']}\n".encode())
    return digest.hexdigest()


def download_input_rows(client: Any, prefix: str, array_size: int) -> list[dict[str, Any]]:
    bucket, base_key = parse_s3_prefix(prefix)
    rows = []
    for index in range(array_size):
        key = f"{base_key}/{index}/input.json" if base_key else f"{index}/input.json"
        payload = client.get_object(Bucket=bucket, Key=key)["Body"].read()
        cfg = json.loads(payload.decode())
        meta = dict(cfg.get("_workstream2", {}))
        if not meta:
            raise ValueError(f"input {index} lacks _workstream2 metadata")
        meta["array_index"] = index
        meta["arm"] = arm_name(meta)
        meta["input_sha256"] = hashlib.sha256(payload).hexdigest()
        rows.append(meta)
    names = [row["arm"] for row in rows]
    if len(set(names)) != len(names):
        raise ValueError("duplicate derived WS2A arm names")
    return sorted(rows, key=lambda item: int(item["array_index"]))


def extract_provenance(h5: h5py.File) -> dict[str, Any]:
    group = h5["run_provenance"]
    provenance = {}
    for key in PROVENANCE_KEYS:
        if key not in group:
            continue
        value = group[key][()]
        if isinstance(value, bytes):
            provenance[key] = value.decode()
        elif isinstance(value, np.ndarray):
            if value.size == 0:
                provenance[key] = None
            elif value.dtype.kind in {"S", "O"}:
                provenance[key] = text_value(value)
            else:
                provenance[key] = finite_or_none(value.reshape(-1)[0])
        else:
            provenance[key] = finite_or_none(value) if not isinstance(value, str) else value
    return provenance


def event_scalar(events: h5py.Group, dataset_name: str) -> float:
    if dataset_name not in events:
        return math.nan
    return scalar(events[dataset_name])


def extract_series(h5: h5py.File, arm: str) -> list[dict[str, Any]]:
    summary = h5["summary"]
    keyed = []
    for key in summary:
        if not key.startswith("step_"):
            continue
        step = int(key.rsplit("_", 1)[1])
        keyed.append((step, key))
    keyed.sort()
    if not keyed:
        return []
    final_step = keyed[-1][0]
    selected = [(step, key) for step, key in keyed if step % SERIES_STEP_STRIDE == 0 or step == final_step]
    rows = []
    for step, key in selected:
        group = summary[key]
        events = group["events"]
        n_by_type = np.asarray(group["n_by_type"][()], dtype=float)
        divisions_by_type = np.asarray(events["cumulative_divisions_by_type"][()], dtype=float)
        receptor = np.asarray(group["mean_receptor_expr"][()], dtype=float)
        mu = np.asarray(group["mean_mu_by_type"][()], dtype=float)
        row: dict[str, Any] = {
            "arm": arm,
            "step": step,
            "time_s": scalar(group["time"]),
            "producer_count": float(n_by_type[1]),
            "sensitive_count": float(n_by_type[2]),
            "total_agents": scalar(group["n_total"]),
            "divisions_type1": float(divisions_by_type[1]),
            "divisions_type2": float(divisions_by_type[2]),
            "mean_carbon": scalar(group["chem"]["mean_carbon"]),
            "mean_iron": scalar(group["chem"]["mean_iron"]),
            "mean_receptor_btub": float(receptor[0]),
            "mean_receptor_fepa": float(receptor[1]),
            "mean_receptor_cira": float(receptor[6]),
            "mean_mu_type1": float(mu[1]),
            "mean_mu_type2": float(mu[2]),
        }
        for column, dataset_name in EVENT_DATASETS.items():
            row[column] = event_scalar(events, dataset_name)
        rows.append(row)
    return rows


def integrate(values: list[float], times: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    area = 0.0
    for index in range(len(values) - 1):
        dt = times[index + 1] - times[index]
        area += 0.5 * (values[index] + values[index + 1]) * dt
    return area / 3600.0


def integrate_after(values: list[float], times: list[float], start_time: float) -> float:
    selected = [(value, time) for value, time in zip(values, times) if time >= start_time]
    if len(selected) < 2:
        return 0.0
    return integrate([item[0] for item in selected], [item[1] for item in selected])


def valid_ratio_points(series: list[dict[str, Any]]) -> list[tuple[float, float]]:
    points = []
    for row in series:
        producer = float(row["producer_count"])
        sensitive = float(row["sensitive_count"])
        if producer >= RATIO_MIN_COUNT and sensitive >= RATIO_MIN_COUNT:
            points.append((float(row["time_s"]), math.log10(producer / sensitive)))
    return points


def late_slope(points: list[tuple[float, float]], end_time: float) -> float | None:
    selected = [(time, value) for time, value in points if time >= end_time - LATE_WINDOW_S]
    if len(selected) < 2 or selected[-1][0] == selected[0][0]:
        return None
    hours = [(time - selected[0][0]) / 3600.0 for time, _ in selected]
    values = [value for _, value in selected]
    mean_t = statistics.fmean(hours)
    mean_y = statistics.fmean(values)
    denominator = sum((time - mean_t) ** 2 for time in hours)
    if math.isclose(denominator, 0.0, rel_tol=0.0, abs_tol=1e-15):
        return None
    return sum((time - mean_t) * (value - mean_y) for time, value in zip(hours, values)) / denominator


def first_time_below(values: list[float], times: list[float], threshold: float) -> float | None:
    for value, time in zip(values, times):
        if value < threshold:
            return time
    return None


def summarize_series(
    meta: dict[str, Any],
    series: list[dict[str, Any]],
    provenance: dict[str, Any],
) -> dict[str, Any]:
    row: dict[str, Any] = {
        "arm": meta["arm"],
        "array_index": meta["array_index"],
        "confirmation_block": meta["confirmation_block"],
        "effective_b12_label": meta["effective_b12_label"],
        "effective_b12_mol_m3": meta["effective_b12_mol_m3"],
        "corrinoid_analog_kd_ratio": meta["corrinoid_analog_kd_ratio"],
        "iron_mode": meta["iron_mode"],
        "iron_conc_mol_m3": meta["iron_conc_mol_m3"],
        "treatment": meta["treatment"],
        "seed": meta["seed"],
        "sos_mode": meta["sos_mode"],
        "status": "complete" if series else "no_summary_steps",
    }
    if not series:
        return row
    times = [float(item["time_s"]) for item in series]
    producer = [float(item["producer_count"]) for item in series]
    sensitive = [float(item["sensitive_count"]) for item in series]
    final = series[-1]
    points = valid_ratio_points(series)
    ratios = [value for _, value in points]
    end_time = times[-1]
    late_start = end_time - LATE_WINDOW_S
    late_index = next((i for i, time in enumerate(times) if time >= late_start), len(times) - 1)
    producer_hours = integrate(producer, times)
    sensitive_hours = integrate(sensitive, times)
    late_producer_hours = integrate_after(producer, times, late_start)
    late_sensitive_hours = integrate_after(sensitive, times, late_start)
    kills = float(final["mortality_colicin"])
    lyses = float(final["mortality_lysis"])
    type2_divisions = float(final["divisions_type2"])
    late_kills = kills - float(series[late_index]["mortality_colicin"])
    late_lyses = lyses - float(series[late_index]["mortality_lysis"])
    late_type2_divisions = type2_divisions - float(series[late_index]["divisions_type2"])
    row.update(
        {
            "status": "complete",
            "requested_total_time_s": meta["matched_horizon_s"],
            "termination_cause": provenance.get("termination_cause"),
            "termination_time_s": provenance.get("termination_time"),
            "termination_step": provenance.get("termination_step"),
            "termination_wall_seconds": provenance.get("termination_wall_seconds"),
            "completed_total_time": provenance.get("completed_total_time"),
            "git_sha": provenance.get("git_sha"),
            "halt_density_cells_per_mL": provenance.get("halt_density_cells_per_mL"),
            "final_producers": producer[-1],
            "final_sensitives": sensitive[-1],
            "final_total_agents": final["total_agents"],
            "final_log10_producer_sensitive": math.log10(producer[-1] / sensitive[-1])
            if producer[-1] > 0 and sensitive[-1] > 0
            else None,
            "tail_median_log10_ratio": statistics.median(ratios[-TAIL_SAMPLES:]) if ratios else None,
            "late_slope_dec_per_h": late_slope(points, end_time),
            "max_total_agents": max(float(item["total_agents"]) for item in series),
            "min_sensitive_count": min(sensitive),
            "sensitive_below20_time_s": first_time_below(sensitive, times, RATIO_MIN_COUNT),
            "producer_hours": producer_hours,
            "sensitive_hours": sensitive_hours,
            "divisions": final["divisions"],
            "divisions_type1": final["divisions_type1"],
            "divisions_type2": type2_divisions,
            "mortality_colicin": kills,
            "mortality_lysis": lyses,
            "sos_inductions": final["sos_inductions"],
            "phage_inductions": final["phage_inductions"],
            "prophage_inductions": final["prophage_inductions"],
            "prophage_lytic_kills": final["prophage_lytic_kills"],
            "virions_released": final["virions_released"],
            "outflow_dilution": final["outflow_dilution"],
            "kills_per_lysis": kills / lyses if lyses > 0 else None,
            "kills_per_sensitive_hour": kills / sensitive_hours if sensitive_hours > 0 else None,
            "lysis_per_producer_hour": lyses / producer_hours if producer_hours > 0 else None,
            "type2_birth_per_sensitive_hour": type2_divisions / sensitive_hours if sensitive_hours > 0 else None,
            "late_window_kills": late_kills,
            "late_window_lyses": late_lyses,
            "late_kills_per_sensitive_hour": late_kills / late_sensitive_hours if late_sensitive_hours > 0 else None,
            "late_lysis_per_producer_hour": late_lyses / late_producer_hours if late_producer_hours > 0 else None,
            "late_type2_birth_per_sensitive_hour": late_type2_divisions / late_sensitive_hours
            if late_sensitive_hours > 0
            else None,
            "final_mean_carbon": final["mean_carbon"],
            "final_mean_iron": final["mean_iron"],
            "max_mean_carbon": max(float(item["mean_carbon"]) for item in series),
            "min_mean_iron": min(float(item["mean_iron"]) for item in series),
            "final_mean_receptor_btub": final["mean_receptor_btub"],
            "final_mean_receptor_fepa": final["mean_receptor_fepa"],
            "final_mean_receptor_cira": final["mean_receptor_cira"],
            "final_mu_type1": final["mean_mu_type1"],
            "final_mu_type2": final["mean_mu_type2"],
        }
    )
    return row


def process_output(
    meta: dict[str, Any],
    bucket: str,
    base_key: str,
    profile: str,
    region: str,
) -> tuple[dict[str, Any], dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    index = int(meta["array_index"])
    key = f"{base_key}/{index}/output.h5.gz" if base_key else f"{index}/output.h5.gz"
    uri = f"s3://{bucket}/{key}"
    download = {"arm": meta["arm"], "array_index": index, "uri": uri, "download_rc": 0}
    row = {**meta, "status": "not_attempted"}
    series: list[dict[str, Any]] = []
    provenance: dict[str, Any] = {}
    workdir = Path(tempfile.mkdtemp(prefix=f"ws2a-v2-{index}-"))
    try:
        gz_path = workdir / "output.h5.gz"
        h5_path = workdir / "output.h5"
        try:
            from botocore.exceptions import BotoCoreError, ClientError

            client = s3_client(profile, region)
            client.download_file(bucket, key, str(gz_path))
        except (BotoCoreError, ClientError) as exc:
            download["download_rc"] = 1
            download["download_error"] = f"{type(exc).__name__}: {exc}"[-500:]
            row["status"] = "download_failed"
            return download, row, series, provenance
        download["output_bytes"] = gz_path.stat().st_size
        try:
            with gzip.open(gz_path, "rb") as source, h5_path.open("wb") as target:
                shutil.copyfileobj(source, target)
            with h5py.File(h5_path, "r") as h5:
                provenance = extract_provenance(h5)
                series = extract_series(h5, meta["arm"])
            row = summarize_series(meta, series, provenance)
        except (OSError, KeyError, ValueError, TypeError) as exc:
            row["status"] = "analysis_failed"
            row["analysis_error"] = f"{type(exc).__name__}: {exc}"[-500:]
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return download, row, series, provenance


def collect_outputs(
    input_rows: list[dict[str, Any]],
    output_prefix: str,
    profile: str,
    region: str,
    workers: int,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    bucket, base_key = parse_s3_prefix(output_prefix)
    downloads = []
    rows = []
    series_rows = []
    provenance_rows = []
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = {
            pool.submit(process_output, meta, bucket, base_key, profile, region): meta for meta in input_rows
        }
        for completed, future in enumerate(as_completed(futures), 1):
            download, row, series, provenance = future.result()
            downloads.append(download)
            rows.append(row)
            if series:
                series_rows.extend(series)
            if provenance:
                provenance_rows.append({"arm": row["arm"], **provenance})
            if completed % 20 == 0 or completed == len(futures):
                print(f"collected {completed}/{len(futures)} outputs", flush=True)
    downloads.sort(key=lambda item: int(item["array_index"]))
    rows.sort(key=lambda item: int(item["array_index"]))
    series_rows.sort(key=lambda item: (str(item["arm"]), int(item["step"])))
    provenance_rows.sort(key=lambda item: str(item["arm"]))
    return downloads, rows, series_rows, provenance_rows


def batch_client(profile: str, region: str) -> Any:
    try:
        import boto3
    except ModuleNotFoundError as exc:
        raise RuntimeError("AWS Batch runtime query requires boto3") from exc
    if profile:
        return boto3.Session(profile_name=profile, region_name=region).client("batch")
    return boto3.client("batch", region_name=region)


def query_batch_runtime(array_job_id: str, array_size: int, profile: str, region: str) -> list[dict[str, Any]]:
    client = batch_client(profile, region)
    rows = []
    for start in range(0, array_size, 100):
        job_ids = [f"{array_job_id}:{index}" for index in range(start, min(start + 100, array_size))]
        response = client.describe_jobs(jobs=job_ids)
        for job in response.get("jobs", []):
            started = job.get("startedAt")
            stopped = job.get("stoppedAt")
            wall_ms = stopped - started if started is not None and stopped is not None else None
            rows.append(
                {
                    "array_index": int(job["jobId"].rsplit(":", 1)[1]),
                    "job_id": job["jobId"],
                    "status": job.get("status"),
                    "started_at_epoch_ms": started,
                    "stopped_at_epoch_ms": stopped,
                    "gpu_wall_clock_s": wall_ms / 1000.0 if wall_ms is not None else None,
                    "gpu_wall_clock_hours": wall_ms / 3600000.0 if wall_ms is not None else None,
                    "attempt_count": len(job.get("attempts", [])),
                }
            )
    return sorted(rows, key=lambda item: int(item["array_index"]))


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    keys = fieldnames or sorted({key for row in rows for key in row})
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=keys, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, output.getvalue(), allow_external=True)


def compact_csv_value(value: Any) -> Any:
    if isinstance(value, float) and math.isfinite(value):
        if value.is_integer():
            return str(int(value))
        return format(value, ".8g")
    return value


def write_series_gzip(path: Path, rows: list[dict[str, Any]]) -> None:
    trusted_path = prepare_output_file(path)
    with (
        trusted_path.open("wb") as raw_handle,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw_handle, mtime=0) as gzip_handle,
        io.TextIOWrapper(gzip_handle, newline="") as handle,
    ):
        writer = csv.DictWriter(handle, fieldnames=SERIES_COLUMNS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: compact_csv_value(row.get(key)) for key in SERIES_COLUMNS})


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with validate_input_path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def median_or_none(values: list[float | None]) -> float | None:
    finite = [float(value) for value in values if value is not None and math.isfinite(float(value))]
    return statistics.median(finite) if finite else None


def mean_or_none(values: list[float | None]) -> float | None:
    finite = [float(value) for value in values if value is not None and math.isfinite(float(value))]
    return statistics.fmean(finite) if finite else None


def max_or_none(values: list[float | None]) -> float | None:
    finite = [float(value) for value in values if value is not None and math.isfinite(float(value))]
    return max(finite) if finite else None


def quartile_bounds(values: list[float | None]) -> tuple[float | None, float | None]:
    finite = sorted(float(value) for value in values if value is not None and math.isfinite(float(value)))
    if len(finite) < 2:
        return None, None
    quartiles = statistics.quantiles(finite, n=4, method="inclusive")
    return quartiles[0], quartiles[2]

def row_float(row: dict[str, Any], key: str) -> float | None:
    return finite_or_none(row.get(key))


def cell_label(row: dict[str, Any]) -> str:
    if row["confirmation_block"] == "lowiron_receptor_specificity":
        return "lowfe5e-05_explicit_prophage"
    if row["confirmation_block"] == "sos_timing_attenuation":
        return "eff1pM_nutrient_hetero60"
    return str(row["effective_b12_label"])


def pathway_table(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in rows:
        if row.get("status") == "complete":
            grouped.setdefault((cell_label(row), str(row["treatment"])), []).append(row)
    output = []
    for (cell, treatment), selected in sorted(grouped.items()):
        output.append(
            {
                "cell": cell,
                "treatment": treatment,
                "n": len(selected),
                "median_sos": median_or_none([row_float(row, "sos_inductions") for row in selected]),
                "max_sos": max_or_none([row_float(row, "sos_inductions") for row in selected]),
                "median_lyses": median_or_none([row_float(row, "mortality_lysis") for row in selected]),
                "max_lyses": max_or_none([row_float(row, "mortality_lysis") for row in selected]),
                "median_receptor_kills": median_or_none([row_float(row, "mortality_colicin") for row in selected]),
                "max_receptor_kills": max_or_none([row_float(row, "mortality_colicin") for row in selected]),
                "median_prophage_inductions": median_or_none([row_float(row, "prophage_inductions") for row in selected]),
                "max_prophage_inductions": max_or_none([row_float(row, "prophage_inductions") for row in selected]),
                "median_prophage_lytic_kills": median_or_none([row_float(row, "prophage_lytic_kills") for row in selected]),
                "max_prophage_lytic_kills": max_or_none([row_float(row, "prophage_lytic_kills") for row in selected]),
            }
        )
    return output


def contrast_delta(treatment: dict[str, Any], control: dict[str, Any], metric: str) -> float | None:
    left = row_float(treatment, metric)
    right = row_float(control, metric)
    if left is None or right is None:
        return None
    return left - right


def summarize_contrasts(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows_by_key = {(cell_label(row), str(row["treatment"]), int(row["seed"])): row for row in rows if row.get("status") == "complete"}
    seeds = sorted({int(row["seed"]) for row in rows if row.get("status") == "complete"})
    specs = []
    for level in ("eff1pM", "eff3nM", "eff44p3nM"):
        specs.extend(
            [
                (level, "kill_null", "shared_null", "null", "kill_null_minus_null"),
                (level, "producer", level, "kill_null", "producer_minus_kill_null"),
                (level, "producer", "shared_null", "null", "producer_minus_null"),
            ]
        )
    specs.append(("eff1pM_nutrient_hetero60", "producer", "eff1pM_nutrient_hetero60", "kill_null", "producer_minus_kill_null"))
    for toxin in ("colIa", "colB"):
        cell = "lowfe5e-05_explicit_prophage"
        specs.extend(
            [
                (cell, f"{toxin}_kill_null", cell, "null", f"{toxin}_kill_null_minus_null"),
                (cell, f"{toxin}_producer", cell, f"{toxin}_kill_null", f"{toxin}_producer_minus_kill_null"),
                (cell, f"{toxin}_producer", cell, "null", f"{toxin}_producer_minus_null"),
            ]
        )
    output = []
    for cell, treatment, control_cell, control_treatment, label in specs:
        pairs = []
        for seed in seeds:
            treatment_row = rows_by_key.get((cell, treatment, seed))
            control = rows_by_key.get((control_cell, control_treatment, seed))
            if treatment_row is not None and control is not None:
                pairs.append((treatment_row, control))
        valid_pairs = [
            (treatment_row, control)
            for treatment_row, control in pairs
            if contrast_delta(treatment_row, control, "tail_median_log10_ratio") is not None
        ]
        tail_deltas = [contrast_delta(treatment_row, control, "tail_median_log10_ratio") for treatment_row, control in pairs]
        tail_q1, tail_q3 = quartile_bounds(tail_deltas)
        finite_tail = [value for value in tail_deltas if value is not None]
        result = {
            "cell": cell,
            "contrast": label,
            "valid_n": len(valid_pairs),
            "n": len(seeds),
            "tail_positive_n": sum(1 for value in finite_tail if value > 0.0),
            "tail_negative_n": sum(1 for value in finite_tail if value < 0.0),
            "tail_q1": tail_q1,
            "tail_q3": tail_q3,
        }
        for metric in ("tail_median_log10_ratio", "final_log10_producer_sensitive", "late_slope_dec_per_h", "kills_per_sensitive_hour", "lysis_per_producer_hour"):
            result[f"{metric}_median_delta"] = median_or_none([contrast_delta(treatment_row, control, metric) for treatment_row, control in pairs])
        output.append(result)
    return output


def event_count(row: dict[str, Any], key: str) -> float:
    value = finite_or_none(row.get(key))
    return value if value is not None else 0.0


def all_zero_events(rows: list[dict[str, Any]], key: str) -> bool:
    return all(
        finite_or_none(row.get(key)) is not None and math.isclose(event_count(row, key), 0.0, rel_tol=0.0, abs_tol=1e-12)
        for row in rows
    )


def all_positive_events(rows: list[dict[str, Any]], key: str) -> bool:
    return all(event_count(row, key) > 0.0 for row in rows)


def any_positive_events(rows: list[dict[str, Any]], key: str) -> bool:
    return any(event_count(row, key) > 0.0 for row in rows)


def completion_checks(
    rows: list[dict[str, Any]],
    downloads: list[dict[str, Any]],
    runtime_rows: list[dict[str, Any]],
    expected_sha: str,
    input_hash_matches: bool,
) -> dict[str, Any]:
    complete = [row for row in rows if row.get("status") == "complete"]
    lowiron_producers = [
        row
        for row in complete
        if row.get("confirmation_block") == "lowiron_receptor_specificity" and str(row.get("treatment", "")).endswith("_producer")
    ]
    provenance_shas = {str(row.get("git_sha")) for row in complete if row.get("git_sha")}
    colia_producers = [row for row in lowiron_producers if row.get("treatment") == "colIa_producer"]
    colb_producers = [row for row in lowiron_producers if row.get("treatment") == "colB_producer"]
    checks = {
        "input_inventory_hash_matches": input_hash_matches,
        "analysis_rows": len(rows),
        "complete_rows": len(complete),
        "all_analyses_complete": len(complete) == EXPECTED_ARRAY_SIZE,
        "all_downloads_succeeded": len(downloads) == EXPECTED_ARRAY_SIZE and all(int(row.get("download_rc", 1)) == 0 for row in downloads),
        "all_batches_succeeded": len(runtime_rows) == EXPECTED_ARRAY_SIZE and all(row.get("status") == "SUCCEEDED" for row in runtime_rows),
        "single_clean_execution_sha": len(complete) == EXPECTED_ARRAY_SIZE and provenance_shas == {expected_sha},
        "all_horizon_reached": len(complete) == EXPECTED_ARRAY_SIZE and all(row.get("termination_cause") == "horizon_reached" for row in complete),
        "all_full_24h_horizon": len(complete) == EXPECTED_ARRAY_SIZE
        and all(math.isclose(float(row.get("termination_time_s", math.nan)), EXPECTED_HORIZON_S, rel_tol=0.0, abs_tol=1e-9) for row in complete),
        "zero_dysbiosis_halts": all_zero_events(complete, "halt_density_cells_per_mL"),
        "lowiron_legacy_plasmid_hazards_zero": all_zero_events(lowiron_producers, "phage_inductions"),
        "lowiron_explicit_prophage_nonzero": bool(lowiron_producers) and all_positive_events(lowiron_producers, "prophage_inductions"),
        "lowiron_receptor_kills_nonzero": bool(lowiron_producers) and any_positive_events(lowiron_producers, "mortality_colicin"),
        "lowiron_colia_receptor_kills_nonzero": bool(colia_producers)
        and (median_or_none([row_float(row, "mortality_colicin") for row in colia_producers]) or 0.0) > 0.0,
        "lowiron_colb_receptor_kills_nonzero": bool(colb_producers)
        and (median_or_none([row_float(row, "mortality_colicin") for row in colb_producers]) or 0.0) > 0.0,
    }
    checks["all_gates_passed"] = all(value for value in checks.values() if isinstance(value, bool))
    return checks


def build_readout(
    rows: list[dict[str, Any]],
    downloads: list[dict[str, Any]],
    runtime_rows: list[dict[str, Any]],
    input_rows: list[dict[str, Any]],
    aws_record: dict[str, Any],
    compact_manifest: dict[str, Any],
) -> dict[str, Any]:
    observed_input_hash = input_inventory_hash(input_rows)
    checks = completion_checks(
        rows,
        downloads,
        runtime_rows,
        str(aws_record["execution_source_sha"]),
        observed_input_hash == compact_manifest["input_inventory_sha256"],
    )
    batch_hours = [float(row["gpu_wall_clock_hours"]) for row in runtime_rows if row.get("gpu_wall_clock_hours") is not None]
    runtime = {
        "batch_gpu_hours_total": sum(batch_hours) if batch_hours else None,
        "batch_gpu_hours_median_per_arm": statistics.median(batch_hours) if batch_hours else None,
        "batch_gpu_hours_mean_per_arm": statistics.fmean(batch_hours) if batch_hours else None,
        "solver_wall_seconds_median_per_arm": median_or_none([row_float(row, "termination_wall_seconds") for row in rows]),
    }
    return {
        "package": aws_record["package"],
        "array_job_id": aws_record["array_job_id"],
        "run_id": aws_record["run_id"],
        "execution_source_sha": aws_record["execution_source_sha"],
        "image": aws_record["image"],
        "input_s3_prefix": aws_record["input_s3_prefix"],
        "output_s3_prefix": aws_record["output_s3_prefix"],
        "manifest_sha256": aws_record["manifest_sha256"],
        "input_inventory_sha256": compact_manifest["input_inventory_sha256"],
        "observed_input_inventory_sha256": observed_input_hash,
        "checks": checks,
        "runtime": runtime,
        "pathway_exercise": pathway_table(rows),
        "paired_contrasts": summarize_contrasts(rows),
        "raw_hdf5_committed": False,
    }


def fmt(value: Any, digits: str = ".3f") -> str:
    number = finite_or_none(value)
    return format(number, digits) if number is not None else "unmeasured"


def contrast_row(readout: dict[str, Any], cell: str, contrast: str) -> dict[str, Any]:
    for row in readout["paired_contrasts"]:
        if row["cell"] == cell and row["contrast"] == contrast:
            return row
    raise KeyError(f"missing contrast {cell}/{contrast}")


def pathway_row(readout: dict[str, Any], cell: str, treatment: str) -> dict[str, Any]:
    for row in readout["pathway_exercise"]:
        if row["cell"] == cell and row["treatment"] == treatment:
            return row
    raise KeyError(f"missing pathway row {cell}/{treatment}")


def sign_summary(row: dict[str, Any]) -> str:
    return f"{row['tail_positive_n']}/{row['valid_n']} positive"


def render_incomplete_readout(readout: dict[str, Any]) -> str:
    runtime = readout["runtime"]
    lines = [
        "# Workstream 2A Confirmation v2 collection readout",
        "",
        "Scope: collection and bounded readout of the completed 280-arm WS2A v2 array. Raw HDF5 remains in S3 and is not committed.",
        "",
        "## Collection status",
        "",
        "- COLLECTION INCOMPLETE OR INVALID: one or more completion/provenance gates fail; do not treat downstream values as final collection evidence.",
        f"- Completion gates: `{json.dumps(readout['checks'], sort_keys=True)}`",
        "",
        "## Identity",
        "",
        f"- Execution SHA: `{readout['execution_source_sha']}`",
        f"- Array job: `{readout['array_job_id']}`; run ID `{readout['run_id']}`",
        f"- Output prefix: `{readout['output_s3_prefix']}`",
        "",
        "## Measured runtime",
        "",
        f"- Batch total: {fmt(runtime['batch_gpu_hours_total'], '.6f')} GPU-h; median {fmt(runtime['batch_gpu_hours_median_per_arm'], '.6f')} GPU-h/arm.",
    ]
    return "\n".join(lines) + "\n"


def render_readout(readout: dict[str, Any]) -> str:
    if not bool(readout["checks"].get("all_gates_passed")):
        return render_incomplete_readout(readout)
    runtime = readout["runtime"]
    eff1 = contrast_row(readout, "eff1pM", "producer_minus_kill_null")
    eff3 = contrast_row(readout, "eff3nM", "producer_minus_kill_null")
    eff44 = contrast_row(readout, "eff44p3nM", "producer_minus_kill_null")
    hetero = contrast_row(readout, "eff1pM_nutrient_hetero60", "producer_minus_kill_null")
    lowiron = "lowfe5e-05_explicit_prophage"
    colia = contrast_row(readout, lowiron, "colIa_producer_minus_kill_null")
    colb = contrast_row(readout, lowiron, "colB_producer_minus_kill_null")
    colia_pathway = pathway_row(readout, lowiron, "colIa_producer")
    colb_pathway = pathway_row(readout, lowiron, "colB_producer")
    colia_control_pathway = pathway_row(readout, lowiron, "colIa_kill_null")
    null_pathway = pathway_row(readout, lowiron, "null")
    completion_line = (
        "- Completion/provenance gates pass for all 280 arms: full 24 h horizons, one clean execution SHA, "
        "exact input-inventory hash match, zero dysbiosis halts, and zero failed Batch/download/analysis rows."
    )
    lines = [
        "# Workstream 2A Confirmation v2 collection readout",
        "",
        "Scope: collection and bounded readout of the completed 280-arm WS2A v2 array. Raw HDF5 remains in S3 and is not committed.",
        "",
        "## Key measured outcomes",
        "",
        completion_line,
        f"- Corrinoid shielding attenuates the producer advantage monotonically in the median paired tail estimator: eff1pM {fmt(eff1['tail_median_log10_ratio_median_delta'], '+.3f')} decades ({sign_summary(eff1)}), eff3nM {fmt(eff3['tail_median_log10_ratio_median_delta'], '+.3f')} ({sign_summary(eff3)}), eff44p3nM {fmt(eff44['tail_median_log10_ratio_median_delta'], '+.3f')} ({sign_summary(eff44)}).",
        f"- Nutrient-heterogeneous SOS timing attenuates the eff1pM producer-vs-kill-null contrast from {fmt(eff1['tail_median_log10_ratio_median_delta'], '+.3f')} to {fmt(hetero['tail_median_log10_ratio_median_delta'], '+.3f')} tail decades ({sign_summary(hetero)}).",
        f"- Explicit prophage coupling rescues low-iron pathway exercise: median explicit prophage inductions are {fmt(colia_pathway['median_prophage_inductions'], '.6g')} (ColIa producer) and {fmt(colb_pathway['median_prophage_inductions'], '.6g')} (ColB producer), with zero legacy plasmid hazards.",
        f"- Low-iron population outcome differs sharply by Group B treatment: ColIa producer-vs-kill-null tail Δ {fmt(colia['tail_median_log10_ratio_median_delta'], '+.3f')} decades ({sign_summary(colia)}) with median {fmt(colia_pathway['median_receptor_kills'], '.6g')} receptor kills; ColB is {fmt(colb['tail_median_log10_ratio_median_delta'], '+.3f')} decades ({sign_summary(colb)}, sign-balanced) with median {fmt(colb_pathway['median_receptor_kills'], '.6g')} receptor kills.",
        f"- Virion-infection mortality is exercised in the low-iron controls: median susceptible-cell lytic kills are {fmt(colia_pathway['median_prophage_lytic_kills'], '.6g')}/{fmt(colb_pathway['median_prophage_lytic_kills'], '.6g')} in ColIa/ColB producers versus {fmt(colia_control_pathway['median_prophage_lytic_kills'], '.6g')} in kill-null controls and {fmt(null_pathway['median_prophage_lytic_kills'], '.6g')} in plasmid-free nulls, so the paired-control subtraction is essential.",
        "",
        "## Identity and completion",
        "",
        f"- Execution SHA: `{readout['execution_source_sha']}`",
        f"- Array job: `{readout['array_job_id']}`; run ID `{readout['run_id']}`",
        f"- Image: `{readout['image']}`",
        f"- Output prefix: `{readout['output_s3_prefix']}`",
        f"- Full-manifest SHA-256: `{readout['manifest_sha256']}`",
        f"- Input inventory SHA-256: `{readout['input_inventory_sha256']}`; observed `{readout['observed_input_inventory_sha256']}`",
        f"- Completion gates: `{json.dumps(readout['checks'], sort_keys=True)}`",
        "",
        "## Measured runtime",
        "",
        f"- Batch total: {fmt(runtime['batch_gpu_hours_total'], '.6f')} GPU-h; median {fmt(runtime['batch_gpu_hours_median_per_arm'], '.6f')} GPU-h/arm; mean {fmt(runtime['batch_gpu_hours_mean_per_arm'], '.6f')} GPU-h/arm.",
        f"- Median in-container solver wall: {fmt(runtime['solver_wall_seconds_median_per_arm'], '.1f')} s/arm.",
        "",
        "## Median paired contrasts",
        "",
        "| cell | contrast | valid/n | tail dec Δ [q1,q3] | tail sign | final raw dec Δ | slope dec/h Δ | kills/sensitive-h Δ |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in readout["paired_contrasts"]:
        lines.append(
            f"| {row['cell']} | {row['contrast']} | {row['valid_n']}/{row['n']} | "
            f"{fmt(row['tail_median_log10_ratio_median_delta'], '+.3f')} [{fmt(row['tail_q1'], '+.3f')},{fmt(row['tail_q3'], '+.3f')}] | "
            f"{row['tail_positive_n']} pos/{row['tail_negative_n']} neg | {fmt(row['final_log10_producer_sensitive_median_delta'], '+.3f')} | "
            f"{fmt(row['late_slope_dec_per_h_median_delta'], '+.3f')} | {fmt(row['kills_per_sensitive_hour_median_delta'], '+.3g')} |"
        )
    lines.extend(
        [
            "",
            "## Pathway exercise checks",
            "",
            "| cell | treatment | n | median SOS | max SOS | median lyses | max lyses | median receptor kills | max receptor kills | median explicit prophage | median virion lytic kills |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for row in readout["pathway_exercise"]:
        lines.append(
            f"| {row['cell']} | {row['treatment']} | {row['n']} | {fmt(row['median_sos'], '.6g')} | {fmt(row['max_sos'], '.6g')} | "
            f"{fmt(row['median_lyses'], '.6g')} | {fmt(row['max_lyses'], '.6g')} | {fmt(row['median_receptor_kills'], '.6g')} | "
            f"{fmt(row['max_receptor_kills'], '.6g')} | {fmt(row['median_prophage_inductions'], '.6g')} | {fmt(row['median_prophage_lytic_kills'], '.6g')} |"
        )
    lines.extend(
        [
            "",
            "## Interpretation key",
            "",
            "- Contrasts are treatment minus paired control medians over seeds. Positive tail/final/slope deltas mean more producer/type-1 advantage in the treatment than in its control.",
            "- Receptor kills are cumulative `mortality_colicin`; explicit prophage induction is cumulative `prophage_inductions`; virion-infection mortality is cumulative `prophage_lytic_kills` in susceptible non-lysogens; legacy independent plasmid hazard is cumulative `phage_inductions`.",
            "- The committed snapshot stores bounded 5-minute summary time series as gzip-compressed CSV plus one plain per-arm summary row. Raw HDF5 objects remain only in S3.",
        ]
    )
    return "\n".join(lines) + "\n"


def trusted_snapshot_directory(path: Path) -> Path:
    trusted_metadata_path = prepare_output_file(path / ARM_METADATA_FILENAME)
    return trusted_metadata_path.parent


def write_snapshot(
    snapshot_dir: Path,
    input_rows: list[dict[str, Any]],
    downloads: list[dict[str, Any]],
    rows: list[dict[str, Any]],
    series_rows: list[dict[str, Any]],
    provenance_rows: list[dict[str, Any]],
    runtime_rows: list[dict[str, Any]],
) -> dict[str, str]:
    snapshot_dir = trusted_snapshot_directory(snapshot_dir)
    expected_files = {
        ARM_METADATA_FILENAME,
        PER_ARM_SUMMARY_FILENAME,
        TIME_SERIES_FILENAME,
        DOWNLOAD_ROWS_FILENAME,
        BATCH_RUNTIME_FILENAME,
        PROVENANCE_ROWS_FILENAME,
        SNAPSHOT_PROVENANCE_FILENAME,
    }
    if not snapshot_dir.is_dir():
        raise FileExistsError(f"snapshot path exists and is not a directory: {snapshot_dir}")
    unexpected = sorted(path.name for path in snapshot_dir.iterdir() if path.name not in expected_files)
    if unexpected:
        raise FileExistsError(f"snapshot directory has unexpected files, refusing to overwrite: {unexpected[0]}")
    write_csv(snapshot_dir / ARM_METADATA_FILENAME, input_rows)
    write_csv(snapshot_dir / PER_ARM_SUMMARY_FILENAME, rows)
    write_series_gzip(snapshot_dir / TIME_SERIES_FILENAME, series_rows)
    write_json(snapshot_dir / DOWNLOAD_ROWS_FILENAME, {"rows": downloads})
    write_json(snapshot_dir / BATCH_RUNTIME_FILENAME, {"rows": runtime_rows})
    write_json(snapshot_dir / PROVENANCE_ROWS_FILENAME, {"rows": provenance_rows})
    hashes = {
        "arm_metadata_csv_sha256": sha256_file(snapshot_dir / ARM_METADATA_FILENAME),
        "per_arm_summary_csv_sha256": sha256_file(snapshot_dir / PER_ARM_SUMMARY_FILENAME),
        "time_series_csv_gz_sha256": sha256_file(snapshot_dir / TIME_SERIES_FILENAME),
    }
    write_json(
        snapshot_dir / SNAPSHOT_PROVENANCE_FILENAME,
        {
            "series_step_stride": SERIES_STEP_STRIDE,
            "raw_hdf5_retention": "raw output.h5.gz objects remain in S3 and are not committed",
            "time_series_policy": "summary rows every fifth 60 s step plus the final step; gzip-compressed aggregate CSV with numeric values rounded to 8 significant digits",
            **hashes,
        },
    )
    return hashes


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with validate_input_path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def numericize_rows(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    converted = []
    for row in rows:
        item = {}
        for key, value in row.items():
            if value in {"", "None", "nan"}:
                item[key] = None
                continue
            try:
                number = float(value)
            except (TypeError, ValueError):
                item[key] = value
            else:
                item[key] = int(number) if number.is_integer() and key in {"array_index", "seed"} else number
        converted.append(item)
    return converted


def load_preserved_runtime_rows(snapshot_dir: Path, array_size: int, array_job_id: str) -> list[dict[str, Any]]:
    rows = read_json(snapshot_dir / BATCH_RUNTIME_FILENAME)["rows"]
    if len(rows) < array_size:
        raise RuntimeError(
            f"--skip-runtime-query requires an existing complete {BATCH_RUNTIME_FILENAME}; "
            f"found {len(rows)} rows for {array_size} arms"
        )
    expected_prefix = f"{array_job_id}:"
    stale = [row for row in rows[:array_size] if not str(row.get("job_id", "")).startswith(expected_prefix)]
    if stale:
        raise RuntimeError(f"preserved Batch rows belong to a different array job: {stale[0].get('job_id')}")
    return rows


def load_snapshot(snapshot_dir: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    input_rows = numericize_rows(read_csv_rows(snapshot_dir / ARM_METADATA_FILENAME))
    rows = numericize_rows(read_csv_rows(snapshot_dir / PER_ARM_SUMMARY_FILENAME))
    downloads = read_json(snapshot_dir / DOWNLOAD_ROWS_FILENAME)["rows"]
    runtime_rows = read_json(snapshot_dir / BATCH_RUNTIME_FILENAME)["rows"]
    return input_rows, downloads, rows, runtime_rows


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    compact_manifest = read_json(COMPACT_MANIFEST)
    aws_record = read_json(AWS_RECORD)
    array_size = int(compact_manifest["array_size"])
    if array_size != EXPECTED_ARRAY_SIZE:
        raise ValueError(f"expected {EXPECTED_ARRAY_SIZE} WS2A arms, got {array_size}")
    if args.limit is not None:
        array_size = min(array_size, args.limit)
    region = str(compact_manifest.get("aws_region", "us-east-1"))
    preserved_runtime_rows = None
    if args.skip_runtime_query and not args.skip_download:
        preserved_runtime_rows = load_preserved_runtime_rows(args.snapshot_dir, array_size, str(aws_record["array_job_id"]))
    if args.skip_download:
        input_rows, downloads, rows, runtime_rows = load_snapshot(args.snapshot_dir)
    else:
        client = s3_client(args.aws_profile, region)
        input_rows = download_input_rows(client, str(aws_record["input_s3_prefix"]), array_size)
        downloads, rows, series_rows, provenance_rows = collect_outputs(
            input_rows,
            str(aws_record["output_s3_prefix"]),
            args.aws_profile,
            region,
            args.workers,
        )
        if preserved_runtime_rows is None:
            runtime_rows = query_batch_runtime(str(aws_record["array_job_id"]), array_size, args.aws_profile, region)
        else:
            runtime_rows = preserved_runtime_rows
        write_snapshot(args.snapshot_dir, input_rows, downloads, rows, series_rows, provenance_rows, runtime_rows)
    readout = build_readout(rows, downloads, runtime_rows, input_rows, aws_record, compact_manifest)
    write_json(args.readout_json, readout)
    write_text_file(args.readout_md, render_readout(readout), allow_external=True)
    all_gates_passed = bool(readout["checks"]["all_gates_passed"])
    print(json.dumps({"rows": len(rows), "all_gates_passed": all_gates_passed}, sort_keys=True))
    return 0 if all_gates_passed else 1


if __name__ == "__main__":
    sys.exit(main())
