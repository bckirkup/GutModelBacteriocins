#!/usr/bin/env python3
"""Local five-seed Group B smoke gate for the WS2A v2 low-iron block.

Runs the five low-iron receptor-specificity treatments at paired seeds with a
bounded smoke horizon, reduces each HDF5 immediately to lightweight JSON/CSV,
and deletes raw HDF5 outputs.  This is a pathway-firing gate, not an ecological
outcome measurement.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    prepare_output_file,
    validate_input_path,
    write_text_file,
)

INPUT_JSON = "input.json"
TREATMENTS = ("colIa_producer", "colIa_kill_null", "colB_producer", "colB_kill_null", "null")
DEFAULT_SEEDS = list(range(20261201, 20261206))
REQUIRED_SUMMARY_DATASETS = {"n_by_type", "time", "events", "mean_receptor_expr"}
CLEAN_GIT_SHA_RE = re.compile(r"[0-9a-f]{40}")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "workstream2a_v2_package")
    parser.add_argument("--work-dir", type=Path, default=ROOT / "groupb_smoke_work")
    parser.add_argument("--output-prefix", default="GROUPB_WS2A_V2_SMOKE")
    parser.add_argument("--gut-ibm", type=Path, default=REPO / "build-serial" / "gut_ibm")
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    parser.add_argument("--horizon-hours", type=float, default=6.0)
    parser.add_argument("--carbon-feed", type=float, default=None)
    parser.add_argument("--dilution-per-h", type=float, default=None)
    parser.add_argument("--timeout-s", type=int, default=4 * 3600)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with validate_input_path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: dict[str, Any] | list[dict[str, Any]]) -> None:
    write_text_file(path, json.dumps(payload, indent=1, sort_keys=True) + "\n", allow_external=True)


def number(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def scalar_event(events: h5py.Group, key: str) -> float:
    if key not in events:
        return math.nan
    value = np.asarray(events[key][()])
    return float(value.flat[0]) if value.size else math.nan


def text_scalar(group: h5py.Group, key: str) -> str:
    if key not in group:
        return ""
    value = group[key][()]
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray) and value.size:
        value = value.flat[0]
        return value.decode() if isinstance(value, bytes) else str(value)
    return str(value)


def summary_steps(h5: h5py.File) -> list[str]:
    return sorted(
        (key for key in h5["summary"]
         if key.startswith("step_") and REQUIRED_SUMMARY_DATASETS.issubset(set(h5["summary"][key].keys()))),
        key=lambda key: int(key.split("_")[-1]),
    )


def read_output(output: Path) -> dict[str, Any]:
    with h5py.File(output, "r") as h5:
        steps = summary_steps(h5)
        if not steps:
            return {"status": "analysis_missing", "missing": "summary_steps"}
        last = h5["summary"][steps[-1]]
        events = last["events"]
        provenance = h5.get("run_provenance")
        row = {
            "status": "complete",
            "summary_steps": len(steps),
            "final_time_s": scalar_event(last, "time"),
            "prophage_inductions": scalar_event(events, "cumulative_prophage_inductions"),
            "plasmid_hazard_inductions": scalar_event(events, "cumulative_phage_inductions"),
            "mortality_lysis": scalar_event(events, "cumulative_mortality_lysis"),
            "mortality_colicin": scalar_event(events, "cumulative_mortality_colicin"),
            "divisions": scalar_event(events, "cumulative_divisions"),
        }
        if provenance is not None:
            row.update({
                "termination_cause": text_scalar(provenance, "termination_cause"),
                "termination_reason_code": scalar_event(provenance, "termination_reason_code"),
                "termination_time_s": scalar_event(provenance, "termination_time"),
                "halt_density_cells_per_ml": scalar_event(provenance, "halt_density_cells_per_mL"),
                "git_sha": text_scalar(provenance, "git_sha"),
            })
        return row


def planned_lowiron_rows(package_dir: Path, seeds: list[int]) -> list[dict[str, Any]]:
    manifest = read_json(package_dir / "manifest.json")
    wanted_seeds = set(seeds)
    rows = [
        row for row in manifest["arms"]
        if row.get("confirmation_block") == "lowiron_receptor_specificity"
        and int(row.get("seed", -1)) in wanted_seeds
        and row.get("treatment") in TREATMENTS
    ]
    expected = len(seeds) * len(TREATMENTS)
    if len(rows) != expected:
        raise ValueError(f"low-iron smoke planned {len(rows)} rows, expected {expected}")
    order = {treatment: index for index, treatment in enumerate(TREATMENTS)}
    return sorted(rows, key=lambda row: (int(row["seed"]), order[str(row["treatment"])]))


def smoke_cache_key(binary_sha256: str, input_sha256: str, reducer_sha256: str) -> str:
    return hashlib.sha256(f"{binary_sha256}:{input_sha256}:{reducer_sha256}".encode()).hexdigest()


def write_smoke_input(row: dict[str, Any], package_dir: Path, job_dir: Path, args: argparse.Namespace) -> str:
    source = validate_input_path(package_dir / "jobs" / str(row["array_index"]) / INPUT_JSON)
    cfg = read_json(source)
    horizon_s = float(args.horizon_hours) * 3600.0
    cfg["total_time"] = horizon_s
    cfg["output_interval"] = min(float(cfg.get("output_interval", 300.0)), 600.0)
    cfg["hdf5_file"] = str(job_dir / "output.h5")
    if args.carbon_feed is not None:
        cfg["carbon.boundary_conc"] = float(args.carbon_feed)
    if args.dilution_per_h is not None:
        cfg["culture.dilution_rate"] = float(args.dilution_per_h) / 3600.0
    write_json(job_dir / INPUT_JSON, cfg)
    metadata = dict(row)
    metadata.update({
        "smoke_horizon_s": horizon_s,
        "smoke_carbon_feed_mol_m3": cfg["carbon.boundary_conc"],
        "smoke_dilution_rate_per_h": float(cfg["culture.dilution_rate"]) * 3600.0,
    })
    write_json(job_dir / "arm_metadata.json", metadata)
    return file_sha256(job_dir / INPUT_JSON)


def run_one(row: dict[str, Any], package_dir: Path, work_dir: Path, args: argparse.Namespace) -> dict[str, Any]:
    job_name = f"{row['treatment']}_s{row['seed']}"
    job_dir = prepare_output_directory(work_dir / "jobs" / job_name)
    row_path = job_dir / "row.json"
    smoke_input_sha256 = write_smoke_input(row, package_dir, job_dir, args)
    cache_key = smoke_cache_key(args.gut_ibm_sha256, smoke_input_sha256, args.smoke_script_sha256)
    if row_path.exists() and not args.overwrite:
        cached = read_json(row_path)
        if cached.get("cache_key") == cache_key:
            return cached
    output = job_dir / "output.h5"
    output.unlink(missing_ok=True)
    started = time.monotonic()
    stdout_path = prepare_output_file(job_dir / "stdout.log")
    with stdout_path.open("w") as log:
        try:
            proc = subprocess.run(
                [str(args.gut_ibm), str(job_dir / INPUT_JSON)],
                cwd=REPO,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=args.timeout_s,
                check=False,
            )
            returncode = proc.returncode
        except subprocess.TimeoutExpired:
            returncode = -9
    elapsed = time.monotonic() - started
    if returncode == 0 and output.exists():
        result = read_output(output)
    else:
        result = {"status": "execution_failed", "returncode": returncode}
    metadata = read_json(job_dir / "arm_metadata.json")
    result.update(metadata)
    result["runner_wall_seconds"] = elapsed
    result["cache_key"] = cache_key
    result["smoke_input_sha256"] = smoke_input_sha256
    result["gut_ibm_sha256"] = args.gut_ibm_sha256
    result["smoke_script_sha256"] = args.smoke_script_sha256
    write_json(row_path, result)
    output.unlink(missing_ok=True)
    return result


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = [
        "treatment", "seed", "status", "termination_cause", "git_sha", "final_time_s",
        "prophage_inductions", "plasmid_hazard_inductions", "mortality_lysis",
        "mortality_colicin", "divisions", "runner_wall_seconds",
        "smoke_carbon_feed_mol_m3", "smoke_dilution_rate_per_h",
    ]
    handle = io.StringIO()
    writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, handle.getvalue(), allow_external=True)


def summarize(rows: list[dict[str, Any]], args: argparse.Namespace) -> dict[str, Any]:
    complete = [row for row in rows if row.get("status") == "complete"]
    dysbiosis = [row for row in complete if row.get("termination_cause") == "dysbiosis_guard"]
    legacy = sum(number(row.get("plasmid_hazard_inductions")) for row in complete)
    prophage = sum(number(row.get("prophage_inductions")) for row in complete)
    lyses = sum(number(row.get("mortality_lysis")) for row in complete)
    toxin_kills = {}
    for toxin in ("colIa", "colB"):
        producer_rows = [row for row in complete if row.get("treatment") == f"{toxin}_producer"]
        toxin_kills[toxin] = sum(number(row.get("mortality_colicin")) for row in producer_rows)
    horizon_short = [
        row for row in complete
        if abs(number(row.get("final_time_s")) - float(args.horizon_hours) * 3600.0) > 1e-6
    ]
    git_shas = sorted({str(row.get("git_sha", "")) for row in complete if row.get("git_sha")})
    single_git_sha = len(git_shas) == 1
    gates = {
        "all_rows_complete": len(complete) == len(rows),
        "single_binary_git_sha": single_git_sha,
        "clean_binary_git_sha": single_git_sha and CLEAN_GIT_SHA_RE.fullmatch(git_shas[0]) is not None,
        "zero_dysbiosis_halts": not dysbiosis,
        "zero_legacy_plasmid_hazard_inductions": math.isclose(legacy, 0.0, abs_tol=1e-12),
        "nonzero_explicit_prophage_inductions": prophage > 0.0,
        "nonzero_lysis_events": lyses > 0.0,
        "nonzero_colIa_receptor_kills": toxin_kills["colIa"] > 0.0,
        "nonzero_colB_receptor_kills": toxin_kills["colB"] > 0.0,
        "all_rows_reached_smoke_horizon": not horizon_short,
    }
    return {
        "gate": "local five-seed Group B low-iron WS2A v2 smoke",
        "pathway_firing_gate_not_ecological_outcome": True,
        "row_count": len(rows),
        "complete_rows": len(complete),
        "seeds": args.seeds,
        "treatments": list(TREATMENTS),
        "horizon_hours": args.horizon_hours,
        "carbon_feed_mol_m3": args.carbon_feed if args.carbon_feed is not None else 5.0e-3,
        "dilution_per_h": args.dilution_per_h if args.dilution_per_h is not None else 0.4,
        "execution_source_sha": git_shas[0] if single_git_sha and CLEAN_GIT_SHA_RE.fullmatch(git_shas[0]) else None,
        "binary_git_shas": git_shas,
        "package_execution_source_sha": read_json(args.package_dir / "manifest.json").get("execution_source_sha"),
        "gut_ibm_sha256": args.gut_ibm_sha256,
        "dysbiosis_halt_rows": len(dysbiosis),
        "legacy_plasmid_hazard_inductions_total": legacy,
        "explicit_prophage_inductions_total": prophage,
        "mortality_lysis_total": lyses,
        "receptor_mediated_kills_by_toxin_producer_total": toxin_kills,
        "gates": gates,
        "valid": all(gates.values()),
    }


def render_markdown(summary: dict[str, Any], rows: list[dict[str, Any]]) -> str:
    status = "PASS" if summary["valid"] else "FAIL"
    lines = [
        "# WS2A v2 Group B local smoke gate",
        "",
        f"Status: **{status}** pathway-firing gate at `{summary['horizon_hours']:g} h`; this is not an ecological outcome measurement.",
        "",
        "| treatment | seed | termination | explicit prophage inductions | legacy plasmid hazards | lyses | receptor kills | wall s |",
        "|---|---:|---|---:|---:|---:|---:|---:|",
    ]
    for row in sorted(rows, key=lambda item: (str(item["treatment"]), int(item["seed"]))):
        lines.append(
            f"| `{row['treatment']}` | {row['seed']} | {row.get('termination_cause', row.get('status', ''))} "
            f"| {number(row.get('prophage_inductions')):.0f} | {number(row.get('plasmid_hazard_inductions')):.0f} "
            f"| {number(row.get('mortality_lysis')):.0f} | {number(row.get('mortality_colicin')):.0f} "
            f"| {number(row.get('runner_wall_seconds')):.1f} |"
        )
    kills = summary["receptor_mediated_kills_by_toxin_producer_total"]
    lines.extend([
        "",
        f"- Rows complete: `{summary['complete_rows']}/{summary['row_count']}`; dysbiosis halts: `{summary['dysbiosis_halt_rows']}`.",
        f"- Explicit prophage inductions total: `{summary['explicit_prophage_inductions_total']:.0f}`; lyses total: `{summary['mortality_lysis_total']:.0f}`.",
        f"- Legacy plasmid-hazard inductions total: `{summary['legacy_plasmid_hazard_inductions_total']:.0f}` (must be zero).",
        f"- Producer receptor-mediated kills: ColIa `{kills['colIa']:.0f}`, ColB `{kills['colB']:.0f}`.",
        f"- Carbon feed `{summary['carbon_feed_mol_m3']:g} mol/m^3`; dilution `{summary['dilution_per_h']:g} h^-1`.",
        f"- Execution source `{summary['execution_source_sha']}` measured from `/run_provenance/git_sha`; package input source `{summary['package_execution_source_sha']}`; `gut_ibm` SHA-256 `{summary['gut_ibm_sha256']}`.",
        "- Raw HDF5 files were reduced in the ignored smoke work directory and deleted; only this table, CSV, and JSON are committed.",
    ])
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    args.gut_ibm = validate_input_path(args.gut_ibm)
    args.gut_ibm_sha256 = file_sha256(args.gut_ibm)
    args.smoke_script_sha256 = file_sha256(Path(__file__).resolve())
    args.work_dir = prepare_output_directory(args.work_dir)
    rows_planned = planned_lowiron_rows(args.package_dir, args.seeds)
    prepare_output_directory(args.work_dir / "jobs")
    rows = []
    if args.workers < 1:
        raise ValueError("--workers must be positive")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(run_one, row, args.package_dir, args.work_dir, args): row
            for row in rows_planned
        }
        for index, future in enumerate(as_completed(futures), start=1):
            row = futures[future]
            rows.append(future.result())
            print(json.dumps({"completed": index, "total": len(rows_planned), "treatment": row["treatment"], "seed": row["seed"]}), flush=True)
    planned_order = {
        (str(row["treatment"]), int(row["seed"])): index
        for index, row in enumerate(rows_planned)
    }
    rows.sort(key=lambda row: planned_order[(str(row["treatment"]), int(row["seed"]))])
    summary = summarize(rows, args)
    prefix = ROOT / args.output_prefix
    write_json(Path(f"{prefix}.json"), {"summary": summary, "rows": rows})
    write_csv(Path(f"{prefix}.csv"), rows)
    write_text_file(Path(f"{prefix}.md"), render_markdown(summary, rows), allow_external=True)
    print(json.dumps({"valid": summary["valid"], "rows": len(rows)}, sort_keys=True))
    return 0 if summary["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
