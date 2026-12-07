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
import json
import math
import re
import statistics
import subprocess
from pathlib import Path
from typing import Any

from analyze import main as analyze_main
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)
from prepare import OUTPUT_H5, render_json, write_rendered_json

ROOT = Path(__file__).resolve().parent
ARM_METADATA_JSON = "arm_metadata.json"
S3_PREFIX_RE = re.compile(r"^s3://[A-Za-z0-9][A-Za-z0-9._-]*(?:/[A-Za-z0-9][A-Za-z0-9._/-]*)?$")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "canary_package")
    parser.add_argument("--s3-output-prefix", required=True)
    parser.add_argument("--run-root", type=Path, default=ROOT / "canary_run")
    parser.add_argument("--ledger", type=Path, default=ROOT / "CANARY_LEDGER.md")
    parser.add_argument("--summary-json", type=Path, default=ROOT / "CANARY_SUMMARY.json")
    parser.add_argument("--skip-download", action="store_true")
    return parser.parse_args(argv)


def load_manifest(package_dir: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(package_dir / "manifest.json").read_text())


def checked_s3_prefix(prefix: str) -> str:
    if not S3_PREFIX_RE.fullmatch(prefix):
        raise ValueError(f"unsafe S3 output prefix: {prefix!r}")
    return prefix.rstrip("/")


def download_one(prefix: str, arm: dict[str, Any], arm_dir: Path) -> dict[str, Any]:
    index = int(arm["array_index"])
    uri = f"{prefix}/{index}/output.h5.gz"
    gz_path = arm_dir / "output.h5.gz"
    proc = subprocess.run(
        ["aws", "s3", "cp", uri, str(gz_path)],
        check=False,
        capture_output=True,
        text=True,
    )
    row = {"arm": arm["arm"], "array_index": index, "uri": uri, "download_rc": proc.returncode}
    if proc.returncode != 0:
        row["download_error"] = (proc.stderr or proc.stdout).strip()[-500:]
        return row
    gz_bytes = gz_path.read_bytes()
    (arm_dir / OUTPUT_H5).write_bytes(gzip.decompress(gz_bytes))
    row["output_bytes"] = len(gz_bytes)
    return row


def download_outputs(manifest: dict[str, Any], prefix: str, run_root: Path) -> list[dict[str, Any]]:
    rows = []
    for arm in manifest["arms"]:
        arm_dir = prepare_output_directory(run_root / arm["arm"])
        write_rendered_json(arm_dir / ARM_METADATA_JSON, render_json(metadata_row(arm)))
        rows.append(download_one(prefix, arm, arm_dir))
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


def summarize_rows(rows: list[dict[str, str]], download_rows: list[dict[str, Any]], manifest: dict[str, Any]) -> dict[str, Any]:
    toxins = sorted({row.get("toxin_arm", "") for row in rows if row.get("toxin_arm")})
    by_toxin = {}
    for toxin in toxins:
        subset = [row for row in rows if row.get("toxin_arm") == toxin and row.get("analysis_status") == "ok"]
        by_toxin[toxin] = {
            "completed_analysis_rows": len(subset),
            "inductions": distribution(finite_values(subset, "prophage_inductions")),
            "inducible_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_inducible_per_bacterium_day")
            ),
            "community_rate_per_bacterium_day": distribution(
                finite_values(subset, "prophage_rate_community_per_bacterium_day")
            ),
        }
    indexed = {(row.get("toxin_arm"), int(float(row.get("seed", "0") or 0))): row for row in rows if row.get("seed")}
    contrasts = {}
    for left, right, label in [
        ("cole2", "null", "cole2_minus_null"),
        ("cole2", "cole2_kill_null", "cole2_minus_kill_null"),
    ]:
        induction_deltas = []
        rate_deltas = []
        for (toxin, seed), row in indexed.items():
            if toxin != left or (right, seed) not in indexed:
                continue
            other = indexed[(right, seed)]
            if row.get("analysis_status") == "ok" and other.get("analysis_status") == "ok":
                induction_deltas.append(float_value(row, "prophage_inductions") - float_value(other, "prophage_inductions"))
                rate_deltas.append(
                    float_value(row, "prophage_rate_inducible_per_bacterium_day")
                    - float_value(other, "prophage_rate_inducible_per_bacterium_day")
                )
        contrasts[label] = {
            "paired_seed_count": len(induction_deltas),
            "induction_delta": distribution(induction_deltas),
            "inducible_rate_delta_per_bacterium_day": distribution(rate_deltas),
        }
    return {
        "package": manifest.get("package"),
        "execution_source_sha": manifest.get("execution_source_sha"),
        "array_size": manifest.get("array_size"),
        "paired_seed_count": manifest.get("paired_seed_count"),
        "canary_cell": manifest.get("canary_cell"),
        "download_success_count": sum(1 for row in download_rows if row.get("download_rc") == 0),
        "download_failure_count": sum(1 for row in download_rows if row.get("download_rc") != 0),
        "analysis_ok_count": sum(1 for row in rows if row.get("analysis_status") == "ok"),
        "false_zero_violation_count": sum(1 for row in rows if truthy(row, "false_zero_rate_violation")),
        "scope_metadata_violation_count": sum(1 for row in rows if truthy(row, "scope_metadata_violation")),
        "by_toxin_arm": by_toxin,
        "paired_contrasts": contrasts,
        "full_factorial_authorized": False,
    }


def render_ledger(summary: dict[str, Any]) -> str:
    lines = [
        "# Spec 14 prophage one-cell canary ledger",
        "",
        "Scope: operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.",
        "",
        f"Execution SHA: `{summary.get('execution_source_sha')}`",
        f"Cell: `{json.dumps(summary.get('canary_cell'), sort_keys=True)}`",
        "",
        "## Measured completion and guardrails",
        "",
        f"- Array size: {summary.get('array_size')} arms across {summary.get('paired_seed_count')} paired seeds.",
        f"- Downloads succeeded: {summary.get('download_success_count')}; failed: {summary.get('download_failure_count')}.",
        f"- Analyzer-ok rows: {summary.get('analysis_ok_count')}.",
        f"- False-zero violations: {summary.get('false_zero_violation_count')}.",
        f"- Scope-metadata violations: {summary.get('scope_metadata_violation_count')}.",
        "",
        "## Measured toxin-arm distributions",
        "",
        "| arm | n | inductions median [min,max] | inducible-rate median /bact/day |",
        "|---|---:|---:|---:|",
    ]
    for toxin, values in sorted(summary.get("by_toxin_arm", {}).items()):
        inductions = values["inductions"]
        rates = values["inducible_rate_per_bacterium_day"]
        lines.append(
            f"| {toxin} | {inductions.get('n', 0)} | {inductions.get('median', math.nan):.6g} "
            f"[{inductions.get('minimum', math.nan):.6g},{inductions.get('maximum', math.nan):.6g}] | "
            f"{rates.get('median', math.nan):.6g} |"
        )
    lines += [
        "",
        "## Paired-seed contrasts",
        "",
        "```json",
        json.dumps(summary.get("paired_contrasts", {}), indent=1, sort_keys=True),
        "```",
        "",
        "## Interpretation boundaries",
        "",
        "- Measured: completion counts, guardrail violations, paired distributions, and contrasts at the execution SHA above.",
        "- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.",
        "- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.",
        "- Kill-null zeroes receptor mortality and bacteriocin SOS cross-induction while retaining nuclease exposure in the prophage DNA-damage Hill term; it is a sublethal-damage probe, not a prophage-damage-negative control.",
        "- The full factorial remains unauthorized pending user review of this canary.",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = load_manifest(args.package_dir)
    prefix = checked_s3_prefix(args.s3_output_prefix)
    run_root = prepare_output_directory(args.run_root)
    if args.skip_download:
        download_rows = []
    else:
        download_rows = download_outputs(manifest, prefix, run_root)
    analysis_rc = analyze_main(["--run-root", str(run_root)])
    rows = read_analysis_rows(run_root)
    summary = summarize_rows(rows, download_rows, manifest)
    write_text_file(args.summary_json, json.dumps(summary, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(args.ledger, render_ledger(summary), allow_external=True)
    print(
        f"canary summary: downloads={summary['download_success_count']}/{summary['array_size']} "
        f"false_zero={summary['false_zero_violation_count']} scope={summary['scope_metadata_violation_count']}"
    )
    return 1 if analysis_rc or summary["download_failure_count"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
