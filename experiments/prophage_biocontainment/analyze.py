#!/usr/bin/env python3
"""Extract lightweight per-arm CSV/provenance and aggregate stress bounds.

The false-zero invariant is explicit: when cumulative prophage inductions are
positive, both exposure denominators and both integrated rates must also be
positive and finite.  Literature bands are classifications, not pass/fail
falsification gates.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
SECONDS_PER_DAY = 86400.0
SUMMARY_CSV = "summary.csv"
LOPEZ_LOW_PER_DAY = 0.001
LOPEZ_HIGH_PER_DAY = 0.01
DEPAEPE_LOW_PER_S = 1.70e-6
DEPAEPE_HIGH_PER_S = 4.44e-6
MITC_LOW_PER_S = 1.03e-4
MITC_HIGH_PER_S = 1.92e-4
HU_VITRO_COPY_FOLD = 2.13
HU_VIVO_COPY_FOLD = 11.0


def scalar(group: h5py.Group, name: str, default: float = 0.0) -> float:
    if name not in group:
        return default
    value = np.asarray(group[name][()]).reshape(-1)[0]
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def text(dataset: h5py.Dataset | None, default: str = "") -> str:
    if dataset is None:
        return default
    raw = dataset[()]
    if isinstance(raw, bytes):
        return raw.decode()
    return str(np.asarray(raw).reshape(-1)[0])


def sorted_steps(group: h5py.Group) -> list[str]:
    return sorted(group.keys(), key=lambda key: int(key.rsplit("_", 1)[1]))


def read_metadata(arm_dir: Path) -> dict[str, Any]:
    path = arm_dir / "arm_metadata.json"
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def band_class(value_per_s: float, low: float, high: float) -> str:
    if not math.isfinite(value_per_s):
        return "nonfinite"
    if value_per_s < low:
        return "below"
    if value_per_s > high:
        return "above"
    return "within"


def lopez_class(value_per_day: float) -> str:
    if not math.isfinite(value_per_day):
        return "nonfinite"
    if value_per_day < LOPEZ_LOW_PER_DAY:
        return "below_contextual_band"
    if value_per_day > LOPEZ_HIGH_PER_DAY:
        return "above_contextual_band_not_veto"
    return "within_contextual_band"


def extract_timeseries(handle: h5py.File) -> list[dict[str, float]]:
    rows = []
    if "summary" not in handle:
        return rows
    for step_name in sorted_steps(handle["summary"]):
        summary = handle["summary"][step_name]
        events = summary.get("events")
        if events is None:
            continue
        rows.append({
            "step": scalar(summary, "step"),
            "time_s": scalar(summary, "time"),
            "n_total": scalar(summary, "n_total"),
            "prophage_inductions": scalar(events, "cumulative_prophage_inductions"),
            "prophage_lytic_kills": scalar(events, "cumulative_prophage_lytic_kills"),
            "prophage_lysogen_conversions": scalar(events, "cumulative_prophage_lysogen_conversions"),
            "prophage_bacterium_seconds": scalar(events, "cumulative_prophage_bacterium_seconds"),
            "prophage_inducible_bacterium_seconds": scalar(events, "cumulative_prophage_inducible_bacterium_seconds"),
            "prophage_rate_community_per_bacterium_day": scalar(events, "cumulative_prophage_induction_rate_per_bacterium_day"),
            "prophage_rate_inducible_per_bacterium_day": scalar(events, "cumulative_prophage_induction_rate_per_inducible_bacterium_day"),
            "virions_released": scalar(events, "cumulative_virions_released"),
            "virions_adsorbed": scalar(events, "cumulative_virions_adsorbed"),
            "virions_decayed": scalar(events, "cumulative_virions_decayed"),
            "sos_nuclease_cross_induction_rate": scalar(events, "cumulative_sos_nuclease_cross_induction_rate"),
            "prophage_scope_conjugation_summary": scalar(events, "prophage_scope_conjugation", -1.0),
            "prophage_scope_transduction_summary": text(events.get("prophage_scope_transduction"), "missing"),
            "mortality_colicin": scalar(events, "cumulative_mortality_colicin"),
            "mortality_lysis": scalar(events, "cumulative_mortality_lysis"),
            "divisions": scalar(events, "cumulative_divisions"),
        })
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    keys = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def add_final_metrics(row: dict[str, Any], final: dict[str, float], meta: dict[str, Any]) -> None:
    row.update(final)
    inductions = final["prophage_inductions"]
    exposure = final["prophage_bacterium_seconds"]
    inducible_exposure = final["prophage_inducible_bacterium_seconds"]
    community_rate = final["prophage_rate_community_per_bacterium_day"]
    inducible_rate = final["prophage_rate_inducible_per_bacterium_day"]
    recomputed_community = (inductions / exposure) * SECONDS_PER_DAY if exposure > 0 else 0.0
    recomputed_inducible = (inductions / inducible_exposure) * SECONDS_PER_DAY if inducible_exposure > 0 else 0.0
    row["recomputed_community_rate_per_bacterium_day"] = recomputed_community
    row["recomputed_inducible_rate_per_bacterium_day"] = recomputed_inducible
    row["community_rate_integration_abs_error"] = abs(community_rate - recomputed_community)
    row["inducible_rate_integration_abs_error"] = abs(inducible_rate - recomputed_inducible)
    row["false_zero_rate_violation"] = bool(
        inductions > 0 and (
            exposure <= 0 or inducible_exposure <= 0
            or community_rate <= 0 or inducible_rate <= 0
            or not all(math.isfinite(v) for v in [community_rate, inducible_rate])
        )
    )
    scope_conjugation = final.get("prophage_scope_conjugation_summary", math.nan)
    row["scope_metadata_violation"] = bool(
        not math.isclose(scope_conjugation, 0.0, rel_tol=0.0, abs_tol=1e-12)
        or final.get("prophage_scope_transduction_summary") != "unmodeled"
    )
    row["lopez_context_class"] = lopez_class(community_rate)
    inducible_per_s = inducible_rate / SECONDS_PER_DAY
    row["inducible_hazard_per_s"] = inducible_per_s
    row["depaepe_mouse_hazard_class"] = band_class(inducible_per_s, DEPAEPE_LOW_PER_S, DEPAEPE_HIGH_PER_S)
    row["mitc_exvivo_hazard_class"] = band_class(inducible_per_s, MITC_LOW_PER_S, MITC_HIGH_PER_S)
    row["hu2023_vitro_copyfold_scaled_rate_per_day"] = community_rate * HU_VITRO_COPY_FOLD
    row["hu2023_vivo_copyfold_scaled_rate_per_day"] = community_rate * HU_VIVO_COPY_FOLD
    row["hu2023_scaling_interpretation"] = "recovered_phage_DNA_copy_abundance_bound_not_direct_hazard"
    target_hazard = float(meta.get("target_hazard_per_s", 0.0) or 0.0)
    if target_hazard > 0.0:
        target_per_day = target_hazard * SECONDS_PER_DAY
        row["stress_target_rate_per_bacterium_day"] = target_per_day
        row["stress_measured_over_target_hazard"] = inducible_rate / target_per_day


def parse_written_value(value: str) -> Any:
    if value == "":
        return math.nan
    try:
        return float(value)
    except ValueError:
        return value


def read_written_timeseries(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return [
            {key: parse_written_value(value) for key, value in row.items()}
            for row in csv.DictReader(handle)
        ]


def read_written_provenance(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def add_series_shape(row: dict[str, Any], timeseries: list[dict[str, Any]]) -> None:
    steps = []
    for item in timeseries:
        try:
            steps.append(float(item.get("step", math.nan)))
        except (TypeError, ValueError):
            steps.append(math.nan)
    row["summary_row_count"] = len(timeseries)
    row["summary_first_step"] = steps[0] if steps else math.nan
    row["summary_final_step"] = steps[-1] if steps else math.nan
    row["summary_steps_finite"] = bool(steps) and all(math.isfinite(step) for step in steps)


def series_analysis_status(timeseries: list[dict[str, Any]]) -> str:
    if not timeseries:
        return "no_summary_rows"
    try:
        first_step = float(timeseries[0].get("step", math.nan))
    except (TypeError, ValueError):
        first_step = math.nan
    if not math.isfinite(first_step):
        return "invalid_summary_start"
    if not math.isclose(first_step, 0.0, rel_tol=0.0, abs_tol=1e-9):
        return "truncated_restart_output"
    return "ok"


def analyze_extracted_arm(arm_dir: Path, meta: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    row: dict[str, Any] = {"arm": arm_dir.name, **meta}
    timeseries = read_written_timeseries(arm_dir / SUMMARY_CSV)
    provenance = read_written_provenance(arm_dir / "provenance.json")
    row["git_sha_full"] = str(provenance.get("git_sha", ""))
    row["git_sha"] = row["git_sha_full"][:12]
    row["termination_cause"] = str(provenance.get("termination_cause", "unknown"))
    row["termination_step"] = json_number(provenance.get("termination_step")) or 0.0
    row["termination_wall_seconds"] = json_number(provenance.get("termination_wall_seconds")) or 0.0
    provenance_time = json_number(provenance.get("termination_time_s"))
    row["termination_time_s"] = (
        float(timeseries[-1].get("time_s", math.nan))
        if timeseries and provenance_time is None
        else provenance_time
    )
    row["scope_conjugation_provenance"] = provenance.get("prophage_scope_conjugation", -1.0)
    row["scope_transduction_provenance"] = provenance.get("prophage_scope_transduction", "missing")
    add_series_shape(row, timeseries)
    if not timeseries:
        if provenance:
            row["analysis_status"] = str(provenance.get("analysis_status", "no_summary_rows"))
            row["output_series_status"] = str(provenance.get("output_series_status", "no_summary_rows"))
        elif (arm_dir / SUMMARY_CSV).exists():
            row["analysis_status"] = "no_summary_rows"
            row["output_series_status"] = "no_summary_rows"
        else:
            row["analysis_status"] = "missing_output"
        return row, timeseries
    add_final_metrics(row, timeseries[-1], meta)
    row["output_series_status"] = series_analysis_status(timeseries)
    row["analysis_status"] = "ok"
    return row, timeseries


def json_number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def analyze_arm(arm_dir: Path, allow_extracted: bool = False) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    output = arm_dir / "output.h5"
    meta = read_metadata(arm_dir)
    row: dict[str, Any] = {"arm": arm_dir.name, **meta}
    if not output.exists():
        if allow_extracted:
            return analyze_extracted_arm(arm_dir, meta)
        row["analysis_status"] = "missing_output"
        return row, []
    timeseries: list[dict[str, float]] = []
    with h5py.File(output, "r") as handle:
        timeseries = extract_timeseries(handle)
        provenance = handle.get("run_provenance")
        row["git_sha_full"] = text(provenance.get("git_sha") if provenance else None)
        row["git_sha"] = row["git_sha_full"][:12]
        row["termination_cause"] = text(provenance.get("termination_cause") if provenance else None, "unknown")
        row["termination_time_s"] = scalar(provenance, "termination_time") if provenance else 0.0
        row["termination_step"] = scalar(provenance, "termination_step") if provenance else 0.0
        row["termination_wall_seconds"] = scalar(provenance, "termination_wall_seconds") if provenance else 0.0
        row["scope_conjugation_provenance"] = scalar(provenance, "prophage_scope_conjugation", -1.0) if provenance else -1.0
        row["scope_transduction_provenance"] = text(
            provenance.get("prophage_scope_transduction") if provenance else None,
            "missing",
        )
        add_series_shape(row, timeseries)
        if timeseries:
            add_final_metrics(row, timeseries[-1], meta)
        row["output_series_status"] = series_analysis_status(timeseries)
        row["analysis_status"] = "ok" if timeseries else "no_summary_rows"

        prov_out = {
            "arm": arm_dir.name,
            "metadata": meta,
            "git_sha": row.get("git_sha_full") or row.get("git_sha", ""),
            "termination_cause": row.get("termination_cause", "unknown"),
            "termination_step": row.get("termination_step", 0.0),
            "termination_time_s": json_number(row.get("termination_time_s")),
            "termination_wall_seconds": json_number(row.get("termination_wall_seconds")),
            "analysis_status": row["analysis_status"],
            "output_series_status": row["output_series_status"],
            "summary_first_step": json_number(row.get("summary_first_step")),
            "summary_final_step": json_number(row.get("summary_final_step")),
            "summary_row_count": row.get("summary_row_count", 0),
            "prophage_scope_conjugation": row.get("scope_conjugation_provenance", "missing"),
            "prophage_scope_transduction": row.get("scope_transduction_provenance", "missing"),
            "dual_use_guardrail": meta.get("dual_use_guardrail", "not_applicable"),
            "containment_axis": meta.get("containment_axis", "not_applicable"),
            "containment_modeling_status": meta.get("containment_modeling_status", "not_applicable"),
        }
        (arm_dir / "provenance.json").write_text(json.dumps(prov_out, indent=1, sort_keys=True) + "\n")
    write_csv(arm_dir / SUMMARY_CSV, timeseries)
    return row, timeseries


def cross_probe_contrasts(rows: list[dict[str, Any]]) -> dict[str, Any]:
    contrasts = {}
    by_arm = {row.get("arm", ""): row for row in rows}
    for physical in ("vitro", "vivo"):
        prefix = f"xind_murine_{physical}_1uM"
        null = by_arm.get(f"{prefix}_null_s20261211", {})
        dnase = by_arm.get(f"{prefix}_cole2_s20261211", {})
        kill_null = by_arm.get(f"{prefix}_cole2_kill_null_s20261211", {})
        if not null or not dnase or not kill_null:
            continue

        def val(row: dict[str, Any], key: str) -> float:
            try:
                return float(row.get(key, 0.0) or 0.0)
            except (TypeError, ValueError):
                return 0.0

        contrasts[physical] = {
            "cole2_minus_null_inductions": val(dnase, "prophage_inductions") - val(null, "prophage_inductions"),
            "cole2_minus_null_inducible_rate_per_day": (
                val(dnase, "prophage_rate_inducible_per_bacterium_day")
                - val(null, "prophage_rate_inducible_per_bacterium_day")
            ),
            "cole2_minus_kill_null_inductions": val(dnase, "prophage_inductions") - val(kill_null, "prophage_inductions"),
            "cole2_minus_kill_null_inducible_rate_per_day": (
                val(dnase, "prophage_rate_inducible_per_bacterium_day")
                - val(kill_null, "prophage_rate_inducible_per_bacterium_day")
            ),
            "cole2_sos_nuclease_cross_induction_rate": val(dnase, "sos_nuclease_cross_induction_rate"),
            "interpretation": "single-seed forced-release mechanism contrast; cole2_kill_null is damage-negative while cole2_sublethal_dnase separately retains the sublethal nuclease-damage probe signal",
        }
    return contrasts


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, default=ROOT / "generated")
    parser.add_argument("--output-dir", type=Path, default=None)
    return parser.parse_args(argv)


def analyze_run_root(run_root: Path) -> list[dict[str, Any]]:
    rows = []
    for arm_dir in sorted(run_root.iterdir()):
        if not arm_dir.is_dir() or arm_dir.name == "analysis":
            continue
        row, _ = analyze_arm(arm_dir, allow_extracted=True)
        rows.append(row)
    return rows


def write_bounded_analysis(rows: list[dict[str, Any]], output_dir: Path) -> tuple[list[str], list[str]]:
    write_csv(output_dir / "summary_by_arm.csv", rows)
    violations = [row["arm"] for row in rows if row.get("false_zero_rate_violation")]
    scope_violations = [row["arm"] for row in rows if row.get("scope_metadata_violation")]
    bounded = {
        "arm_count": len(rows),
        "false_zero_rate_violations": violations,
        "scope_metadata_violations": scope_violations,
        "literature_interpretation": {
            "lopez_2025": "0.001-0.01 events/bacterium/day human community contextual baseline, never hard ceiling",
            "depaepe_2016": "1.70e-6 to 4.44e-6 /s monoxenic mouse lysogen hazard",
            "frazao_2022_mitc": "1.03e-4 to 1.92e-4 /s ex vivo MitC assay bounds",
            "hu_2023": "2.13x vitro / 11x vivo recovered phage DNA fold, not a direct microscopic hazard",
            "henrot_2026": "unreviewed observational context only, never hard falsification gate",
        },
        "cross_induction_contrasts": cross_probe_contrasts(rows),
        "structural_subgates": {
            "phage_immune_control": "phenocopy only; no independent non-prophage immunity bit",
            "majeed_cole7_reciprocal": "blocked; ColE7 missing from plasmid library",
            "orthogonal_kill_switch": "metadata axis only; no dynamic engine mechanism",
        },
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "bounded_diagnostic_summary.json").write_text(
        json.dumps(bounded, indent=1, sort_keys=True) + "\n"
    )
    return violations, scope_violations


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_dir = args.output_dir or args.run_root / "analysis"
    rows = analyze_run_root(args.run_root)
    violations, scope_violations = write_bounded_analysis(rows, output_dir)
    print(f"analyzed {len(rows)} arms; false-zero violations={len(violations)}; scope violations={len(scope_violations)}")
    return 1 if violations or scope_violations else 0


if __name__ == "__main__":
    raise SystemExit(main())
