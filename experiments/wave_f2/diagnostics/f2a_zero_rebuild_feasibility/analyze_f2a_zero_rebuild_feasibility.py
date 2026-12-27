#!/usr/bin/env python3
"""Analyze the zero-AWS F2a zero-rebuild feasibility evidence bundles."""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[4]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

PATCH_AREA_MM2 = 0.09
# Above this density the patch is more crowded than the highest locked
# interface exemplar (6.5e4 cells/mm2); treated as a packing warning, not as
# a hidden recalibration target.
PACKING_WARNING_PER_MM2 = 65000.0
STATIONARY_SLOPE_PER_H = 0.05
EXPECTED_SUPPLY_KNOTS = [0.25, 0.5, 1.0, 2.0, 4.0]
EXPECTED_MIDPOINTS = [0.35, 0.71, 1.41, 2.83]


def load_json(path: Path) -> dict[str, Any]:
    trusted_path = validate_input_path(path)
    payload = json.loads(trusted_path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise TypeError(f"{trusted_path}: expected JSON object")
    return payload


def fmt(value: Any, digits: int = 3) -> str:
    if value is None:
        return "-"
    if isinstance(value, int):
        return str(value)
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(number):
        return "-"
    nonzero = abs(number) > 0.0
    if nonzero and (abs(number) < 1.0e-3 or abs(number) >= 1.0e5):
        return f"{number:.3e}"
    return f"{number:.{digits}f}"


def enrich_rows_from_h5(rows: list[dict[str, Any]], h5_dir: Path | None) -> None:
    if h5_dir is None:
        return
    for row in rows:
        h5_path = h5_dir / f"{row['cell_id']}.h5"
        if not h5_path.exists():
            continue
        try:
            with h5py.File(h5_path, "r") as handle:
                summary = handle["summary"]
                last = summary[max(summary.keys())]
                mean_z = last.get("mean_z_by_type")
                in_crypt = last.get("n_in_crypt")
                if mean_z is not None:
                    values = mean_z[()]
                    row["final_mean_z_um_type1"] = float(values[1]) * 1.0e6
                if in_crypt is not None:
                    values = in_crypt[()]
                    row["final_n_in_crypt_type1"] = int(values[1])
        except OSError:
            row["auxiliary_h5_read_error"] = True


def nonstationary_failure(row: dict[str, Any]) -> str:
    slope = row.get("terminal_window_log_slope_per_h")
    final_n = row.get("final_n")
    if slope is not None and float(slope) > STATIONARY_SLOPE_PER_H:
        return "positive_terminal_growth"
    if slope is not None and float(slope) < -STATIONARY_SLOPE_PER_H:
        return "negative_terminal_decay"
    if final_n is not None and int(final_n) < 20:
        return "subcritical_final_population"
    if row.get("k_micro_cells") is not None and float(row["k_micro_cells"]) < 20.0:
        return "subcritical_terminal_window_mean"
    return "nonstationary_window"


def cell_passes(row: dict[str, Any], *, valid_physics: bool, stationary: bool, packing_warning: bool) -> bool:
    final_n = row.get("final_n")
    return bool(
        valid_physics
        and row.get("termination_cause") == "horizon_reached"
        and stationary
        and final_n is not None
        and int(final_n) >= 20
        and not packing_warning
    )


def failure_mode_for(row: dict[str, Any], *, valid_physics: bool, stationary: bool, packing_warning: bool) -> str:
    cause = row.get("termination_cause")
    if cause == "population_stop":
        return "population_stop"
    if cause != "horizon_reached":
        return "startup_or_output_error"
    if packing_warning:
        return "runaway_packing_warning"
    if not stationary:
        return nonstationary_failure(row)
    if not valid_physics:
        return "invalid_candidate_physics"
    return "pass"


def classify_row(row: dict[str, Any]) -> dict[str, Any]:
    cause = row.get("termination_cause")
    k_micro = row.get("k_micro_per_mm2")
    stationary = row.get("stationary_positive") is True
    packing_warning = (
        k_micro is not None and float(k_micro) > PACKING_WARNING_PER_MM2
    )
    valid_physics = str(row.get("candidate_validity", "")).startswith("valid_candidate")
    return {
        "population_stop": cause == "population_stop",
        "horizon_reached": cause == "horizon_reached",
        "stationary": stationary,
        "packing_warning": packing_warning,
        "valid_physics": valid_physics,
        "cell_pass": cell_passes(
            row,
            valid_physics=valid_physics,
            stationary=stationary,
            packing_warning=packing_warning,
        ),
        "failure_mode": failure_mode_for(
            row,
            valid_physics=valid_physics,
            stationary=stationary,
            packing_warning=packing_warning,
        ),
    }


def index_rows(rows: list[dict[str, Any]]) -> dict[tuple[str, str, str, float, int], dict[str, Any]]:
    indexed = {}
    for row in rows:
        key = (
            str(row["arm_id"]),
            str(row["stratum"]),
            str(row["oxygen_regime"]),
            float(row["supply_mult"]),
            int(row.get("seed", 0)),
        )
        indexed[key] = row
    return indexed


def inv_a2_comparison(
    indexed: dict[tuple[str, str, str, float, int], dict[str, Any]],
    *,
    arm_id: str,
    regime: str,
    supply_mult: float,
    seed: int,
    exposed_stratum: str,
) -> dict[str, Any]:
    crypt = indexed.get((arm_id, "Crypt", regime, supply_mult, seed))
    exposed = indexed.get((arm_id, exposed_stratum, regime, supply_mult, seed))
    if crypt is None or exposed is None:
        status = "missing_cell"
    elif crypt.get("k_micro_per_mm2") is None or exposed.get("k_micro_per_mm2") is None:
        status = "unevaluable_no_stationary_k"
    elif float(exposed["k_micro_per_mm2"]) + 1.0e-9 < float(crypt["k_micro_per_mm2"]):
        status = "violation"
    else:
        status = "pass"
    return {
        "oxygen_regime": regime,
        "supply_mult": supply_mult,
        "seed": seed,
        "exposed_stratum": exposed_stratum,
        "crypt_k_micro_per_mm2": None if crypt is None else crypt.get("k_micro_per_mm2"),
        "exposed_k_micro_per_mm2": None if exposed is None else exposed.get("k_micro_per_mm2"),
        "status": status,
    }


def inv_a2_for_arm(
    indexed: dict[tuple[str, str, str, float, int], dict[str, Any]],
    arm_id: str,
    arm_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    seen = {
        (str(row["oxygen_regime"]), float(row["supply_mult"]), int(row.get("seed", 0)))
        for row in arm_rows
    }
    comparisons = [
        inv_a2_comparison(
            indexed,
            arm_id=arm_id,
            regime=regime,
            supply_mult=sm,
            seed=seed,
            exposed_stratum=exposed,
        )
        for regime, sm, seed in sorted(seen)
        for exposed in ("ExposedProximal", "ExposedDistal")
    ]
    violations = [c for c in comparisons if c["status"] == "violation"]
    unevaluable = [c for c in comparisons if c["status"] not in {"pass", "violation"}]
    return {
        "comparisons": comparisons,
        "violation_count": len(violations),
        "unevaluable_count": len(unevaluable),
        "passes": not violations and not unevaluable,
    }


def inv_a2_summary(rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    indexed = index_rows(rows)
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["arm_id"])].append(row)
    return {
        arm_id: inv_a2_for_arm(indexed, arm_id, arm_rows)
        for arm_id, arm_rows in grouped.items()
    }


def summarize_screen(rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    inv = inv_a2_summary(rows)
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["arm_id"])].append(row)
    summary = {}
    for arm_id, arm_rows in sorted(grouped.items()):
        classes = [classify_row(row) for row in arm_rows]
        failure_counts: dict[str, int] = defaultdict(int)
        for cls in classes:
            failure_counts[str(cls["failure_mode"])] += 1
        summary[arm_id] = {
            "label": arm_rows[0].get("candidate_label"),
            "validity": arm_rows[0].get("candidate_validity"),
            "cell_count": len(arm_rows),
            "population_stop_count": sum(1 for cls in classes if cls["population_stop"]),
            "horizon_reached_count": sum(1 for cls in classes if cls["horizon_reached"]),
            "stationary_count": sum(1 for cls in classes if cls["stationary"]),
            "packing_warning_count": sum(1 for cls in classes if cls["packing_warning"]),
            "passing_cell_count": sum(1 for cls in classes if cls["cell_pass"]),
            "failure_counts": dict(sorted(failure_counts.items())),
            "inv_a2": inv[arm_id],
            "screen_pass": (
                len(arm_rows) > 0
                and all(cls["cell_pass"] for cls in classes)
                and inv[arm_id]["passes"]
            ),
        }
    return summary


def static_cpp_audits() -> dict[str, Any]:
    patch_source = (REPO_ROOT / "src/layer2/patch_table_v2.cpp").read_text(encoding="utf-8")
    segment_source = (REPO_ROOT / "src/layer2/segment.cpp").read_text(encoding="utf-8")
    input_source = (REPO_ROOT / "src/io/input_parser.cpp").read_text(encoding="utf-8")
    mechanics_source = (REPO_ROOT / "src/fixes/fix_mechanics.cpp").read_text(encoding="utf-8")
    motility_source = (REPO_ROOT / "src/fixes/fix_motility.cpp").read_text(encoding="utf-8")
    def cpp_array(name: str) -> list[float]:
        match = re.search(name + r"\s*=\s*\{([^}]+)\}", patch_source, re.DOTALL)
        if match is None:
            return []
        return [float(item.strip()) for item in match.group(1).split(",") if item.strip()]

    supply_values = cpp_array("kExpectedSupply")
    midpoint_values = cpp_array("kExpectedMidpoints")
    return {
        "loader_supply_knots": EXPECTED_SUPPLY_KNOTS,
        "loader_midpoint_knots": EXPECTED_MIDPOINTS,
        "loader_exact_arrays_present": (
            supply_values == EXPECTED_SUPPLY_KNOTS and midpoint_values == EXPECTED_MIDPOINTS
        ),
        "f2b_live_config_copies_top_level": "SimulationConfig live = *cfg_;" in segment_source,
        "f2b_live_disables_immigration": "live.immigration.enabled = false;" in segment_source,
        "mucin_enabled_forces_dynamic_mucin": "cfg.vbf.use_dynamic_mucin = true;" in input_source,
        "mucin_drag_requires_mucin_species": "cfg_.mucin_drag_enabled" in motility_source,
        "adhesion_is_pairwise_not_surface_anchor": "adhesion_force" in mechanics_source
        and "epithelial" not in mechanics_source.lower(),
    }


def render_screen_table(rows: list[dict[str, Any]]) -> list[str]:
    lines = [
        "| Candidate | Cells | PopStop | Horizon | Stationary | Packing warn | Pass cells | INV-A2 | Main failure modes |",
        "|---|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    summary = summarize_screen(rows)
    for arm_id, item in summary.items():
        failures = ", ".join(f"{key}:{value}" for key, value in item["failure_counts"].items())
        inv = item["inv_a2"]
        inv_text = (
            f"pass ({len(inv['comparisons'])} cmp)"
            if inv["passes"]
            else f"{inv['violation_count']} viol / {inv['unevaluable_count']} uneval"
        )
        lines.append(
            f"| `{arm_id}` | {item['cell_count']} | {item['population_stop_count']} | "
            f"{item['horizon_reached_count']} | {item['stationary_count']} | "
            f"{item['packing_warning_count']} | {item['passing_cell_count']} | {inv_text} | {failures} |"
        )
    return lines


def render_detail_table(rows: list[dict[str, Any]], *, max_rows: int = 120) -> list[str]:
    lines = [
        "| Candidate | Stratum | Regime | s | Seed | N0->N1->Nf | Cause | K_micro/mm2 | dlnN/dt /h | shed /s | z_um/crypt | Failure |",
        "|---|---|---|---:|---:|---|---|---:|---:|---:|---|---|",
    ]
    for row in rows[:max_rows]:
        cls = classify_row(row)
        regime = str(row["oxygen_regime"]).replace("tissue_robin_", "")
        lines.append(
            f"| `{row['arm_id']}` | {row['stratum']} | {regime} | {row['supply_mult']} | "
            f"{row.get('seed', '-')} | {row.get('initial_n')}->{row.get('step1_n')}->{row.get('final_n')} | "
            f"{row.get('termination_cause')} | {fmt(row.get('k_micro_per_mm2'))} | "
            f"{fmt(row.get('terminal_window_log_slope_per_h'))} | {fmt(row.get('shed_rate_per_s'))} | "
            f"{fmt(row.get('final_mean_z_um_type1'))}/{row.get('final_n_in_crypt_type1', '-')} | "
            f"{cls['failure_mode']} |"
        )
    if len(rows) > max_rows:
        lines.append("| ... | ... | ... | ... | ... | ... | ... | ... | ... | ... | ... | rows omitted |")
    return lines


def merge_rows(payloads: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    merged: dict[str, dict[str, Any]] = {}
    for payload in payloads.values():
        for row in payload.get("results", []):
            merged[str(row["cell_id"])] = row
    return list(merged.values())


def build_report(payloads: dict[str, dict[str, Any]]) -> dict[str, Any]:
    screen_rows = merge_rows(payloads)
    return {
        "schema": "f2a_zero_rebuild_feasibility_analysis.v1",
        "screen_summary": summarize_screen(screen_rows),
        "static_cpp_audits": static_cpp_audits(),
        "packing_warning_threshold_per_mm2": PACKING_WARNING_PER_MM2,
        "payloads": {name: {"cell_count": len(payload.get("results", []))} for name, payload in payloads.items()},
    }


def render_markdown(analysis: dict[str, Any], rows: list[dict[str, Any]]) -> str:
    lines = [
        "# F2a Zero-Rebuild PatchTableV2 Feasibility Readout",
        "",
        "Diagnostic-only exact-image evidence. Zero AWS spend; production F2a configs and launch gates unchanged.",
        "",
        "## Screen summary",
        "",
        *render_screen_table(rows),
        "",
        "## Cell-level screen evidence",
        "",
        *render_detail_table(rows),
        "",
        "## Static binary/schema contract audits",
        "",
    ]
    audits = analysis["static_cpp_audits"]
    for key, value in sorted(audits.items()):
        lines.append(f"- `{key}`: `{value}`")
    lines.extend(
        [
            "",
            f"Packing warning threshold used for triage: `{PACKING_WARNING_PER_MM2:.3e}` cells/mm². This is a transparent screen heuristic, not a recalibrated production constant.",
        ]
    )
    return "\n".join(lines) + "\n"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen", type=Path, required=True, action="append")
    parser.add_argument("--screen-h5-dir", type=Path, default=None)
    parser.add_argument("--json-out", type=Path, required=True)
    parser.add_argument("--md-out", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    payloads = {path.stem: load_json(path) for path in args.screen}
    merged_rows = merge_rows(payloads)
    enrich_rows_from_h5(merged_rows, args.screen_h5_dir)
    payloads["screen"] = {"results": merged_rows}
    analysis = build_report(payloads)
    write_text_file(args.json_out, json.dumps(analysis, indent=2, sort_keys=True, allow_nan=False) + "\n", allow_external=True)
    write_text_file(args.md_out, render_markdown(analysis, merged_rows), allow_external=True)
    print(json.dumps({"json_out": str(args.json_out), "md_out": str(args.md_out)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
