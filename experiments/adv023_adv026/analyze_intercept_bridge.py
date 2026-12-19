#!/usr/bin/env python3
"""Compute ADV-023/ADV-026 bridge contrasts and intercept evidence tables."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "prophage_biocontainment"))
import analyze as prophage_analyze
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

BASELINE_WS2_CSV = REPO / "experiments" / "spec14_sec8" / "WORKSTREAM2A_CONFIRMATION_PER_ARM.csv"
CANARY_SNAPSHOT = REPO / "experiments" / "prophage_biocontainment" / "canary_snapshot"
VIVO_SNAPSHOT = REPO / "experiments" / "prophage_biocontainment" / "vivo_verification_snapshot"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ws2a-locked-csv", type=Path)
    parser.add_argument("--prophage-locked-csv", type=Path)
    parser.add_argument("--adv026-csv", type=Path)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    return parser.parse_args(argv)


def number(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def read_rows(path: Path) -> list[dict[str, Any]]:
    with validate_input_path(path).open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def keyed_ws2(rows: list[dict[str, Any]]) -> dict[tuple[str, str, int], dict[str, Any]]:
    return {(str(r["cell"]), str(r["treatment"]), int(float(r["seed"]))): r for r in rows}


def finite_pair(row: dict[str, Any]) -> bool:
    return str(row.get("termination_cause")) == "horizon_reached" and number(row.get("termination_time_s")) >= 21599.0


def contrast_rows(rows: list[dict[str, Any]], pairs: list[tuple[str, str, str]]) -> list[dict[str, Any]]:
    by_key = keyed_ws2(rows)
    out = []
    for cell, treatment, control in pairs:
        seeds = sorted({seed for c, t, seed in by_key if c == cell and t == treatment} & {seed for c, t, seed in by_key if c == cell and t == control})
        for seed in seeds:
            trt = by_key[(cell, treatment, seed)]
            ctl = by_key[(cell, control, seed)]
            valid = finite_pair(trt) and finite_pair(ctl)
            row = {
                "family": "workstream2a",
                "cell": cell,
                "seed": seed,
                "treatment": treatment,
                "control": control,
                "valid_paired_horizon": valid,
                "tail_separation_dec": number(trt.get("tail_median_log10_ratio")) - number(ctl.get("tail_median_log10_ratio")),
                "slope_delta_dec_per_h": number(trt.get("late_slope_dec_per_h")) - number(ctl.get("late_slope_dec_per_h")),
                "late_bounded_score_delta": number(trt.get("late_bounded_kill_growth_score")) - number(ctl.get("late_bounded_kill_growth_score")),
                "late_rate_contrast_delta_per_h": number(trt.get("late_kill_minus_sensitive_net_growth_per_h")) - number(ctl.get("late_kill_minus_sensitive_net_growth_per_h")),
                "treatment_lysis_count": number(trt.get("mortality_lysis")),
                "control_lysis_count": number(ctl.get("mortality_lysis")),
                "lysis_count_delta": number(trt.get("mortality_lysis")) - number(ctl.get("mortality_lysis")),
                "treatment_kills": number(trt.get("mortality_colicin")),
                "control_kills": number(ctl.get("mortality_colicin")),
            }
            out.append(row)
    return out


def pct_shift(new: float, old: float) -> float:
    if not math.isfinite(new) or not math.isfinite(old) or abs(old) < 1e-12:
        return math.nan
    return 100.0 * (new - old) / abs(old)


def _ws2_shift_rows(new: dict[str, Any], base_map: dict[tuple[Any, ...], dict[str, Any]]) -> list[dict[str, Any]]:
    if not new["valid_paired_horizon"]:
        return []
    key = (new["cell"], new["control"], int(new["seed"]))
    old = base_map.get(key)
    if old is None:
        return []
    rows = []
    for metric in ("tail_separation_dec", "slope_delta_dec_per_h", "late_bounded_score_delta", "late_rate_contrast_delta_per_h", "lysis_count_delta"):
        shift = pct_shift(float(new[metric]), float(old[metric]))
        rows.append({
            "family": "workstream2a",
            "cell": new["cell"],
            "contrast": f"{new['treatment']}_minus_{new['control']}",
            "seed": new["seed"],
            "metric": metric,
            "pre_pr529": old[metric],
            "locked_pr529": new[metric],
            "percent_shift": shift,
            "abs_percent_shift": abs(shift),
            "valid_percent": math.isfinite(shift),
        })
    return rows


def compare_ws2(locked_csv: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pairs = [
        ("eff1pM", "producer", "kill_null"),
        ("eff1pM", "producer", "null"),
        ("eff3nM", "producer", "kill_null"),
        ("eff44p3nM", "producer", "kill_null"),
        ("eff1pM_nutrient_hetero60", "producer", "kill_null"),
    ]
    baseline = contrast_rows(read_rows(BASELINE_WS2_CSV), pairs)
    locked = contrast_rows(read_rows(locked_csv), pairs)
    base_map = {(r["cell"], r["control"], int(r["seed"])): r for r in baseline if r["valid_paired_horizon"]}
    rows = []
    for new in locked:
        rows.extend(_ws2_shift_rows(new, base_map))
    aggregate = _ws2_shift_aggregate(rows)
    ridge = nutrient_ridge(locked)
    return rows, {"aggregate": aggregate, "nutrient_equifinality_ridge": ridge}


def _shift_aggregate(rows: list[dict[str, Any]], keys: tuple[str, ...]) -> dict[str, Any]:
    aggregate = {}
    for group_key, group in group_rows(rows, keys).items():
        finite = [float(r["percent_shift"]) for r in group if r["valid_percent"]]
        aggregate["|".join(str(part) for part in group_key)] = {
            "n": len(group),
            "finite_percent_n": len(finite),
            "median_percent_shift": float(np.median(finite)) if finite else math.nan,
            "median_abs_percent_shift": float(np.median(np.abs(finite))) if finite else math.nan,
            "median_pre_pr529": float(np.median([float(r["pre_pr529"]) for r in group])) if group else math.nan,
            "median_locked_pr529": float(np.median([float(r["locked_pr529"]) for r in group])) if group else math.nan,
        }
    return aggregate


def _ws2_shift_aggregate(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return _shift_aggregate(rows, ("cell", "contrast", "metric"))


def group_rows(rows: list[dict[str, Any]], keys: tuple[str, ...]) -> dict[tuple[Any, ...], list[dict[str, Any]]]:
    grouped: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for row in rows:
        grouped.setdefault(tuple(row[key] for key in keys), []).append(row)
    return grouped


def nutrient_ridge(locked_contrasts: list[dict[str, Any]]) -> dict[str, Any]:
    wanted = {"eff3nM": [], "eff1pM_nutrient_hetero60": []}
    for row in locked_contrasts:
        if row["control"] == "kill_null" and row["cell"] in wanted and row["valid_paired_horizon"]:
            wanted[row["cell"]].append(row)
    output = {}
    for cell, rows in wanted.items():
        output[cell] = {
            "n": len(rows),
            "median_tail_separation_dec": float(np.median([r["tail_separation_dec"] for r in rows])) if rows else math.nan,
            "median_treatment_lysis_count": float(np.median([r["treatment_lysis_count"] for r in rows])) if rows else math.nan,
        }
    paired = sorted(((a, b) for a in wanted["eff3nM"] for b in wanted["eff1pM_nutrient_hetero60"] if int(a["seed"]) == int(b["seed"])), key=lambda pair: int(pair[0]["seed"]))
    if len(paired) >= 2:
        diffs = [float(a["treatment_lysis_count"]) - float(b["treatment_lysis_count"]) for a, b in paired]
        try:
            p_value = float(wilcoxon(diffs, alternative="two-sided").pvalue)
        except ValueError:
            p_value = math.nan
        output["wilcoxon"] = {
            "n_paired_seeds": len(paired),
            "statistic_target": "eff3nM_minus_eff1pM_nutrient_hetero60 treatment lysis_count",
            "p_value": p_value,
            "passes_p_lt_0p01": bool(math.isfinite(p_value) and p_value < 0.01),
        }
    return output


def _archived_seed(row: dict[str, Any], arm_dir: Path) -> int | None:
    try:
        return int(float(row.get("seed", math.nan)))
    except (TypeError, ValueError):
        match = re.search(r"_s(\d+)$", arm_dir.name)
        if match is None:
            return None
        seed = int(match.group(1))
        row["seed"] = seed
        return seed


def _collect_archived_root(root: Path, physical: str, rows: dict[tuple[str, str, int], dict[str, Any]]) -> None:
    if not root.exists():
        return
    for arm_dir in sorted(root.iterdir()):
        if not arm_dir.is_dir() or arm_dir.name == "analysis":
            continue
        row, _ = prophage_analyze.analyze_arm(arm_dir, allow_extracted=True)
        toxin = str(row.get("toxin_arm", ""))
        seed = _archived_seed(row, arm_dir)
        if seed is None:
            continue
        row_physical = str(row.get("physical_regime") or physical)
        if toxin in {"null", "cole2", "cole2_kill_null"}:
            rows[(row_physical, toxin, seed)] = row


def archived_prophage_rows() -> dict[tuple[str, str, int], dict[str, Any]]:
    rows: dict[tuple[str, str, int], dict[str, Any]] = {}
    for root, physical in ((CANARY_SNAPSHOT, "vitro"), (VIVO_SNAPSHOT, "vivo")):
        _collect_archived_root(root, physical, rows)
    return rows


def locked_prophage_rows(path: Path) -> dict[tuple[str, str, int], dict[str, Any]]:
    rows = {}
    for row in read_rows(path):
        physical = str(row.get("physical_regime", ""))
        toxin = str(row.get("toxin_arm", ""))
        seed = int(float(row.get("seed", math.nan)))
        rows[(physical, toxin, seed)] = row
    return rows


def prophage_effects(rows: dict[tuple[str, str, int], dict[str, Any]]) -> dict[tuple[str, int], dict[str, Any]]:
    effects = {}
    for (physical, toxin, seed), treatment in rows.items():
        if toxin != "cole2":
            continue
        kill_null = rows.get((physical, "cole2_kill_null", seed))
        null = rows.get((physical, "null", seed))
        if kill_null is None or null is None:
            continue
        effects[(physical, seed)] = {
            "physical_regime": physical,
            "seed": seed,
            "hazard_effect_per_s": number(treatment.get("inducible_hazard_per_s")) - number(kill_null.get("inducible_hazard_per_s")),
            "induction_count_effect": number(treatment.get("prophage_inductions")) - number(kill_null.get("prophage_inductions")),
            "treatment_hazard_per_s": number(treatment.get("inducible_hazard_per_s")),
            "kill_null_hazard_per_s": number(kill_null.get("inducible_hazard_per_s")),
            "treatment_inductions": number(treatment.get("prophage_inductions")),
            "kill_null_inductions": number(kill_null.get("prophage_inductions")),
            "null_inductions": number(null.get("prophage_inductions")),
        }
    return effects


def _prophage_shift_rows(old_effects: dict[Any, Any], new_effects: dict[Any, Any]) -> list[dict[str, Any]]:
    rows = []
    for key, new in sorted(new_effects.items()):
        old = old_effects.get(key)
        if old is None:
            continue
        for metric in ("hazard_effect_per_s", "induction_count_effect"):
            shift = pct_shift(float(new[metric]), float(old[metric]))
            rows.append({
                "family": "prophage",
                "cell": new["physical_regime"],
                "contrast": "cole2_minus_cole2_kill_null",
                "seed": new["seed"],
                "metric": metric,
                "pre_pr529": old[metric],
                "locked_pr529": new[metric],
                "percent_shift": shift,
                "abs_percent_shift": abs(shift),
                "valid_percent": math.isfinite(shift),
                "new_treatment_hazard_per_s": new["treatment_hazard_per_s"],
                "new_treatment_inductions": new["treatment_inductions"],
                "old_treatment_hazard_per_s": old["treatment_hazard_per_s"],
                "old_treatment_inductions": old["treatment_inductions"],
            })
    return rows


def compare_prophage(locked_csv: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    old_effects = prophage_effects(archived_prophage_rows())
    new_effects = prophage_effects(locked_prophage_rows(locked_csv))
    rows = _prophage_shift_rows(old_effects, new_effects)
    aggregate = _shift_aggregate(rows, ("cell", "metric"))
    return rows, {"aggregate": aggregate, "archived_baseline_note": "pre-PR529 snapshots; verified zero src/ diff from PR526 SHA 13041bba through PR528 execution SHA 00463426"}


def _killing_p(finite_diffs: list[float]) -> float:
    if len(finite_diffs) < 3:
        return math.nan
    try:
        return float(wilcoxon(finite_diffs, alternative="greater").pvalue)
    except ValueError:
        return math.nan


def _adv026_producer_summary(
    treatment: str,
    treatment_rows: list[Any],
    control_rows: list[Any],
) -> dict[str, Any]:
    valid_pairs = [(t, c) for t, c in zip(treatment_rows, control_rows, strict=True) if t and c and finite_pair(t) and finite_pair(c)]
    diffs = [number(t.get("tail_median_log10_ratio")) - number(c.get("tail_median_log10_ratio")) for t, c in valid_pairs]
    finite_diffs = [d for d in diffs if math.isfinite(d)]
    killing_p = _killing_p(finite_diffs)
    receptor_key = "final_mean_receptor_cira" if treatment == "colIa_producer" else "final_mean_receptor_fepa"
    receptors = [number(t.get(receptor_key)) for t, _ in valid_pairs]
    lyses = [number(t.get("mortality_lysis")) for t, _ in valid_pairs]
    sos = [number(t.get("sos_inductions")) for t, _ in valid_pairs]
    bounded_finite = sum(1 for t, _ in valid_pairs if math.isfinite(number(t.get("late_bounded_kill_growth_score"))))
    return {
        "valid_pairs": len(valid_pairs),
        "median_tail_separation_dec": float(np.median(finite_diffs)) if finite_diffs else math.nan,
        "wilcoxon_greater_p": killing_p,
        "median_receptor_expression": float(np.median(receptors)) if receptors else math.nan,
        "min_receptor_expression": float(np.min(receptors)) if receptors else math.nan,
        "median_mortality_lysis": float(np.median(lyses)) if lyses else math.nan,
        "median_sos_inductions": float(np.median(sos)) if sos else math.nan,
        "bounded_estimator_finite_fraction": bounded_finite / len(valid_pairs) if valid_pairs else math.nan,
        "passes_receptor_min_2p7": bool(receptors and min(receptors) >= 2.7),
        "passes_lysis_10_to_30": bool(lyses and 10.0 <= float(np.median(lyses)) <= 30.0),
        "passes_killing_p_lt_0p05": bool(math.isfinite(killing_p) and killing_p < 0.05),
    }


def analyze_adv026(csv_path: Path) -> dict[str, Any]:
    rows = read_rows(csv_path)
    by_key = keyed_ws2(rows)
    cells = sorted({str(r["cell"]) for r in rows})
    output = {}
    for cell in cells:
        seeds = sorted({int(float(r["seed"])) for r in rows if str(r["cell"]) == cell})
        control_rows = [by_key.get((cell, "colIa_kill_null", seed)) for seed in seeds]
        cell_out: dict[str, Any] = {"n_seeds": len(seeds), "producers": {}}
        all_rows = [r for r in rows if str(r["cell"]) == cell]
        cell_out["dysbiosis_guard_halts"] = sum(1 for r in all_rows if str(r.get("termination_cause")) != "horizon_reached")
        for treatment in ("colIa_producer", "colB_producer"):
            treatment_rows = [by_key.get((cell, treatment, seed)) for seed in seeds]
            cell_out["producers"][treatment] = _adv026_producer_summary(treatment, treatment_rows, control_rows)
        output[cell] = cell_out
    return output


def write_csv_rows(rows: list[dict[str, Any]], path: Path) -> None:
    import io

    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    handle = io.StringIO()
    writer = csv.DictWriter(handle, keys, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, handle.getvalue(), allow_external=True)


def strict_json_payload(value: Any) -> Any:
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {str(key): strict_json_payload(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [strict_json_payload(item) for item in value]
    return value


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    all_rows: list[dict[str, Any]] = []
    summary: dict[str, Any] = {}
    if args.ws2a_locked_csv:
        rows, ws2_summary = compare_ws2(args.ws2a_locked_csv)
        all_rows.extend(rows)
        summary["workstream2a"] = ws2_summary
    if args.prophage_locked_csv:
        rows, prophage_summary = compare_prophage(args.prophage_locked_csv)
        all_rows.extend(rows)
        summary["prophage"] = prophage_summary
    if args.adv026_csv:
        summary["adv026"] = analyze_adv026(args.adv026_csv)
    write_csv_rows(all_rows, args.output_csv)
    write_text_file(args.output_json, json.dumps(strict_json_payload(summary), indent=1, sort_keys=True, allow_nan=False) + "\n", allow_external=True)
    print(json.dumps({"contrast_rows": len(all_rows), "output_json": str(args.output_json)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
