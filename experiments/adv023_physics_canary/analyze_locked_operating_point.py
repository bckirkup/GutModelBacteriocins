#!/usr/bin/env python3
"""Quantify the locked-yield operating-point shift from committed lightweight data."""
from __future__ import annotations

import csv
import json
import math
import statistics
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
YIELD_RATIO = 3.18 / 0.5


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def median(values: list[float]) -> float | None:
    finite = [value for value in values if math.isfinite(value)]
    return statistics.median(finite) if finite else None


def vivo_prophage_bridge() -> dict[str, Any]:
    locked_rows = read_csv(REPO / "experiments/adv023_adv026/PROPHAGE_LOCKED_BRIDGE.csv")
    pairs = []
    for locked in locked_rows:
        if locked["physical_regime"] != "vivo" or locked["toxin_arm"] != "cole2":
            continue
        seed = locked["seed"]
        pre_path = (
            REPO / "experiments/prophage_biocontainment/vivo_verification_snapshot"
            / f"murine_monoxenic_vivo_1pM_inducible_lysogen_cole2_s{seed}" / "summary.csv"
        )
        if not pre_path.exists():
            continue
        pre_final = read_csv(pre_path)[-1]
        pairs.append({
            "seed": int(seed),
            "pre_pr529": {
                "n_total": float(pre_final["n_total"]),
                "divisions": float(pre_final["divisions"]),
                "mortality_lysis": float(pre_final["mortality_lysis"]),
                "prophage_inductions": float(pre_final["prophage_inductions"]),
                "prophage_bacterium_seconds": float(pre_final["prophage_bacterium_seconds"]),
                "inducible_rate_per_bacterium_day": float(pre_final["prophage_rate_inducible_per_bacterium_day"]),
            },
            "locked_pr529": {
                "n_total": float(locked["n_total"]),
                "divisions": float(locked["divisions"]),
                "mortality_lysis": float(locked["mortality_lysis"]),
                "prophage_inductions": float(locked["prophage_inductions"]),
                "prophage_bacterium_seconds": float(locked["prophage_bacterium_seconds"]),
                "inducible_rate_per_bacterium_day": float(locked["prophage_rate_inducible_per_bacterium_day"]),
            },
        })
    keys = ["n_total", "divisions", "mortality_lysis", "prophage_inductions",
            "prophage_bacterium_seconds", "inducible_rate_per_bacterium_day"]
    medians = {
        key: {
            "pre_pr529": median([pair["pre_pr529"][key] for pair in pairs]),
            "locked_pr529": median([pair["locked_pr529"][key] for pair in pairs]),
            "paired_pre_over_locked_ratio": median([
                pair["pre_pr529"][key] / pair["locked_pr529"][key]
                for pair in pairs if not math.isclose(pair["locked_pr529"][key], 0.0, rel_tol=0.0, abs_tol=1e-300)
            ]),
        }
        for key in keys
    }
    return {
        "comparison": "same murine_monoxenic vivo 1pM inducible_lysogen cole2 seed set, 10-day horizon",
        "n_paired_seeds": len(pairs),
        "pairs": pairs,
        "medians": medians,
    }


def doubling_hours(mu_per_s: float | None) -> float | None:
    if mu_per_s is None or mu_per_s <= 0.0:
        return None
    return math.log(2.0) / mu_per_s / 3600.0


WS2A_METRIC_KEYS = (
    "final_total_agents", "divisions", "final_mean_carbon",
    "mean_mu_type1_timeavg", "mortality_lysis", "sos_inductions",
)


def _ws2a_selected_metrics(rows: list[dict[str, Any]], cell: str, treatment: str) -> dict[str, Any] | None:
    selected = [
        row for row in rows
        if row["cell"] == cell and row["treatment"] == treatment and row.get("status") == "complete"
    ]
    if not selected:
        return None
    metrics = {}
    for key in WS2A_METRIC_KEYS:
        metrics[key] = median([
            float(row[key]) for row in selected
            if row.get(key) not in (None, "", "nan")
        ])
    metrics["type1_doubling_time_h"] = doubling_hours(metrics["mean_mu_type1_timeavg"])
    return {"n": len(selected), "median": metrics}


def _ws2a_ratios(grouped: dict[str, Any]) -> dict[str, Any]:
    ratios = {}
    for key in WS2A_METRIC_KEYS:
        old = grouped["pre_pr529"]["median"][key]
        new = grouped["locked_pr529"]["median"][key]
        ratios[f"pre_over_locked_{key}"] = old / new if new not in (None, 0.0) else None
    return ratios


def ws2a_bridge() -> dict[str, Any]:
    pre_rows = read_csv(REPO / "experiments/spec14_sec8/WORKSTREAM2A_CONFIRMATION_PER_ARM.csv")
    locked_rows = read_csv(REPO / "experiments/adv023_adv026/WS2A24_LOCKED_BRIDGE.csv")
    out = {}
    for cell in ("eff1pM", "eff1pM_nutrient_hetero60", "eff3nM", "eff44p3nM"):
        treatment_rows = {}
        for treatment in ("producer", "kill_null", "null"):
            grouped = {}
            for label, rows in (("pre_pr529", pre_rows), ("locked_pr529", locked_rows)):
                selected = _ws2a_selected_metrics(rows, cell, treatment)
                if selected is None:
                    continue
                grouped[label] = selected
            if set(grouped) == {"pre_pr529", "locked_pr529"}:
                grouped["ratios"] = _ws2a_ratios(grouped)
            treatment_rows[treatment] = grouped
        out[cell] = treatment_rows
    return {
        "comparison": "matched 24 h vitro_chemostat WS2A rows; pre/locked seed windows differ, so these are distribution medians rather than paired-seed contrasts",
        "cells": out,
    }


def main() -> None:
    result = {
        "yield_change": {
            "legacy_inherited_yield_carbon": 0.5,
            "locked_yield_carbon": 3.18,
            "locked_over_legacy_ratio": YIELD_RATIO,
            "units": "mol hexose-equivalent substrate per kg wet cell mass",
        },
        "vivo_prophage": vivo_prophage_bridge(),
        "workstream2a": ws2a_bridge(),
        "operating_point_reanchor_proposal": {
            "vivo_transfer_coeff_unadjusted_m_s": 1.3445e-7,
            "vivo_transfer_coeff_reanchored_m_s": 1.3445e-7 * YIELD_RATIO,
            "vitro_carbon_feed_unadjusted_mol_m3": 1.0e-2,
            "vitro_carbon_feed_reanchored_mol_m3": 1.0e-2 * YIELD_RATIO,
            "ws2a_carbon_feed_unadjusted_mol_m3": 5.0e-3,
            "ws2a_carbon_feed_reanchored_mol_m3": 5.0e-3 * YIELD_RATIO,
        },
    }
    output = ROOT / "LOCKED_OPERATING_POINT_DIAGNOSIS.json"
    output.write_text(json.dumps(result, indent=1, sort_keys=True) + "\n")
    print(output)


if __name__ == "__main__":
    main()
