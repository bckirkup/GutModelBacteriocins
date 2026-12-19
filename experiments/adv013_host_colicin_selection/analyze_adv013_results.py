#!/usr/bin/env python3
"""Analyze ADV-013 Layer-1 host-colicin chemostat outputs."""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

BIO_DT_S = 60.0
H24_S = 86400.0
H72_S = 259200.0
EPS = 1e-12
BOOTSTRAP_REPLICATES = 2000
COL01_METRICS = ("producer_fraction_end", "delta_log10_ps_end")
SHORT_METRICS = ("producer_fraction_24h", "delta_log10_ps_24h")


def scalar(dataset: Any) -> float:
    value = dataset[()]
    if isinstance(value, np.ndarray):
        return float(value.flat[0])
    return float(value)


def step_number(name: str) -> int:
    return int(name.rsplit("_", 1)[1])


def nearest_summary_step(h5: h5py.File, time_s: float) -> str:
    best_name = ""
    best_error = float("inf")
    for name in h5["summary"]:
        error = abs(scalar(h5[f"summary/{name}/time"]) - time_s)
        if error < best_error:
            best_name = name
            best_error = error
    if best_error > 1.0:
        raise ValueError(f"no summary census within 1 s of {time_s}; nearest error {best_error}")
    return best_name


def nearest_agent_step(h5: h5py.File, time_s: float, *, tolerance_s: float = 61.0) -> str | None:
    best_name = ""
    best_error = float("inf")
    for name in h5["agents"]:
        step = step_number(name)
        error = abs(step * BIO_DT_S - time_s)
        if error < best_error:
            best_name = name
            best_error = error
    if best_error > tolerance_s:
        return None
    return best_name


def type_counts(h5: h5py.File, agent_step: str) -> tuple[int, int]:
    types = h5[f"agents/{agent_step}/type"][:]
    return int(np.sum(types == 1)), int(np.sum(types == 2))


def cumulative(h5: h5py.File, summary_step: str, key: str) -> float:
    return scalar(h5[f"summary/{summary_step}/events/{key}"])


def termination(h5: h5py.File) -> dict[str, Any]:
    prov = h5["run_provenance"]
    def text(name: str) -> str:
        if name not in prov:
            return ""
        raw = prov[name][()]
        return raw.decode("utf-8") if isinstance(raw, bytes) else str(raw)
    return {
        "termination_cause": text("termination_cause"),
        "termination_detail": text("termination_detail"),
        "termination_time_s": scalar(prov["termination_time"]) if "termination_time" in prov else math.nan,
        "git_sha": text("git_sha"),
    }


def ratio_log10(p_count: int, s_count: int) -> float:
    if p_count <= 0 or s_count <= 0:
        return math.nan
    return math.log10(p_count / s_count)


def _census_counts(h5, step):
    if step is None:
        return False, -1, -1
    p_count, s_count = type_counts(h5, step)
    return True, p_count, s_count


def _relative_fitness_24h(p0, s0, p24, s24):
    ln_p = math.log(p24 / p0) if p0 > 0 and p24 > 0 else math.nan
    ln_s = math.log(s24 / s0) if s0 > 0 and s24 > 0 else math.nan
    if math.isfinite(ln_p) and math.isfinite(ln_s) and abs(ln_s) > EPS:
        return ln_p / ln_s
    return math.nan


def _delta_log10(later, baseline):
    if math.isfinite(later) and math.isfinite(baseline):
        return later - baseline
    return math.nan


def _producer_fraction(p_count, s_count, present):
    if not present:
        return math.nan
    return p_count / max(1, p_count + s_count)


def _census_row(cell, p0, s0, has_24h, p24, s24, has_end, pend, send):
    initial_total = p0 + s0
    pulsed = int(cell["invader_pulse_count"]) > 0
    n_inv0 = p0
    n_res0 = s0
    n_eq = s0 if pulsed else initial_total
    f0 = n_inv0 / max(1, n_inv0 + n_res0)
    logratio0 = ratio_log10(p0, s0)
    logratio24 = ratio_log10(p24, s24)
    logratio_end = ratio_log10(pend, send)
    relfit = _relative_fitness_24h(p0, s0, p24, s24)
    return {
        "index": int(cell["index"]), "tag": cell["tag"], "block": cell["block"],
        "frequency_label": cell["frequency_label"], "corrinoid": cell["corrinoid"],
        "seed": int(cell["seed"]), "arm": cell["arm"],
        "dilution_per_h": float(cell["dilution_per_h"]),
        "n_inv_0": n_inv0, "n_res_0": n_res0, "n_eq": n_eq, "f0": f0,
        "p0": p0, "s0": s0, "p24": p24 if has_24h else "", "s24": s24 if has_24h else "",
        "p_end": pend if has_end else "", "s_end": send if has_end else "",
        "has_24h_census": int(has_24h), "has_end_census": int(has_end),
        "producer_fraction_24h": _producer_fraction(p24, s24, has_24h),
        "producer_fraction_end": _producer_fraction(pend, send, has_end),
        "delta_log10_ps_24h": _delta_log10(logratio24, logratio0),
        "delta_log10_ps_end": _delta_log10(logratio_end, logratio0),
        "relative_fitness_24h": relfit,
        "extinct_24h": int(p24 == 0) if has_24h else "", "extinct_end": int(pend == 0) if has_end else "",
        "established_gt_f0_end": int((pend / max(1, pend + send)) > f0) if has_end else "",
        "established_gt_half_end": int((pend / max(1, pend + send)) > 0.5) if has_end else "",
        "relative_fitness_censored": int(not math.isfinite(relfit)),
    }


def read_cell(h5_path: Path, cell: dict[str, Any]) -> dict[str, Any]:
    invasion_s = float(cell["invasion_time_s"])
    horizon_s = float(cell["post_invasion_horizon_s"])
    with h5py.File(h5_path, "r") as h5:
        initial_agent_step = nearest_agent_step(h5, invasion_s)
        t24_agent_step = nearest_agent_step(h5, invasion_s + H24_S)
        end_agent_step = nearest_agent_step(h5, invasion_s + horizon_s)
        summary_steps = sorted(h5["summary"], key=step_number)
        if not summary_steps:
            raise ValueError(f"{h5_path}: no summary census")
        final_summary_step = summary_steps[-1]
        if initial_agent_step is None:
            raise ValueError(f"{h5_path}: missing initial agent census")
        p0, s0 = type_counts(h5, initial_agent_step)
        has_24h, p24, s24 = _census_counts(h5, t24_agent_step)
        has_end, pend, send = _census_counts(h5, end_agent_step)
        row = _census_row(cell, p0, s0, has_24h, p24, s24, has_end, pend, send)
        row.update({
            "toxin_kill_deaths": cumulative(h5, final_summary_step, "cumulative_mortality_colicin"),
            "sos_lysis_deaths": cumulative(h5, final_summary_step, "cumulative_mortality_lysis"),
            "cumulative_divisions": cumulative(h5, final_summary_step, "cumulative_divisions"),
            "cumulative_outflow_dilution": cumulative(h5, final_summary_step, "cumulative_outflow_dilution"),
            **termination(h5),
        })
    return row


def load_rows(results_dir: Path, manifest_path: Path) -> list[dict[str, Any]]:
    manifest = json.loads(validate_input_path(manifest_path).read_text(encoding="utf-8"))
    rows = []
    missing = []
    for cell in manifest["cells"]:
        candidates = [results_dir / f"{cell['index']}.h5", results_dir / f"{cell['tag']}.h5"]
        path = next((candidate for candidate in candidates if candidate.is_file()), None)
        if path is None:
            missing.append(cell["tag"])
            continue
        rows.append(read_cell(path, cell))
    if missing:
        raise ValueError(f"missing {len(missing)} outputs; first: {missing[:5]}")
    return rows


def paired_values(rows: list[dict[str, Any]], filters: dict[str, Any], arm: str, metric: str) -> dict[int, float]:
    result = {}
    for row in rows:
        if row["arm"] != arm or not math.isfinite(float(row.get(metric, math.nan))):
            continue
        if all(row.get(key) == value for key, value in filters.items()):
            result[int(row["seed"])] = float(row[metric])
    return result


def bootstrap_mean_ci(differences: np.ndarray, seed: int = 20261213) -> tuple[float, float]:
    if differences.size == 0:
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    means = np.empty(BOOTSTRAP_REPLICATES)
    for i in range(BOOTSTRAP_REPLICATES):
        means[i] = float(np.mean(rng.choice(differences, size=differences.size, replace=True)))
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def paired_stat(rows: list[dict[str, Any]], filters: dict[str, Any], numerator_arm: str, denominator_arm: str, metric: str) -> dict[str, Any]:
    a = paired_values(rows, filters, numerator_arm, metric)
    b = paired_values(rows, filters, denominator_arm, metric)
    seeds = sorted(set(a) & set(b))
    differences = np.array([a[seed] - b[seed] for seed in seeds], dtype=float)
    nonzero = differences[np.abs(differences) > 0.0]
    if nonzero.size >= 2:
        test = stats.wilcoxon(nonzero, zero_method="wilcox", alternative="two-sided", method="exact")
        p_value = float(test.pvalue)
        statistic = float(test.statistic)
    else:
        p_value = math.nan
        statistic = math.nan
    ci_low, ci_high = bootstrap_mean_ci(differences) if differences.size else (math.nan, math.nan)
    return {
        "contrast": f"{numerator_arm}-{denominator_arm}", "metric": metric, **filters,
        "n_pairs": len(seeds), "n_nonzero": int(nonzero.size), "mean_difference": float(np.mean(differences)) if differences.size else math.nan,
        "median_difference": float(np.median(differences)) if differences.size else math.nan,
        "bootstrap95_mean": [ci_low, ci_high], "wilcoxon_statistic": statistic, "wilcoxon_p_exact": p_value,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"no rows for {path}")
    fieldnames = sorted({key for row in rows for key in row})
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def contrasts_for(rows: list[dict[str, Any]], block: str) -> list[dict[str, Any]]:
    output = []
    group_keys = ["frequency_label", "corrinoid"] if block != "tr12_turnover" else ["frequency_label", "corrinoid", "dilution_per_h"]
    groups = sorted({tuple(row[key] for key in group_keys) for row in rows if row["block"] == block})
    for values in groups:
        filters = dict(zip(group_keys, values, strict=True))
        metrics = COL01_METRICS if block == "col01" else SHORT_METRICS
        for metric in metrics:
            for a, b in (("cole2_producer", "cole2_kill_null"), ("cole2_kill_null", "shared_null"), ("cole2_producer", "shared_null")):
                stat = paired_stat(rows, filters, a, b, metric)
                if stat["n_pairs"]:
                    stat["block"] = block
                    output.append(stat)
    return output


def tr12_spearman(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    output = []
    for corrinoid in sorted({row["corrinoid"] for row in rows if row["block"] == "tr12_turnover"}):
        points = []
        for dilution in sorted({float(row["dilution_per_h"]) for row in rows if row["block"] == "tr12_turnover"}):
            stat = paired_stat(rows, {"corrinoid": corrinoid, "dilution_per_h": dilution}, "cole2_producer", "shared_null", "delta_log10_ps_24h")
            if stat["n_pairs"]:
                points.append((dilution, stat["mean_difference"]))
        if len(points) >= 3:
            x, y = zip(*points, strict=True)
            rho, p_value = stats.spearmanr(x, y)
            output.append({"corrinoid": corrinoid, "n_dilution_points": len(points), "dilution_per_h": list(x), "mean_net_selection": list(y), "spearman_rho": float(rho), "spearman_p": float(p_value)})
    return output



def finite(row: dict[str, Any], key: str) -> bool:
    try:
        return math.isfinite(float(row.get(key, math.nan)))
    except (TypeError, ValueError):
        return False


def mean_finite(rows: list[dict[str, Any]], key: str) -> float:
    values = [float(row[key]) for row in rows if finite(row, key)]
    return float(np.mean(values)) if values else math.nan


def rate(rows: list[dict[str, Any]], key: str) -> float:
    values = [float(row[key]) for row in rows if row.get(key) not in ("", None)]
    return float(np.mean(values)) if values else math.nan


def group_summary(rows: list[dict[str, Any]], block: str, keys: list[str], metrics: list[str]) -> list[dict[str, Any]]:
    groups: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for row in rows:
        if row["block"] != block:
            continue
        groups.setdefault(tuple(row[key] for key in keys), []).append(row)
    output = []
    for values, group_rows in sorted(groups.items()):
        item: dict[str, Any] = dict(zip(keys, values, strict=True))
        item["n_rows"] = len(group_rows)
        item["n_24h_census"] = sum(int(row.get("has_24h_census", 0)) for row in group_rows)
        item["n_end_census"] = sum(int(row.get("has_end_census", 0)) for row in group_rows)
        for metric in metrics:
            item[f"mean_{metric}"] = mean_finite(group_rows, metric)
            item[f"median_{metric}"] = float(np.median([float(row[metric]) for row in group_rows if finite(row, metric)])) if any(finite(row, metric) for row in group_rows) else math.nan
        item["mean_toxin_kill_deaths"] = mean_finite(group_rows, "toxin_kill_deaths")
        item["mean_sos_lysis_deaths"] = mean_finite(group_rows, "sos_lysis_deaths")
        output.append(item)
    return output


def block_summaries(rows: list[dict[str, Any]]) -> dict[str, Any]:
    col01 = group_summary(
        rows, "col01", ["frequency_label", "corrinoid", "arm"],
        ["producer_fraction_24h", "producer_fraction_end", "delta_log10_ps_24h", "delta_log10_ps_end"],
    )
    for item in col01:
        subset = [row for row in rows if row["block"] == "col01" and row["frequency_label"] == item["frequency_label"] and row["corrinoid"] == item["corrinoid"] and row["arm"] == item["arm"]]
        item["establishment_rate_gt_f0_end"] = rate(subset, "established_gt_f0_end")
        item["establishment_rate_gt_half_end"] = rate(subset, "established_gt_half_end")
        item["extinction_rate_end"] = rate(subset, "extinct_end")
    col04 = group_summary(
        rows, "col04", ["frequency_label", "corrinoid", "arm"],
        ["producer_fraction_24h", "delta_log10_ps_24h", "relative_fitness_24h"],
    )
    for item in col04:
        subset = [row for row in rows if row["block"] == "col04" and row["frequency_label"] == item["frequency_label"] and row["corrinoid"] == item["corrinoid"] and row["arm"] == item["arm"]]
        item["n_finite_relative_fitness"] = sum(1 for row in subset if finite(row, "relative_fitness_24h"))
        item["n_censored_relative_fitness"] = sum(1 for row in subset if not finite(row, "relative_fitness_24h"))
        item["extinction_rate_24h"] = rate(subset, "extinct_24h")
    tr12 = group_summary(
        rows, "tr12_turnover", ["dilution_per_h", "corrinoid", "arm"],
        ["producer_fraction_24h", "delta_log10_ps_24h", "relative_fitness_24h"],
    )
    for item in tr12:
        subset = [row for row in rows if row["block"] == "tr12_turnover" and row["dilution_per_h"] == item["dilution_per_h"] and row["corrinoid"] == item["corrinoid"] and row["arm"] == item["arm"]]
        item["termination_causes"] = sorted({row["termination_cause"] for row in subset})
        item["guard_halt_count"] = sum(1 for row in subset if row["termination_cause"] == "dysbiosis_guard")
    return {
        "schema": "adv013_block_summaries.v1",
        "col01": col01,
        "col04": col04,
        "col04_ghazaryan_reference": {
            "study": "Ghazaryan et al. 2019",
            "relative_fitness_w": 1.94,
            "uncertainty": 0.38,
            "reported_frequency_threshold": "0.5%-2% producer initial frequency",
        },
        "tr12_turnover": tr12,
        "private_carbon_rescue": "Out-of-Scope (Single-Carbon Engine Limit)",
    }

def analyze(rows: list[dict[str, Any]], out_dir: Path) -> dict[str, Any]:
    rows = sorted(rows, key=lambda row: int(row["index"]))
    col01 = [row for row in rows if row["block"] == "col01"]
    col04 = [row for row in rows if row["block"] == "col04"]
    for source in col01:
        reused_spec = {
            "rare_lt1pct": ("freq0p5pct", "col01_rare_lt1pct_24h_dedup"),
            "balanced_50pct": ("freq50pct", "col01_balanced_50pct_24h_dedup"),
        }.get(source["frequency_label"])
        if reused_spec is not None:
            reused = dict(source)
            reused["block"] = "col04"
            reused["frequency_label"], reused["source_block"] = reused_spec
            col04.append(reused)
            rows.append(reused)
    col04 = sorted(col04, key=lambda row: (row["frequency_label"], row["corrinoid"], row["arm"], row["seed"]))
    tr12 = [row for row in rows if row["block"] == "tr12_turnover"]
    write_csv(out_dir / "col01_per_arm_summary.csv", col01)
    write_csv(out_dir / "col04_freq_per_arm_summary.csv", col04)
    write_csv(out_dir / "tr12_turnover_per_arm_summary.csv", tr12)
    stats_data = {
        "schema": "adv013_host_colicin_stats.v1",
        "bootstrap_replicates": BOOTSTRAP_REPLICATES,
        "col01": contrasts_for(rows, "col01"),
        "col04": contrasts_for(rows, "col04"),
        "tr12_turnover": contrasts_for(rows, "tr12_turnover"),
        "tr12_turnover_spearman": tr12_spearman(rows),
        "tr12_verdict_label": "TR-12 Layer-1 Well-Mixed Turnover Analog (Whole-Gut Layer-3 Blocked on Live-Patch Serialization)",
    }
    write_text_file(out_dir / "adv013_paired_stats.json", json.dumps(stats_data, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(out_dir / "adv013_block_summaries.json", json.dumps(block_summaries(rows), indent=1, sort_keys=True) + "\n", allow_external=True)
    return stats_data


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=ROOT / "out/results_h5")
    parser.add_argument("--manifest", type=Path, default=ROOT / "out/generated/manifest.compact.json")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    args = parser.parse_args(argv)
    rows = load_rows(args.results_dir, args.manifest)
    analyze(rows, args.output_dir)
    print(json.dumps({"rows": len(rows), "output_dir": str(args.output_dir)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
