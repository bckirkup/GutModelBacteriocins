#!/usr/bin/env python3
"""Analyze ADV-014 longitudinal Layer-3 lineage exports without scope pooling."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))

from gut_ibm_tools.forward_ops.detection import (
    DEFAULT_RNG_SEED,
    observe_amplicon_sequencing,
    score_detection_by_scope,
)
from gut_ibm_tools.forward_ops.hierarchy import (
    HierarchicalObservation,
    HierarchySpec,
    export_hierarchical_samples,
    split_hierarchical_scoring,
)
from gut_ibm_tools.forward_ops.units import (
    AssayUnit,
    SampleMatrix,
    TargetScope,
)
from gut_ibm_tools.path_utils import (
    PathValidationError,
    validate_input_path,
    validate_input_path_within,
    validate_path_syntax,
    write_text_file,
)

GENOTYPES = (1, 2, 3, 4)
REGION_NAMES = ("cecum", "transverse", "descending")
STOOL_PROXY_REGION = "descending"
STOOL_PROXY_MATRIX = "descending-lumen stool proxy"
N_READS = 100_000
LOD_FRACTION = 0.01
ADF_CRITICAL_5PCT = -2.86
LONG07_BURNIN_DAYS = 30
EXPECTED_CLEAN_BASE_SHA = "6e070bdcbab312be8aba1cbcc6db18002f8c0964"
SCORE_CSV = ROOT / "LONGITUDINAL_LAYER3_SCORES.csv"
SCORE_JSON = ROOT / "LONGITUDINAL_LAYER3_SCORES.json"
READOUT_MD = ROOT / "LONGITUDINAL_LAYER3_READOUT.md"


def json_safe(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return [json_safe(item) for item in value.tolist()]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(
        path,
        json.dumps(json_safe(payload), indent=1, sort_keys=True) + "\n",
        allow_external=True,
    )


def validate_input_directory(path: Path) -> Path:
    candidate = validate_path_syntax(path)
    if not candidate.exists():
        raise PathValidationError(f"input directory not found: {candidate}")
    if not candidate.is_dir():
        raise PathValidationError(f"input path is not a directory: {candidate}")
    return candidate.resolve()


def load_daily_records(ensemble_dir: Path) -> dict[int, list[dict[str, Any]]]:
    records: dict[int, list[dict[str, Any]]] = {}
    for seed_dir in sorted(ensemble_dir.glob("seed*")):
        jsonl = seed_dir / "daily_lineages.jsonl"
        if not jsonl.is_file():
            continue
        seed = int(seed_dir.name.removeprefix("seed"))
        rows = [json.loads(line) for line in jsonl.read_text(encoding="utf-8").splitlines() if line.strip()]
        rows.sort(key=lambda row: int(row["day"]))
        if not rows:
            raise ValueError(f"{jsonl} contains no daily rows")
        records[seed] = rows
    if not records:
        raise ValueError(f"no seed daily_lineages.jsonl files found below {ensemble_dir}")
    return records


def filter_records_to_manifest(
    records: dict[int, list[dict[str, Any]]],
    manifest: dict[str, Any],
) -> dict[int, list[dict[str, Any]]]:
    manifest_seeds = manifest.get("seeds")
    if not manifest_seeds:
        return records
    seeds = [int(seed) for seed in manifest_seeds]
    missing = [seed for seed in seeds if seed not in records]
    if missing:
        raise ValueError(f"manifest seeds lack daily lineage rows: {missing}")
    return {seed: records[seed] for seed in seeds}


def aggregate_genotype_counts(row: dict[str, Any], region: str) -> np.ndarray:
    counts = np.zeros(len(GENOTYPES), dtype=np.float64)
    index = {genotype: i for i, genotype in enumerate(GENOTYPES)}
    for entry in row["regions"][region]["lineages"]:
        genotype = int(entry["genotype"])
        if genotype not in index:
            raise ValueError(f"unexpected genotype {genotype}; fixed axis is {GENOTYPES}")
        counts[index[genotype]] += float(entry["count"])
    return counts


def count_tensor(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    day: int,
    regions: tuple[str, ...],
) -> np.ndarray:
    tensor = np.zeros((1, len(seeds), len(regions), len(GENOTYPES)), dtype=np.float64)
    for mouse, seed in enumerate(seeds):
        rows = records[seed]
        if day < 1 or day > len(rows):
            raise ValueError(f"day {day} outside horizon for seed {seed}")
        row = rows[day - 1]
        if int(row["day"]) != day:
            raise ValueError(f"seed {seed} daily rows are not contiguous at day {day}")
        for replicate, region in enumerate(regions):
            tensor[0, mouse, replicate] = aggregate_genotype_counts(row, region)
    return tensor


def hierarchy_spec(n_seeds: int, regions: tuple[str, ...], scope: TargetScope) -> HierarchySpec:
    if scope == TargetScope.STRAIN_WITHIN_E_COLI:
        unit = AssayUnit.STRAIN_FRACTION
    elif scope == TargetScope.MULTI_SPECIES_GUT:
        unit = AssayUnit.RELATIVE_ABUNDANCE_PERCENT
    else:
        raise ValueError(f"unsupported scoring scope {scope}")
    return HierarchySpec(
        n_cages=1,
        mice_per_cage=n_seeds,
        replicates_per_mouse=len(regions),
        matrix=SampleMatrix.LUMEN,
        sample_kind="regional_lumen_stock" if len(regions) > 1 else "descending_lumen_stool_proxy",
        unit=unit,
        target_scope=scope,
    )


def observations_for_day(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    day: int,
    regions: tuple[str, ...],
    scope: TargetScope,
) -> tuple[list[HierarchicalObservation], dict[str, Any], dict[tuple[int, int], dict[str, Any]]]:
    spec = hierarchy_spec(len(seeds), regions, scope)
    samples = export_hierarchical_samples(
        count_tensor(records, seeds, day, regions),
        spec,
    )
    observations: list[HierarchicalObservation] = []
    keyed: dict[tuple[int, int], dict[str, Any]] = {}
    leaf_scores = []
    for sample in samples:
        seed = seeds[sample.mouse_id]
        rng = np.random.default_rng((
            DEFAULT_RNG_SEED,
            seed,
            day,
            sample.replicate_id,
            1 if scope == TargetScope.MULTI_SPECIES_GUT else 0,
        ))
        outcome = observe_amplicon_sequencing(
            sample.true_counts,
            n_reads=N_READS,
            lod_fraction=LOD_FRACTION,
            rng=rng,
        )
        score = score_detection_by_scope(
            outcome,
            target_scope=scope,
            focal_indices=tuple(range(len(GENOTYPES))),
        )
        leaf_scores.append(score)
        observations.append(HierarchicalObservation(sample=sample, outcome=outcome))
        keyed[(seed, sample.replicate_id)] = {
            "sample": sample,
            "outcome": outcome,
            "score": score,
        }
    split = split_hierarchical_scoring(
        observations,
        focal_indices=tuple(range(len(GENOTYPES))),
    )
    return observations, {"split": split, "leaf_scores": leaf_scores}, keyed


def mean_ci(
    values: list[float] | np.ndarray,
    *,
    lower_bound: float | None = None,
    upper_bound: float | None = None,
) -> dict[str, float | int | None]:
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return {"n": 0, "mean": None, "ci95_lo": None, "ci95_hi": None, "sd": None}
    mean = float(np.mean(arr))
    if arr.size < 2:
        lo = hi = mean
        sd = 0.0
    else:
        sd = float(np.std(arr, ddof=1))
        half = float(stats.t.ppf(0.975, arr.size - 1) * sd / math.sqrt(arr.size))
        lo = mean - half
        hi = mean + half
    if lower_bound is not None:
        lo = max(float(lower_bound), lo)
    if upper_bound is not None:
        hi = min(float(upper_bound), hi)
    return {
        "n": int(arr.size),
        "mean": mean,
        "ci95_lo": lo,
        "ci95_hi": hi,
        "sd": sd,
    }


def ci_includes(summary: dict[str, Any], target: float) -> bool | None:
    if summary["mean"] is None:
        return None
    return bool(summary["ci95_lo"] <= target <= summary["ci95_hi"])


def ci_overlaps_range(summary: dict[str, Any], lo: float, hi: float) -> bool | None:
    if summary["mean"] is None:
        return None
    return bool(summary["ci95_hi"] >= lo and summary["ci95_lo"] <= hi)


def fmt(value: Any, digits: int = 4) -> str:
    if value is None:
        return "NA"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(number):
        return "NA"
    return f"{number:.{digits}g}"


def compare_label(included: bool | None) -> str:
    if included is None:
        return "not_identifiable"
    return "consistent_ci_overlap" if included else "inconsistent"


def max_abs_pairwise_regional_difference(true_stack: np.ndarray) -> float:
    arr = np.asarray(true_stack, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] < 1:
        raise ValueError("regional true fractions must be a two-dimensional array")
    return float(np.max(np.ptp(arr, axis=0)))


def long01_score(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    horizon_days: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    regions = REGION_NAMES
    _obs, operator, keyed = observations_for_day(
        records,
        seeds,
        horizon_days,
        regions,
        TargetScope.STRAIN_WITHIN_E_COLI,
    )
    distal_idx = regions.index(STOOL_PROXY_REGION)
    n_detected = []
    structured_flags = []
    per_host = []
    max_true_regional_difference = 0.0
    min_distal_true_fraction = math.inf
    for seed in seeds:
        distal = keyed[(seed, distal_idx)]
        detected_distal = np.asarray(distal["outcome"].detected_mask, dtype=bool)
        n = int(np.sum(detected_distal))
        n_detected.append(float(n))
        regional_masks = []
        regional_shares = []
        regional_true = []
        for replicate in range(len(regions)):
            item = keyed[(seed, replicate)]
            regional_masks.append(np.asarray(item["outcome"].detected_mask, dtype=bool))
            regional_shares.append(np.asarray(item["outcome"].observed_values, dtype=float).tolist())
            regional_true.append(np.asarray(item["sample"].true_fractions, dtype=float))
        true_stack = np.vstack(regional_true)
        max_true_regional_difference = max(
            max_true_regional_difference,
            max_abs_pairwise_regional_difference(true_stack),
        )
        min_distal_true_fraction = min(
            min_distal_true_fraction,
            float(np.min(true_stack[distal_idx])),
        )
        detection_differs = bool(
            np.any(np.vstack(regional_masks) != np.vstack(regional_masks)[0:1, :])
        ) if len(regions) > 1 else False
        structured = bool(n >= 2 and detection_differs)
        if n >= 2:
            structured_flags.append(float(structured))
        per_host.append(
            {
                "seed": seed,
                "n_detected_distal_genotypes": n,
                "multi_genotype": n >= 2,
                "regionally_structured": structured,
                "detection_differs_across_regions": detection_differs,
                "regional_observed_fractions": regional_shares,
            }
        )
    genotype_summary = mean_ci(n_detected)
    structure_fraction = float(np.mean(structured_flags)) if structured_flags else None
    mean_includes = ci_includes(genotype_summary, 3.5)
    structure_pass = structure_fraction is not None and structure_fraction > 0.5
    numeric = "consistent" if mean_includes and structure_pass else "inconsistent"
    if mean_includes is None or structure_fraction is None:
        numeric = "not_identifiable"
    result = {
        "target_id": "LONG-01",
        "verdict": "partial",
        "numeric_comparison": numeric,
        "target": "3.5 genotypes/host; more than 0.50 of multi-genotype hosts regionally structured",
        "measured_mean_genotypes_per_host": genotype_summary,
        "measured_regional_structure_fraction_multi_genotype_hosts": structure_fraction,
        "max_abs_true_regional_fraction_difference": max_true_regional_difference,
        "min_distal_true_fraction_across_hosts_genotypes": min_distal_true_fraction,
        "n_multi_genotype_hosts": len(structured_flags),
        "scope": TargetScope.STRAIN_WITHIN_E_COLI.value,
        "matrix": f"{STOOL_PROXY_MATRIX} plus three regional lumen stocks",
        "limitations": [
            "No lineage-resolved stool compartment exists in format-version-3 Layer-3 checkpoints.",
            "Regional structure is an operator detection-pattern difference at 1 percent LOD, not a direct mucosal-biopsy measurement.",
            "The inoculum is a fixed four-genotype neutral panel; without immigration or mutation, LONG-01 measures loss/retention within that panel rather than an acquisition-loss equilibrium.",
        ],
        "per_host": per_host,
    }
    return result, operator


def endpoint_detection_sets(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    day: int,
) -> tuple[dict[int, set[int]], dict[str, Any]]:
    _obs, operator, keyed = observations_for_day(
        records,
        seeds,
        day,
        (STOOL_PROXY_REGION,),
        TargetScope.MULTI_SPECIES_GUT,
    )
    detected = {}
    for seed in seeds:
        mask = np.asarray(keyed[(seed, 0)]["outcome"].detected_mask, dtype=bool)
        detected[seed] = {GENOTYPES[i] for i in range(len(GENOTYPES)) if mask[i]}
    return detected, operator


def persistence_scores(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    baseline, baseline_op = endpoint_detection_sets(records, seeds, 1)
    day180, day180_op = endpoint_detection_sets(records, seeds, 180)
    day365, day365_op = endpoint_detection_sets(records, seeds, 365)
    retention_6mo = []
    replacement_6mo = []
    retention_1yr = []
    per_seed = []
    for seed in seeds:
        base = baseline[seed]
        end6 = day180[seed]
        end12 = day365[seed]
        r6 = len(base & end6) / len(base) if base else math.nan
        repl6 = len(end6 - base) / len(end6) if end6 else math.nan
        r12 = len(base & end12) / len(base) if base else math.nan
        retention_6mo.append(r6)
        replacement_6mo.append(repl6)
        retention_1yr.append(r12)
        per_seed.append(
            {
                "seed": seed,
                "baseline_detected": sorted(base),
                "day180_detected": sorted(end6),
                "day365_detected": sorted(end12),
                "retention_6mo": r6,
                "replacement_6mo": repl6,
                "retention_1yr": r12,
            }
        )
    s6 = mean_ci(retention_6mo, lower_bound=0.0, upper_bound=1.0)
    rpl = mean_ci(replacement_6mo, lower_bound=0.0, upper_bound=1.0)
    s12 = mean_ci(retention_1yr, lower_bound=0.0, upper_bound=1.0)
    results = {
        "LONG-04": {
            "target_id": "LONG-04",
            "verdict": "partial",
            "numeric_comparison": compare_label(ci_includes(s6, 0.975)),
            "target": "approximately 0.975 six-month resident retention",
            "measured_retention": s6,
            "scope": TargetScope.MULTI_SPECIES_GUT.value,
            "matrix": STOOL_PROXY_MATRIX,
            "estimand": "fraction of day-1 detected genotypes detected again at day 180, host mean",
        },
        "LONG-08": {
            "target_id": "LONG-08",
            "verdict": "partial",
            "numeric_comparison": "not_identifiable_structural_zero",
            "target": "approximately 0.025 six-month replacement",
            "measured_replacement": rpl,
            "scope": TargetScope.MULTI_SPECIES_GUT.value,
            "matrix": STOOL_PROXY_MATRIX,
            "estimand": "fraction of day-180 detected genotypes absent at day 1, host mean",
            "limitations": [
                "No immigration or de novo mutation enters the closed genotype axis; replacement by a truly novel genotype is structurally impossible, so zero is not evidence of biological realism."
            ],
        },
        "LONG-06": {
            "target_id": "LONG-06",
            "verdict": "partial",
            "numeric_comparison": compare_label(ci_overlaps_range(s12, 0.93, 0.95)),
            "target": "0.93-0.95 one-year adult strain persistence",
            "measured_persistence": s12,
            "scope": TargetScope.MULTI_SPECIES_GUT.value,
            "matrix": STOOL_PROXY_MATRIX,
            "estimand": "fraction of day-1 detected genotypes detected again at day 365, host mean",
        },
    }
    limitations = [
        "Layer-3 models focal Enterobacteriaceae only; multi-species-gut rows are focal-genotype scope-separated proxies, not whole-community metagenomic persistence.",
        "Luminal lineages are continuous fractional populations with a mucosal reattachment reservoir, so persistence does not include stochastic individual-lineage extinction risk.",
        "The capability registry labels LONG-04 strain_within_e_coli, but the user-specified ADV-014 comparison uses MULTI_SPECIES_GUT for LONG-04/LONG-08; this artifact follows the user-specified scope and records the registry mismatch.",
    ]
    for item in results.values():
        item["limitations"] = [*limitations, *item.get("limitations", [])]
        item["per_seed"] = per_seed
    operators = {
        "baseline_day1": baseline_op,
        "day180": day180_op,
        "day365": day365_op,
    }
    return results, operators


def adf_lag0_test(log_values: np.ndarray) -> dict[str, float | bool]:
    x = np.asarray(log_values, dtype=np.float64)
    if x.ndim != 1 or x.size < 20 or not np.all(np.isfinite(x)):
        raise ValueError("ADF input must be a finite one-dimensional series with at least 20 points")
    y = np.diff(x)
    lag = x[:-1]
    design = np.column_stack([np.ones_like(lag), lag])
    coef, residuals, _rank, _sv = np.linalg.lstsq(design, y, rcond=None)
    fitted = design @ coef
    resid = y - fitted
    dof = max(1, len(y) - design.shape[1])
    if residuals.size and residuals[0] > 0.0:
        sigma2 = float(residuals[0]) / dof
    else:
        sigma2 = float(np.sum(resid**2)) / dof
    xtx_inv = np.linalg.inv(design.T @ design)
    beta = float(coef[1])
    se = math.sqrt(max(sigma2 * float(xtx_inv[1, 1]), 0.0))
    if se > 0.0:
        t_stat = beta / se
    elif beta < 0.0:
        t_stat = -math.inf
    else:
        t_stat = math.inf
    stationary = bool(beta < 0.0 and t_stat < ADF_CRITICAL_5PCT)
    return {
        "beta": beta,
        "t_stat": float(t_stat),
        "critical_5pct": ADF_CRITICAL_5PCT,
        "stationary": stationary,
    }


def series_slm_diagnostics(series: np.ndarray) -> dict[str, Any]:
    arr = np.asarray(series, dtype=np.float64)
    positive = arr[arr > 0.0]
    mean = float(np.mean(arr))
    variance = float(np.var(arr, ddof=1))
    cv = math.sqrt(variance) / mean if mean > 0.0 else math.nan
    shape = 1.0 / (cv * cv) if math.isfinite(cv) and cv > 0.0 else math.inf
    gamma_p = None
    if math.isfinite(shape) and shape > 0.0 and mean > 0.0:
        scaled = arr / mean
        gamma_p = float(stats.kstest(scaled, "gamma", args=(shape, 0.0, 1.0 / shape)).pvalue)
    first = arr[: arr.size // 3]
    latter = arr[arr.size // 3 :]
    base = {
        "mean": mean,
        "variance": variance,
        "cv": cv,
        "gamma_shape_moment": shape,
        "gamma_ks_p_uncalibrated": gamma_p,
        "first_third_mean": float(np.mean(first)),
        "latter_two_thirds_mean": float(np.mean(latter)),
        "first_third_variance": float(np.var(first, ddof=1)),
        "latter_two_thirds_variance": float(np.var(latter, ddof=1)),
        "n_positive_days": int(positive.size),
    }
    if positive.size == 0:
        return {
            **base,
            "included": True,
            "adf": None,
            "slm_stationary_proxy": False,
            "reason": "never detected; treated as non-stationary rather than excluded",
        }
    if positive.size != arr.size:
        return {
            **base,
            "included": True,
            "adf": None,
            "slm_stationary_proxy": False,
            "reason": "one or more censored zero days; treated as non-stationary rather than excluded",
        }
    adf = adf_lag0_test(np.log(arr))
    return {
        **base,
        "included": True,
        "adf": adf,
        "slm_stationary_proxy": adf["stationary"],
        "reason": "positive throughout; ADF proxy evaluated",
    }


def collect_long07_series(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    horizon_days: int,
) -> tuple[dict[tuple[int, int], np.ndarray], dict[tuple[int, int], np.ndarray], dict[str, Any], int]:
    series_days = horizon_days - LONG07_BURNIN_DAYS
    all_series: dict[tuple[int, int], np.ndarray] = {}
    observed_series: dict[tuple[int, int], np.ndarray] = {}
    operator_samples: dict[str, Any] = {}
    for day in range(LONG07_BURNIN_DAYS + 1, horizon_days + 1):
        _obs, operator, keyed = observations_for_day(
            records,
            seeds,
            day,
            (STOOL_PROXY_REGION,),
            TargetScope.MULTI_SPECIES_GUT,
        )
        if day in (LONG07_BURNIN_DAYS + 1, 180, horizon_days):
            operator_samples[f"day{day}"] = operator
        for seed in seeds:
            true_fractions = np.asarray(keyed[(seed, 0)]["sample"].true_fractions, dtype=np.float64)
            assay_fractions = np.asarray(keyed[(seed, 0)]["outcome"].observed_values, dtype=np.float64)
            series_index = day - LONG07_BURNIN_DAYS - 1
            for idx, genotype in enumerate(GENOTYPES):
                key = (seed, genotype)
                all_series.setdefault(key, np.zeros(series_days))[series_index] = true_fractions[idx]
                observed_series.setdefault(key, np.zeros(series_days))[series_index] = assay_fractions[idx]
    return all_series, observed_series, operator_samples, series_days


def summarize_true_long07_series(
    all_series: dict[tuple[int, int], np.ndarray],
    seeds: list[int],
) -> dict[str, Any]:
    diagnostics: dict[str, Any] = {}
    stationary_flags = []
    stationary_by_seed: dict[int, list[float]] = {seed: [] for seed in seeds}
    taylor_points = []
    gamma_shapes = []
    gamma_passes = []
    temporal_cvs = []
    for (seed, genotype), series in sorted(all_series.items()):
        diag = series_slm_diagnostics(series)
        diagnostics[f"seed{seed}_type{genotype}"] = diag
        if not diag.get("included"):
            continue
        flag = float(bool(diag["slm_stationary_proxy"]))
        stationary_flags.append(flag)
        stationary_by_seed[seed].append(flag)
        taylor_points.append((float(diag["mean"]), float(diag["variance"])))
        if math.isfinite(float(diag["cv"])):
            temporal_cvs.append(float(diag["cv"]))
        if math.isfinite(float(diag["gamma_shape_moment"])):
            gamma_shapes.append(float(diag["gamma_shape_moment"]))
        if diag.get("gamma_ks_p_uncalibrated") is not None:
            gamma_passes.append(float(float(diag["gamma_ks_p_uncalibrated"]) > 0.05))
    host_stationary_fractions = [
        float(np.mean(flags)) for flags in stationary_by_seed.values() if flags
    ]
    return {
        "diagnostics": diagnostics,
        "stationary_flags": stationary_flags,
        "stationary_summary": mean_ci(host_stationary_fractions, lower_bound=0.0, upper_bound=1.0),
        "taylor_points": taylor_points,
        "gamma_shapes": gamma_shapes,
        "gamma_passes": gamma_passes,
        "temporal_cvs": temporal_cvs,
    }


def fit_taylor_law(taylor_points: list[tuple[float, float]]) -> dict[str, float | int | None]:
    means = np.asarray([point[0] for point in taylor_points], dtype=np.float64)
    variances = np.asarray([point[1] for point in taylor_points], dtype=np.float64)
    valid = (means > 0.0) & (variances > 0.0)
    if np.sum(valid) < 3:
        return {"alpha": None, "r_squared": None, "p_value": None, "n_series": int(np.sum(valid))}
    fit = stats.linregress(np.log(means[valid]), np.log(variances[valid]))
    return {
        "alpha": float(fit.slope),
        "intercept": float(fit.intercept),
        "r_squared": float(fit.rvalue**2),
        "p_value": float(fit.pvalue),
        "n_series": int(np.sum(valid)),
    }


def summarize_observed_long07_series(
    observed_series: dict[tuple[int, int], np.ndarray],
    seeds: list[int],
) -> tuple[dict[str, float | int | None], int]:
    observed_by_seed: dict[int, list[float]] = {seed: [] for seed in seeds}
    observed_adf_count = 0
    for (seed, _genotype), series in sorted(observed_series.items()):
        observed_diag = series_slm_diagnostics(series)
        if observed_diag.get("adf") is not None:
            observed_adf_count += 1
        observed_by_seed[seed].append(float(bool(observed_diag["slm_stationary_proxy"])))
    observed_host_fractions = [
        float(np.mean(flags)) for flags in observed_by_seed.values() if flags
    ]
    return mean_ci(observed_host_fractions, lower_bound=0.0, upper_bound=1.0), observed_adf_count


def long07_score(
    records: dict[int, list[dict[str, Any]]],
    seeds: list[int],
    horizon_days: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    if horizon_days <= LONG07_BURNIN_DAYS + 30:
        raise ValueError("LONG-07 requires more than 30 post-burn-in daily samples")
    all_series, observed_series, operator_samples, series_days = collect_long07_series(records, seeds, horizon_days)
    true_summary = summarize_true_long07_series(all_series, seeds)
    diagnostics = true_summary["diagnostics"]
    stationary_flags = true_summary["stationary_flags"]
    stationary_summary = true_summary["stationary_summary"]
    taylor = fit_taylor_law(true_summary["taylor_points"])
    gamma_shapes = true_summary["gamma_shapes"]
    gamma_passes = true_summary["gamma_passes"]
    temporal_cvs = true_summary["temporal_cvs"]
    gamma = {
        "n_series": len(gamma_shapes),
        "median_shape_moment": float(np.median(gamma_shapes)) if gamma_shapes else None,
        "fraction_gamma_ks_p_gt_0p05_uncalibrated": float(np.mean(gamma_passes)) if gamma_passes else None,
    }
    observed_stationary_summary, observed_adf_count = summarize_observed_long07_series(observed_series, seeds)
    result = {
        "target_id": "LONG-07",
        "verdict": "partial",
        "numeric_comparison": compare_label(ci_includes(stationary_summary, 0.79)),
        "target": "0.79 fraction stationary under stochastic-logistic dynamics; gamma AFD and Taylor-law diagnostics",
        "measured_slm_stationary_fraction": stationary_summary,
        "operator_observed_stationary_fraction_sensitivity": observed_stationary_summary,
        "operator_observed_adf_evaluated_series": observed_adf_count,
        "taylor_law": taylor,
        "gamma_afd": gamma,
        "median_temporal_cv": float(np.median(temporal_cvs)) if temporal_cvs else None,
        "scope": TargetScope.MULTI_SPECIES_GUT.value,
        "matrix": f"{STOOL_PROXY_MATRIX} true daily fractions with operator-observed sensitivity",
        "method_limitations": [
            "The exact Wolff Text-S1 transition-likelihood goodness-of-fit test was unavailable; the stationary fraction is a lag-0 ADF mean-reversion proxy for SLM stationarity, not the paper's exact test.",
            "Gamma diagnostics use moment-shaped normalized abundances and KS tests rather than the paper's rescaled pooled bin fit; because the shape is estimated from the same autocorrelated series, the KS p values are descriptive and uncalibrated rather than formal goodness-of-fit results.",
            "Only focal Enterobacteriaceae genotype series are present; there is no whole-community panel.",
            "Series with any censored zero day are classified as non-stationary rather than silently excluded, avoiding a persistence-conditioned upward bias.",
            "Primary dynamics use true regional fractions because independent multinomial read noise can itself look mean-reverting; the operator-observed stationary fraction is reported as a sensitivity, not as the primary biological measurement.",
            "Confidence intervals are host-level t intervals across independent seeds; the four focal series within a host are compositionally coupled and are not treated as independent hosts.",
        ],
        "burnin_days_excluded": LONG07_BURNIN_DAYS,
        "post_burnin_days": series_days,
        "n_evaluable_series": len(stationary_flags),
        "n_adf_evaluated_series": sum(1 for diag in diagnostics.values() if diag.get("adf") is not None),
        "series_diagnostics": diagnostics,
    }
    return result, operator_samples


def scope_limit_results(records: dict[int, list[dict[str, Any]]]) -> dict[str, dict[str, Any]]:
    observed_genotypes = set()
    max_lineages = 0
    for rows in records.values():
        for row in rows:
            for region in REGION_NAMES:
                for entry in row["regions"][region]["lineages"]:
                    observed_genotypes.add(int(entry["genotype"]))
                max_lineages = max(max_lineages, int(row["regions"][region]["n_lineages"]))
    fixed_axis = sorted(observed_genotypes) == list(GENOTYPES)
    long02 = {
        "target_id": "LONG-02",
        "verdict": "model_scope_limit",
        "numeric_comparison": "not_identifiable",
        "target": "0.83 immigration / 0.17 evolution",
        "scope": TargetScope.STRAIN_WITHIN_E_COLI.value,
        "diagnostic_evidence": [
            "Generated non-live Layer-3 configs contain no immigration object and no mutation-fix selection.",
            "src/layer3 contains no immigration implementation; the top-level immigration module belongs to live Layer-1 Simulation execution and live-patch construction explicitly disables it.",
            "src/layer3 contains no de novo mutation implementation; genome.mutations increments occur in fix_mutation.cpp, which non-live Layer-3 does not execute.",
            f"Observed exemplar genotype axis remained exactly the initial types {sorted(observed_genotypes)}; fixed axis check: {fixed_axis}.",
            f"Maximum regional clonal lineage stocks was {max_lineages}; these are deposit/reattachment lineage IDs within fixed initial types, not de novo evolved genotypes.",
        ],
        "measured": None,
    }
    long05 = {
        "target_id": "LONG-05",
        "verdict": "model_scope_limit",
        "numeric_comparison": "not_identifiable",
        "target": "Bacteroides fragilis multi-year coexistence",
        "scope": TargetScope.MULTI_SPECIES_GUT.value,
        "diagnostic_evidence": [
            "GutIBM agents are focal Enterobacteriaceae; initial_strains carries no species/taxon field capable of declaring Bacteroides fragilis.",
            "The run's genotype axis is limited to focal types 1-4 and no non-Enterobacteriaceae taxon exists in the Layer-3 state.",
            "The continuum flora density is an unscaffolded background scalar, not a lineage-resolved B. fragilis population.",
        ],
        "measured": None,
    }
    return {"LONG-02": long02, "LONG-05": long05, "_max_lineages_in_region": max_lineages}


def write_scores_csv(path: Path, results: dict[str, dict[str, Any]]) -> None:
    rows = []
    for target_id in ("LONG-01", "LONG-02", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08"):
        item = results[target_id]
        measured = item.get("measured_mean_genotypes_per_host")
        if measured is None:
            measured = item.get("measured_retention") or item.get("measured_replacement") or item.get("measured_persistence") or item.get("measured_slm_stationary_fraction")
        rows.append(
            {
                "target_id": target_id,
                "verdict": item["verdict"],
                "numeric_comparison": item.get("numeric_comparison", ""),
                "measured_mean": "" if not isinstance(measured, dict) else measured.get("mean"),
                "ci95_lo": "" if not isinstance(measured, dict) else measured.get("ci95_lo"),
                "ci95_hi": "" if not isinstance(measured, dict) else measured.get("ci95_hi"),
                "target": item.get("target", ""),
                "scope": item.get("scope", ""),
                "matrix": item.get("matrix", ""),
            }
        )
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, buffer.getvalue(), allow_external=True)


def binary_provenance(manifest: dict[str, Any]) -> dict[str, Any]:
    binary_info = dict(manifest.get("binary", {}))
    binary_path = binary_info.get("binary")
    recorded_embedded = binary_info.get("expected_source_sha_embedded")
    embedded = recorded_embedded if isinstance(recorded_embedded, bool) else None
    display = binary_path
    if binary_path:
        try:
            validated_binary = validate_input_path_within(REPO, str(binary_path))
        except PathValidationError:
            validated_binary = None
        if validated_binary is not None:
            display = str(validated_binary.relative_to(REPO.resolve()))
            if embedded is None:
                blob = validated_binary.read_bytes()
                recorded_sha256 = binary_info.get("sha256")
                if recorded_sha256 and hashlib.sha256(blob).hexdigest() == recorded_sha256:
                    embedded = EXPECTED_CLEAN_BASE_SHA.encode("ascii") in blob
    return {
        **binary_info,
        "binary": display,
        "expected_source_sha": EXPECTED_CLEAN_BASE_SHA,
        "expected_source_sha_embedded": embedded,
    }


def execution_provenance_lines(manifest: dict[str, Any]) -> list[str]:
    binary = binary_provenance(manifest)
    return [
        "# ADV-014 Layer-3 longitudinal multi-genotype readout",
        "",
        "## Execution provenance",
        "",
        f"- Clean source base: `{EXPECTED_CLEAN_BASE_SHA}`; experiment harness and artifacts are the PR delta on that base.",
        f"- Binary SHA256: `{binary.get('sha256', 'unknown')}`; embedded clean-base source SHA present: {binary.get('expected_source_sha_embedded')}.",
        f"- Seeds: {len(manifest.get('seeds', []))}; horizon: {manifest.get('horizon_days')} days; regions: cecum, transverse, descending.",
        f"- Mucosal patch panel: {manifest.get('n_patches_per_region')} patches per region, {fmt(float(manifest.get('patch_lateral_m', 0.0)) * 1e6, 3)} um lateral by {fmt(float(manifest.get('patch_depth_m', 0.0)) * 1e6, 3)} um deep; initial patch fraction {fmt(manifest.get('initial_patch_fraction'), 3)}.",
        "- Compute: CPU-only serial `build-serial/gut_ibm`; AWS Batch was not used, cloud spend was zero, and no GPU queue or GPU binary was used.",
        "- Restart method: exact Layer-3 checkpoint restart at each daily boundary, with lineage stocks exported before the transient HDF5 state was replaced.",
        "- Closure validation recomputes expected and actual population stocks from exact checkpoint state rather than the six-significant-digit provenance JSON.",
        "",
    ]


def benchmark_section_lines(benchmark: dict[str, Any] | None) -> list[str]:
    if not benchmark:
        return []
    lines = [
        "## Single-seed continuous benchmark",
        "",
        "| horizon_d | wall_s | max_rss_MiB | closure_error |",
        "|---:|---:|---:|---:|",
    ]
    for row in benchmark.get("results", []):
        rss = row.get("max_rss_kib")
        rss_mib = None if rss is None else float(rss) / 1024.0
        lines.append(f"| {row.get('horizon_days')} | {fmt(row.get('wall_s'), 4)} | {fmt(rss_mib, 4)} | {fmt(row.get('closure_error'), 3)} |")
    lines.append("")
    return lines


def ensemble_section_lines(ensemble_summary: dict[str, Any] | None) -> list[str]:
    if not ensemble_summary:
        return []
    max_closure = max(
        (float(s.get("max_closure_error", 0.0)) for s in ensemble_summary.get("summaries", [])),
        default=0.0,
    )
    return [
        "## Ensemble runtime and closure",
        "",
        f"- Ensemble wall time: {fmt(ensemble_summary.get('wall_s'), 5)} s using {ensemble_summary.get('workers')} local worker(s).",
        f"- Maximum ledger closure error across accepted daily chunks: {fmt(max_closure, 3)}.",
        "- Nonzero exact closure values at this scale are consistent with double-precision accumulation/summation roundoff; they do not by themselves establish a population leak.",
        "",
    ]


def scope_and_scorecard_header_lines() -> list[str]:
    return [
        "## Scope and matrix limits",
        "",
        "- Format-version-3 Layer-3 checkpoints store lineage stocks only in cecum, transverse, and descending lumen. Stool is a cumulative boundary flux, not a lineage-resolved compartment; descending lumen is therefore labeled a stool proxy and every longitudinal endpoint is at most partial.",
        "- The mucosal numerical panel is deliberately sparse: 20 patches per region at 20 percent initial occupancy, not the shipped 400-patch default. All results are conditional on that CPU-feasible regional resolution and must not be read as a dense-human-mucus convergence claim.",
        "- The engine state contains focal Enterobacteriaceae genotypes only. Multi-species rows are scope-separated focal-genotype proxies, not whole-metagenome community measurements.",
        "- Luminal lineages are continuous fractional populations rather than stochastic individuals, and reattachment can preserve a mucosal reservoir. Multi-month persistence is therefore a deterministic-reservoir measurement, not evidence of individual-lineage extinction risk.",
        "- Non-live Layer-3 has no host-level immigration or de novo mutation mechanism in this configuration. LONG-02 and LONG-05 are not scored numerically.",
        "- `acid_inhibition_enabled=false` is pinned exactly as required, but shipped Layer-3 luminal growth invokes acid inhibition unconditionally with Ki 2.0. The measured dynamics are therefore acid-inhibited Layer-3 dynamics, not a true acid-inhibition-disabled control.",
        "",
        "## Target scorecard",
        "",
        "| target | verdict | numeric comparison | measured | comparator |",
        "|---|---|---|---|---|",
    ]


def primary_measured_stat(item: dict[str, Any]) -> Any:
    measured = item.get("measured_mean_genotypes_per_host")
    if measured is not None:
        return measured
    return (
        item.get("measured_retention")
        or item.get("measured_replacement")
        or item.get("measured_persistence")
        or item.get("measured_slm_stationary_fraction")
    )


def scorecard_lines(results: dict[str, dict[str, Any]]) -> list[str]:
    lines = []
    for target_id in ("LONG-01", "LONG-02", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08"):
        item = results[target_id]
        measured = primary_measured_stat(item)
        measured_text = "NA" if not isinstance(measured, dict) else f"{fmt(measured.get('mean'))} [{fmt(measured.get('ci95_lo'))}, {fmt(measured.get('ci95_hi'))}]"
        lines.append(f"| {target_id} | {item['verdict']} | {item.get('numeric_comparison', '')} | {measured_text} | {item.get('target', '')} |")
    return lines


def long01_detail_lines(results: dict[str, dict[str, Any]]) -> list[str]:
    long01 = results["LONG-01"]
    return [
        "",
        "## LONG-01 regional composition",
        "",
        f"- Mean detected distal genotypes per host: {fmt(long01['measured_mean_genotypes_per_host']['mean'])}.",
        f"- Multi-genotype hosts: {long01['n_multi_genotype_hosts']} of {len(long01['per_host'])}; regionally structured fraction among them: {fmt(long01['measured_regional_structure_fraction_multi_genotype_hosts'])}.",
        f"- Minimum final distal true genotype fraction across hosts and genotypes: {fmt(long01['min_distal_true_fraction_across_hosts_genotypes'])}; maximum absolute true-fraction difference across regions: {fmt(long01['max_abs_true_regional_fraction_difference'])}.",
        "",
        "## Persistence and replacement",
        "",
    ]


def persistence_stat_key(item: dict[str, Any]) -> str:
    if "measured_retention" in item:
        return "measured_retention"
    if "measured_replacement" in item:
        return "measured_replacement"
    return "measured_persistence"


def persistence_detail_lines(results: dict[str, dict[str, Any]]) -> list[str]:
    lines = []
    for target_id in ("LONG-04", "LONG-08", "LONG-06"):
        item = results[target_id]
        key = persistence_stat_key(item)
        stat = item[key]
        lines.append(f"- {target_id}: {key.removeprefix('measured_')} {fmt(stat['mean'])} with 95 percent CI [{fmt(stat['ci95_lo'])}, {fmt(stat['ci95_hi'])}].")
    lines.extend([
        "",
        "LONG-08 replacement is a structural zero in a closed genotype axis, not a biological confirmation of the empirical replacement rate.",
        "",
        "## LONG-07 daily dynamics",
        "",
    ])
    return lines


def long07_detail_lines(results: dict[str, dict[str, Any]]) -> list[str]:
    long07 = results["LONG-07"]
    return [
        f"- Classified genotype series: {long07['n_evaluable_series']} of {len(long07['series_diagnostics'])}; ADF evaluated on {long07['n_adf_evaluated_series']} positive-throughout series.",
        f"- ADF SLM-stationarity proxy fraction on true fractions: {fmt(long07['measured_slm_stationary_fraction']['mean'])}; multinomial-read-observed sensitivity: {fmt(long07['operator_observed_stationary_fraction_sensitivity']['mean'])}; median temporal coefficient of variation: {fmt(long07['median_temporal_cv'])}.",
        f"- Taylor exponent alpha: {fmt(long07['taylor_law'].get('alpha'))}; R squared: {fmt(long07['taylor_law'].get('r_squared'))}; Wolff reference exponent: approximately 1.8.",
        f"- Gamma AFD median moment shape: {fmt(long07['gamma_afd'].get('median_shape_moment'))}; fraction with uncalibrated gamma KS p greater than 0.05: {fmt(long07['gamma_afd'].get('fraction_gamma_ks_p_gt_0p05_uncalibrated'))}. These p values are descriptive rather than calibrated goodness-of-fit results; the very large shape values reflect extremely small temporal variance around nearly fixed compositions, not realistic ecological fluctuation.",
        "",
    ]


def estimand_and_artifact_lines() -> list[str]:
    return [
        "## Estimand notes",
        "",
        "- Detection uses multinomial amplicon read sampling with 100000 reads and a 1 percent relative-abundance LOD at each regional lumen-stock leaf.",
        "- Numeric consistency means the empirical point or range overlaps a host-level 95 percent t interval; because no target-specific tolerance was supplied, degenerate zero-variance ensembles are left as exact intervals rather than padded with imaginary biological variance.",
        "- Retention is the host-level fraction of day-1 detected genotypes detected at the endpoint. Replacement is the host-level fraction of endpoint-detected genotypes absent at day 1.",
        "- Regional structure is a binary operator-visible difference in genotype detection masks across cecum, transverse, and descending lumen for hosts with at least two distal detected genotypes.",
        "- The SLM stationary fraction is a lag-zero augmented Dickey-Fuller mean-reversion proxy at 5 percent significance after excluding the first 30 days as an artificial colonization burn-in. Its interval is a host-level t interval because same-host focal series are compositionally coupled. The exact Wolff supplement transition test was not available in the article XML, so LONG-07 is explicitly approximate.",
        "",
        "## Artifact discipline",
        "",
        "- No raw HDF5 checkpoint is committed. The committed artifacts are this readout, machine-readable CSV/JSON scores, the runner, the analyzer, and tests.",
        "- Raw checkpoint state was transient and deleted after daily export; compact JSONL lineage rows remain local run evidence rather than repository artifacts.",
    ]


def render_readout(
    *,
    results: dict[str, dict[str, Any]],
    manifest: dict[str, Any],
    benchmark: dict[str, Any] | None,
    ensemble_summary: dict[str, Any] | None,
) -> str:
    lines = [
        *execution_provenance_lines(manifest),
        *benchmark_section_lines(benchmark),
        *ensemble_section_lines(ensemble_summary),
        *scope_and_scorecard_header_lines(),
        *scorecard_lines(results),
        *long01_detail_lines(results),
        *persistence_detail_lines(results),
        *long07_detail_lines(results),
        *estimand_and_artifact_lines(),
    ]
    text = "\n".join(lines) + "\n"
    table_lines = [line for line in text.splitlines() if line.startswith("|")]
    if any("$" in line for line in table_lines):
        raise AssertionError("readout tables must contain zero dollar signs")
    return text


def load_ensemble_manifest(ensemble_dir: Path) -> dict[str, Any]:
    manifest_path = ensemble_dir / "ensemble_manifest.json"
    if not manifest_path.is_file():
        return {}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("run_complete") is False:
        raise ValueError("ensemble manifest marks the run incomplete; refusing mixed-run scoring")
    return manifest


def analyze(
    ensemble_dir: Path,
    benchmark_path: Path | None = None,
    output_dir: Path = ROOT,
) -> dict[str, Any]:
    ensemble_dir = validate_input_directory(ensemble_dir)
    output_dir = validate_path_syntax(output_dir)
    validated_benchmark_path = None
    if benchmark_path is not None:
        benchmark_candidate = validate_path_syntax(benchmark_path)
        if benchmark_candidate.exists():
            validated_benchmark_path = validate_input_path(benchmark_candidate)
    raw_manifest = load_ensemble_manifest(ensemble_dir)
    manifest = dict(raw_manifest)
    if "binary" in manifest:
        manifest["binary"] = binary_provenance(raw_manifest)
    records = filter_records_to_manifest(load_daily_records(ensemble_dir), raw_manifest)
    seeds = sorted(records)
    horizon_days = max(len(rows) for rows in records.values())
    if any(len(rows) != horizon_days for rows in records.values()):
        raise ValueError("all seeds must have the same number of daily rows")
    if horizon_days < 365:
        raise ValueError("operator-ready scoring requires a 365-day daily horizon")

    ensemble_summary_path = ensemble_dir / "ensemble_run_summary.json"
    ensemble_summary = json.loads(ensemble_summary_path.read_text(encoding="utf-8")) if ensemble_summary_path.is_file() else None
    benchmark = json.loads(validated_benchmark_path.read_text(encoding="utf-8")) if validated_benchmark_path is not None else None
    if benchmark is not None and "binary" in benchmark:
        benchmark["binary"] = binary_provenance({"binary": benchmark["binary"]})
    for summary_list in (
        manifest.get("seed_summaries", []),
        [] if ensemble_summary is None else ensemble_summary.get("summaries", []),
    ):
        for seed_summary in summary_list:
            seed_summary.pop("daily_jsonl", None)

    long01, long01_op = long01_score(records, seeds, horizon_days)
    persistence, persistence_ops = persistence_scores(records, seeds)
    long07, long07_ops = long07_score(records, seeds, horizon_days)
    scope_limits = scope_limit_results(records)
    results: dict[str, dict[str, Any]] = {
        "LONG-01": long01,
        "LONG-02": scope_limits["LONG-02"],
        "LONG-04": persistence["LONG-04"],
        "LONG-05": scope_limits["LONG-05"],
        "LONG-06": persistence["LONG-06"],
        "LONG-07": long07,
        "LONG-08": persistence["LONG-08"],
    }
    payload = {
        "artifact_schema": "adv014_longitudinal_layer3_scores_v1",
        "analysis_parameters": {
            "n_reads": N_READS,
            "lod_fraction": LOD_FRACTION,
            "stool_proxy_region": STOOL_PROXY_REGION,
            "genotypes": list(GENOTYPES),
            "regions": list(REGION_NAMES),
            "adf_critical_5pct": ADF_CRITICAL_5PCT,
            "long07_burnin_days": LONG07_BURNIN_DAYS,
        },
        "results": results,
        "forward_operator_evidence": {
            "long01": long01_op,
            "persistence": persistence_ops,
            "long07_representative_days": long07_ops,
        },
        "manifest": manifest,
        "binary_provenance": binary_provenance(manifest),
        "ensemble_summary": ensemble_summary,
        "benchmark": benchmark,
    }
    write_json(output_dir / SCORE_JSON.name, payload)
    write_scores_csv(output_dir / SCORE_CSV.name, results)
    write_text_file(
        output_dir / READOUT_MD.name,
        render_readout(
            results=results,
            manifest=manifest,
            benchmark=benchmark,
            ensemble_summary=ensemble_summary,
        ),
        allow_external=True,
    )
    return payload


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ensemble-dir", type=Path, default=ROOT / "out" / "ensemble")
    parser.add_argument("--benchmark", type=Path, default=ROOT / "out" / "benchmark" / "benchmark_summary.json")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    payload = analyze(args.ensemble_dir, args.benchmark, args.output_dir)
    results = payload["results"]
    print(json.dumps({key: {"verdict": item["verdict"], "numeric_comparison": item.get("numeric_comparison")} for key, item in results.items()}, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
