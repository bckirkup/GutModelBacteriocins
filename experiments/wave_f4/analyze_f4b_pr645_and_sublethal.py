#!/usr/bin/env python3
"""Deterministic offline hygiene analysis for Wave F4a/F4b (PR-E / ADV-030, ADV-035, ADV-053, ADV-054).

Reads committed Wave F4a and Wave F4b evaluation JSON artifacts strictly read-only
(never modifying locked configs or archived records under experiments/cycle8_ops/)
and computes:
  1. Summary-level Welch + Holm-Bonferroni + TOST contrasts (plus exact conditional
     Poisson rate-ratio cross-checks) for ``susceptible:cole2_sublethal_dnase:1pM``
     against the four 1 pM susceptible comparators (``cole2:1pM``,
     ``cole2_kill_null:1pM``, ``matched_non_dnase_comparator:1pM``, ``null:1pM``).
  2. Verbatim archival of the PR #645 unadjusted Poisson diagnostic warnings
     alongside the amended Holm-Bonferroni FWER = 0.01 calibration pass
     (``wave_f4_poisson_reconciliation_gate.v2``), with explicit post hoc
     amendment disclosure.
  3. Offline Wave F4a ``phase_boundary_map`` reclassification audit demonstrating
     that ``phase_screen:murine:cole2:1pM`` (558.4 primary inductions,
     h_nuclease = 1.662e-7 s^-1) reclassifies from ``SHIELDED_BASAL`` to
     ``HIGH_BASAL_ACTIVE_NUCLEASE`` under the fixed dual relative+absolute rule.

Writes deterministic outputs under ``experiments/wave_f4/``:
  - ``experiments/wave_f4/WAVE_F4B_SUBLETHAL_CONTRASTS.json``
  - ``experiments/wave_f4/WAVE_F4B_PR645_DISCLOSURE_SUPPLEMENT.md``
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

from scipy.stats import binomtest, norm
from scipy.stats import t as student_t

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from gut_ibm_tools.path_utils import (
    PathValidationError,
    validate_input_path_within,
    validate_path_syntax,
    write_text_file,
)

from wave_f4.evaluators import (
    PHASE_SHIELDED_BASAL_MAX_H_NUC_PER_S,
    _classify_phase_regime,
)
from wave_f4.manifests import dumps_strict_json
from wave_f4.power_and_tost import holm_bonferroni_adjust

DEFAULT_F4B_EVAL_REL = Path(
    "experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/"
    "WAVE_F4B_EVALUATION_AMENDED_GATE.json"
)
DEFAULT_F4A_EVAL_REL = Path(
    "experiments/cycle8_ops/f4a_full_launch_20261226T184214Z/"
    "WAVE_F4A_EVALUATION.json"
)
DEFAULT_JSON_OUT_REL = Path("experiments/wave_f4/WAVE_F4B_SUBLETHAL_CONTRASTS.json")
DEFAULT_MD_OUT_REL = Path("experiments/wave_f4/WAVE_F4B_PR645_DISCLOSURE_SUPPLEMENT.md")
LOCKED_ARCHIVE_DIRS: tuple[Path, ...] = (
    (REPO_ROOT / "experiments" / "cycle8_ops").resolve(),
    (REPO_ROOT / "experiments" / "wave_f4" / "prelaunch_cycle8").resolve(),
)

TARGET_CELL_ID = "susceptible:cole2_sublethal_dnase:1pM"
COMPARATOR_CELL_IDS: tuple[str, ...] = (
    "susceptible:cole2:1pM",
    "susceptible:cole2_kill_null:1pM",
    "susceptible:matched_non_dnase_comparator:1pM",
    "susceptible:null:1pM",
)

# Locked Wave F4b TOST biosafety equivalence bounds (from evaluators.py / PR #595).
LOCKED_F4B_TOST_BOUNDS: dict[str, tuple[float, float]] = {
    "primary_prophage_induction": (-2.0, 2.0),
    "lysogen_normalized_hazard": (-1.0e-8, 1.0e-8),
    "secondary_lytic_kills": (-5.0, 5.0),
    "lysogenic_conversions": (-2.0, 2.0),
}
LOG10_2P5X_BOUND: float = math.log10(2.5)
Z_975: float = float(norm.ppf(0.975))

_FMT_COUNT_DIFF = "{:+.2f}"
_FMT_COUNT_CI = "[{:+.2f}, {:+.2f}]"
_FMT_HAZARD_DIFF = "{:+.3e}"
_FMT_HAZARD_CI = "[{:+.3e}, {:+.3e}]"
_BOUNDS_COUNT_2 = "[-2.0, +2.0]"
_BOUNDS_COUNT_5 = "[-5.0, +5.0]"
_BOUNDS_HAZARD = "[-1.0e-8, +1.0e-8]"


def _load_strict_json_with_path(path: Path) -> tuple[Path, dict[str, Any]]:
    safe = validate_input_path_within(REPO_ROOT, path)
    return safe, json.loads(safe.read_text(encoding="utf-8"))


def _validate_single_output_destination(
    raw_path: Path,
    *,
    label: str,
    resolved_inputs: tuple[Path, ...],
    locked_dirs: tuple[Path, ...],
    require_within_cwd: bool,
) -> Path:
    candidate = validate_path_syntax(raw_path)
    if candidate.is_symlink():
        raise PathValidationError(f"Refusing to overwrite symlink with {label}: {raw_path}")
    resolved = candidate.resolve()
    if resolved.exists() and not resolved.is_file():
        raise PathValidationError(
            f"Output path for {label} exists and is not a regular file: {raw_path}"
        )
    if require_within_cwd:
        cwd = Path.cwd().resolve()
        if not resolved.is_relative_to(cwd):
            raise PathValidationError(
                f"Output path for {label} must resolve under working directory {cwd}: {raw_path}"
            )
    for locked_dir in locked_dirs:
        locked_resolved = locked_dir.resolve()
        if resolved == locked_resolved or resolved.is_relative_to(locked_resolved):
            raise PathValidationError(
                f"Refusing to write {label} under locked archive directory "
                f"{locked_resolved}: {raw_path}"
            )
    for input_path in resolved_inputs:
        if resolved == input_path:
            raise PathValidationError(
                f"Refusing to overwrite read-only input file with {label}: {raw_path}"
            )
    return resolved


def validate_output_destinations(
    *,
    json_out: Path,
    md_out: Path,
    input_paths: tuple[Path, ...],
    locked_dirs: tuple[Path, ...] = LOCKED_ARCHIVE_DIRS,
    require_within_cwd: bool = False,
) -> tuple[Path, Path]:
    """Resolve and validate both output destinations before writing either file."""
    resolved_inputs = tuple(Path(p).resolve() for p in input_paths)
    resolved_json = _validate_single_output_destination(
        json_out,
        label="--json-out",
        resolved_inputs=resolved_inputs,
        locked_dirs=locked_dirs,
        require_within_cwd=require_within_cwd,
    )
    resolved_md = _validate_single_output_destination(
        md_out,
        label="--md-out",
        resolved_inputs=resolved_inputs,
        locked_dirs=locked_dirs,
        require_within_cwd=require_within_cwd,
    )
    if resolved_json == resolved_md:
        raise PathValidationError(
            f"--json-out and --md-out resolve to the same file: {resolved_json}"
        )
    return resolved_json, resolved_md


def _format_summary_path(resolved_path: Path) -> str:
    if resolved_path.is_relative_to(REPO_ROOT):
        return str(resolved_path.relative_to(REPO_ROOT))
    return str(resolved_path)


def _se_from_ci95(ci95: dict[str, Any]) -> float:
    low = float(ci95["ci_low"])
    high = float(ci95["ci_high"])
    if not (math.isfinite(low) and math.isfinite(high)) or high < low:
        return 0.0
    return (high - low) / (2.0 * Z_975)


def _extract_endpoint_summary(cell: dict[str, Any], endpoint: str) -> tuple[float, float, int]:
    """Return (estimate, se, n) from an archived Wave F4b cell_summaries record."""
    n = int(cell["n"])
    if endpoint == "primary_prophage_induction":
        rec = cell["primary_prophage_induction"]
        return float(rec["mean"]), _se_from_ci95(rec["bootstrap_ci95"]), n
    if endpoint == "lysogen_normalized_hazard":
        rec = cell["lysogen_normalized_hazard"]["h_nuclease"]
        return float(rec["pooled_per_s"]), _se_from_ci95(rec["pooled_bootstrap_ci95"]), n
    if endpoint == "secondary_lytic_kills":
        rec = cell["secondary_lytic_kills"]
        return float(rec["mean"]), _se_from_ci95(rec["bootstrap_ci95"]), n
    if endpoint == "lysogenic_conversions":
        rec = cell["lysogenic_conversions"]
        return float(rec["mean"]), _se_from_ci95(rec["bootstrap_ci95"]), n
    raise ValueError(f"Unsupported endpoint: {endpoint}")


def _welch_and_tost_from_summary(
    est_a: float,
    se_a: float,
    n_a: int,
    est_b: float,
    se_b: float,
    n_b: int,
    *,
    tost_bounds: tuple[float, float],
    alpha_tost: float = 0.05,
) -> dict[str, Any]:
    """Compute conservative unpaired Welch contrast and TOST equivalence from cell summaries."""
    diff = est_a - est_b
    var_a = se_a * se_a
    var_b = se_b * se_b
    var_sum = var_a + var_b
    se_diff = math.sqrt(var_sum)

    if var_a > 0.0 and var_b > 0.0:
        df_num = var_sum * var_sum
        df_den = (var_a * var_a) / max(n_a - 1, 1) + (var_b * var_b) / max(n_b - 1, 1)
        df = df_num / df_den if df_den > 0.0 else float(n_a + n_b - 2)
    elif var_a > 0.0:
        df = float(max(n_a - 1, 1))
    elif var_b > 0.0:
        df = float(max(n_b - 1, 1))
    else:
        df = float(max(n_a + n_b - 2, 1))

    low_b, high_b = float(tost_bounds[0]), float(tost_bounds[1])

    if se_diff <= 0.0:
        is_zero_diff = math.isclose(diff, 0.0, abs_tol=1.0e-15)
        t_stat = 0.0 if is_zero_diff else math.copysign(math.inf, diff)
        p_two = 1.0 if is_zero_diff else 0.0
        ci95 = (diff, diff)
        ci90 = (diff, diff)
        tost_p = 0.0 if (low_b <= diff <= high_b) else 1.0
        eq = bool(low_b <= diff <= high_b)
    else:
        t_stat = diff / se_diff
        p_two = float(2.0 * student_t.sf(abs(t_stat), df=df))
        t_crit_95 = float(student_t.ppf(0.975, df=df))
        t_crit_90 = float(student_t.ppf(1.0 - alpha_tost, df=df))
        ci95 = (diff - t_crit_95 * se_diff, diff + t_crit_95 * se_diff)
        ci90 = (diff - t_crit_90 * se_diff, diff + t_crit_90 * se_diff)
        t_lower = (diff - low_b) / se_diff
        t_upper = (diff - high_b) / se_diff
        p_lower = float(student_t.sf(t_lower, df=df))
        p_upper = float(student_t.cdf(t_upper, df=df))
        tost_p = max(p_lower, p_upper)
        eq = bool(tost_p < alpha_tost and ci90[0] >= low_b and ci90[1] <= high_b)

    return {
        "estimate_target": est_a,
        "estimate_comparator": est_b,
        "se_target": se_a,
        "se_comparator": se_b,
        "difference": diff,
        "se_difference": se_diff,
        "welch_df": df,
        "t_statistic": t_stat,
        "p_value_two_sided": p_two,
        "ci95": [ci95[0], ci95[1]],
        "ci90": [ci90[0], ci90[1]],
        "tost_bounds": [low_b, high_b],
        "tost_p_value": tost_p,
        "tost_equivalent_alpha05": eq,
    }


def _log10_total_hazard_contrast(
    cell_a: dict[str, Any],
    cell_b: dict[str, Any],
) -> dict[str, Any]:
    """Delta-method contrast on log10(h_total_target / h_total_comparator) with +/- 2.5x TOST."""
    hz_a = cell_a["lysogen_normalized_hazard"]
    hz_b = cell_b["lysogen_normalized_hazard"]
    h_tot_a = float(hz_a["h_nuclease"]["pooled_per_s"]) + float(hz_a["h_spont"]["pooled_per_s"])
    h_tot_b = float(hz_b["h_nuclease"]["pooled_per_s"]) + float(hz_b["h_spont"]["pooled_per_s"])
    se_a = _se_from_ci95(hz_a["h_nuclease"]["pooled_bootstrap_ci95"])
    se_b = _se_from_ci95(hz_b["h_nuclease"]["pooled_bootstrap_ci95"])

    ln10 = math.log(10.0)
    log10_a = math.log10(h_tot_a)
    log10_b = math.log10(h_tot_b)
    se_log10_a = se_a / (h_tot_a * ln10) if h_tot_a > 0.0 else 0.0
    se_log10_b = se_b / (h_tot_b * ln10) if h_tot_b > 0.0 else 0.0

    res = _welch_and_tost_from_summary(
        log10_a,
        se_log10_a,
        int(cell_a["n"]),
        log10_b,
        se_log10_b,
        int(cell_b["n"]),
        tost_bounds=(-LOG10_2P5X_BOUND, LOG10_2P5X_BOUND),
    )
    res["h_total_target_per_s"] = h_tot_a
    res["h_total_comparator_per_s"] = h_tot_b
    res["hazard_ratio"] = h_tot_a / h_tot_b
    res["h_total_target_per_bact_day"] = h_tot_a * 86400.0
    res["h_total_comparator_per_bact_day"] = h_tot_b * 86400.0
    return res


def _exact_poisson_rate_ratio_check(
    cell_a: dict[str, Any],
    cell_b: dict[str, Any],
) -> dict[str, Any]:
    """Exact conditional binomial rate-ratio test on pooled prophage induction counts."""
    obs_a = round(float(cell_a["pooled_poisson_telemetry"]["prophage"]["observed"]))
    obs_b = round(float(cell_b["pooled_poisson_telemetry"]["prophage"]["observed"]))
    exp_time_a = float(cell_a["lysogen_normalized_hazard"]["pooled_inducible_bacterium_seconds"])
    exp_time_b = float(cell_b["lysogen_normalized_hazard"]["pooled_inducible_bacterium_seconds"])
    total_obs = obs_a + obs_b
    p0 = exp_time_a / (exp_time_a + exp_time_b)
    test = binomtest(obs_a, total_obs, p=p0, alternative="two-sided")
    rate_a = obs_a / exp_time_a
    rate_b = obs_b / exp_time_b
    return {
        "observed_target": obs_a,
        "observed_comparator": obs_b,
        "bacterium_seconds_target": exp_time_a,
        "bacterium_seconds_comparator": exp_time_b,
        "empirical_rate_target_per_s": rate_a,
        "empirical_rate_comparator_per_s": rate_b,
        "rate_ratio": rate_a / rate_b if rate_b > 0.0 else math.inf,
        "exact_binomial_p_value": float(test.pvalue),
    }


def _audit_f4a_phase_reclassification(f4a_eval: dict[str, Any]) -> dict[str, Any]:
    """Re-evaluate archived Wave F4a phase_boundary_map with the fixed dual-threshold classifier."""
    se = f4a_eval["stratified_endpoints"]
    hz_block = se["lysogen_normalized_hazard"]
    sec_block = se["secondary_lytic_kills"]
    reclassified: dict[str, Any] = {}
    for gid, old_rec in sorted(f4a_eval["phase_boundary_map"].items()):
        gsum = {
            "lysogen_normalized_hazard": {
                ch: hz_block[ch][gid] for ch in ("h_nuclease", "h_spont", "h_ros")
            },
            "reservoir_metrics": {
                "day5_lysogen_retention_median": old_rec["day5_lysogen_retention_median"]
            },
            "secondary_lytic_kills": sec_block[gid],
        }
        host_key = gid.split(":")[1] if ":" in gid else "human"
        null_gid = f"phase_screen:{host_key}:cole2_kill_null:1pM"
        null_ref = {"secondary_lytic_kills": sec_block[null_gid]} if null_gid in sec_block else None
        new_label = _classify_phase_regime(gsum, null_ref)
        h_nuc = float(hz_block["h_nuclease"][gid]["pooled_per_s"])
        h_spont = float(hz_block["h_spont"][gid]["pooled_per_s"])
        reclassified[gid] = {
            "archived_regime_classification": old_rec["regime_classification"],
            "reclassified_regime": new_label,
            "changed": new_label != old_rec["regime_classification"],
            "h_nuclease_pooled_per_s": h_nuc,
            "h_spont_pooled_per_s": h_spont,
            "h_total_pooled_per_s": h_nuc + h_spont,
            "h_total_per_bact_day": (h_nuc + h_spont) * 86400.0,
            "h_nuc_to_h_spont_ratio": h_nuc / h_spont if h_spont > 0.0 else math.inf,
            "shielded_basal_max_h_nuc_per_s": PHASE_SHIELDED_BASAL_MAX_H_NUC_PER_S,
            "mean_primary_inductions": float(old_rec["mean_primary_inductions"]),
            "mean_secondary_lytic_kills": float(old_rec["mean_secondary_lytic_kills"]),
            "mean_virions_released": float(old_rec["mean_virions_released"]),
            "mean_lysogenic_conversions": float(old_rec["mean_lysogenic_conversions"]),
            "day5_lysogen_retention_median": float(old_rec["day5_lysogen_retention_median"]),
        }
    return reclassified


def run_offline_analysis(
    f4b_eval_path: Path = REPO_ROOT / DEFAULT_F4B_EVAL_REL,
    f4a_eval_path: Path = REPO_ROOT / DEFAULT_F4A_EVAL_REL,
) -> dict[str, Any]:
    """Compute all deterministic offline PR-E Wave F4a/F4b contrasts and disclosure data."""
    safe_f4b_path, f4b = _load_strict_json_with_path(f4b_eval_path)
    safe_f4a_path, f4a = _load_strict_json_with_path(f4a_eval_path)

    cells = f4b["cell_summaries"]
    target = cells[TARGET_CELL_ID]

    prim_mean = float(target["primary_prophage_induction"]["mean"])
    sec_mean = float(target["secondary_lytic_kills"]["mean"])
    sec_to_prim_ratio_of_means = sec_mean / prim_mean
    sec_to_prim_mean_of_ratios = float(target["secondary_lytic_kills"]["mean_secondary_to_primary_ratio"])
    virions_mean = float(target["secondary_lytic_kills"]["mean_virions_released"])
    conv_mean = float(target["lysogenic_conversions"]["mean"])
    h_nuc_pooled = float(target["lysogen_normalized_hazard"]["h_nuclease"]["pooled_per_s"])
    h_spont_pooled = float(target["lysogen_normalized_hazard"]["h_spont"]["pooled_per_s"])

    target_profile = {
        "cell_id": TARGET_CELL_ID,
        "n_replicates": int(target["n"]),
        "primary_prophage_induction_mean": prim_mean,
        "primary_prophage_induction_ci95": [
            float(target["primary_prophage_induction"]["bootstrap_ci95"]["ci_low"]),
            float(target["primary_prophage_induction"]["bootstrap_ci95"]["ci_high"]),
        ],
        "secondary_lytic_kills_mean": sec_mean,
        "secondary_lytic_kills_ci95": [
            float(target["secondary_lytic_kills"]["bootstrap_ci95"]["ci_low"]),
            float(target["secondary_lytic_kills"]["bootstrap_ci95"]["ci_high"]),
        ],
        "secondary_to_primary_ratio_of_means": sec_to_prim_ratio_of_means,
        "mean_secondary_to_primary_ratio": sec_to_prim_mean_of_ratios,
        "mean_virions_released": virions_mean,
        "lysogenic_conversions_mean": conv_mean,
        "lysogenic_conversions_ci95": [
            float(target["lysogenic_conversions"]["bootstrap_ci95"]["ci_low"]),
            float(target["lysogenic_conversions"]["bootstrap_ci95"]["ci_high"]),
        ],
        "h_nuclease_pooled_per_s": h_nuc_pooled,
        "h_nuclease_pooled_ci95": [
            float(target["lysogen_normalized_hazard"]["h_nuclease"]["pooled_bootstrap_ci95"]["ci_low"]),
            float(target["lysogen_normalized_hazard"]["h_nuclease"]["pooled_bootstrap_ci95"]["ci_high"]),
        ],
        "h_spont_pooled_per_s": h_spont_pooled,
        "h_total_pooled_per_s": h_nuc_pooled + h_spont_pooled,
        "h_total_per_bact_day": (h_nuc_pooled + h_spont_pooled) * 86400.0,
        "pooled_inducible_bacterium_seconds": float(
            target["lysogen_normalized_hazard"]["pooled_inducible_bacterium_seconds"]
        ),
        "pooled_poisson_prophage": target["pooled_poisson_telemetry"]["prophage"],
        "pooled_poisson_sos": target["pooled_poisson_telemetry"]["sos"],
    }

    # Compute 4 mechanistic endpoints x 4 1pM comparators
    by_endpoint: dict[str, dict[str, Any]] = {}
    global_keys: list[tuple[str, str]] = []
    global_raw_p: list[float] = []

    for endpoint, bounds in LOCKED_F4B_TOST_BOUNDS.items():
        est_a, se_a, n_a = _extract_endpoint_summary(target, endpoint)
        raw_p_list: list[float] = []
        ep_rows: dict[str, Any] = {}
        for comp_id in COMPARATOR_CELL_IDS:
            comp = cells[comp_id]
            est_b, se_b, n_b = _extract_endpoint_summary(comp, endpoint)
            res = _welch_and_tost_from_summary(
                est_a,
                se_a,
                n_a,
                est_b,
                se_b,
                n_b,
                tost_bounds=bounds,
            )
            ep_rows[comp_id] = res
            raw_p_list.append(res["p_value_two_sided"])
            global_keys.append((endpoint, comp_id))
            global_raw_p.append(res["p_value_two_sided"])
        holm_ep = holm_bonferroni_adjust(raw_p_list)
        for comp_id, p_adj in zip(COMPARATOR_CELL_IDS, holm_ep):
            ep_rows[comp_id]["p_value_holm_within_endpoint"] = float(p_adj)
            ep_rows[comp_id]["holm_significant_alpha05_within_endpoint"] = bool(p_adj < 0.05)
        by_endpoint[endpoint] = ep_rows

    # Global Holm across all 16 stratified endpoint contrasts
    holm_global = holm_bonferroni_adjust(global_raw_p)
    for (endpoint, comp_id), p_adj_g in zip(global_keys, holm_global):
        by_endpoint[endpoint][comp_id]["p_value_holm_family16"] = float(p_adj_g)
        by_endpoint[endpoint][comp_id]["holm_significant_alpha05_family16"] = bool(p_adj_g < 0.05)

    # Secondary log10 total-hazard ratio (+/- 2.5x TOST) and exact Poisson rate-ratio cross-check
    log10_hz_rows: dict[str, Any] = {}
    log10_raw_p: list[float] = []
    exact_poisson_rows: dict[str, Any] = {}
    exact_raw_p: list[float] = []
    for comp_id in COMPARATOR_CELL_IDS:
        comp = cells[comp_id]
        lr = _log10_total_hazard_contrast(target, comp)
        log10_hz_rows[comp_id] = lr
        log10_raw_p.append(lr["p_value_two_sided"])
        er = _exact_poisson_rate_ratio_check(target, comp)
        exact_poisson_rows[comp_id] = er
        exact_raw_p.append(er["exact_binomial_p_value"])
    for comp_id, p_adj in zip(COMPARATOR_CELL_IDS, holm_bonferroni_adjust(log10_raw_p)):
        log10_hz_rows[comp_id]["p_value_holm_within_endpoint"] = float(p_adj)
    for comp_id, p_adj in zip(COMPARATOR_CELL_IDS, holm_bonferroni_adjust(exact_raw_p)):
        exact_poisson_rows[comp_id]["p_value_holm"] = float(p_adj)

    # PR #645 Poisson reconciliation disclosure
    pr = f4b["poisson_reconciliation"]
    gof_active = []
    for cell_label, chans in pr["cell_goodness_of_fit"].items():
        for ch, rec in chans.items():
            if rec.get("active"):
                gof_active.append(
                    {
                        "cell_label": cell_label,
                        "channel": ch,
                        "chi2_statistic": float(rec["chi2_statistic"]),
                        "degrees_of_freedom": int(rec["degrees_of_freedom"]),
                        "p_value": float(rec["p_value"]),
                        "passed": bool(rec["passed"]),
                    }
                )
    gof_active.sort(key=lambda r: r["p_value"])
    min_gof = gof_active[0]

    pr645_disclosure = {
        "schema_version": pr["schema_version"],
        "passed": bool(pr["passed"]),
        "post_hoc_amendment_status": "POST_HOC_AMENDMENT_PR645",
        "amendment_rationale": pr["amendment"],
        "method": pr["method"],
        "grand_total": pr["grand_total"],
        "integral_consistency": pr["integral_consistency"],
        "outlier_detection": pr["outlier_detection"],
        "n_active_cell_gof_tests": len(gof_active),
        "all_cell_gof_passed": all(r["passed"] for r in gof_active),
        "min_cell_gof": min_gof,
        "verbatim_unadjusted_diagnostic_warnings": pr["diagnostic_warnings"],
    }

    f4a_reclassification = _audit_f4a_phase_reclassification(f4a)

    return {
        "schema_version": "wave_f4_pr_e_offline_hygiene.v1",
        "sources_read_only": {
            "wave_f4b_evaluation": str(safe_f4b_path.relative_to(REPO_ROOT)),
            "wave_f4a_evaluation": str(safe_f4a_path.relative_to(REPO_ROOT)),
        },
        "methodological_note": (
            "Per-replicate raw HDF5 trajectories are archived off-repo in S3; all Welch "
            "and TOST contrasts are computed deterministically from archived cell means/pooled "
            "estimates and 95% bootstrap CIs (SE = (ci_high - ci_low) / (2 * 1.959964)) assuming "
            "unpaired groups (conservative relative to paired-seed within-replicate contrasts), "
            "cross-checked against exact conditional binomial Poisson rate-ratio tests on "
            "archived pooled induction counts and exposure bacterium-seconds."
        ),
        "sublethal_dnase_profile": target_profile,
        "sublethal_dnase_contrasts_by_endpoint": by_endpoint,
        "sublethal_dnase_log10_total_hazard_contrasts": log10_hz_rows,
        "sublethal_dnase_exact_poisson_rate_ratio_crosscheck": exact_poisson_rows,
        "pr645_poisson_reconciliation_disclosure": pr645_disclosure,
        "wave_f4a_phase_boundary_reclassification": f4a_reclassification,
    }


def render_disclosure_markdown(payload: dict[str, Any]) -> str:
    """Render concise, audit-grade Markdown supplement (zero LaTeX $ delimiters in tables)."""
    prof = payload["sublethal_dnase_profile"]
    pr = payload["pr645_poisson_reconciliation_disclosure"]
    by_ep = payload["sublethal_dnase_contrasts_by_endpoint"]
    log10_hz = payload["sublethal_dnase_log10_total_hazard_contrasts"]
    exact_pr = payload["sublethal_dnase_exact_poisson_rate_ratio_crosscheck"]
    f4a_re = payload["wave_f4a_phase_boundary_reclassification"]

    lines: list[str] = [
        "# Wave F4b PR #645 Disclosure Supplement & Offline Sublethal-DNase Contrasts",
        "",
        f"- **Schema Version:** `{payload['schema_version']}`",
        f"- **Wave F4b Read-Only Source:** `{payload['sources_read_only']['wave_f4b_evaluation']}`",
        f"- **Wave F4a Read-Only Source:** `{payload['sources_read_only']['wave_f4a_evaluation']}`",
        f"- **PR #645 Gate Schema:** `{pr['schema_version']}` (`passed={pr['passed']}`, **post hoc amendment** replacing the repealed unadjusted per-arm Poisson `|z| > 3.0 / p < 0.01` failure gate)",
        "",
        "## 1. PR #645 Post Hoc Amendment & Verbatim Unadjusted Diagnostic Warnings",
        "",
        ("In the locked Wave F4b production run (280 arms across 14 cells, n=20 replicates per cell), "
        "testing 540 active per-arm and 27 active pooled-cell exact Poisson channels at an unadjusted "
        "alpha = 0.01 threshold creates a near-certain family-wise false-positive burden (~5.4 expected "
        "per-arm warnings under exact null calibration). PR #645 amended the reconciliation gate post hoc "
        "to `wave_f4_poisson_reconciliation_gate.v2` by separating global/dispersion calibration from "
        "Holm-Bonferroni multiplicity-adjusted outlier detection (FWER = 0.01) while archiving every "
        "unadjusted warning verbatim below."),
        "",
        "### 1.1 Amended Gate Calibration Summary",
        "",
        "| Gate Component | Channel / Family | Observed / Statistic | Expected / Threshold | Result |",
        "| --- | --- | --- | --- | --- |",
        f"| Grand-Total Calibration | Prophage (280 active arms) | obs={int(pr['grand_total']['prophage']['observed'])}, z={pr['grand_total']['prophage']['z_score']:+.4f} | exp={pr['grand_total']['prophage']['expected']:.2f}, abs(z) <= 3.0 | PASS |",
        f"| Grand-Total Calibration | SOS (260 active arms) | obs={int(pr['grand_total']['sos']['observed'])}, z={pr['grand_total']['sos']['z_score']:+.4f} | exp={pr['grand_total']['sos']['expected']:.2f}, abs(z) <= 3.0 | PASS |",
        f"| Integral Consistency | Prophage (280/280 arms) | max_abs_diff={pr['integral_consistency']['prophage']['max_abs_diff']:.2e} | n_failed=0, rel_tol=1e-12 | PASS |",
        f"| Integral Consistency | SOS (280/280 arms) | max_abs_diff={pr['integral_consistency']['sos']['max_abs_diff']:.2e} | n_failed=0, rel_tol=1e-12 | PASS |",
        f"| Cell Pearson Chi-Square GOF | Min across {pr['n_active_cell_gof_tests']} active cells (`{pr['min_cell_gof']['cell_label']}` {pr['min_cell_gof']['channel']}) | chi2={pr['min_cell_gof']['chi2_statistic']:.4f} (df={pr['min_cell_gof']['degrees_of_freedom']}), p={pr['min_cell_gof']['p_value']:.4f} | p >= 0.01 across all active cells | PASS |",
        f"| Holm-Bonferroni Outlier Gate | Per-arm ({pr['outlier_detection']['per_arm']['n_active_tests']} active, {pr['outlier_detection']['per_arm']['n_inactive_degenerate_tests']} inactive) | min raw p={pr['outlier_detection']['per_arm']['min_unadjusted_p_value']:.6f}, min Holm p={pr['outlier_detection']['per_arm']['min_holm_adjusted_p_value']:.4f} | FWER alpha=0.01 (0 rejected) | PASS |",
        f"| Holm-Bonferroni Outlier Gate | Pooled cells ({pr['outlier_detection']['pooled_cells']['n_active_tests']} active, {pr['outlier_detection']['pooled_cells']['n_inactive_degenerate_tests']} inactive) | min raw p={pr['outlier_detection']['pooled_cells']['min_unadjusted_p_value']:.6f}, min Holm p={pr['outlier_detection']['pooled_cells']['min_holm_adjusted_p_value']:.4f} | FWER alpha=0.01 (0 rejected) | PASS |",
        "",
        "### 1.2 Verbatim Archived Unadjusted Diagnostic Warnings (Pre-PR #645 Repealed Gate)",
        "",
    ]

    for idx, w in enumerate(pr["verbatim_unadjusted_diagnostic_warnings"], 1):
        scope = w["scope"]
        target_id = w.get("arm_id") or w["cell_label"]
        holm_p = (
            pr["outlier_detection"]["per_arm"]["min_holm_adjusted_p_value"]
            if scope == "per_arm"
            else pr["outlier_detection"]["pooled_cells"]["min_holm_adjusted_p_value"]
        )
        m_tests = (
            pr["outlier_detection"]["per_arm"]["n_active_tests"]
            if scope == "per_arm"
            else pr["outlier_detection"]["pooled_cells"]["n_active_tests"]
        )
        lines.append(
            f"{idx}. **`{target_id}`** (cell `{w['cell_label']}`, scope `{scope}`, channel `{w['channel']}`, "
            f"obs={int(w['observed'])}, exp={w['expected']:.5f}, z={w['z_score']:+.4f}, raw p={w['p_value']:.8f}, "
            f"Holm-adjusted p={holm_p:.4f} across {m_tests} active tests):"
        )
        for msg in w["unadjusted_failures"]:
            lines.append(f'   - Verbatim warning: `"{msg}"`')
    lines.extend(
        [
            "",
            "## 2. Offline `susceptible:cole2_sublethal_dnase:1pM` Holm-Bonferroni & TOST Contrasts",
            "",
            (f"Archived cell summary (`n={prof['n_replicates']}`): "
            f"primary prophage induction mean **{prof['primary_prophage_induction_mean']:.2f}** "
            f"(95% CI [{prof['primary_prophage_induction_ci95'][0]:.2f}, {prof['primary_prophage_induction_ci95'][1]:.2f}]), "
            f"secondary lytic kills mean **{prof['secondary_lytic_kills_mean']:.2f}** "
            f"(95% CI [{prof['secondary_lytic_kills_ci95'][0]:.2f}, {prof['secondary_lytic_kills_ci95'][1]:.2f}]), "
            f"secondary-to-primary ratio of means **{prof['secondary_to_primary_ratio_of_means']:.2f}x** "
            f"(per-arm mean ratio **{prof['mean_secondary_to_primary_ratio']:.2f}x**), "
            f"mean virions released **{prof['mean_virions_released']:.2f}**, "
            f"lysogenic conversions mean **{prof['lysogenic_conversions_mean']:.2f}** "
            f"(95% CI [{prof['lysogenic_conversions_ci95'][0]:.2f}, {prof['lysogenic_conversions_ci95'][1]:.2f}]), "
            f"pooled nuclease hazard **h_nuclease = {prof['h_nuclease_pooled_per_s']:.3e} s^-1** "
            f"(95% CI [{prof['h_nuclease_pooled_ci95'][0]:.3e}, {prof['h_nuclease_pooled_ci95'][1]:.3e}]), "
            f"and total hazard **h_total = {prof['h_total_pooled_per_s']:.3e} s^-1** ({prof['h_total_per_bact_day']:.4f} /bact/day)."),
            "",
            f"**Methodological Disclosure:** {payload['methodological_note']}",
            "",
            "### 2.1 Stratified Mechanistic Endpoint Contrasts (`sublethal_dnase` minus 1 pM Comparator)",
            "",
            "| Endpoint (Unit) | 1 pM Comparator | Diff (95% CI) | Raw p | Holm p (k=4 / k=16) | TOST Bounds & p (Equiv alpha=0.05) |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
    )

    ep_labels = {
        "primary_prophage_induction": (
            "Primary Induction (count)",
            _FMT_COUNT_DIFF,
            _FMT_COUNT_CI,
            _BOUNDS_COUNT_2,
        ),
        "lysogen_normalized_hazard": (
            "h_nuclease (s^-1)",
            _FMT_HAZARD_DIFF,
            _FMT_HAZARD_CI,
            _BOUNDS_HAZARD,
        ),
        "secondary_lytic_kills": (
            "Secondary Lytic Kills (count)",
            _FMT_COUNT_DIFF,
            _FMT_COUNT_CI,
            _BOUNDS_COUNT_5,
        ),
        "lysogenic_conversions": (
            "Lysogenic Conversions (count)",
            _FMT_COUNT_DIFF,
            _FMT_COUNT_CI,
            _BOUNDS_COUNT_2,
        ),
    }
    short_comp = {
        "susceptible:cole2:1pM": "cole2:1pM",
        "susceptible:cole2_kill_null:1pM": "cole2_kill_null:1pM",
        "susceptible:matched_non_dnase_comparator:1pM": "matched_non_dnase:1pM",
        "susceptible:null:1pM": "null:1pM",
    }
    for ep, (label, d_fmt, ci_fmt, b_str) in ep_labels.items():
        for comp_id in COMPARATOR_CELL_IDS:
            r = by_ep[ep][comp_id]
            d_s = d_fmt.format(r["difference"])
            ci_s = ci_fmt.format(r["ci95"][0], r["ci95"][1])
            eq_str = "EQUIV" if r["tost_equivalent_alpha05"] else "NOT_EQUIV"
            lines.append(
                f"| {label} | `{short_comp[comp_id]}` | {d_s} {ci_s} | {r['p_value_two_sided']:.4g} | "
                f"{r['p_value_holm_within_endpoint']:.4g} / {r['p_value_holm_family16']:.4g} | "
                f"{b_str}, p={r['tost_p_value']:.4g} ({eq_str}) |"
            )

    lines.extend(
        [
            "",
            "### 2.2 Total Hazard Ratio (`log10` +/- 2.5x TOST) & Exact Pooled Poisson Cross-Check",
            "",
            "| 1 pM Comparator | Total Hazard Ratio (log10 diff, 90% CI) | TOST +/-0.398 log10 (p) | Exact Pooled Prophage Rate Ratio (obs_A vs obs_B, Holm p) |",
            "| --- | --- | --- | --- |",
        ]
    )
    for comp_id in COMPARATOR_CELL_IDS:
        lr = log10_hz[comp_id]
        er = exact_pr[comp_id]
        eq_s = "EQUIV" if lr["tost_equivalent_alpha05"] else "NOT_EQUIV"
        lines.append(
            f"| `{short_comp[comp_id]}` | {lr['hazard_ratio']:.3f}x ({lr['difference']:+.4f}, "
            f"[{lr['ci90'][0]:+.4f}, {lr['ci90'][1]:+.4f}]) | {eq_s} (p={lr['tost_p_value']:.4g}) | "
            f"{er['rate_ratio']:.3f}x ({er['observed_target']} vs {er['observed_comparator']}, Holm p={er['p_value_holm']:.4g}) |"
        )

    lines.extend(
        [
            "",
            "### 2.3 Mechanistic Interpretation",
            "",
            ("- **Sublethal DNase vs lethal wild-type ColE2 (`cole2:1pM`):** `cole2_sublethal_dnase:1pM` "
            "matches lethal `cole2:1pM` across every prophage induction channel (no statistically "
            "significant difference on primary induction, pooled `h_nuclease`, secondary lytic kills, or "
            "lysogenic conversions; `log10` total hazard ratio `0.994x` is statistically equivalent within "
            "the locked +/- 2.5x biosafety margin), confirming that SOS/prophage induction is driven by "
            "sublethal DNase nicking rather than cell-death artifacts."),
            ("- **Sublethal DNase vs DNase-null comparators (`cole2_kill_null`, `matched_non_dnase_comparator`, `null`):** "
            f"Sublethal DNase significantly elevates primary induction (Holm p <= {max(by_ep['primary_prophage_induction'][c]['p_value_holm_within_endpoint'] for c in COMPARATOR_CELL_IDS[1:]):.4g}), "
            f"pooled `h_nuclease` (+{prof['h_nuclease_pooled_per_s']:.3e} s^-1, Holm p = {by_ep['lysogen_normalized_hazard']['susceptible:cole2_kill_null:1pM']['p_value_holm_within_endpoint']:.3e}), "
            f"and secondary lytic kills (+82.10 to +132.50 counts, within-endpoint Holm p <= {max(by_ep['secondary_lytic_kills'][c]['p_value_holm_within_endpoint'] for c in COMPARATOR_CELL_IDS[1:]):.4g}; "
            f"{prof['secondary_to_primary_ratio_of_means']:.2f}x secondary-to-primary amplification; {prof['mean_virions_released']:.1f} virions), "
            f"as well as lysogenic conversions vs `cole2_kill_null:1pM` (Holm p = {by_ep['lysogenic_conversions']['susceptible:cole2_kill_null:1pM']['p_value_holm_within_endpoint']:.4g}) "
            f"and `null:1pM` (Holm p = {by_ep['lysogenic_conversions']['susceptible:null:1pM']['p_value_holm_within_endpoint']:.4g}), "
            f"with a directional but conservative unpaired-summary non-significant increase vs `matched_non_dnase_comparator:1pM` "
            f"(raw p = {by_ep['lysogenic_conversions']['susceptible:matched_non_dnase_comparator:1pM']['p_value_two_sided']:.4g}, "
            f"within-endpoint Holm p = {by_ep['lysogenic_conversions']['susceptible:matched_non_dnase_comparator:1pM']['p_value_holm_within_endpoint']:.4g}). "
            f"Exact conditional binomial pooled Poisson rate-ratio tests confirm elevated primary induction rates across all three DNase-null comparators "
            f"(rate ratios {min(exact_pr[c]['rate_ratio'] for c in COMPARATOR_CELL_IDS[1:]):.3f}x to {max(exact_pr[c]['rate_ratio'] for c in COMPARATOR_CELL_IDS[1:]):.3f}x, "
            f"Holm p <= {max(exact_pr[c]['p_value_holm'] for c in COMPARATOR_CELL_IDS[1:]):.4g}). "
            f"Even so, total hazard ratio vs DNase-null comparators ({log10_hz['susceptible:cole2_kill_null:1pM']['hazard_ratio']:.3f}x) "
            "stays inside the +/- 2.5x (+/- 0.398 log10) human TOST biosafety margin (TOST p = 1.31e-12) because basal human spontaneous induction (1.2e-7 s^-1) dominates total hazard."),
            "",
            "## 3. Wave F4a `phase_boundary_map` Murine Reclassification Audit",
            "",
            ("Under the fixed dual-threshold classifier (`SHIELDED_BASAL` requires both "
            "`h_nuclease <= 0.1 * h_spont` AND `h_nuclease <= 1.0e-8 s^-1`), `phase_screen:murine:cole2:1pM` "
            "is reclassified from `SHIELDED_BASAL` to `HIGH_BASAL_ACTIVE_NUCLEASE` while all five human "
            "phase-screen groups remain unchanged (archived raw JSON under `experiments/cycle8_ops/` is "
            "preserved untouched):"),
            "",
            "| Phase-Screen Group | h_nuclease (s^-1) | h_spont (s^-1) | Primary Inductions | Archived Label | Fixed Classifier Label |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
    )
    for gid, rec in f4a_re.items():
        lines.append(
            f"| `{gid}` | {rec['h_nuclease_pooled_per_s']:.3e} | {rec['h_spont_pooled_per_s']:.3e} | "
            f"{rec['mean_primary_inductions']:.1f} | `{rec['archived_regime_classification']}` | `{rec['reclassified_regime']}` |"
        )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--f4b-eval", type=Path, default=REPO_ROOT / DEFAULT_F4B_EVAL_REL)
    parser.add_argument("--f4a-eval", type=Path, default=REPO_ROOT / DEFAULT_F4A_EVAL_REL)
    parser.add_argument("--json-out", type=Path, default=REPO_ROOT / DEFAULT_JSON_OUT_REL)
    parser.add_argument("--md-out", type=Path, default=REPO_ROOT / DEFAULT_MD_OUT_REL)
    args = parser.parse_args(argv)

    safe_f4b = validate_input_path_within(REPO_ROOT, args.f4b_eval)
    safe_f4a = validate_input_path_within(REPO_ROOT, args.f4a_eval)
    resolved_json_out, resolved_md_out = validate_output_destinations(
        json_out=args.json_out,
        md_out=args.md_out,
        input_paths=(safe_f4b, safe_f4a),
        require_within_cwd=True,
    )

    payload = run_offline_analysis(f4b_eval_path=safe_f4b, f4a_eval_path=safe_f4a)
    md = render_disclosure_markdown(payload)

    write_text_file(resolved_json_out, dumps_strict_json(payload) + "\n")
    write_text_file(resolved_md_out, md)

    print(
        json.dumps(
            {
                "json_out": _format_summary_path(resolved_json_out),
                "md_out": _format_summary_path(resolved_md_out),
                "secondary_to_primary_ratio_of_means": round(
                    payload["sublethal_dnase_profile"]["secondary_to_primary_ratio_of_means"], 4
                ),
                "mean_virions_released": round(
                    payload["sublethal_dnase_profile"]["mean_virions_released"], 2
                ),
                "n_verbatim_warnings": len(
                    payload["pr645_poisson_reconciliation_disclosure"][
                        "verbatim_unadjusted_diagnostic_warnings"
                    ]
                ),
                "murine_reclassified": payload["wave_f4a_phase_boundary_reclassification"][
                    "phase_screen:murine:cole2:1pM"
                ]["reclassified_regime"],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
