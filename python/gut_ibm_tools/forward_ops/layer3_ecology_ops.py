"""Layer-3 Track C ecological & colicin-kinetics forward operators.

Provides fail-closed scorers consuming per-strain C/S/R census, explicit
``/stool/`` flux, luminal toxin trajectories, and per-mechanism death telemetry
for held-out benchmarks:

- ``TR-12``: Barnes, Sidhu & Gordon 2007 (DOI:10.1099/mic.0.2007/007120-0)
- ``HOST-ECO-01``: Abraham, Gordon et al. 2012 (DOI:10.1128/aem.01688-12)
- ``COL-04``: Ghazaryan et al. 2019 (DOI:10.3390/microorganisms7110564)
- ``KIN-COL-09``: Majeed, Gillor, Kerr & Riley 2010 (DOI:10.1038/ismej.2010.90)
- ``KIN-COL-10``: Gordon, Riley & Pinou 1998 (DOI:10.1099/00221287-144-8-2233)
- ``KIN-COL-11``: Bosak et al. 2018 (DOI:10.1038/s41598-018-30729-7)
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy.stats import spearmanr


def _as_1d_float(values: Sequence[float] | np.ndarray, name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim != 1 or arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be a non-empty 1D array of finite numbers")
    return arr


def score_tr12_turnover_gradient(
    host_transit_h: Sequence[float] | np.ndarray,
    producer_frequencies: Sequence[float] | np.ndarray,
    *,
    empirical_switch_tau_h: float = 3.96,
) -> dict[str, Any]:
    """Score cross-host transit-time vs colicin-producer frequency gradient (TR-12).

    Evaluates Spearman rank correlation and regime contrast across the Barnes,
    Sidhu & Gordon 2007 stochastic switch threshold (``tau = 3.96 h``).
    Fails closed on fewer than 3 hosts, non-positive transit times, out-of-range
    frequencies, or degenerate constant inputs.
    """
    transit = _as_1d_float(host_transit_h, "host_transit_h")
    freq = _as_1d_float(producer_frequencies, "producer_frequencies")
    if transit.shape != freq.shape or transit.size < 3:
        raise ValueError(
            "host_transit_h and producer_frequencies must have identical length >= 3"
        )
    if np.any(transit <= 0.0):
        raise ValueError("host_transit_h values must be strictly positive")
    if np.any((freq < 0.0) | (freq > 1.0)):
        raise ValueError("producer_frequencies must lie in [0, 1]")
    if float(np.ptp(transit)) <= 1.0e-12:
        raise ValueError("host_transit_h must span distinct transit regimes")
    if not np.isfinite(empirical_switch_tau_h) or empirical_switch_tau_h <= 0.0:
        raise ValueError("empirical_switch_tau_h must be finite and positive")

    if float(np.ptp(freq)) <= 1.0e-12:
        rho, pval = 0.0, 1.0
    else:
        res = spearmanr(transit, freq)
        rho = float(res.statistic)
        pval = float(res.pvalue)

    fast_mask = transit < empirical_switch_tau_h
    slow_mask = ~fast_mask
    fast_mean = float(np.mean(freq[fast_mask])) if np.any(fast_mask) else None
    slow_mean = float(np.mean(freq[slow_mask])) if np.any(slow_mask) else None
    switch_delta = (
        float(slow_mean - fast_mean)
        if fast_mean is not None and slow_mean is not None
        else None
    )

    return {
        "n_hosts": int(transit.size),
        "spearman_rho": rho,
        "spearman_p_value": pval,
        "monotone_positive_gradient": bool(rho > 0.0),
        "empirical_switch_tau_h": float(empirical_switch_tau_h),
        "fast_transit_mean_producer_freq": fast_mean,
        "slow_transit_mean_producer_freq": slow_mean,
        "switch_delta_slow_minus_fast": switch_delta,
        "quantitative_threshold_status": "pending_wave_f1_t_unit_patch_recalibration",
        "target_ids": ["TR-12"],
    }


def score_host_eco01_porcine_amova(
    regional_strain_counts: np.ndarray | Sequence[Sequence[Sequence[float]]],
    *,
    region_names: tuple[str, ...] = ("cecum", "transverse", "descending"),
    producer_indices: tuple[int, ...] | None = None,
    empirical_amova_target_pct: float = 25.3,
) -> dict[str, Any]:
    """Compute regional AMOVA variance partitioning & ColE2 gradient (HOST-ECO-01).

    Expects ``regional_strain_counts`` with shape ``(n_hosts, n_regions, n_strains)``
    from per-region mucosa/lumen strain census (Abraham, Gordon et al. 2012,
    target regional AMOVA variance ``25.3%``). Fails closed on zero-count
    samples or zero total compositional variance.
    """
    counts = np.asarray(regional_strain_counts, dtype=np.float64)
    if counts.ndim != 3:
        raise ValueError(
            "regional_strain_counts must be 3D (n_hosts, n_regions, n_strains)"
        )
    n_hosts, n_regions, n_strains = counts.shape
    if n_hosts < 2 or n_regions < 2 or n_strains < 2:
        raise ValueError("HOST-ECO-01 AMOVA requires n_hosts>=2, n_regions>=2, n_strains>=2")
    if len(region_names) != n_regions:
        raise ValueError(
            f"region_names length ({len(region_names)}) must match n_regions ({n_regions})"
        )
    if not np.all(np.isfinite(counts)) or np.any(counts < 0.0):
        raise ValueError("regional_strain_counts must be finite and non-negative")

    totals = np.sum(counts, axis=2, keepdims=True)
    if np.any(totals <= 0.0):
        raise ValueError("every (host, region) sample must have positive total strain counts")
    freqs = counts / totals

    grand_mean = np.mean(freqs, axis=(0, 1))
    region_means = np.mean(freqs, axis=0)
    ss_between = float(n_hosts * np.sum((region_means - grand_mean) ** 2))
    ss_within = float(np.sum((freqs - region_means[None, :, :]) ** 2))
    ss_total = ss_between + ss_within
    if ss_total <= 0.0:
        raise ValueError("compositional variance is zero across all hosts and regions")

    df_between = n_regions - 1
    df_within = n_regions * (n_hosts - 1)
    ms_between = ss_between / float(df_between)
    ms_within = ss_within / float(df_within)
    var_between = max(0.0, (ms_between - ms_within) / float(n_hosts))
    var_within = ms_within
    var_total = var_between + var_within
    amova_pct = 100.0 * (var_between / var_total) if var_total > 0.0 else 0.0
    f_stat = float(ms_between / ms_within) if ms_within > 0.0 else float("inf")

    result: dict[str, Any] = {
        "n_hosts": int(n_hosts),
        "n_regions": int(n_regions),
        "n_strains": int(n_strains),
        "region_names": tuple(region_names),
        "regional_amova_variance_pct": float(amova_pct),
        "ss_between_fraction_pct": float(100.0 * ss_between / ss_total),
        "f_statistic": f_stat,
        "empirical_amova_target_pct": float(empirical_amova_target_pct),
        "discrepancy_pct_points": float(amova_pct - empirical_amova_target_pct),
        "target_ids": ["HOST-ECO-01"],
    }

    if producer_indices is not None:
        if not producer_indices or any(idx < 0 or idx >= n_strains for idx in producer_indices):
            raise ValueError("producer_indices must be valid non-empty strain indices")
        prod_by_region = np.mean(np.sum(freqs[:, :, list(producer_indices)], axis=2), axis=0)
        result["regional_producer_fraction"] = {
            name: float(val) for name, val in zip(region_names, prod_by_region, strict=True)
        }
        result["proximal_to_distal_producer_delta"] = float(
            prod_by_region[-1] - prod_by_region[0]
        )

    return result


def score_kin_col09_sos_induction_fraction(
    sos_lysis_deaths: float | Sequence[float] | np.ndarray,
    producer_cell_seconds: float | Sequence[float] | np.ndarray | None = None,
    *,
    producer_cells: Sequence[float] | np.ndarray | None = None,
    dt_s: float | None = None,
    basal_sos_rate_per_s: float = 1.0e-6,
) -> dict[str, Any]:
    """Estimate ColE2 SOS-induction activity via the Layer-3 SOS-lysis rate proxy (KIN-COL-09).

    Protocol-bounded scope note: Layer-3 does not simulate single-cell GFP
    operon fluorescence kinetics; this operator evaluates the realized
    ``sos_lysis_deaths / producer_cell_seconds`` hazard rate as an explicit
    SOS-lysis rate proxy for Majeed, Gillor, Kerr & Riley 2010.
    """
    deaths_arr = np.asarray(sos_lysis_deaths, dtype=np.float64)
    if deaths_arr.size == 0 or not np.all(np.isfinite(deaths_arr)) or np.any(deaths_arr < 0.0):
        raise ValueError("sos_lysis_deaths must be non-empty, finite, and non-negative")
    total_deaths = float(np.sum(deaths_arr))

    if producer_cell_seconds is not None:
        exposure_arr = np.asarray(producer_cell_seconds, dtype=np.float64)
        if exposure_arr.size == 0 or not np.all(np.isfinite(exposure_arr)) or np.any(exposure_arr < 0.0):
            raise ValueError("producer_cell_seconds must be non-empty, finite, and non-negative")
        total_exposure = float(np.sum(exposure_arr))
    elif producer_cells is not None and dt_s is not None:
        if not np.isfinite(dt_s) or dt_s <= 0.0:
            raise ValueError("dt_s must be finite and strictly positive")
        cells_arr = np.asarray(producer_cells, dtype=np.float64)
        if cells_arr.size == 0 or not np.all(np.isfinite(cells_arr)) or np.any(cells_arr < 0.0):
            raise ValueError("producer_cells must be non-empty, finite, and non-negative")
        total_exposure = float(np.sum(cells_arr) * float(dt_s))
    else:
        raise ValueError(
            "provide either producer_cell_seconds or both producer_cells and dt_s"
        )

    if total_exposure <= 0.0:
        raise ValueError("total producer_cell_seconds must be strictly positive")
    if not np.isfinite(basal_sos_rate_per_s) or basal_sos_rate_per_s <= 0.0:
        raise ValueError("basal_sos_rate_per_s must be finite and strictly positive")

    rate_per_s = total_deaths / total_exposure
    rate_per_h = rate_per_s * 3600.0
    per_hour_frac = 1.0 - math.exp(-rate_per_h)

    return {
        "total_sos_lysis_deaths": total_deaths,
        "producer_cell_seconds": total_exposure,
        "effective_sos_lysis_rate_per_s": float(rate_per_s),
        "effective_sos_lysis_rate_per_h": float(rate_per_h),
        "per_hour_lysed_fraction": float(per_hour_frac),
        "fold_above_basal": float(rate_per_s / basal_sos_rate_per_s),
        "proxy_scope": "sos_lysis_rate_proxy_not_gfp_operon_fluorescence",
        "target_ids": ["KIN-COL-09"],
    }


def score_kin_col10_csr_dynamics(
    time_days: Sequence[float] | np.ndarray,
    c_cells: Sequence[float] | np.ndarray,
    s_cells: Sequence[float] | np.ndarray,
    r_cells: Sequence[float] | np.ndarray,
    *,
    target_window_days: tuple[float, float] = (180.0, 210.0),
    empirical_c_bounds: tuple[float, float] = (0.15, 0.65),
    empirical_r_over_rs_min: float = 0.65,
) -> dict[str, Any]:
    """Score 7-month C/S/R prevalence and resistance trajectory from stool flux (KIN-COL-10).

    Evaluates terminal-window producer fraction ``C / (C + S + R)`` and
    resistance-among-non-producers ``R / (R + S)`` against Gordon, Riley & Pinou
    1998 (target ``C in [0.15, 0.65]``, ``R/(R+S) >= 0.65``). Fails closed on
    zero denominators or empty target windows.
    """
    t = _as_1d_float(time_days, "time_days")
    c = _as_1d_float(c_cells, "c_cells")
    s = _as_1d_float(s_cells, "s_cells")
    r = _as_1d_float(r_cells, "r_cells")
    if not (t.shape == c.shape == s.shape == r.shape) or t.size < 2:
        raise ValueError("time_days, c_cells, s_cells, and r_cells must share length >= 2")
    if np.any(np.diff(t) <= 0.0):
        raise ValueError("time_days must be strictly increasing")
    if np.any(c < 0.0) or np.any(s < 0.0) or np.any(r < 0.0):
        raise ValueError("C/S/R cell counts must be non-negative")

    win_lo, win_hi = float(target_window_days[0]), float(target_window_days[1])
    if win_hi < win_lo:
        raise ValueError("target_window_days must satisfy start <= end")
    mask = (t >= win_lo) & (t <= win_hi)
    if not np.any(mask):
        raise ValueError(
            f"no timepoints fall within target_window_days=[{win_lo}, {win_hi}]"
        )

    totals = c + s + r
    if np.any(totals[mask] <= 0.0):
        raise ValueError("total C + S + R count must be strictly positive in target window")

    rs_win = r[mask] + s[mask]
    if np.any(rs_win <= 0.0):
        raise ValueError("R + S count must be strictly positive in target window to score R/(R+S)")

    c_frac_win = c[mask] / totals[mask]
    s_frac_win = s[mask] / totals[mask]
    r_frac_win = r[mask] / totals[mask]
    r_over_rs_win = r[mask] / rs_win

    term_c = float(np.mean(c_frac_win))
    term_s = float(np.mean(s_frac_win))
    term_r = float(np.mean(r_frac_win))
    term_r_rs = float(np.mean(r_over_rs_win))

    return {
        "n_window_points": int(np.sum(mask)),
        "target_window_days": (win_lo, win_hi),
        "terminal_c_fraction": term_c,
        "terminal_s_fraction": term_s,
        "terminal_r_fraction": term_r,
        "terminal_r_over_rs": term_r_rs,
        "c_within_empirical_bounds": bool(
            empirical_c_bounds[0] <= term_c <= empirical_c_bounds[1]
        ),
        "r_over_rs_meets_target": bool(term_r_rs >= empirical_r_over_rs_min),
        "producer_collapsed": bool(term_c < 0.01),
        "quantitative_threshold_status": "pending_wave_f1_t_unit_patch_recalibration",
        "target_ids": ["KIN-COL-10"],
    }


def score_kin_col11_luminal_toxin_persistence(
    time_s: Sequence[float] | np.ndarray,
    lumen_toxin_mol_m3: Sequence[float] | np.ndarray,
    *,
    empirical_min_half_life_min: float = 45.0,
    min_positive_points: int = 3,
) -> dict[str, Any]:
    """Fit first-order luminal colicin protease decay half-life (KIN-COL-11).

    Protocol-bounded to first-order luminal protease inactivation against Bosak
    et al. 2018 (``t_1/2 >= 45 min``; quarantined prophage secondary lysis
    excluded). Fails closed on non-positive concentrations or non-decaying curves.
    """
    if min_positive_points < 2:
        raise ValueError("min_positive_points must be >= 2")
    t = _as_1d_float(time_s, "time_s")
    conc = _as_1d_float(lumen_toxin_mol_m3, "lumen_toxin_mol_m3")
    if t.shape != conc.shape:
        raise ValueError("time_s and lumen_toxin_mol_m3 must have identical length")
    if np.any(np.diff(t) <= 0.0):
        raise ValueError("time_s must be strictly increasing")
    if np.any(conc < 0.0):
        raise ValueError("lumen_toxin_mol_m3 must be non-negative")

    pos = conc > 0.0
    if int(np.sum(pos)) < min_positive_points:
        raise ValueError(
            f"KIN-COL-11 decay fit requires at least {min_positive_points} strictly positive points"
        )
    c_pos = conc[pos]
    if float(np.ptp(c_pos)) <= 1.0e-12 * float(np.max(c_pos)):
        raise ValueError(
            "expected positive first-order decay rate; lumen_toxin_mol_m3 series is constant"
        )
    t_pos = t[pos] - t[pos][0]
    log_c = np.log(c_pos)
    log_c_mean = float(np.mean(log_c))
    slope, intercept_centered = np.polyfit(t_pos, log_c - log_c_mean, 1)
    decay_rate_per_s = float(-slope)
    if not np.isfinite(decay_rate_per_s) or decay_rate_per_s <= 1.0e-12:
        raise ValueError(
            f"expected positive first-order decay rate, got k_decay={decay_rate_per_s:.3e} /s"
        )

    pred = slope * t_pos + (intercept_centered + log_c_mean)
    ss_res = float(np.sum((log_c - pred) ** 2))
    ss_tot = float(np.sum((log_c - float(np.mean(log_c))) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 1.0
    half_life_s = math.log(2.0) / decay_rate_per_s
    half_life_min = half_life_s / 60.0

    return {
        "n_points_fitted": int(np.sum(pos)),
        "decay_rate_per_s": decay_rate_per_s,
        "half_life_s": float(half_life_s),
        "half_life_min": float(half_life_min),
        "r_squared": float(r_squared),
        "empirical_min_half_life_min": float(empirical_min_half_life_min),
        "meets_persistence_threshold": bool(half_life_min >= empirical_min_half_life_min),
        "quarantine_note": "luminal_first_order_protease_decay_only_prophage_secondary_lysis_excluded",
        "target_ids": ["KIN-COL-11"],
    }


def score_col04_paired_advantage(
    producer_abundances: Sequence[float] | np.ndarray,
    kill_null_abundances: Sequence[float] | np.ndarray,
    *,
    empirical_log10_w: float = 0.287801729931,
) -> dict[str, Any]:
    """Score paired producer-vs-kill-null log10 abundance advantage (COL-04).

    Protocol-bounded paired comparison for Ghazaryan et al. 2019
    (DOI:10.3390/microorganisms7110564; empirical ``log10(w) ~= 0.2878`` decades).
    Fails closed on non-positive abundances or mismatched replicate arrays.
    """
    prod = _as_1d_float(producer_abundances, "producer_abundances")
    null = _as_1d_float(kill_null_abundances, "kill_null_abundances")
    if prod.shape != null.shape:
        raise ValueError("producer_abundances and kill_null_abundances must have identical length")
    if np.any(prod <= 0.0) or np.any(null <= 0.0):
        raise ValueError("paired abundances must be strictly positive for log10 ratio scoring")

    deltas = np.log10(prod / null)
    q1, med, q3 = np.percentile(deltas, [25.0, 50.0, 75.0])
    return {
        "n_replicates": int(deltas.size),
        "paired_log10_decades": deltas,
        "median_log10_decades": float(med),
        "q1_log10_decades": float(q1),
        "q3_log10_decades": float(q3),
        "mean_log10_decades": float(np.mean(deltas)),
        "empirical_log10_w": float(empirical_log10_w),
        "discrepancy_log10_decades": float(med - empirical_log10_w),
        "positive_advantage": bool(med > 0.0),
        "target_ids": ["COL-04"],
    }


__all__ = [
    "score_col04_paired_advantage",
    "score_host_eco01_porcine_amova",
    "score_kin_col09_sos_induction_fraction",
    "score_kin_col10_csr_dynamics",
    "score_kin_col11_luminal_toxin_persistence",
    "score_tr12_turnover_gradient",
]
