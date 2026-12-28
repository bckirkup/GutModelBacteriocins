"""Tier-2 confirmatory statistics, TOST equivalence, MDE, and exact Poisson telemetry.

Implements Cycle 8 Wave F4 statistical requirements (ADV-045 and Wave F0 F0-6
diagnosis):
- Paired-arm standardized effect size ``d_z`` with analytical t and seeded
  bootstrap two-sided 95% confidence intervals
- Step-down Holm-Bonferroni family-wise error correction
- Two one-sided paired t-tests (TOST) against explicit equivalence bounds
- Exact non-central t minimum detectable effect size (MDE ``d_z``)
- Exact two-sided Poisson goodness-of-fit (``p >= 0.01`` and ``|z| <= 3.0``)
  for prophage and SOS telemetry reconciliation
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy.optimize import brentq
from scipy.stats import nct, norm, poisson, wilcoxon
from scipy.stats import t as student_t

from wave_f4 import POISSON_MAX_ABS_Z, POISSON_MIN_TWO_SIDED_P


def wilson_ci(successes: int, total: int, *, alpha: float = 0.05) -> dict[str, float | int | str]:
    """Compute exact Wilson score confidence interval strictly bounded in ``[0.0, 1.0]``."""
    if total <= 0 or not (0 <= successes <= total) or not (0.0 < alpha < 1.0):
        raise ValueError(
            f"Invalid Wilson CI arguments: successes={successes}, total={total}, alpha={alpha}"
        )
    n_f = float(total)
    phat = float(successes) / n_f
    z_crit = float(norm.isf(alpha * 0.5))
    z_sq = z_crit * z_crit
    inv_denom = 1.0 / (1.0 + z_sq / n_f)
    mid = (phat + 0.5 * z_sq / n_f) * inv_denom
    rad = z_crit * inv_denom * math.sqrt((phat * (1.0 - phat) + 0.25 * z_sq / n_f) / n_f)
    lower = max(0.0, min(phat, mid - rad))
    upper = min(1.0, max(phat, mid + rad))
    return {
        "proportion": phat,
        "ci_low": lower,
        "ci_high": upper,
        "method": "wilson",
        "alpha": float(alpha),
        "successes": int(successes),
        "n": int(total),
    }


def bootstrap_ci(
    values: Sequence[float] | np.ndarray,
    *,
    stat: str = "mean",
    n_boot: int = 2000,
    seed: int = 20280491,
    alpha: float = 0.05,
) -> dict[str, float | int | str]:
    """Compute deterministic seeded percentile bootstrap two-sided CI."""
    vec = np.asarray(values, dtype=np.float64)
    if vec.ndim != 1 or vec.size == 0 or not np.all(np.isfinite(vec)):
        raise ValueError("values must be a non-empty 1D array of finite numbers")
    reducers = {"mean": np.mean, "median": np.median}
    if stat not in reducers or n_boot < 200 or not (0.0 < alpha < 1.0):
        raise ValueError(f"Invalid bootstrap arguments: stat={stat!r}, n_boot={n_boot}, alpha={alpha}")
    reducer = reducers[stat]
    gen = np.random.default_rng(seed)
    draws = vec[gen.integers(0, vec.size, size=(n_boot, vec.size))]
    boot_dist = reducer(draws, axis=1)
    q_lo, q_hi = np.quantile(boot_dist, [alpha * 0.5, 1.0 - alpha * 0.5])
    return {
        "estimate": float(reducer(vec)),
        "ci_low": float(q_lo),
        "ci_high": float(q_hi),
        "method": f"bootstrap_{stat}",
        "alpha": float(alpha),
        "n": int(vec.size),
    }


def bootstrap_ratio_ci(
    numerators: Sequence[float] | np.ndarray,
    denominators: Sequence[float] | np.ndarray,
    *,
    n_boot: int = 2000,
    seed: int = 20280401,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Nonparametric percentile bootstrap CI for a pooled ratio sum(num) / sum(den).

    Resamples paired ``(numerator, denominator)`` observations with replacement so
    the interval targets the exact exposure-weighted pooled rate estimator rather
    than an unweighted arithmetic mean of per-arm ratios.
    """
    num = np.asarray(numerators, dtype=np.float64)
    den = np.asarray(denominators, dtype=np.float64)
    if num.shape != den.shape:
        raise ValueError(f"numerators and denominators shape mismatch: {num.shape} vs {den.shape}")
    mask = np.isfinite(num) & np.isfinite(den) & (den > 0.0)
    num = num[mask]
    den = den[mask]
    n = int(num.size)
    if n == 0:
        return {
            "estimate": math.nan,
            "ci_low": math.nan,
            "ci_high": math.nan,
            "n": 0,
            "alpha": alpha,
            "method": "bootstrap_pooled_ratio",
        }
    est = float(np.sum(num) / np.sum(den))
    if n == 1:
        return {
            "estimate": est,
            "ci_low": est,
            "ci_high": est,
            "n": 1,
            "alpha": alpha,
            "method": "bootstrap_pooled_ratio",
        }
    if n_boot < 200:
        raise ValueError(f"n_boot must be >= 200, got {n_boot}")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_num = np.sum(num[idx], axis=1)
    boot_den = np.sum(den[idx], axis=1)
    boot_rates = boot_num / boot_den
    lo = float(np.quantile(boot_rates, alpha / 2.0))
    hi = float(np.quantile(boot_rates, 1.0 - alpha / 2.0))
    return {
        "estimate": est,
        "ci_low": lo,
        "ci_high": hi,
        "n": n,
        "alpha": alpha,
        "method": "bootstrap_pooled_ratio",
    }


def holm_bonferroni_adjust(p_values: Sequence[float]) -> list[float]:
    """Apply step-down Holm-Bonferroni family-wise error correction."""
    m = len(p_values)
    if m == 0:
        return []
    for p in p_values:
        val = float(p)
        if not math.isfinite(val) or val < 0.0 or val > 1.0:
            raise ValueError(f"p-value must lie in [0, 1], got {p!r}")
    indexed = sorted(enumerate(float(p) for p in p_values), key=lambda pair: pair[1])
    adjusted = [0.0] * m
    running_max = 0.0
    for rank, (orig_idx, p_val) in enumerate(indexed):
        val = min(1.0, max(running_max, p_val * float(m - rank)))
        running_max = val
        adjusted[orig_idx] = val
    return adjusted


def _paired_two_sided_wilcoxon_p(deltas: np.ndarray) -> float:
    nonzero = deltas[np.abs(deltas) > 1.0e-15]
    if nonzero.size == 0:
        return 1.0
    try:
        res = wilcoxon(nonzero, alternative="two-sided", zero_method="wilcox")
        return float(res.pvalue)
    except ValueError:
        return 1.0


def paired_mde_dz(
    n: int,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    n_comparisons: int = 1,
) -> float:
    """Compute exact two-sided paired-t minimum detectable standardized effect ``d_z``.

    Uses exact non-central ``t`` power with adaptive upper bracketing to avoid
    ``scipy.stats.nct`` numerical overflow at extreme non-centrality parameters.
    """
    if n < 2:
        raise ValueError(f"n must be >= 2 for paired t-test MDE, got {n}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")
    if not (alpha < power < 1.0):
        raise ValueError(f"power must lie in (alpha, 1), got {power}")
    if n_comparisons < 1:
        raise ValueError(f"n_comparisons must be >= 1, got {n_comparisons}")

    df = n - 1
    eff_alpha = alpha / float(n_comparisons)
    t_crit = float(student_t.ppf(1.0 - eff_alpha / 2.0, df=df))
    sqrt_n = math.sqrt(float(n))

    def achieved_power(dz: float) -> float:
        nc = dz * sqrt_n
        if nc > 30.0:
            # Asymptotic normal power is exact to <1e-12 when nc > 30
            return float(norm.sf(t_crit - nc) + norm.cdf(-t_crit - nc))
        upper_tail = float(nct.sf(t_crit, df, nc))
        lower_tail = float(nct.cdf(-t_crit, df, nc))
        if not (math.isfinite(upper_tail) and math.isfinite(lower_tail)):
            return float(norm.sf(t_crit - nc) + norm.cdf(-t_crit - nc))
        return upper_tail + lower_tail

    lo = 1.0e-6
    hi = 0.25
    while achieved_power(hi) < power and hi < 100.0:
        hi *= 1.5
    if achieved_power(hi) < power:
        raise ValueError(f"Unable to bracket paired MDE for n={n}, alpha={eff_alpha}, power={power}")

    return float(brentq(lambda dz: achieved_power(dz) - power, lo, hi, xtol=1.0e-10))


def paired_effect_size_dz(
    deltas: Sequence[float] | np.ndarray,
    *,
    alpha: float = 0.05,
    n_boot: int = 2000,
    seed: int = 20280491,
    n_comparisons: int = 1,
    target_power: float = 0.80,
) -> dict[str, Any]:
    """Summarize paired differences with ``d_z``, analytical & bootstrap 95% CIs, p-values, and MDE."""
    arr = np.asarray(deltas, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2 or not np.all(np.isfinite(arr)):
        raise ValueError("paired_effect_size_dz requires at least 2 finite paired observations")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")

    n = int(arr.size)
    df = n - 1
    mean_val = float(np.mean(arr))
    sd_val = float(np.std(arr, ddof=1))
    se_val = sd_val / math.sqrt(float(n))

    if sd_val <= 1.0e-15:
        dz: float | None = 0.0 if abs(mean_val) <= 1.0e-15 else None
        t_stat: float | None = 0.0 if abs(mean_val) <= 1.0e-15 else None
        p_t = 1.0 if abs(mean_val) <= 1.0e-15 else 0.0
        ci_low = ci_high = mean_val
    else:
        dz = mean_val / sd_val
        t_stat = mean_val / se_val
        p_t = float(2.0 * student_t.sf(abs(t_stat), df=df))
        t_crit = float(student_t.ppf(1.0 - alpha / 2.0, df=df))
        ci_low = mean_val - t_crit * se_val
        ci_high = mean_val + t_crit * se_val

    p_wilcox = _paired_two_sided_wilcoxon_p(arr)
    boot = bootstrap_ci(arr, stat="mean", n_boot=n_boot, seed=seed, alpha=alpha)
    mde_unadj = paired_mde_dz(n, alpha=alpha, power=target_power, n_comparisons=1)
    mde_holm = paired_mde_dz(n, alpha=alpha, power=target_power, n_comparisons=n_comparisons)

    return {
        "n_pairs": n,
        "mean_diff": mean_val,
        "sd_diff": sd_val,
        "se_diff": se_val,
        "d_z": dz,
        "t_stat": t_stat,
        "p_value_paired_t": p_t,
        "p_value_wilcoxon": p_wilcox,
        "analytical_ci95": {
            "estimate": mean_val,
            "ci_low": float(ci_low),
            "ci_high": float(ci_high),
            "method": "paired_t",
            "alpha": float(alpha),
            "n": n,
        },
        "bootstrap_ci95": boot,
        "mde_dz_unadjusted": mde_unadj,
        "mde_dz_holm_worst_case": mde_holm,
        "mde_power": float(target_power),
        "mde_n_comparisons": int(n_comparisons),
    }


def tost_equivalence(
    deltas: Sequence[float] | np.ndarray,
    *,
    delta_low: float,
    delta_high: float,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Two one-sided paired t-tests (TOST) for equivalence within ``[delta_low, delta_high]``."""
    arr = np.asarray(deltas, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2 or not np.all(np.isfinite(arr)):
        raise ValueError("TOST requires at least 2 finite paired observations")
    if not (math.isfinite(delta_low) and math.isfinite(delta_high) and delta_low < delta_high):
        raise ValueError(
            f"TOST requires finite delta_low < delta_high, got ({delta_low!r}, {delta_high!r})"
        )
    if not (0.0 < alpha < 0.5):
        raise ValueError(f"TOST alpha must lie in (0, 0.5), got {alpha}")

    n = int(arr.size)
    df = n - 1
    mean_val = float(np.mean(arr))
    sd_val = float(np.std(arr, ddof=1))
    se_val = sd_val / math.sqrt(float(n))

    if se_val <= 1.0e-15:
        inside = delta_low < mean_val < delta_high
        p_low = 0.0 if mean_val > delta_low else 1.0
        p_high = 0.0 if mean_val < delta_high else 1.0
        t_low: float | None = None
        t_high: float | None = None
        ci90_low = ci90_high = mean_val
    else:
        t_low = (mean_val - delta_low) / se_val
        t_high = (mean_val - delta_high) / se_val
        p_low = float(student_t.sf(t_low, df=df))
        p_high = float(student_t.cdf(t_high, df=df))
        t_crit90 = float(student_t.ppf(1.0 - alpha, df=df))
        ci90_low = mean_val - t_crit90 * se_val
        ci90_high = mean_val + t_crit90 * se_val
        inside = max(p_low, p_high) < alpha

    return {
        "n": n,
        "mean": mean_val,
        "sd": sd_val,
        "se": se_val,
        "delta_low": float(delta_low),
        "delta_high": float(delta_high),
        "t_lower": None if t_low is None else float(t_low),
        "p_lower": float(p_low),
        "t_upper": None if t_high is None else float(t_high),
        "p_upper": float(p_high),
        "p_tost": float(max(p_low, p_high)),
        "alpha": float(alpha),
        "ci90_low": float(ci90_low),
        "ci90_high": float(ci90_high),
        "equivalent": bool(inside),
    }


def two_by_two_paired_interaction(
    a0_b0: Sequence[float] | np.ndarray,
    a0_b1: Sequence[float] | np.ndarray,
    a1_b0: Sequence[float] | np.ndarray,
    a1_b1: Sequence[float] | np.ndarray,
    *,
    tost_bounds: tuple[float, float] = (-0.25, 0.25),
    alpha: float = 0.05,
    n_comparisons: int = 1,
    n_boot: int = 2000,
    seed: int = 20280511,
) -> dict[str, Any]:
    """Paired 2x2 interaction contrast ``I_s = (y11_s - y10_s) - (y01_s - y00_s)``."""
    y00 = np.asarray(a0_b0, dtype=np.float64)
    y01 = np.asarray(a0_b1, dtype=np.float64)
    y10 = np.asarray(a1_b0, dtype=np.float64)
    y11 = np.asarray(a1_b1, dtype=np.float64)
    if not (y00.shape == y01.shape == y10.shape == y11.shape) or y00.ndim != 1 or y00.size < 2:
        raise ValueError("2x2 paired interaction requires four equal-length 1D arrays with n >= 2")
    interactions = (y11 - y10) - (y01 - y00)
    summary = paired_effect_size_dz(
        interactions,
        alpha=alpha,
        n_boot=n_boot,
        seed=seed,
        n_comparisons=n_comparisons,
    )
    summary["tost_equivalence"] = tost_equivalence(
        interactions,
        delta_low=tost_bounds[0],
        delta_high=tost_bounds[1],
        alpha=alpha,
    )
    return summary


def exact_poisson_two_sided_pvalue(observed: int, expected: float) -> float:
    """Exact probability-ordered two-sided Poisson goodness-of-fit p-value.

    Matches the ``Wave F0`` ``F0-6`` diagnostic convention:
    ``P(X ~ Poisson(expected): pmf(X) <= pmf(observed))``.
    """
    if observed < 0:
        raise ValueError(f"observed Poisson count must be non-negative, got {observed}")
    if not math.isfinite(expected) or expected < 0.0:
        raise ValueError(f"expected Poisson mean must be finite and non-negative, got {expected!r}")
    if expected <= 0.0:
        return 1.0 if observed == 0 else 0.0

    # For very large Poisson means, normal continuity approximation is exact to <1e-8
    if expected > 1.0e6:
        z_abs = abs(float(observed) - expected) / math.sqrt(expected)
        return float(min(1.0, 2.0 * norm.sf(z_abs)))

    p_obs = float(poisson.pmf(observed, expected))
    sigma = math.sqrt(max(expected, 1.0))
    span = max(math.ceil(14.0 * sigma + 40.0), abs(observed - round(expected)) + 40)
    lo = max(0, math.floor(expected) - span)
    hi = math.ceil(expected) + span
    ks = np.arange(lo, hi + 1, dtype=np.int64)
    pmfs = poisson.pmf(ks, expected)
    prob_window = float(np.sum(pmfs[pmfs <= p_obs * (1.0 + 1.0e-12)]))
    tail_left = float(poisson.cdf(lo - 1, expected)) if lo > 0 else 0.0
    tail_right = float(poisson.sf(hi, expected))
    return float(min(1.0, max(0.0, prob_window + tail_left + tail_right)))


def exact_poisson_telemetry_check(
    observed: float,
    expected: float,
    *,
    min_p_value: float = POISSON_MIN_TWO_SIDED_P,
    max_abs_z: float = POISSON_MAX_ABS_Z,
    channel: str = "prophage",
    integrated_hazard_expected: float | None = None,
    integral_rel_tol: float = 1.0e-12,
) -> dict[str, Any]:
    """Exact two-sided Poisson telemetry consistency check replacing 5% point-error gates.

    Passes iff ``p_value >= min_p_value`` (default ``0.01``) AND
    ``abs(z_score) <= max_abs_z`` (default ``3.0``), plus optional machine-precision
    consistency between ``expected`` and ``integrated_hazard_expected``.
    """
    if not math.isfinite(float(observed)) or float(observed) < 0.0:
        raise ValueError(f"{channel}: observed count must be finite and non-negative, got {observed!r}")
    obs_int = round(float(observed))
    if not math.isclose(float(observed), float(obs_int), rel_tol=0.0, abs_tol=1.0e-9):
        raise ValueError(f"{channel}: observed Poisson count must be integer-valued, got {observed!r}")
    if not math.isfinite(float(expected)) or float(expected) < 0.0:
        raise ValueError(f"{channel}: expected count must be finite and non-negative, got {expected!r}")

    exp_val = float(expected)
    statistical_failures: list[str] = []
    integral_failures: list[str] = []

    if exp_val <= 0.0:
        z_score = 0.0 if obs_int == 0 else math.inf
        rel_err = 0.0 if obs_int == 0 else math.inf
        p_value = 1.0 if obs_int == 0 else 0.0
    else:
        z_score = (float(obs_int) - exp_val) / math.sqrt(exp_val)
        rel_err = abs(float(obs_int) - exp_val) / max(exp_val, 1.0)
        p_value = exact_poisson_two_sided_pvalue(obs_int, exp_val)

    if p_value < min_p_value:
        statistical_failures.append(
            f"{channel}: exact Poisson p={p_value:.6g} < {min_p_value} "
            f"(obs={obs_int}, exp={exp_val:.5f}, z={z_score:+.2f})"
        )
    if not math.isfinite(z_score) or abs(z_score) > max_abs_z:
        statistical_failures.append(
            f"{channel}: |z|={abs(z_score):.3f} > {max_abs_z} "
            f"(obs={obs_int}, exp={exp_val:.5f}, p={p_value:.6g})"
        )

    integral_ok: bool | None = None
    integral_abs_diff: float | None = None
    if integrated_hazard_expected is not None:
        ref = float(integrated_hazard_expected)
        tol = integral_rel_tol * max(1.0, abs(exp_val), abs(ref))
        integral_abs_diff = abs(exp_val - ref)
        integral_ok = math.isfinite(ref) and integral_abs_diff <= tol
        if not integral_ok:
            integral_failures.append(
                f"{channel}: expected={exp_val:.12g} diverges from integrated hazard {ref:.12g}"
            )

    return {
        "channel": channel,
        "observed": int(obs_int),
        "expected": exp_val,
        "relative_error": None if not math.isfinite(rel_err) else float(rel_err),
        "z_score": None if not math.isfinite(z_score) else float(z_score),
        "p_value": float(p_value),
        "min_p_value": float(min_p_value),
        "max_abs_z": float(max_abs_z),
        "integral_consistent": integral_ok,
        "integral_abs_diff": integral_abs_diff,
        "integral_rel_tol": float(integral_rel_tol),
        "passed": len(statistical_failures) == 0 and len(integral_failures) == 0,
        "failures": statistical_failures + integral_failures,
        "unadjusted_failures": statistical_failures,
        "integral_failures": integral_failures,
    }
