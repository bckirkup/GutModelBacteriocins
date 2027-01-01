"""Deterministic LHS sampling, rank-based PRCC, Saltelli/Jansen Sobol & VIF audit (ADV-036).

Propagates:
  1. ``PatchTableV2`` knot standard errors (``KnotStat(mean, sd, n) -> se = sd / sqrt(n)``),
  2. Post-``Wave F1`` ``T_unit_patch`` 95% bootstrap CI bounds (log-scale), and
  3. Frozen Track C mechanistic parameter uncertainty bounds
into Layer-3 endpoints with fail-closed validation on NaN/Inf, constant columns,
and collinearity.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.stats import norm, rankdata
from scipy.stats import t as student_t

from wave_f3 import MIN_LHS_DRAWS
from wave_f3.configs import CalibrationProvenance

DEFAULT_VIF_WARN = 5.0
DEFAULT_VIF_SEVERE = 10.0
MIN_COHOUSING_SENSITIVITY_DRAWS = 9
DEFAULT_COHOUSING_SENSITIVITY_DRAWS = 18


@dataclass(frozen=True)
class UncertaintyParamSpec:
    """Distribution specification for one global sensitivity parameter."""

    name: str
    distribution: str  # "uniform" | "log_uniform" | "truncated_normal"
    low: float
    high: float
    nominal: float
    se: float | None = None
    source: str = "frozen_mechanistic_uncertainty"

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("UncertaintyParamSpec.name must be non-empty")
        if self.distribution not in {"uniform", "log_uniform", "truncated_normal"}:
            raise ValueError(f"Unsupported distribution {self.distribution!r}")
        if not (math.isfinite(self.low) and math.isfinite(self.high) and self.high > self.low):
            raise ValueError(
                f"Parameter {self.name!r} requires finite low < high, got [{self.low}, {self.high}]"
            )
        if self.distribution == "log_uniform" and self.low <= 0.0:
            raise ValueError(f"log_uniform parameter {self.name!r} requires low > 0")
        if self.distribution == "truncated_normal" and (
            self.se is None or not math.isfinite(self.se) or self.se <= 0.0
        ):
            raise ValueError(f"truncated_normal parameter {self.name!r} requires finite se > 0")

    def transform_unit(self, u: np.ndarray) -> np.ndarray:
        """Map unit-interval quantiles ``u in (0, 1)`` to physical parameter values."""
        u_clip = np.clip(np.asarray(u, dtype=np.float64), 1.0e-9, 1.0 - 1.0e-9)
        if self.distribution == "uniform":
            return self.low + (self.high - self.low) * u_clip
        if self.distribution == "log_uniform":
            log_lo = math.log(self.low)
            log_hi = math.log(self.high)
            return np.exp(log_lo + (log_hi - log_lo) * u_clip)
        assert self.se is not None
        cdf_lo = float(norm.cdf((self.low - self.nominal) / self.se))
        cdf_hi = float(norm.cdf((self.high - self.nominal) / self.se))
        mapped_cdf = cdf_lo + (cdf_hi - cdf_lo) * u_clip
        z = norm.ppf(np.clip(mapped_cdf, 1.0e-12, 1.0 - 1.0e-12))
        return np.clip(self.nominal + self.se * z, self.low, self.high)


def build_wave_f3_uncertainty_specs(
    provenance: CalibrationProvenance,
    *,
    include_lysogen_hazard: bool = False,
) -> list[UncertaintyParamSpec]:
    """Build Wave F3 uncertainty parameter specs from PatchTableV2 SEs, T_unit CI & frozen bounds.

    Non-lysogenic ``F3c`` arms set ``is_lysogen = False`` on all strains, so
    ``prophage_inducible_hazard_per_s`` has zero causal effect (dead knob with
    ``PRCC = 0``) and is excluded by default (12 active Layer-3 parameters).
    Pass ``include_lysogen_hazard=True`` only when building a dedicated lysogenic
    (``is_lysogen = True``) sensitivity design.
    """
    k_se = max(0.01, float(provenance.patch_knot_rel_se.get("k_micro_per_mm2", 0.06)))
    mu_se = max(0.01, float(provenance.patch_knot_rel_se.get("mu_gross_per_s", 0.05)))
    supply_se = max(k_se, mu_se)
    shed_se = max(0.01, float(provenance.patch_knot_rel_se.get("shed_rate_per_s", 0.07)))
    shed_nominal = 0.04  # src/layer3/layer3_config.h default eco_patch_shed_base_per_h

    t_lo = float(provenance.t_unit_ci95_low_mol_m3)
    t_hi = float(provenance.t_unit_ci95_high_mol_m3)
    if math.isclose(t_lo, t_hi, rel_tol=1.0e-9):
        t_lo = float(provenance.t_unit_patch_mol_m3) * 0.85
        t_hi = float(provenance.t_unit_patch_mol_m3) * 1.15

    specs = [
        UncertaintyParamSpec(
            name="patch_supply_scale",
            distribution="truncated_normal",
            low=max(0.5, 1.0 - 3.0 * supply_se),
            high=1.0 + 3.0 * supply_se,
            nominal=1.0,
            se=supply_se,
            source="PatchTableV2 KnotStat k_micro/mu_gross SE -> regional layer3.*_patch_supply_scale",
        ),
        UncertaintyParamSpec(
            name="eco_patch_shed_base_per_h",
            distribution="truncated_normal",
            low=max(0.005, shed_nominal * (1.0 - 3.0 * shed_se)),
            high=shed_nominal * (1.0 + 3.0 * shed_se),
            nominal=shed_nominal,
            se=shed_nominal * shed_se,
            source="PatchTableV2 KnotStat shed_rate_per_s SE -> layer3.eco_patch_shed_base_per_h",
        ),
        UncertaintyParamSpec(
            name="t_unit_patch_mol_m3",
            distribution="log_uniform",
            low=t_lo,
            high=t_hi,
            nominal=float(provenance.t_unit_patch_mol_m3),
            source="Post-Wave-F1 T_unit_patch 95% bootstrap CI",
        ),
        UncertaintyParamSpec(
            name="spatial_hetero_overlap",
            distribution="uniform",
            low=float(provenance.spatial_hetero_ci95_low),
            high=float(provenance.spatial_hetero_ci95_high),
            nominal=float(provenance.spatial_hetero_overlap),
            source="Unit-interval mucosal-overlap prior/F2-derived sweep; raw HETERO60 ratio retained as provenance",
        ),
        UncertaintyParamSpec(
            name="eco_env_tau_days",
            distribution="uniform",
            low=1.5,
            high=4.0,
            nominal=2.5,
            source="parameter_provenance_table_v2 OU tau uncertainty",
        ),
        UncertaintyParamSpec(
            name="eco_env_sigma_shared",
            distribution="uniform",
            low=0.08,
            high=0.22,
            nominal=0.14,
            source="parameter_provenance_table_v2 OU shared SD uncertainty",
        ),
        UncertaintyParamSpec(
            name="eco_env_sigma_guild",
            distribution="uniform",
            low=0.25,
            high=0.55,
            nominal=0.40,
            source="parameter_provenance_table_v2 OU guild SD uncertainty",
        ),
        UncertaintyParamSpec(
            name="eco_immigration_rate_per_day",
            distribution="uniform",
            low=0.015,
            high=0.040,
            nominal=0.026,
            source="parameter_provenance_table_v2 immigration hazard uncertainty",
        ),
        UncertaintyParamSpec(
            name="plasmid_carriage_cost",
            distribution="uniform",
            low=0.003,
            high=0.010,
            nominal=0.006,
            source="parameter_provenance_table_v2 plasmid carriage cost range",
        ),
        UncertaintyParamSpec(
            name="resistance_cost",
            distribution="uniform",
            low=0.0015,
            high=0.006,
            nominal=0.003,
            source="parameter_provenance_table_v2 resistance cost range",
        ),
        UncertaintyParamSpec(
            name="sos_basal_vivo_scale",
            distribution="uniform",
            low=0.08,
            high=0.25,
            nominal=0.15,
            source="parameter_provenance_table_v2 in vivo SOS scaling range",
        ),
        UncertaintyParamSpec(
            name="toxin_protease_decay_s",
            distribution="uniform",
            low=1.5e-4,
            high=4.0e-4,
            nominal=2.5e-4,
            source="parameter_provenance_table_v2 Bosak 2018 protease decay range",
        ),
    ]

    nominal_hazard = float(provenance.prophage_inducible_hazard_per_s)
    components = dict(provenance.prophage_hazard_components)
    ci = components.get("h_nuclease_1pM_bootstrap_ci95") or {}
    if include_lysogen_hazard and nominal_hazard > 0.0 and ci:
        background = float(components.get("h_spont_per_s", 0.0)) + float(
            components.get("h_ros_per_s", 0.0)
        )
        specs.append(
            UncertaintyParamSpec(
                name="prophage_inducible_hazard_per_s",
                distribution="log_uniform",
                low=background + float(ci["ci_low"]),
                high=background + float(ci["ci_high"]),
                nominal=nominal_hazard,
                source=(
                    "Wave F4b h_total_1pM_per_s scalar; bounds are fixed h_spont+h_ros plus "
                    "the h_nuclease_1pM bootstrap CI. B12-shielded 1uM components are provenance-only."
                ),
            )
        )
    return specs


def build_col07_cohousing_uncertainty_specs() -> list[UncertaintyParamSpec]:
    """Build 3-parameter murine fecal-oral coprophagy coupling specs for COL-07 F3c."""
    return [
        UncertaintyParamSpec(
            name="coprophagy_transfer_rate_per_day",
            distribution="log_uniform",
            low=0.05,
            high=1.0,
            nominal=0.2,
            source="COL-07 murine co-housing fecal-oral event frequency sensitivity range",
        ),
        UncertaintyParamSpec(
            name="coprophagy_bolus_cells",
            distribution="log_uniform",
            low=1.0e6,
            high=3.0e7,
            nominal=6.0e6,
            source="COL-07 viable E. coli cells ingested per fecal-oral coprophagy bolus",
        ),
        UncertaintyParamSpec(
            name="coprophagy_pellet_halflife_h",
            distribution="log_uniform",
            low=4.0,
            high=24.0,
            nominal=12.0,
            source="COL-07 fresh fecal pellet viability / cage-bedding clearance half-life (h)",
        ),
    ]


def _latin_hypercube_unit(n_draws: int, n_params: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    unit = np.empty((n_draws, n_params), dtype=np.float64)
    base = np.arange(n_draws, dtype=np.float64)
    for col in range(n_params):
        jitter = rng.uniform(0.0, 1.0, size=n_draws)
        stratified = (base + jitter) / float(n_draws)
        rng.shuffle(stratified)
        unit[:, col] = stratified
    return unit


def generate_lhs_design(
    specs: Sequence[UncertaintyParamSpec],
    *,
    n_draws: int = 64,
    seed: int = 20280301,
) -> dict[str, Any]:
    """Generate a deterministic seeded Latin-Hypercube design (enforcing ``n_draws >= 50``)."""
    if n_draws < MIN_LHS_DRAWS:
        raise ValueError(f"LHS global sensitivity requires n_draws >= {MIN_LHS_DRAWS}, got {n_draws}")
    if not specs:
        raise ValueError("At least one UncertaintyParamSpec is required")
    names = [s.name for s in specs]
    if len(set(names)) != len(names):
        raise ValueError("UncertaintyParamSpec names must be unique")

    unit = _latin_hypercube_unit(n_draws, len(specs), seed)
    matrix = np.empty_like(unit)
    for col, spec in enumerate(specs):
        matrix[:, col] = spec.transform_unit(unit[:, col])

    draws = [
        {name: float(matrix[row, col]) for col, name in enumerate(names)}
        for row in range(n_draws)
    ]
    return {
        "n_draws": int(n_draws),
        "seed": int(seed),
        "parameter_names": names,
        "matrix": matrix,
        "draws": draws,
    }


def generate_cohousing_lhs_design(
    specs: Sequence[UncertaintyParamSpec],
    *,
    n_draws: int = DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    seed: int = 20280318,
) -> dict[str, Any]:
    """Generate a bounded seeded LHS design for the 3-parameter COL-07 coupling sub-block."""
    if n_draws < MIN_COHOUSING_SENSITIVITY_DRAWS:
        raise ValueError(
            f"COL-07 coupling sensitivity requires n_draws >= {MIN_COHOUSING_SENSITIVITY_DRAWS}, got {n_draws}"
        )
    if not specs:
        raise ValueError("At least one UncertaintyParamSpec is required")
    names = [s.name for s in specs]
    if len(set(names)) != len(names):
        raise ValueError("UncertaintyParamSpec names must be unique")

    unit = _latin_hypercube_unit(n_draws, len(specs), seed)
    matrix = np.empty_like(unit)
    for col, spec in enumerate(specs):
        matrix[:, col] = spec.transform_unit(unit[:, col])

    draws = [
        {name: float(matrix[row, col]) for col, name in enumerate(names)}
        for row in range(n_draws)
    ]
    return {
        "n_draws": int(n_draws),
        "seed": int(seed),
        "parameter_names": names,
        "matrix": matrix,
        "draws": draws,
    }


def generate_sobol_saltelli_design(
    specs: Sequence[UncertaintyParamSpec],
    *,
    n_base: int = 256,
    seed: int = 20280302,
) -> dict[str, Any]:
    """Generate deterministic Saltelli (A, B, AB_i) matrices for Jansen Sobol estimation."""
    if n_base < 16:
        raise ValueError(f"Saltelli Sobol design requires n_base >= 16, got {n_base}")
    if not specs:
        raise ValueError("At least one UncertaintyParamSpec is required")
    k = len(specs)
    names = [s.name for s in specs]
    unit_a = _latin_hypercube_unit(n_base, k, seed)
    unit_b = _latin_hypercube_unit(n_base, k, seed + 104729)

    mat_a = np.column_stack([spec.transform_unit(unit_a[:, j]) for j, spec in enumerate(specs)])
    mat_b = np.column_stack([spec.transform_unit(unit_b[:, j]) for j, spec in enumerate(specs)])
    mat_ab: list[np.ndarray] = []
    for j in range(k):
        ab_j = mat_a.copy()
        ab_j[:, j] = mat_b[:, j]
        mat_ab.append(ab_j)

    return {
        "n_base": int(n_base),
        "n_total_evaluations": int(n_base * (k + 2)),
        "seed": int(seed),
        "parameter_names": names,
        "A": mat_a,
        "B": mat_b,
        "AB": mat_ab,
    }


def _validate_design_matrix(
    x_mat: np.ndarray | Sequence[Sequence[float]],
    param_names: Sequence[str],
    *,
    context: str,
) -> np.ndarray:
    arr = np.asarray(x_mat, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] < 3 or arr.shape[1] < 1:
        raise ValueError(f"{context}: X must be 2D with n_samples >= 3 and n_params >= 1")
    if arr.shape[1] != len(param_names):
        raise ValueError(
            f"{context}: param_names length ({len(param_names)}) != X columns ({arr.shape[1]})"
        )
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{context}: X contains NaN or infinite values")
    stds = np.std(arr, axis=0, ddof=1)
    const_cols = [param_names[i] for i, s in enumerate(stds) if s <= 1.0e-15]
    if const_cols:
        raise ValueError(f"{context}: constant (zero-variance) parameter columns: {const_cols}")
    return arr


def _validate_response_vector(
    y_vec: np.ndarray | Sequence[float],
    n_samples: int,
    *,
    context: str,
) -> np.ndarray:
    y = np.asarray(y_vec, dtype=np.float64)
    if y.ndim != 1 or y.shape[0] != n_samples:
        raise ValueError(f"{context}: y must be 1D with length {n_samples}")
    if not np.all(np.isfinite(y)):
        raise ValueError(f"{context}: y contains NaN or infinite values")
    if float(np.std(y, ddof=1)) <= 1.0e-15:
        raise ValueError(f"{context}: y is constant (zero variance)")
    return y


def _holm_bonferroni(p_values: Sequence[float]) -> list[float]:
    m = len(p_values)
    order = np.argsort(np.asarray(p_values, dtype=np.float64))
    adjusted = np.empty(m, dtype=np.float64)
    running_max = 0.0
    for rank_idx, orig_idx in enumerate(order):
        scaled = float(p_values[orig_idx]) * float(m - rank_idx)
        running_max = max(running_max, min(1.0, scaled))
        adjusted[orig_idx] = running_max
    return [float(v) for v in adjusted]


def compute_vif(
    x_mat: np.ndarray | Sequence[Sequence[float]],
    param_names: Sequence[str],
    *,
    warn_threshold: float = DEFAULT_VIF_WARN,
    severe_threshold: float = DEFAULT_VIF_SEVERE,
) -> dict[str, Any]:
    """Compute Variance Inflation Factors (VIF) with fail-closed NaN/constant validation (ADV-036)."""
    arr = _validate_design_matrix(x_mat, param_names, context="VIF")
    n, k = arr.shape
    if n <= k + 1:
        raise ValueError(f"VIF requires n_samples ({n}) > n_params + 1 ({k + 1})")

    z = (arr - np.mean(arr, axis=0)) / np.std(arr, axis=0, ddof=1)
    entries: dict[str, dict[str, Any]] = {}
    max_vif = 1.0
    for j, name in enumerate(param_names):
        if k == 1:
            r2 = 0.0
            vif = 1.0
        else:
            others = np.delete(z, j, axis=1)
            target = z[:, j]
            coef, *_ = np.linalg.lstsq(others, target, rcond=None)
            pred = others @ coef
            ss_res = float(np.sum((target - pred) ** 2))
            ss_tot = float(np.sum((target - float(np.mean(target))) ** 2))
            r2 = max(0.0, min(1.0, 1.0 - ss_res / ss_tot)) if ss_tot > 0.0 else 1.0
            vif = float("inf") if (1.0 - r2) <= 1.0e-12 else float(1.0 / (1.0 - r2))
        max_vif = max(max_vif, vif)
        entries[name] = {
            "vif": vif,
            "r_squared_on_others": float(r2),
            "collinear_warning": bool(vif >= warn_threshold),
            "severe_collinearity": bool(vif >= severe_threshold),
        }

    return {
        "n_samples": int(n),
        "n_parameters": int(k),
        "warn_threshold": float(warn_threshold),
        "severe_threshold": float(severe_threshold),
        "max_vif": float(max_vif),
        "any_collinear_warning": any(e["collinear_warning"] for e in entries.values()),
        "any_severe_collinearity": any(e["severe_collinearity"] for e in entries.values()),
        "parameters": entries,
    }


def _prcc_point_vector(x_ranks: np.ndarray, y_ranks: np.ndarray) -> np.ndarray:
    k = x_ranks.shape[1]
    n = x_ranks.shape[0]
    ones = np.ones((n, 1), dtype=np.float64)
    out = np.empty(k, dtype=np.float64)
    for j in range(k):
        others = np.delete(x_ranks, j, axis=1)
        design = np.hstack([ones, others]) if k > 1 else ones
        coef_x, *_ = np.linalg.lstsq(design, x_ranks[:, j], rcond=None)
        coef_y, *_ = np.linalg.lstsq(design, y_ranks, rcond=None)
        rx = x_ranks[:, j] - design @ coef_x
        ry = y_ranks - design @ coef_y
        denom = float(np.linalg.norm(rx) * np.linalg.norm(ry))
        if denom <= 1.0e-15:
            raise ValueError(f"PRCC degenerate residual norm at parameter index {j}")
        out[j] = float(np.clip(np.dot(rx, ry) / denom, -1.0, 1.0))
    return out


def compute_prcc(
    x_mat: np.ndarray | Sequence[Sequence[float]],
    y_vec: np.ndarray | Sequence[float],
    param_names: Sequence[str],
    *,
    n_bootstrap: int = 500,
    seed: int = 20280311,
) -> dict[str, Any]:
    """Compute Partial Rank Correlation Coefficients (PRCC) with Holm p-values & bootstrap CIs."""
    arr = _validate_design_matrix(x_mat, param_names, context="PRCC")
    y = _validate_response_vector(y_vec, arr.shape[0], context="PRCC")
    n, k = arr.shape
    df = n - k - 1
    if df < 2:
        raise ValueError(f"PRCC requires n_samples ({n}) >= n_params + 3 ({k + 3})")

    x_ranks = np.column_stack([rankdata(arr[:, j]) for j in range(k)])
    y_ranks = rankdata(y)
    prcc = _prcc_point_vector(x_ranks, y_ranks)

    p_values: list[float] = []
    for val in prcc:
        if abs(val) >= 1.0 - 1.0e-15:
            p_values.append(0.0)
        else:
            t_stat = val * math.sqrt(float(df) / max(1.0e-15, 1.0 - val * val))
            p_values.append(float(2.0 * student_t.sf(abs(t_stat), df)))
    holm_p = _holm_bonferroni(p_values)

    boot_low = np.full(k, math.nan, dtype=np.float64)
    boot_high = np.full(k, math.nan, dtype=np.float64)
    if n_bootstrap >= 50:
        rng = np.random.default_rng(seed)
        samples = np.empty((n_bootstrap, k), dtype=np.float64)
        valid = 0
        for _ in range(n_bootstrap):
            idx = rng.integers(0, n, size=n)
            xb = arr[idx]
            yb = y[idx]
            if np.any(np.std(xb, axis=0, ddof=1) <= 1.0e-15) or float(np.std(yb, ddof=1)) <= 1.0e-15:
                continue
            xr_b = np.column_stack([rankdata(xb[:, j]) for j in range(k)])
            yr_b = rankdata(yb)
            try:
                samples[valid] = _prcc_point_vector(xr_b, yr_b)
                valid += 1
            except ValueError:
                continue
        if valid >= 20:
            boot_low = np.percentile(samples[:valid], 2.5, axis=0)
            boot_high = np.percentile(samples[:valid], 97.5, axis=0)

    params: dict[str, dict[str, Any]] = {}
    for j, name in enumerate(param_names):
        params[name] = {
            "prcc": float(prcc[j]),
            "abs_prcc": float(abs(prcc[j])),
            "p_value": float(p_values[j]),
            "p_value_holm": float(holm_p[j]),
            "ci95_low": float(boot_low[j]) if math.isfinite(boot_low[j]) else None,
            "ci95_high": float(boot_high[j]) if math.isfinite(boot_high[j]) else None,
        }

    ranked = sorted(param_names, key=lambda nm: params[nm]["abs_prcc"], reverse=True)
    return {
        "n_samples": int(n),
        "n_parameters": int(k),
        "df": int(df),
        "ranked_parameters": ranked,
        "parameters": params,
    }


def _jansen_sobol_point(
    ya: np.ndarray,
    yb: np.ndarray,
    yab_list: list[np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    y_all = np.concatenate([ya, yb])
    var_y = float(np.var(y_all, ddof=1))
    if not math.isfinite(var_y) or var_y <= 1.0e-15:
        raise ValueError("Sobol estimation failed: output variance is zero or non-finite")
    k = len(yab_list)
    s1 = np.empty(k, dtype=np.float64)
    st = np.empty(k, dtype=np.float64)
    for j, yab in enumerate(yab_list):
        s1[j] = 1.0 - float(np.mean((yb - yab) ** 2)) / (2.0 * var_y)
        st[j] = float(np.mean((ya - yab) ** 2)) / (2.0 * var_y)
    return s1, st


def compute_sobol_jansen(
    y_a: Sequence[float] | np.ndarray,
    y_b: Sequence[float] | np.ndarray,
    y_ab: Sequence[Sequence[float] | np.ndarray],
    param_names: Sequence[str],
    *,
    n_bootstrap: int = 500,
    seed: int = 20280313,
) -> dict[str, Any]:
    """Compute first-order (S1) and total-order (ST) Sobol indices via Jansen (1999) estimator."""
    ya = np.asarray(y_a, dtype=np.float64)
    yb = np.asarray(y_b, dtype=np.float64)
    if ya.ndim != 1 or yb.ndim != 1 or ya.shape != yb.shape or ya.size < 8:
        raise ValueError("Sobol Jansen estimator requires 1D y_a and y_b of equal length >= 8")
    if not np.all(np.isfinite(ya)) or not np.all(np.isfinite(yb)):
        raise ValueError("Sobol y_a and y_b must be finite")
    if len(y_ab) != len(param_names) or len(param_names) < 1:
        raise ValueError("y_ab length must match param_names (>= 1)")

    yab_list: list[np.ndarray] = []
    for idx, arr_like in enumerate(y_ab):
        arr = np.asarray(arr_like, dtype=np.float64)
        if arr.shape != ya.shape or not np.all(np.isfinite(arr)):
            raise ValueError(f"Sobol y_ab[{idx}] must be finite with shape {ya.shape}")
        yab_list.append(arr)

    s1, st = _jansen_sobol_point(ya, yb, yab_list)
    n = ya.size
    k = len(param_names)
    s1_lo = np.full(k, math.nan)
    s1_hi = np.full(k, math.nan)
    st_lo = np.full(k, math.nan)
    st_hi = np.full(k, math.nan)
    n_bootstrap_valid = 0
    n_bootstrap_skipped_degenerate = 0
    if n_bootstrap >= 50:
        rng = np.random.default_rng(seed)
        s1_boot = np.empty((n_bootstrap, k), dtype=np.float64)
        st_boot = np.empty((n_bootstrap, k), dtype=np.float64)
        for _ in range(n_bootstrap):
            idx = rng.integers(0, n, size=n)
            try:
                s1_b, st_b = _jansen_sobol_point(ya[idx], yb[idx], [arr[idx] for arr in yab_list])
            except ValueError:
                n_bootstrap_skipped_degenerate += 1
                continue
            s1_boot[n_bootstrap_valid] = s1_b
            st_boot[n_bootstrap_valid] = st_b
            n_bootstrap_valid += 1
        if n_bootstrap_valid >= 20:
            s1_lo, s1_hi = np.percentile(s1_boot[:n_bootstrap_valid], [2.5, 97.5], axis=0)
            st_lo, st_hi = np.percentile(st_boot[:n_bootstrap_valid], [2.5, 97.5], axis=0)

    params: dict[str, dict[str, Any]] = {}
    for j, name in enumerate(param_names):
        params[name] = {
            "S1": float(s1[j]),
            "S1_ci95_low": float(s1_lo[j]) if math.isfinite(s1_lo[j]) else None,
            "S1_ci95_high": float(s1_hi[j]) if math.isfinite(s1_hi[j]) else None,
            "ST": float(st[j]),
            "ST_ci95_low": float(st_lo[j]) if math.isfinite(st_lo[j]) else None,
            "ST_ci95_high": float(st_hi[j]) if math.isfinite(st_hi[j]) else None,
            "interaction_ST_minus_S1": float(st[j] - s1[j]),
        }

    ranked = sorted(param_names, key=lambda nm: params[nm]["ST"], reverse=True)
    return {
        "estimator": "saltelli_jansen_1999",
        "n_base": int(n),
        "n_parameters": int(k),
        "n_bootstrap_requested": int(n_bootstrap) if n_bootstrap >= 50 else 0,
        "n_bootstrap_valid": int(n_bootstrap_valid),
        "n_bootstrap_skipped_degenerate": int(n_bootstrap_skipped_degenerate),
        "sum_S1": float(np.sum(s1)),
        "sum_ST": float(np.sum(st)),
        "ranked_by_ST": ranked,
        "parameters": params,
    }


def run_global_sensitivity_audit(
    *,
    x_lhs: np.ndarray | Sequence[Sequence[float]],
    y_lhs: np.ndarray | Sequence[float],
    param_names: Sequence[str],
    sobol_outputs: dict[str, Any] | None = None,
    n_bootstrap: int = 500,
    seed: int = 20280311,
) -> dict[str, Any]:
    """Run unified PRCC + VIF + optional Saltelli/Jansen Sobol global sensitivity audit."""
    vif = compute_vif(x_lhs, param_names)
    prcc = compute_prcc(x_lhs, y_lhs, param_names, n_bootstrap=n_bootstrap, seed=seed)
    sobol = None
    if sobol_outputs is not None:
        sobol = compute_sobol_jansen(
            sobol_outputs["y_a"],
            sobol_outputs["y_b"],
            sobol_outputs["y_ab"],
            param_names,
            n_bootstrap=n_bootstrap,
            seed=seed + 2,
        )
    return {
        "schema_version": "wave_f3_global_sensitivity.v1",
        "n_lhs_samples": prcc["n_samples"],
        "meets_min_lhs_draws": bool(prcc["n_samples"] >= MIN_LHS_DRAWS),
        "prcc": prcc,
        "vif": vif,
        "sobol": sobol,
    }
