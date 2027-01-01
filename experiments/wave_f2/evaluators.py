"""Fail-closed prelaunch validation and statistical evaluators for Cycle 8 Wave F2.

Provides four core entry points:
  - ``validate_f2_prelaunch``: fail-closed manifest + arm JSON gate enforcing
    ``<= 150`` CPU arms/sub-wave, ``ecr_guard.verify_archival_ecr_image``,
    ``validate_campaign_numerics``, Stage-0 DtN hash ``7bfe901346d98657``,
    post-Wave-F1 ``t_unit_patch_mol_m3`` provenance, and ``biosafety_scope_boundaries``.
  - ``evaluate_f2a_patch_table``: validates compiled ``PatchTableV2`` (or assembles
    and validates from per-seed results) through ``patch_table_gate``.
  - ``evaluate_f2b_spat_microscopy``: scores C++ Layer-2 lean snapshots
    (``30 B`` ``LeanAgentRecord`` + ``18 B`` ``LeanLatticePatchRecord``) via
    ``gut_ibm_tools.forward_ops.lean_snapshot.score_lean_snapshot_spat08_spat09_spat03``,
    reporting domain-bounded CIs (Wilson / logit-bootstrap for ``[0, 1]`` proportions
    and log / percentile bootstrap for positive ratios and depths), execution-independence
    audits, and replicate output-tie audits that fail only on excessive non-boundary
    duplicate fractions.
  - ``evaluate_f2c_b4_v2``: evaluates Tier-2 ``n = 20`` paired ``ColE2`` producer vs
    ``kill_null`` ``delta_f_C`` with two-sided 95% Student-t + bootstrap CIs,
    Holm-Bonferroni correction, TOST equivalence bounds, Wilson proportion CIs,
    execution-independence audits, and replicate output-tie audits that preserve
    legitimate discrete-state/absorbing-boundary ties as telemetry.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import validate_campaign_numerics
from replicate_integrity import (
    MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
    audit_execution_independence,
    audit_pairwise_output_ties,
)

from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.forward_ops.lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    score_lean_snapshot_spat08_spat09_spat03,
)
from gut_ibm_tools.path_utils import validate_input_path, validate_input_path_within
from wave_f2 import (
    ALLOWED_BIO_DT_S,
    BIOSAFETY_SCOPE_BOUNDARIES,
    CANONICAL_OXYGEN_PRESET_HASH,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_CLIP_TO_FLUX_RATIO,
    OFF_SANDBOX_CZI_PSF_SCOPE,
    POST_WAVE_F1_CALIBRATED_STATUS,
    STAGE0_DTN_OXYGEN_REGIMES,
    TIER2_MIN_PAIRED_SEEDS,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)
from wave_f2.configs import (
    F2B_UNIFORM_Z_SLAB_FRACTION,
    WAVE_F2_ALL_SUB_WAVES,
    WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    assert_strict_cpp_config_keys,
    validate_f2c_pure_tabulated_config,
    validate_layer1_mechanism_pairing,
)
from wave_f2.manifests import (
    ESCALATION_SUB_WAVE_RE,
    assert_no_deprecated_mucus_accessibility,
    assert_no_quarantined_constants,
    dumps_strict_json,
    sanitize_for_json,
)
from wave_f2.patch_table_gate import (
    LIVE_SCHEMA_V2_PATH,
    assemble_and_validate_patch_table_v2,
    validate_patch_table_v2_locked,
)

T_UNIT_REQUIRED_SUB_WAVES: frozenset[str] = frozenset(
    {
        "F2a_knots_val_colicin",
        WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
        WAVE_F2C_SUB_WAVE,
    }
)

EXPECTED_AGENT_RECORD_BYTES = 30
EXPECTED_LATTICE_PATCH_BYTES = 18

# ADV-047 fail-closed pairwise trajectory uniqueness tolerance across distinct seeds.
PAIRWISE_TRAJECTORY_UNIQUENESS_TOL: float = 1.0e-12

# ADV-049 domain taxonomy for bounded Wave F2b confidence intervals.
F2B_METRIC_KEYS: tuple[str, ...] = (
    "spat08_gt_outer_inner_ratio",
    "spat08_gt_log2fc",
    "spat08_optical_superficial_to_deep_ratio",
    "spat08_optical_outer_vs_inner_log2fc",
    "spat09_sterile_inner_mucus_depth_um",
    "spat09_frac_outside_inner_50um",
    "spat03_lattice_occupancy_frac",
    "spat03_morans_i",
)
F2B_PROPORTION_METRICS: frozenset[str] = frozenset(
    {
        "spat09_frac_outside_inner_50um",
        "spat03_lattice_occupancy_frac",
    }
)
F2B_POSITIVE_METRICS: frozenset[str] = frozenset(
    {
        "spat08_gt_outer_inner_ratio",
        "spat08_optical_superficial_to_deep_ratio",
        "spat09_sterile_inner_mucus_depth_um",
    }
)
F2B_CORRELATION_METRICS: frozenset[str] = frozenset({"spat03_morans_i"})


def _is_valid_sub_wave_name(name: Any) -> bool:
    if not isinstance(name, str):
        return False
    return name in WAVE_F2_ALL_SUB_WAVES or bool(ESCALATION_SUB_WAVE_RE.fullmatch(name))


def _biosafety_matches_exact(candidate: Any) -> bool:
    if not isinstance(candidate, Mapping):
        return False
    if set(candidate.keys()) != set(BIOSAFETY_SCOPE_BOUNDARIES.keys()):
        return False
    for key, expected in BIOSAFETY_SCOPE_BOUNDARIES.items():
        actual = candidate.get(key)
        if type(actual) is not type(expected) or actual != expected:
            return False
    return True


def _check_arm_completion_and_conservation(
    record: Mapping[str, Any],
    *,
    arm_id: str,
    max_clip_ratio: float,
) -> list[str]:
    errors: list[str] = []
    term_code = record.get("termination_reason_code", 0)
    if isinstance(term_code, bool) or int(term_code) != 0:
        errors.append(f"{arm_id}: non-zero termination_reason_code={term_code!r}")

    neg_o2 = record.get("negative_o2_excursions", record.get("max_negative_o2_excursions", 0))
    if isinstance(neg_o2, bool) or int(neg_o2) != 0:
        errors.append(f"{arm_id}: negative_o2_excursions={neg_o2!r} != 0")

    clip_val = record.get(
        "all_species_clip_to_flux_max",
        record.get("max_reaction_clip_ratio", 0.0),
    )
    if isinstance(clip_val, bool) or not isinstance(clip_val, (int, float)):
        errors.append(f"{arm_id}: non-numeric clip_to_flux ratio {clip_val!r}")
    else:
        cf = float(clip_val)
        if not math.isfinite(cf) or cf < 0.0 or cf > max_clip_ratio:
            errors.append(f"{arm_id}: clip_to_flux={cf:.3e} exceeds {max_clip_ratio:.1e}")
    return errors


def _holm_stepdown_adjust(pvalues: Mapping[str, float]) -> dict[str, float]:
    """Compute step-down Holm-Bonferroni family-wise adjusted p-values."""
    items = list(pvalues.items())
    total = len(items)
    if total == 0:
        return {}
    ordered = sorted(items, key=lambda kv: float(kv[1]))
    adjusted: dict[str, float] = {}
    floor = 0.0
    for idx, (label, raw_p) in enumerate(ordered):
        scaled = min(1.0, max(floor, float(raw_p) * float(total - idx)))
        floor = scaled
        adjusted[label] = scaled
    return adjusted


def _wilson_proportion_interval(
    count: int,
    total: int,
    *,
    alpha: float = 0.05,
) -> dict[str, Any]:
    if total <= 0 or count < 0 or count > total:
        raise ValueError(f"Invalid Wilson count/total: {count}/{total}")
    phat = count / float(total)
    zcrit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    zsq = zcrit * zcrit
    scale = 1.0 + zsq / float(total)
    mid = (phat + zsq / (2.0 * total)) / scale
    rad = (zcrit / scale) * math.sqrt(
        (phat * (1.0 - phat) + zsq / (4.0 * total)) / float(total)
    )
    return {
        "proportion": phat,
        "ci_low": max(0.0, mid - rad),
        "ci_high": min(1.0, mid + rad),
        "count": int(count),
        "n": int(total),
        "alpha": float(alpha),
    }


def _validate_uniqueness_tol(tol: float) -> float:
    val = float(tol)
    if val < 0.0 or not math.isfinite(val):
        raise ValueError(f"uniqueness tolerance must be finite and >= 0, got {tol!r}")
    return val


def _sorted_seed_pairs(
    values: Mapping[int, Any] | Sequence[tuple[int, Any]],
) -> list[tuple[int, Any]]:
    raw = values.items() if isinstance(values, Mapping) else values
    return sorted((int(k), v) for k, v in raw)


def _int_key_if_possible(key: Any) -> Any:
    try:
        return int(str(key))
    except (TypeError, ValueError):
        return key


def _add_legacy_collision_aliases(audit: Mapping[str, Any], *, scalar: bool) -> dict[str, Any]:
    out = dict(audit)
    collisions: list[dict[str, Any]] = []
    for pair in audit.get("tie_pairs", []):
        row = {
            "seed_a": _int_key_if_possible(pair["key_a"]),
            "seed_b": _int_key_if_possible(pair["key_b"]),
            "absorbing_boundary_tie": bool(pair.get("absorbing_boundary_tie")),
        }
        if scalar:
            row.update(
                {
                    "value_a": pair.get("endpoint_a"),
                    "value_b": pair.get("endpoint_b"),
                    "abs_diff": pair.get("max_abs_diff"),
                }
            )
        else:
            row["linf_diff"] = pair.get("max_abs_diff")
        collisions.append(row)
    out["n_collisions"] = int(audit.get("n_tie_pairs", 0))
    out["collisions"] = collisions
    out["n_seeds"] = int(audit.get("n_trajectories", 0))
    if scalar:
        out["min_pairwise_abs_diff"] = audit.get("min_pairwise_max_abs_diff")
    else:
        out["min_pairwise_linf_diff"] = audit.get("min_pairwise_max_abs_diff")
    return out


def check_pairwise_trajectory_uniqueness(
    seed_values: Mapping[int, float] | Sequence[tuple[int, float]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectory",
    boundary_values: Sequence[float] = (0.0, 1.0),
    max_nonboundary_cluster_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Audit distinct-seed scalar output ties while preserving all i.i.d. replicates.

    Isolated discrete-state or absorbing-boundary ties are telemetry.  The audit
    fails only for an excessive connected non-boundary duplicate-output cluster.
    """
    tol_f = _validate_uniqueness_tol(tol)
    audit = audit_pairwise_output_ties(
        seed_values,
        tol=tol_f,
        label=label,
        boundary_values=boundary_values,
        max_nonboundary_cluster_fraction=max_nonboundary_cluster_fraction,
    )
    return _add_legacy_collision_aliases(audit, scalar=True)


def check_pairwise_vector_uniqueness(
    seed_vectors: Mapping[int, Sequence[float]] | Sequence[tuple[int, Sequence[float]]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectory_vector",
    boundary_values: Sequence[float] = (),
    max_nonboundary_cluster_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Audit distinct-seed vector output ties while preserving all i.i.d. replicates."""
    tol_f = _validate_uniqueness_tol(tol)
    audit = audit_pairwise_output_ties(
        seed_vectors,
        tol=tol_f,
        label=label,
        boundary_values=boundary_values,
        max_nonboundary_cluster_fraction=max_nonboundary_cluster_fraction,
    )
    return _add_legacy_collision_aliases(audit, scalar=False)


def check_cross_condition_same_seed_uniqueness(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    metric_keys: Sequence[str] = F2B_METRIC_KEYS,
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    max_tie_pair_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Audit same-seed output ties across distinct conditions.

    Rare discrete-state coincidences (for example zero-crypt small lattices) are
    retained as telemetry.  Failure is reserved for a saturated cross-condition
    collapse in which tied same-seed pairs exceed ``max_tie_pair_fraction``.
    """
    tol_f = _validate_uniqueness_tol(tol)
    max_frac = float(max_tie_pair_fraction)
    if not math.isfinite(max_frac) or max_frac <= 0.0 or max_frac >= 1.0:
        raise ValueError(f"max cross-condition tie pair fraction must lie in (0, 1), got {max_frac!r}")
    cond_names = sorted(by_condition.keys())
    cond_seed_vecs = {
        cid: {
            int(row["seed"]): np.asarray([float(row[k]) for k in metric_keys], dtype=np.float64)
            for row in by_condition[cid]
        }
        for cid in cond_names
    }
    collisions: list[dict[str, Any]] = []
    nonfinite_pairs = 0
    min_linf: float | None = None
    checked = 0
    for i, cid_a in enumerate(cond_names):
        map_a = cond_seed_vecs[cid_a]
        for cid_b in cond_names[i + 1 :]:
            map_b = cond_seed_vecs[cid_b]
            for seed in sorted(set(map_a).intersection(map_b)):
                checked += 1
                linf = float(np.max(np.abs(map_a[seed] - map_b[seed])))
                if not math.isfinite(linf):
                    nonfinite_pairs += 1
                    collisions.append(
                        {"condition_a": cid_a, "condition_b": cid_b, "seed": seed, "linf_diff": linf}
                    )
                    continue
                min_linf = linf if min_linf is None else min(min_linf, linf)
                if linf <= tol_f:
                    collisions.append(
                        {"condition_a": cid_a, "condition_b": cid_b, "seed": seed, "linf_diff": linf}
                    )
    tie_fraction = float(len(collisions)) / float(checked) if checked else 0.0
    structural_failure = nonfinite_pairs > 0 or (checked > 0 and tie_fraction > max_frac)
    return {
        "schema": "cross_condition_output_tie_audit.v1",
        "tol": tol_f,
        "n_shared_pairs_checked": checked,
        "n_nonfinite_pairs": nonfinite_pairs,
        "min_cross_condition_linf_diff": min_linf,
        "n_collisions": len(collisions),
        "n_tie_pairs": len(collisions),
        "tie_pair_fraction": tie_fraction,
        "max_tie_pair_fraction": max_frac,
        "collisions": collisions,
        "tie_pairs": collisions,
        "structural_cross_condition_collapse": structural_failure,
        "passed": not structural_failure,
    }


def _stable_metric_seed(base_seed: int, cond_id: str, metric_key: str) -> int:
    digest = hashlib.sha256(f"{base_seed}:{cond_id}:{metric_key}".encode()).digest()
    return int.from_bytes(digest[:8], "little") % (2**31 - 1)


def _bootstrap_means(arr: np.ndarray, *, n_bootstrap: int, rng: np.random.Generator) -> np.ndarray:
    draws = arr[rng.integers(0, int(arr.size), size=(n_bootstrap, int(arr.size)))]
    return np.mean(draws, axis=1)


def _bounded_proportion_ci(
    arr: np.ndarray,
    *,
    metric_key: str,
    alpha: float,
    n_bootstrap: int,
    rng: np.random.Generator,
) -> tuple[float, float, str]:
    if float(np.min(arr)) < -1.0e-12 or float(np.max(arr)) > 1.0 + 1.0e-12:
        raise ValueError(
            f"Proportion metric {metric_key!r} has out-of-[0,1] values: "
            f"[{float(np.min(arr))}, {float(np.max(arr))}]"
        )
    clipped = np.clip(arr, 0.0, 1.0)
    if bool(np.all((clipped <= 1.0e-12) | (clipped >= 1.0 - 1.0e-12))):
        wilson = _wilson_proportion_interval(int(np.sum(clipped >= 0.5)), int(clipped.size), alpha=alpha)
        return float(wilson["ci_low"]), float(wilson["ci_high"]), "wilson"
    if clipped.size == 1:
        val = float(clipped[0])
        return val, val, "logit_bootstrap"
    boot_means = _bootstrap_means(clipped, n_bootstrap=n_bootstrap, rng=rng)
    eps = 1.0e-12
    p_safe = np.clip(boot_means, eps, 1.0 - eps)
    q_lo, q_hi = 100.0 * (alpha / 2.0), 100.0 * (1.0 - alpha / 2.0)
    l_lo, l_hi = np.percentile(np.log(p_safe / (1.0 - p_safe)), [q_lo, q_hi])
    ci_low = float(1.0 / (1.0 + math.exp(-float(l_lo))))
    ci_high = float(1.0 / (1.0 + math.exp(-float(l_hi))))
    if float(np.min(boot_means)) <= eps and ci_low <= 2.0 * eps:
        ci_low = 0.0
    if float(np.max(boot_means)) >= 1.0 - eps and ci_high >= 1.0 - 2.0 * eps:
        ci_high = 1.0
    ci_low = max(0.0, min(1.0, ci_low))
    return ci_low, max(ci_low, min(1.0, ci_high)), "logit_bootstrap"


def _bounded_positive_ci(
    arr: np.ndarray,
    *,
    metric_key: str,
    alpha: float,
    n_bootstrap: int,
    rng: np.random.Generator,
) -> tuple[float, float, str]:
    if float(np.min(arr)) < -1.0e-12:
        raise ValueError(f"Positive metric {metric_key!r} has negative value {float(np.min(arr))!r}")
    nonneg = np.maximum(arr, 0.0)
    q_lo, q_hi = 100.0 * (alpha / 2.0), 100.0 * (1.0 - alpha / 2.0)
    if nonneg.size == 1:
        val = float(nonneg[0])
        return val, val, ("log_bootstrap" if val > 0.0 else "percentile_bootstrap")
    boot_means = _bootstrap_means(nonneg, n_bootstrap=n_bootstrap, rng=rng)
    if bool(np.all(nonneg > 0.0)):
        l_lo, l_hi = np.percentile(np.log(boot_means), [q_lo, q_hi])
        return float(math.exp(float(l_lo))), float(math.exp(float(l_hi))), "log_bootstrap"
    b_lo, b_hi = np.percentile(boot_means, [q_lo, q_hi])
    ci_low = max(0.0, float(b_lo))
    return ci_low, max(ci_low, float(b_hi)), "percentile_bootstrap"


def _summarize_f2b_metric_bounded(
    vals: np.ndarray,
    *,
    metric_key: str,
    cond_id: str = "",
    alpha: float = 0.05,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20262599,
) -> dict[str, Any]:
    """Compute domain-respecting 95% CIs for Wave F2b microscopy metrics (ADV-049)."""
    arr = np.asarray(vals, dtype=np.float64)
    n = int(arr.size)
    if n < 1 or not np.all(np.isfinite(arr)):
        raise ValueError(f"Bounded CI requires >= 1 finite value for {metric_key!r}")
    if n_bootstrap < 200:
        raise ValueError(f"n_bootstrap must be >= 200, got {n_bootstrap}")

    mean_v = float(np.mean(arr))
    rng = np.random.default_rng(_stable_metric_seed(bootstrap_seed, cond_id, metric_key))
    if metric_key in F2B_PROPORTION_METRICS:
        ci_low, ci_high, ci_method = _bounded_proportion_ci(
            arr, metric_key=metric_key, alpha=alpha, n_bootstrap=n_bootstrap, rng=rng
        )
    elif metric_key in F2B_POSITIVE_METRICS:
        ci_low, ci_high, ci_method = _bounded_positive_ci(
            arr, metric_key=metric_key, alpha=alpha, n_bootstrap=n_bootstrap, rng=rng
        )
    else:
        ci_method = "percentile_bootstrap"
        if n == 1:
            ci_low, ci_high = mean_v, mean_v
        else:
            q_lo, q_hi = 100.0 * (alpha / 2.0), 100.0 * (1.0 - alpha / 2.0)
            b_lo, b_hi = np.percentile(
                _bootstrap_means(arr, n_bootstrap=n_bootstrap, rng=rng), [q_lo, q_hi]
            )
            ci_low, ci_high = float(b_lo), float(b_hi)
        if metric_key in F2B_CORRELATION_METRICS:
            ci_low = max(-1.0, min(1.0, ci_low))
            ci_high = max(ci_low, min(1.0, ci_high))

    return {
        "mean": mean_v,
        "sd": float(np.std(arr, ddof=1)) if n > 1 else 0.0,
        "median": float(np.median(arr)),
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "ci_method": ci_method,
    }


def _summarize_f2b_conditions(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    *,
    alpha: float,
    n_bootstrap: int,
    bootstrap_seed: int,
    uniqueness_tol: float,
) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]], dict[str, Any]]:
    """Shared condition-level bounded CI + pairwise uniqueness summarization for F2b."""
    condition_summaries: dict[str, dict[str, Any]] = {}
    within_checks: dict[str, dict[str, Any]] = {}
    for cond_id, rows in sorted(by_condition.items()):
        stats_block = {
            mkey: _summarize_f2b_metric_bounded(
                np.asarray([float(r[mkey]) for r in rows], dtype=np.float64),
                metric_key=mkey,
                cond_id=cond_id,
                alpha=alpha,
                n_bootstrap=n_bootstrap,
                bootstrap_seed=bootstrap_seed,
            )
            for mkey in F2B_METRIC_KEYS
        }
        condition_summaries[cond_id] = {"n": len(rows), "metrics": stats_block}
        within_checks[cond_id] = check_pairwise_vector_uniqueness(
            [(int(r["seed"]), [float(r[m]) for m in F2B_METRIC_KEYS]) for r in rows],
            tol=uniqueness_tol,
            label=f"f2b:{cond_id}",
        )
    cross_check = check_cross_condition_same_seed_uniqueness(
        by_condition, F2B_METRIC_KEYS, tol=uniqueness_tol
    )
    return condition_summaries, within_checks, cross_check


def audit_f2b_ci_bounds(
    condition_summaries: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """Audit F2b condition summary CIs for domain violations (0 OOB CIs required)."""
    violations: list[dict[str, Any]] = []
    n_checked = 0
    for cond_id, block in sorted(condition_summaries.items()):
        metrics = block.get("metrics") if isinstance(block, Mapping) else None
        if not isinstance(metrics, Mapping):
            continue
        for mkey, stats_row in sorted(metrics.items()):
            if not isinstance(stats_row, Mapping):
                continue
            lo, hi = stats_row.get("ci95_low"), stats_row.get("ci95_high")
            if lo is None or hi is None:
                continue
            n_checked += 1
            lo_f, hi_f = float(lo), float(hi)
            reasons: list[str] = []
            if not (math.isfinite(lo_f) and math.isfinite(hi_f)):
                reasons.append("non_finite_ci")
            elif lo_f > hi_f + 1.0e-15:
                reasons.append("inverted_ci_bounds")
            if mkey in F2B_PROPORTION_METRICS:
                if lo_f < 0.0:
                    reasons.append("proportion_ci_low_lt_0")
                if hi_f > 1.0:
                    reasons.append("proportion_ci_high_gt_1")
            elif mkey in F2B_POSITIVE_METRICS and lo_f < 0.0:
                reasons.append("positive_metric_ci_low_lt_0")
            elif mkey in F2B_CORRELATION_METRICS:
                if lo_f < -1.0:
                    reasons.append("correlation_ci_low_lt_minus_1")
                if hi_f > 1.0:
                    reasons.append("correlation_ci_high_gt_1")
            if reasons:
                violations.append(
                    {
                        "condition_id": cond_id,
                        "metric": mkey,
                        "ci95_low": lo_f,
                        "ci95_high": hi_f,
                        "reasons": reasons,
                    }
                )
    return {
        "passed": len(violations) == 0,
        "n_checked": n_checked,
        "n_violations": len(violations),
        "violations": violations,
    }


def recompute_f2b_bounded_cis(
    readout: Mapping[str, Any] | str | Path,
    *,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20262599,
    alpha: float = 0.05,
    uniqueness_tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
) -> dict[str, Any]:
    """Offline helper: recompute domain-bounded F2b CIs from an existing readout JSON/dict."""
    if isinstance(readout, (str, Path)):
        payload = json.loads(validate_input_path(readout).read_text(encoding="utf-8"))
    else:
        payload = dict(readout)

    per_arm = payload.get("per_arm_scores")
    if not isinstance(per_arm, list) or not per_arm:
        raise ValueError("recompute_f2b_bounded_cis requires non-empty 'per_arm_scores'")

    legacy_audit = audit_f2b_ci_bounds(payload.get("condition_summaries") or {})
    by_condition: dict[str, list[Mapping[str, Any]]] = {}
    for row in per_arm:
        by_condition.setdefault(str(row["condition_id"]), []).append(row)

    bounded_summaries, within_checks, cross_check = _summarize_f2b_conditions(
        by_condition,
        alpha=alpha,
        n_bootstrap=n_bootstrap,
        bootstrap_seed=bootstrap_seed,
        uniqueness_tol=uniqueness_tol,
    )
    return sanitize_for_json(
        {
            "n_arms": len(per_arm),
            "n_bootstrap": int(n_bootstrap),
            "bootstrap_seed": int(bootstrap_seed),
            "alpha": float(alpha),
            "legacy_ci_audit": legacy_audit,
            "bounded_ci_audit": audit_f2b_ci_bounds(bounded_summaries),
            "condition_summaries": bounded_summaries,
            "pairwise_uniqueness": {
                "within_condition": within_checks,
                "cross_condition_same_seed": cross_check,
                "passed": bool(
                    cross_check["passed"] and all(c["passed"] for c in within_checks.values())
                ),
            },
        }
    )


def _summarize_paired_differences(
    deltas: np.ndarray,
    *,
    tost_margin: float,
    n_bootstrap: int,
    bootstrap_seed: int,
    alpha: float,
) -> dict[str, Any]:
    """Compute Student-t 95% CI, percentile bootstrap 95% CI, Wilcoxon p, and TOST."""
    n = int(deltas.size)
    if n < 2 or not np.all(np.isfinite(deltas)):
        raise ValueError("Paired summary requires >= 2 finite delta values")
    if n_bootstrap < 200:
        raise ValueError(f"n_bootstrap must be >= 200, got {n_bootstrap}")
    if tost_margin <= 0.0:
        raise ValueError(f"tost_margin must be > 0, got {tost_margin}")

    df = n - 1
    mean_val = float(np.mean(deltas))
    median_val = float(np.median(deltas))
    sd_val = float(np.std(deltas, ddof=1))
    se_val = sd_val / math.sqrt(n)

    # Two-sided Student-t 95% CI & p-value
    if se_val <= 1.0e-15:
        t_stat = 0.0 if abs(mean_val) <= 1.0e-15 else math.copysign(math.inf, mean_val)
        p_ttest = 1.0 if abs(mean_val) <= 1.0e-15 else 0.0
        t_ci_low = mean_val
        t_ci_high = mean_val
    else:
        t_stat = mean_val / se_val
        p_ttest = float(2.0 * stats.t.sf(abs(t_stat), df=df))
        t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df=df))
        t_ci_low = mean_val - t_crit * se_val
        t_ci_high = mean_val + t_crit * se_val

    # Seeded percentile bootstrap 95% CIs (mean and median)
    rng = np.random.default_rng(bootstrap_seed)
    draws = deltas[rng.integers(0, n, size=(n_bootstrap, n))]
    boot_means = np.mean(draws, axis=1)
    boot_medians = np.median(draws, axis=1)
    q_lo, q_hi = 100.0 * (alpha / 2.0), 100.0 * (1.0 - alpha / 2.0)
    bmean_lo, bmean_hi = (float(x) for x in np.percentile(boot_means, [q_lo, q_hi]))
    bmed_lo, bmed_hi = (float(x) for x in np.percentile(boot_medians, [q_lo, q_hi]))

    # Two-sided Wilcoxon signed-rank p-value
    nonzero = deltas[np.abs(deltas) > 1.0e-15]
    if nonzero.size == 0:
        p_wilcoxon = 1.0
    else:
        try:
            p_wilcoxon = float(stats.wilcoxon(nonzero, alternative="two-sided").pvalue)
        except ValueError:
            p_wilcoxon = 1.0

    # TOST equivalence test within [-tost_margin, +tost_margin]
    low_bound = -float(tost_margin)
    high_bound = float(tost_margin)
    if se_val <= 1.0e-15:
        p_lower = 0.0 if mean_val > low_bound else 1.0
        p_upper = 0.0 if mean_val < high_bound else 1.0
        ci90_low = mean_val
        ci90_high = mean_val
    else:
        t_low = (mean_val - low_bound) / se_val
        t_high = (mean_val - high_bound) / se_val
        p_lower = float(stats.t.sf(t_low, df=df))
        p_upper = float(stats.t.cdf(t_high, df=df))
        t90 = float(stats.t.ppf(1.0 - alpha, df=df))
        ci90_low = mean_val - t90 * se_val
        ci90_high = mean_val + t90 * se_val
    p_tost = max(p_lower, p_upper)

    return {
        "n_pairs": n,
        "mean": mean_val,
        "median": median_val,
        "sd": sd_val,
        "se": se_val,
        "student_t": {
            "t_stat": t_stat,
            "df": df,
            "p_two_sided": p_ttest,
            "ci95_low": t_ci_low,
            "ci95_high": t_ci_high,
        },
        "bootstrap_mean": {
            "estimate": mean_val,
            "ci95_low": bmean_lo,
            "ci95_high": bmean_hi,
            "n_bootstrap": n_bootstrap,
            "seed": bootstrap_seed,
        },
        "bootstrap_median": {
            "estimate": median_val,
            "ci95_low": bmed_lo,
            "ci95_high": bmed_hi,
            "n_bootstrap": n_bootstrap,
            "seed": bootstrap_seed,
        },
        "wilcoxon_p_two_sided": p_wilcoxon,
        "tost": {
            "delta_low": low_bound,
            "delta_high": high_bound,
            "p_lower": p_lower,
            "p_upper": p_upper,
            "p_tost": p_tost,
            "ci90_low": ci90_low,
            "ci90_high": ci90_high,
            "alpha": float(alpha),
            "equivalent": bool(p_tost < alpha),
        },
    }


def validate_f2_prelaunch(
    manifest: Mapping[str, Any],
    *,
    config_root: str | Path | None = None,
    require_config_root: bool = False,
    ecr: Any | None = None,
    skip_aws: bool = False,
    allow_pending_wave_f0_lock: bool = True,
) -> dict[str, Any]:
    """Fail-closed prelaunch validation gate for any Wave F2 sub-wave manifest."""
    sub_wave = manifest.get("sub_wave")
    if not _is_valid_sub_wave_name(sub_wave):
        raise ValueError(f"Unknown Wave F2 sub_wave: {sub_wave!r}")

    arms = manifest.get("arms")
    if not isinstance(arms, list) or not arms:
        raise ValueError(f"Manifest {sub_wave}: 'arms' must be a non-empty list")
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Manifest {sub_wave}: exceeds fractional ceiling {MAX_ARMS_PER_SUB_WAVE} "
            f"(got {len(arms)} arms)"
        )
    if manifest.get("total_arms") != len(arms):
        raise ValueError(
            f"Manifest {sub_wave}: total_arms={manifest.get('total_arms')!r} != len(arms)={len(arms)}"
        )

    if not _biosafety_matches_exact(manifest.get("biosafety_scope_boundaries")):
        raise ValueError(
            f"Manifest {sub_wave}: biosafety_scope_boundaries missing or mismatched; "
            f"expected {BIOSAFETY_SCOPE_BOUNDARIES!r}"
        )

    if manifest.get("oxygen_preset_hash") != CANONICAL_OXYGEN_PRESET_HASH:
        raise ValueError(
            f"Manifest {sub_wave}: oxygen_preset_hash={manifest.get('oxygen_preset_hash')!r} "
            f"!= canonical {CANONICAL_OXYGEN_PRESET_HASH!r}"
        )

    bio_dt = manifest.get("bio_dt_s")
    if isinstance(bio_dt, bool) or not isinstance(bio_dt, (int, float)):
        raise TypeError(f"Manifest {sub_wave}: invalid bio_dt_s={bio_dt!r}")
    if float(bio_dt) not in ALLOWED_BIO_DT_S:
        raise ValueError(
            f"Manifest {sub_wave}: bio_dt_s={bio_dt!r} not in allowed {ALLOWED_BIO_DT_S}"
        )
    pending_lock = bool(manifest.get("pending_wave_f0_lock", True))
    if pending_lock and not allow_pending_wave_f0_lock:
        raise ValueError(
            f"Manifest {sub_wave}: pending_wave_f0_lock=True rejected when signed bio_dt required"
        )

    if sub_wave in T_UNIT_REQUIRED_SUB_WAVES:
        t_prov = manifest.get("t_unit_patch_provenance")
        if not isinstance(t_prov, Mapping):
            raise ValueError(
                f"Manifest {sub_wave}: missing required post-Wave-F1 t_unit_patch_provenance"
            )
        if t_prov.get("source_status") != POST_WAVE_F1_CALIBRATED_STATUS:
            raise ValueError(
                f"Manifest {sub_wave}: t_unit_patch_provenance.source_status must be "
                f"{POST_WAVE_F1_CALIBRATED_STATUS!r}, got {t_prov.get('source_status')!r}"
            )
        t_val = t_prov.get("t_unit_patch_mol_m3")
        if (
            isinstance(t_val, bool)
            or not isinstance(t_val, (int, float))
            or not math.isfinite(float(t_val))
            or float(t_val) <= 0.0
        ):
            raise ValueError(f"Manifest {sub_wave}: invalid t_unit_patch_mol_m3={t_val!r}")

    assert_no_quarantined_constants(dumps_strict_json(dict(manifest)), context=f"manifest:{sub_wave}")

    # Archival ECR guard
    ecr_block = manifest.get("ecr_image") or {}
    image = ecr_block.get("image") if isinstance(ecr_block, Mapping) else None
    ecr_verified = False
    ecr_tags: list[str] = []
    if not skip_aws:
        if not image:
            raise ValueError(f"Manifest {sub_wave}: missing ECR image URI for live prelaunch check")
        if ecr is None:
            raise ValueError(f"Manifest {sub_wave}: live ECR client required when skip_aws=False")
        info = verify_archival_ecr_image(ecr, str(image))
        ecr_verified = True
        ecr_tags = list(info["archival_tags"])
    elif image:
        parse_canonical_ecr_image(str(image))

    # Optional/required per-arm JSON verification on disk
    arms_checked = 0
    if require_config_root and config_root is None:
        raise ValueError(f"Manifest {sub_wave}: config_root is required for per-arm verification")

    seen_ids: set[str] = set()
    for entry in arms:
        arm_id = str(entry.get("arm_id", ""))
        if not arm_id or arm_id in seen_ids:
            raise ValueError(f"Manifest {sub_wave}: missing or duplicate arm_id {arm_id!r}")
        seen_ids.add(arm_id)
        if config_root is not None:
            rel = entry.get("relative_config_path")
            if not isinstance(rel, str) or not rel:
                raise ValueError(f"Manifest {sub_wave} {arm_id}: missing relative_config_path")
            cfg_path = validate_input_path_within(config_root, rel)
            raw_text = cfg_path.read_text(encoding="utf-8")
            assert_no_quarantined_constants(raw_text, context=arm_id)
            actual_sha = hashlib.sha256(raw_text.encode("utf-8")).hexdigest()
            expected_sha = entry.get("config_sha256")
            if expected_sha and actual_sha != expected_sha:
                raise ValueError(
                    f"Manifest {sub_wave} {arm_id}: SHA-256 mismatch "
                    f"(expected {expected_sha}, got {actual_sha})"
                )
            cfg = json.loads(raw_text)
            assert_strict_cpp_config_keys(cfg, context=f"Wave F2 {sub_wave} {arm_id}")
            assert_no_deprecated_mucus_accessibility(cfg, context=arm_id)
            if sub_wave == WAVE_F2C_SUB_WAVE:
                validate_f2c_pure_tabulated_config(
                    cfg, context=f"Wave F2 {sub_wave} {arm_id}"
                )
            else:
                validate_campaign_numerics(cfg, f"Wave F2 {sub_wave} {arm_id}")
                validate_layer1_mechanism_pairing(cfg, context=f"Wave F2 {sub_wave} {arm_id}")
                preset = cfg.get("oxygen.preset")
                if preset not in STAGE0_DTN_OXYGEN_REGIMES:
                    raise ValueError(
                        f"Manifest {sub_wave} {arm_id}: oxygen.preset={preset!r} is not one of "
                        f"Stage-0 DtN regimes {STAGE0_DTN_OXYGEN_REGIMES}"
                    )
            if cfg.get("_oxygen_preset_hash") != CANONICAL_OXYGEN_PRESET_HASH:
                raise ValueError(
                    f"Manifest {sub_wave} {arm_id}: config _oxygen_preset_hash mismatch"
                )
            if sub_wave in {WAVE_F2B_SUB_WAVE, WAVE_F2B_UNIFORM_Z_SUB_WAVE}:
                l2 = cfg.get("layer2") or {}
                if not l2.get("lean_snapshot_file"):
                    raise ValueError(
                        f"Manifest {sub_wave} {arm_id}: missing layer2.lean_snapshot_file"
                    )
                if int(l2.get("lean_snapshot_interval_steps", 0)) <= 0:
                    raise ValueError(
                        f"Manifest {sub_wave} {arm_id}: layer2.lean_snapshot_interval_steps must be > 0"
                    )
                audit = l2.get("audit") or {}
                patch_indices = audit.get("patch_indices") if isinstance(audit, Mapping) else None
                if not isinstance(patch_indices, list) or not patch_indices:
                    raise ValueError(
                        f"Manifest {sub_wave} {arm_id}: F2b microscopy requires live layer2.audit.patch_indices"
                    )
                if sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE:
                    z_frac = l2.get("live_immigration_z_slab_fraction")
                    if (
                        isinstance(z_frac, bool)
                        or not isinstance(z_frac, (int, float))
                        or not math.isclose(
                            float(z_frac), F2B_UNIFORM_Z_SLAB_FRACTION, rel_tol=0.0, abs_tol=1.0e-12
                        )
                    ):
                        raise ValueError(
                            f"Manifest {sub_wave} {arm_id}: uniform-z control requires "
                            f"layer2.live_immigration_z_slab_fraction == {F2B_UNIFORM_Z_SLAB_FRACTION}, "
                            f"got {z_frac!r}"
                        )
            if sub_wave == WAVE_F2C_SUB_WAVE:
                l2 = cfg.get("layer2") or {}
                l2_spec = cfg.get("_wave_f2_layer2_spec") or {}
                if l2_spec.get("microcolony_coupling_mode") != "sparse_microcolony_occupancy":
                    raise ValueError(
                        f"Manifest {sub_wave} {arm_id}: B4 v2 requires sparse_microcolony_occupancy"
                    )
                if float(l2.get("t_unit_patch_mol_m3", 0.0)) <= 0.0:
                    raise ValueError(f"Manifest {sub_wave} {arm_id}: missing positive t_unit_patch")
            arms_checked += 1

    return sanitize_for_json(
        {
            "passed": True,
            "sub_wave": sub_wave,
            "total_arms": len(arms),
            "arms_checked_on_disk": arms_checked,
            "bio_dt_s": float(bio_dt),
            "pending_wave_f0_lock": pending_lock,
            "oxygen_preset_hash": CANONICAL_OXYGEN_PRESET_HASH,
            "ecr_verified": ecr_verified,
            "ecr_archival_tags": ecr_tags,
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        }
    )


F2B_EVALUATION_SUB_WAVES: tuple[str, ...] = (
    WAVE_F2B_SUB_WAVE,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
)
F2B_UNIFORM_Z_HEALTHY_CONDITION: str = "healthy_distal_uniform_z"
F2B_UNIFORM_Z_INFLAMED_CONDITION: str = "inflamed_distal_uniform_z"
F2B_UNIFORM_Z_REQUIRED_CONDITIONS: tuple[str, ...] = (
    F2B_UNIFORM_Z_HEALTHY_CONDITION,
    F2B_UNIFORM_Z_INFLAMED_CONDITION,
)


def evaluate_f2a_patch_table(
    *,
    patch_table: Mapping[str, Any] | str | Path | None = None,
    results_dir: str | Path | None = None,
    t_unit_patch_json: str | Path | None = None,
    wave_f0_signoff: str | Path | None = None,
    git_sha: str | None = None,
    ecr_archival_tag: str | None = None,
    coupled_takeover_check: Sequence[dict[str, Any]] | Mapping[str, Any] | None = None,
    coupled_takeover_table_sha256: str | None = None,
    require_coupled_takeover_check: bool = False,
    require_coupled_takeover_table_match: bool = False,
    schema_path: str | Path = LIVE_SCHEMA_V2_PATH,
    output_patch_table_path: str | Path | None = None,
) -> dict[str, Any]:
    """Evaluate Wave F2a PatchTableV2 from either a compiled JSON or raw seed results."""
    if patch_table is None and results_dir is None:
        raise ValueError("Provide either patch_table or results_dir to evaluate_f2a_patch_table")

    if results_dir is not None:
        missing = [
            name
            for name, val in (
                ("t_unit_patch_json", t_unit_patch_json),
                ("wave_f0_signoff", wave_f0_signoff),
                ("git_sha", git_sha),
                ("ecr_archival_tag", ecr_archival_tag),
            )
            if val is None
        ]
        if missing:
            raise ValueError(
                f"Assembling PatchTableV2 from results_dir requires: {', '.join(missing)}"
            )
        _, gate_report = assemble_and_validate_patch_table_v2(
            results_dir,
            t_unit_patch_json=t_unit_patch_json,  # type: ignore[arg-type]
            wave_f0_signoff=wave_f0_signoff,  # type: ignore[arg-type]
            git_sha=str(git_sha),
            ecr_archival_tag=str(ecr_archival_tag),
            coupled_takeover_check=coupled_takeover_check,
            coupled_takeover_table_sha256=coupled_takeover_table_sha256,
            require_coupled_takeover_check=require_coupled_takeover_check,
            require_coupled_takeover_table_match=require_coupled_takeover_table_match,
            schema_path=schema_path,
            output_path=output_patch_table_path,
        )
        return sanitize_for_json({"wave": "F2a", **gate_report})

    expected_table_sha256: str | None = None
    if isinstance(patch_table, (str, Path)):
        trusted = validate_input_path(patch_table)
        raw_bytes = trusted.read_bytes()
        expected_table_sha256 = hashlib.sha256(raw_bytes).hexdigest()
        table_dict = json.loads(raw_bytes.decode("utf-8"))
    else:
        table_dict = dict(patch_table)  # type: ignore[arg-type]

    gate_report = validate_patch_table_v2_locked(
        table_dict,
        schema_path=schema_path,
        coupled_takeover_check=coupled_takeover_check,
        expected_patch_table_sha256=expected_table_sha256,
        coupled_takeover_table_sha256=coupled_takeover_table_sha256,
        require_coupled_takeover_check=require_coupled_takeover_check,
        require_coupled_takeover_table_match=require_coupled_takeover_table_match,
        raise_on_failure=False,
    )
    return sanitize_for_json({"wave": "F2a", **gate_report})


def _evaluate_f2b_spat08_gate(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    spat08_conds: list[str],
    *,
    spat08_min_gt_ratio: float,
    require_all_targets: bool,
    raw_pvalues: dict[str, float],
    failures: list[str],
) -> dict[str, Any] | None:
    if spat08_conds:
        gt_ratios = [
            float(r["spat08_gt_outer_inner_ratio"])
            for c in spat08_conds
            for r in by_condition[c]
        ]
        log2fcs = np.asarray(
            [float(r["spat08_gt_log2fc"]) for c in spat08_conds for r in by_condition[c]],
            dtype=np.float64,
        )
        mean_ratio = float(np.mean(gt_ratios))
        p_spat08 = (
            float(stats.ttest_1samp(log2fcs, 0.0, alternative="greater").pvalue)
            if log2fcs.size >= 2 and float(np.std(log2fcs, ddof=1)) > 1.0e-15
            else (0.0 if float(np.mean(log2fcs)) > 0.0 else 1.0)
        )
        raw_pvalues["SPAT-08_outer_enrichment"] = p_spat08
        spat08_ok = mean_ratio >= spat08_min_gt_ratio
        if not spat08_ok:
            failures.append(
                f"SPAT-08 failed: mean outer/inner ratio {mean_ratio:.3f} < {spat08_min_gt_ratio}"
            )
        return {
            "evaluated": True,
            "conditions": spat08_conds,
            "mean_gt_outer_inner_ratio": mean_ratio,
            "mean_gt_log2fc": float(np.mean(log2fcs)),
            "p_raw": p_spat08,
            "passed": spat08_ok,
        }
    if require_all_targets:
        failures.append("SPAT-08 not evaluated: missing healthy microscopy condition(s)")
        return {"evaluated": False, "passed": False}
    return None


def _evaluate_f2b_spat09_gate(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    distal_condition: str,
    *,
    spat09_min_distal_exclusion_frac: float,
    require_all_targets: bool,
    failures: list[str],
) -> dict[str, Any] | None:
    if distal_condition in by_condition:
        dist_rows = by_condition[distal_condition]
        excl_vals = np.asarray(
            [float(r["spat09_frac_outside_inner_50um"]) for r in dist_rows], dtype=np.float64
        )
        mean_excl = float(np.mean(excl_vals))
        spat09_ok = mean_excl >= spat09_min_distal_exclusion_frac
        if not spat09_ok:
            failures.append(
                f"SPAT-09 failed: distal frac_outside_inner_50um={mean_excl:.3f} "
                f"< {spat09_min_distal_exclusion_frac}"
            )
        return {
            "evaluated": True,
            "condition": distal_condition,
            "mean_frac_outside_inner_50um": mean_excl,
            "mean_sterile_inner_mucus_depth_um": float(
                np.mean([float(r["spat09_sterile_inner_mucus_depth_um"]) for r in dist_rows])
            ),
            "passed": spat09_ok,
        }
    if require_all_targets:
        failures.append(f"SPAT-09 not evaluated: missing condition {distal_condition!r}")
        return {"evaluated": False, "passed": False}
    return None


def _evaluate_f2b_spat03_gate(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    *,
    spat03_min_seeded_morans_i: float,
    require_all_targets: bool,
    raw_pvalues: dict[str, float],
    failures: list[str],
) -> dict[str, Any] | None:
    if (
        "spat03_lattice_local_seeded" in by_condition
        and "spat03_lattice_well_mixed_null" in by_condition
    ):
        seeded_mi = np.asarray(
            [float(r["spat03_morans_i"]) for r in by_condition["spat03_lattice_local_seeded"]],
            dtype=np.float64,
        )
        null_mi = np.asarray(
            [float(r["spat03_morans_i"]) for r in by_condition["spat03_lattice_well_mixed_null"]],
            dtype=np.float64,
        )
        if seeded_mi.size >= 2 and null_mi.size >= 2:
            p_spat03 = float(
                stats.mannwhitneyu(seeded_mi, null_mi, alternative="greater").pvalue
            )
        else:
            p_spat03 = 1.0
        raw_pvalues["SPAT-03_seeded_vs_null_morans_i"] = p_spat03
        mean_seeded = float(np.mean(seeded_mi))
        mean_null = float(np.mean(null_mi))
        spat03_ok = mean_seeded >= spat03_min_seeded_morans_i and mean_seeded > mean_null
        if not spat03_ok:
            failures.append(
                f"SPAT-03 failed: local-seeded Moran's I ({mean_seeded:.4f}) not exceeding "
                f"well-mixed null ({mean_null:.4f}) and floor ({spat03_min_seeded_morans_i})"
            )
        return {
            "evaluated": True,
            "mean_seeded_morans_i": mean_seeded,
            "mean_well_mixed_null_morans_i": mean_null,
            "p_raw": p_spat03,
            "passed": spat03_ok,
        }
    if require_all_targets:
        failures.append(
            "SPAT-03 not evaluated: missing 'spat03_lattice_local_seeded' or "
            "'spat03_lattice_well_mixed_null'"
        )
        return {"evaluated": False, "passed": False}
    return None


def _evaluate_f2b_uniform_z_gates(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    *,
    min_paired_seeds: int,
    spat08_min_gt_ratio: float,
    spat09_min_distal_exclusion_frac: float,
    require_all_targets: bool,
    n_bootstrap: int,
    rng_seed: int,
    alpha: float,
    raw_pvalues: dict[str, float],
    failures: list[str],
) -> tuple[dict[str, Any], int]:
    """Evaluate paired-seed SPAT-08/SPAT-09 gates for F2b_uniform_z_control."""
    expected_set = set(F2B_UNIFORM_Z_REQUIRED_CONDITIONS)
    unexpected = sorted(set(by_condition.keys()) - expected_set)
    if unexpected:
        failures.append(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} contains unexpected condition(s): {unexpected}"
        )
    missing = [c for c in F2B_UNIFORM_Z_REQUIRED_CONDITIONS if c not in by_condition]
    if missing and require_all_targets:
        failures.append(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} missing required condition(s): {missing}"
        )

    seed_maps: dict[str, dict[int, Mapping[str, Any]]] = {}
    for cond_id in F2B_UNIFORM_Z_REQUIRED_CONDITIONS:
        rows = by_condition.get(cond_id, ())
        smap: dict[int, Mapping[str, Any]] = {}
        dup_seeds: list[int] = []
        for row in rows:
            s = int(row["seed"])
            if s in smap:
                dup_seeds.append(s)
            else:
                smap[s] = row
        if dup_seeds:
            failures.append(
                f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} condition {cond_id} has duplicate seeds: "
                f"{sorted(dup_seeds)}"
            )
        seed_maps[cond_id] = smap

    healthy_map = seed_maps[F2B_UNIFORM_Z_HEALTHY_CONDITION]
    inflamed_map = seed_maps[F2B_UNIFORM_Z_INFLAMED_CONDITION]
    paired_seeds = sorted(set(healthy_map).intersection(inflamed_map))
    unpaired_healthy = sorted(set(healthy_map) - set(inflamed_map))
    unpaired_inflamed = sorted(set(inflamed_map) - set(healthy_map))
    if unpaired_healthy or unpaired_inflamed:
        failures.append(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} has unpaired seeds: "
            f"healthy_only={unpaired_healthy}, inflamed_only={unpaired_inflamed}"
        )
    if require_all_targets and len(paired_seeds) < min_paired_seeds:
        failures.append(
            f"{WAVE_F2B_UNIFORM_Z_SUB_WAVE} requires >= {min_paired_seeds} paired seeds, "
            f"got {len(paired_seeds)}"
        )

    target_gates: dict[str, Any] = {}
    spat08_conds = (
        [F2B_UNIFORM_Z_HEALTHY_CONDITION]
        if F2B_UNIFORM_Z_HEALTHY_CONDITION in by_condition
        else []
    )
    spat08_gate = _evaluate_f2b_spat08_gate(
        by_condition,
        spat08_conds,
        spat08_min_gt_ratio=spat08_min_gt_ratio,
        require_all_targets=require_all_targets,
        raw_pvalues=raw_pvalues,
        failures=failures,
    )
    if spat08_gate is not None:
        target_gates["SPAT-08"] = spat08_gate

    spat09_gate = _evaluate_f2b_spat09_gate(
        by_condition,
        F2B_UNIFORM_Z_HEALTHY_CONDITION,
        spat09_min_distal_exclusion_frac=spat09_min_distal_exclusion_frac,
        require_all_targets=require_all_targets,
        failures=failures,
    )
    if spat09_gate is not None:
        target_gates["SPAT-09"] = spat09_gate

    if len(paired_seeds) >= 2:
        paired_specs = (
            (
                "SPAT-08",
                "spat08_gt_log2fc",
                "paired_healthy_vs_inflamed_log2fc",
                "SPAT-08_paired_healthy_vs_inflamed_log2fc",
                rng_seed + 17,
            ),
            (
                "SPAT-09",
                "spat09_frac_outside_inner_50um",
                "paired_healthy_vs_inflamed_exclusion",
                "SPAT-09_paired_healthy_vs_inflamed_exclusion",
                rng_seed + 29,
            ),
        )
        for gate_key, metric_key, field_name, p_label, bseed in paired_specs:
            deltas = np.asarray(
                [
                    float(healthy_map[s][metric_key]) - float(inflamed_map[s][metric_key])
                    for s in paired_seeds
                ],
                dtype=np.float64,
            )
            paired_summary = _summarize_paired_differences(
                deltas,
                tost_margin=0.05,
                n_bootstrap=n_bootstrap,
                bootstrap_seed=bseed,
                alpha=alpha,
            )
            raw_pvalues[p_label] = float(paired_summary["student_t"]["p_two_sided"])
            if gate_key in target_gates:
                target_gates[gate_key]["n_paired_seeds"] = len(paired_seeds)
                target_gates[gate_key][field_name] = paired_summary

    return target_gates, len(paired_seeds)


def evaluate_f2b_spat_microscopy(
    records: Sequence[Mapping[str, Any]],
    *,
    sub_wave: str = WAVE_F2B_SUB_WAVE,
    expected_arm_ids: Sequence[str] | None = None,
    require_all_targets: bool = True,
    min_seeds_per_condition: int | None = None,
    max_clip_ratio: float = MAX_CLIP_TO_FLUX_RATIO,
    spat08_min_gt_ratio: float = 1.0,
    spat09_min_distal_exclusion_frac: float = 0.80,
    spat03_min_seeded_morans_i: float = 0.05,
    rng_seed: int = 20262599,
    n_bootstrap: int = 2000,
    alpha: float = 0.05,
    require_pairwise_uniqueness: bool = True,
    uniqueness_tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    require_execution_provenance: bool = False,
) -> dict[str, Any]:
    """Score F2b C++ Layer-2 lean-snapshot microscopy outputs for SPAT-08/09/03 or uniform-z."""
    if sub_wave not in F2B_EVALUATION_SUB_WAVES:
        raise ValueError(
            f"Unsupported F2b sub_wave {sub_wave!r}; expected one of {F2B_EVALUATION_SUB_WAVES}"
        )
    if AGENT_RECORD_DTYPE.itemsize != EXPECTED_AGENT_RECORD_BYTES:
        raise ValueError(
            f"AGENT_RECORD_DTYPE size changed: expected {EXPECTED_AGENT_RECORD_BYTES} B, "
            f"got {AGENT_RECORD_DTYPE.itemsize} B"
        )
    if LATTICE_PATCH_DTYPE.itemsize != EXPECTED_LATTICE_PATCH_BYTES:
        raise ValueError(
            f"LATTICE_PATCH_DTYPE size changed: expected {EXPECTED_LATTICE_PATCH_BYTES} B, "
            f"got {LATTICE_PATCH_DTYPE.itemsize} B"
        )
    if not records:
        raise ValueError("evaluate_f2b_spat_microscopy requires at least one arm record")

    effective_min_seeds = (
        int(min_seeds_per_condition)
        if min_seeds_per_condition is not None
        else (
            TIER2_MIN_PAIRED_SEEDS
            if sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE
            else 10
        )
    )

    failures: list[str] = []
    execution_independence = audit_execution_independence(
        records,
        label=f"F2b:{sub_wave}",
        require_provenance=require_execution_provenance,
    )
    failures.extend(execution_independence["failures"])
    seen_arms: set[str] = set()
    by_condition: dict[str, list[dict[str, Any]]] = {}
    per_arm_scores: list[dict[str, Any]] = []

    for idx, rec in enumerate(records):
        arm_id = str(rec.get("arm_id", f"arm_{idx}"))
        if arm_id in seen_arms:
            failures.append(f"duplicate arm_id in F2b records: {arm_id}")
            continue
        seen_arms.add(arm_id)
        failures.extend(
            _check_arm_completion_and_conservation(
                rec, arm_id=arm_id, max_clip_ratio=max_clip_ratio
            )
        )

        cond_id = str(rec.get("condition_id", rec.get("treatment", "unspecified")))
        snap_source = rec.get("snapshot", rec.get("snapshot_path"))
        if snap_source is None:
            failures.append(f"{arm_id}: missing 'snapshot' or 'snapshot_path'")
            continue

        seed_val = int(rec.get("seed", idx))
        scored = score_lean_snapshot_spat08_spat09_spat03(
            snap_source,
            step_idx=rec.get("step_idx"),
            rng=np.random.default_rng(rng_seed + seed_val),
        )
        entry = {
            "arm_id": arm_id,
            "condition_id": cond_id,
            "seed": seed_val,
            "n_agents": int(scored["n_agents"]),
            "spat08_gt_outer_inner_ratio": float(scored["spat08_gt_outer_inner_ratio"]),
            "spat08_gt_log2fc": float(scored["spat08_gt_log2fc"]),
            "spat08_optical_superficial_to_deep_ratio": float(
                scored["spat08_optical_superficial_to_deep_ratio"]
            ),
            "spat08_optical_outer_vs_inner_log2fc": float(
                scored["spat08_optical_outer_vs_inner_log2fc"]
            ),
            "spat09_sterile_inner_mucus_depth_um": float(
                scored["spat09_sterile_inner_mucus_depth_um"]
            ),
            "spat09_frac_outside_inner_50um": float(scored["spat09_frac_outside_inner_50um"]),
            "spat03_lattice_occupancy_frac": float(scored["spat03_lattice_occupancy_frac"]),
            "spat03_morans_i": float(scored["spat03_morans_i"]),
        }
        per_arm_scores.append(entry)
        by_condition.setdefault(cond_id, []).append(entry)

    if expected_arm_ids is not None:
        missing_arms = sorted(set(expected_arm_ids) - seen_arms)
        if missing_arms:
            failures.append(f"missing {len(missing_arms)} expected F2b arm(s): {missing_arms[:5]}")

    condition_summaries, within_uniqueness, cross_uniqueness = _summarize_f2b_conditions(
        by_condition,
        alpha=alpha,
        n_bootstrap=n_bootstrap,
        bootstrap_seed=rng_seed,
        uniqueness_tol=uniqueness_tol,
    )
    for cond_id, rows in sorted(by_condition.items()):
        if len(rows) < effective_min_seeds:
            failures.append(
                f"condition {cond_id}: n={len(rows)} < required min_seeds_per_condition={effective_min_seeds}"
            )
        within_chk = within_uniqueness[cond_id]
        if require_pairwise_uniqueness and not within_chk["passed"]:
            if within_chk.get("insufficient_replicates"):
                failures.append(
                    f"insufficient distinct-seed replicates for output-tie audit in {cond_id}: "
                    f"{within_chk['n_trajectories']} replicate(s)"
                )
            else:
                failures.append(
                    f"replicate output structural duplicate cluster in {cond_id}: "
                    f"{within_chk['total_nonboundary_tied_replicate_count']}/{within_chk['n_seeds']} tied replicate(s); "
                    f"{within_chk['failure_reasons']}"
                )
    if require_pairwise_uniqueness and not cross_uniqueness["passed"]:
        failures.append(
            f"cross-condition same-seed saturated output collapse: "
            f"{cross_uniqueness['n_tie_pairs']}/{cross_uniqueness['n_shared_pairs_checked']} tied pair(s) "
            f"exceeds fraction {cross_uniqueness['max_tie_pair_fraction']:.3f}"
        )

    ci_bounds_audit = audit_f2b_ci_bounds(condition_summaries)
    if not ci_bounds_audit["passed"]:
        failures.append(
            f"ADV-049 F2b CI domain violation: {ci_bounds_audit['n_violations']} out-of-bounds CI(s)"
        )

    raw_pvalues: dict[str, float] = {}
    n_paired_seeds: int | None = None
    if sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE:
        target_gates, n_paired_seeds = _evaluate_f2b_uniform_z_gates(
            by_condition,
            min_paired_seeds=effective_min_seeds,
            spat08_min_gt_ratio=spat08_min_gt_ratio,
            spat09_min_distal_exclusion_frac=spat09_min_distal_exclusion_frac,
            require_all_targets=require_all_targets,
            n_bootstrap=n_bootstrap,
            rng_seed=rng_seed,
            alpha=alpha,
            raw_pvalues=raw_pvalues,
            failures=failures,
        )
    else:
        target_gates = {}
        spat08_conds = [c for c in condition_summaries if "healthy" in c]
        spat08_gate = _evaluate_f2b_spat08_gate(
            by_condition,
            spat08_conds,
            spat08_min_gt_ratio=spat08_min_gt_ratio,
            require_all_targets=require_all_targets,
            raw_pvalues=raw_pvalues,
            failures=failures,
        )
        if spat08_gate is not None:
            target_gates["SPAT-08"] = spat08_gate

        spat09_gate = _evaluate_f2b_spat09_gate(
            by_condition,
            "spat08_09_healthy_distal",
            spat09_min_distal_exclusion_frac=spat09_min_distal_exclusion_frac,
            require_all_targets=require_all_targets,
            failures=failures,
        )
        if spat09_gate is not None:
            target_gates["SPAT-09"] = spat09_gate

        spat03_gate = _evaluate_f2b_spat03_gate(
            by_condition,
            spat03_min_seeded_morans_i=spat03_min_seeded_morans_i,
            require_all_targets=require_all_targets,
            raw_pvalues=raw_pvalues,
            failures=failures,
        )
        if spat03_gate is not None:
            target_gates["SPAT-03"] = spat03_gate

    holm_adjusted = _holm_stepdown_adjust(raw_pvalues)
    for target_key, p_label, out_key in (
        ("SPAT-08", "SPAT-08_outer_enrichment", "p_holm"),
        ("SPAT-08", "SPAT-08_paired_healthy_vs_inflamed_log2fc", "paired_p_holm"),
        ("SPAT-09", "SPAT-09_paired_healthy_vs_inflamed_exclusion", "paired_p_holm"),
        ("SPAT-03", "SPAT-03_seeded_vs_null_morans_i", "p_holm"),
    ):
        if target_key in target_gates and p_label in holm_adjusted:
            target_gates[target_key][out_key] = holm_adjusted[p_label]

    result: dict[str, Any] = {
        "wave": "F2b",
        "sub_wave": sub_wave,
        "passed": len(failures) == 0,
        "n_arms": len(per_arm_scores),
        "n_bootstrap": int(n_bootstrap),
        "require_all_targets": bool(require_all_targets),
        "lean_snapshot_record_bytes": {
            "agent_record_bytes": AGENT_RECORD_DTYPE.itemsize,
            "lattice_patch_record_bytes": LATTICE_PATCH_DTYPE.itemsize,
        },
        "condition_summaries": condition_summaries,
        "ci_bounds_audit": ci_bounds_audit,
        "execution_independence": execution_independence,
        "pairwise_uniqueness": {
            "semantics": "replicate_output_tie_audit.v1",
            "within_condition": within_uniqueness,
            "cross_condition_same_seed": cross_uniqueness,
            "passed": bool(
                cross_uniqueness["passed"]
                and all(c["passed"] for c in within_uniqueness.values())
            ),
        },
        "target_gates": target_gates,
        "holm_adjusted_pvalues": holm_adjusted,
        "off_sandbox_czi_psf_scope": dict(OFF_SANDBOX_CZI_PSF_SCOPE),
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "per_arm_scores": per_arm_scores,
        "failures": failures,
    }
    if n_paired_seeds is not None:
        result["n_paired_seeds"] = n_paired_seeds
    return sanitize_for_json(result)


def _extract_producer_fraction(record: Mapping[str, Any], arm_id: str) -> float:
    if "final_producer_fraction" in record and record["final_producer_fraction"] is not None:
        val = float(record["final_producer_fraction"])
    elif "f_c" in record and record["f_c"] is not None:
        val = float(record["f_c"])
    elif "final_producer_cells" in record and "final_sensitive_cells" in record:
        prod = float(record["final_producer_cells"])
        sens = float(record["final_sensitive_cells"])
        total = prod + sens
        val = (prod / total) if total > 0.0 else 0.0
    else:
        raise ValueError(
            f"{arm_id}: missing final_producer_fraction / f_c / (final_producer_cells, final_sensitive_cells)"
        )
    if not math.isfinite(val) or val < 0.0 or val > 1.0:
        raise ValueError(f"{arm_id}: producer fraction must lie in [0, 1], got {val!r}")
    return val


def evaluate_f2c_b4_v2(
    records: Sequence[Mapping[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    min_paired_seeds: int = TIER2_MIN_PAIRED_SEEDS,
    tost_margin: float = 0.05,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20263099,
    alpha: float = 0.05,
    max_clip_ratio: float = MAX_CLIP_TO_FLUX_RATIO,
    require_pairwise_uniqueness: bool = True,
    uniqueness_tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    require_execution_provenance: bool = False,
) -> dict[str, Any]:
    """Evaluate Tier-2 ``n = 20`` paired ``B4 v2`` ``ColE2`` producer vs ``kill_null`` arms."""
    if not records:
        raise ValueError("evaluate_f2c_b4_v2 requires paired producer and kill_null arm records")

    failures: list[str] = []
    execution_independence = audit_execution_independence(
        records,
        label="F2c_b4_v2",
        require_provenance=require_execution_provenance,
    )
    failures.extend(execution_independence["failures"])
    seen_arms: set[str] = set()
    by_seed: dict[int, dict[str, dict[str, Any]]] = {}

    for idx, rec in enumerate(records):
        arm_id = str(rec.get("arm_id", f"b4v2_arm_{idx}"))
        if arm_id in seen_arms:
            failures.append(f"duplicate arm_id in F2c records: {arm_id}")
            continue
        seen_arms.add(arm_id)
        failures.extend(
            _check_arm_completion_and_conservation(
                rec, arm_id=arm_id, max_clip_ratio=max_clip_ratio
            )
        )
        if rec.get("supercritical_takeover") is True:
            failures.append(f"{arm_id}: supercritical Layer-2->Layer-3 takeover flagged")

        if "seed" not in rec or isinstance(rec["seed"], bool):
            failures.append(f"{arm_id}: missing integer 'seed'")
            continue
        seed = int(rec["seed"])
        treatment = str(rec.get("treatment", ""))
        if treatment not in {"cole2_producer", "kill_null"}:
            failures.append(
                f"{arm_id}: unexpected treatment {treatment!r}; expected 'cole2_producer' or 'kill_null'"
            )
            continue

        try:
            f_c = _extract_producer_fraction(rec, arm_id)
        except ValueError as exc:
            failures.append(str(exc))
            continue

        seed_bucket = by_seed.setdefault(seed, {})
        if treatment in seed_bucket:
            failures.append(f"duplicate ({seed}, {treatment}) pair entry")
            continue
        seed_bucket[treatment] = {
            "arm_id": arm_id,
            "f_c": f_c,
            "final_sensitive_cells": rec.get("final_sensitive_cells"),
        }

    if expected_arm_ids is not None:
        missing_arms = sorted(set(expected_arm_ids) - seen_arms)
        if missing_arms:
            failures.append(f"missing {len(missing_arms)} expected F2c arm(s): {missing_arms[:5]}")

    paired_rows: list[dict[str, Any]] = []
    unpaired_seeds: list[int] = []
    for seed in sorted(by_seed):
        bucket = by_seed[seed]
        if "cole2_producer" in bucket and "kill_null" in bucket:
            fc_prod = float(bucket["cole2_producer"]["f_c"])
            fc_null = float(bucket["kill_null"]["f_c"])
            paired_rows.append(
                {
                    "seed": seed,
                    "f_c_producer": fc_prod,
                    "f_c_kill_null": fc_null,
                    "delta_f_c": fc_prod - fc_null,
                }
            )
        else:
            unpaired_seeds.append(seed)

    if unpaired_seeds:
        failures.append(f"unpaired seeds missing producer or kill_null arm: {unpaired_seeds}")
    if len(paired_rows) < min_paired_seeds:
        failures.append(
            f"Tier-2 B4 v2 requires >= {min_paired_seeds} paired seeds, got {len(paired_rows)}"
        )

    uniqueness_checks: dict[str, dict[str, Any]] = {
        key: check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r[key])) for r in paired_rows],
            tol=uniqueness_tol,
            label=f"f2c:{key}",
        )
        for key in ("f_c_producer", "f_c_kill_null", "delta_f_c")
    }
    uniqueness_passed = all(c["passed"] for c in uniqueness_checks.values())
    if require_pairwise_uniqueness and not uniqueness_passed:
        for metric_name, chk in uniqueness_checks.items():
            if not chk["passed"]:
                if chk.get("insufficient_replicates"):
                    failures.append(
                        f"insufficient distinct-seed replicates for output-tie audit on {metric_name}: "
                        f"{chk['n_trajectories']} replicate(s)"
                    )
                else:
                    failures.append(
                        f"replicate output structural duplicate cluster on {metric_name}: "
                        f"{chk['total_nonboundary_tied_replicate_count']}/{chk['n_seeds']} tied replicate(s); "
                        f"{chk['failure_reasons']}"
                    )

    delta_stats: dict[str, Any] | None = None
    wilson_pos: dict[str, Any] | None = None
    holm_pvalues: dict[str, float] = {}
    if len(paired_rows) >= 2:
        deltas = np.asarray([r["delta_f_c"] for r in paired_rows], dtype=np.float64)
        delta_stats = _summarize_paired_differences(
            deltas,
            tost_margin=tost_margin,
            n_bootstrap=n_bootstrap,
            bootstrap_seed=bootstrap_seed,
            alpha=alpha,
        )
        n_pos = int(np.sum(deltas > 0.0))
        wilson_pos = _wilson_proportion_interval(n_pos, len(paired_rows), alpha=alpha)

        raw_family_p: dict[str, float] = {
            "delta_f_c_student_t": float(delta_stats["student_t"]["p_two_sided"]),
            "delta_f_c_wilcoxon": float(delta_stats["wilcoxon_p_two_sided"]),
        }
        # Optional secondary paired sensitive-cell log10 suppression contrast
        sens_deltas: list[float] = []
        for row in paired_rows:
            s_prod = by_seed[row["seed"]]["cole2_producer"].get("final_sensitive_cells")
            s_null = by_seed[row["seed"]]["kill_null"].get("final_sensitive_cells")
            if s_prod is not None and s_null is not None:
                sens_deltas.append(math.log10(float(s_prod) + 1.0) - math.log10(float(s_null) + 1.0))
        if len(sens_deltas) == len(paired_rows):
            s_arr = np.asarray(sens_deltas, dtype=np.float64)
            if float(np.std(s_arr, ddof=1)) > 1.0e-15:
                raw_family_p["delta_log10_sensitive_cells"] = float(
                    stats.ttest_1samp(s_arr, 0.0).pvalue
                )
            else:
                raw_family_p["delta_log10_sensitive_cells"] = (
                    1.0 if abs(float(np.mean(s_arr))) <= 1.0e-15 else 0.0
                )
        holm_pvalues = _holm_stepdown_adjust(raw_family_p)

    return sanitize_for_json(
        {
            "wave": "F2c",
            "passed": len(failures) == 0,
            "n_arms": len(seen_arms),
            "n_paired_seeds": len(paired_rows),
            "min_required_paired_seeds": min_paired_seeds,
            "delta_f_c": delta_stats,
            "positive_advantage_wilson_ci": wilson_pos,
            "holm_adjusted_pvalues": holm_pvalues,
            "execution_independence": execution_independence,
            "pairwise_uniqueness": {
                "semantics": "replicate_output_tie_audit.v1",
                "tol": float(uniqueness_tol),
                "passed": uniqueness_passed,
                "checks": uniqueness_checks,
            },
            "paired_observations": paired_rows,
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "failures": failures,
        }
    )


__all__ = [
    "F2B_CORRELATION_METRICS",
    "F2B_EVALUATION_SUB_WAVES",
    "F2B_METRIC_KEYS",
    "F2B_POSITIVE_METRICS",
    "F2B_PROPORTION_METRICS",
    "F2B_UNIFORM_Z_HEALTHY_CONDITION",
    "F2B_UNIFORM_Z_INFLAMED_CONDITION",
    "F2B_UNIFORM_Z_REQUIRED_CONDITIONS",
    "PAIRWISE_TRAJECTORY_UNIQUENESS_TOL",
    "audit_f2b_ci_bounds",
    "check_cross_condition_same_seed_uniqueness",
    "check_pairwise_trajectory_uniqueness",
    "check_pairwise_vector_uniqueness",
    "evaluate_f2a_patch_table",
    "evaluate_f2b_spat_microscopy",
    "evaluate_f2c_b4_v2",
    "recompute_f2b_bounded_cis",
    "validate_f2_prelaunch",
]
