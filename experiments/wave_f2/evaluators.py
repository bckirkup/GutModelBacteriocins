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
    and log / percentile bootstrap for positive ratios and depths) and fail-closed
    pairwise trajectory-uniqueness checks (``min_{i<j} |x_i - x_j| > 1e-12``).
  - ``evaluate_f2c_b4_v2``: evaluates Tier-2 ``n = 20`` paired ``ColE2`` producer vs
    ``kill_null`` ``delta_f_C`` with two-sided 95% Student-t + bootstrap CIs,
    Holm-Bonferroni correction, TOST equivalence bounds, Wilson proportion CIs,
    and fail-closed pairwise trajectory-uniqueness checks.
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
    WAVE_F2_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
    WAVE_F2C_SUB_WAVE,
)
from wave_f2.configs import (
    F2B_UNIFORM_Z_SLAB_FRACTION,
    WAVE_F2A_COLICIN_ROBUSTNESS_SUB_WAVE,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    WAVE_F2_ALL_SUB_WAVES,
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


def check_pairwise_trajectory_uniqueness(
    seed_values: Mapping[int, float] | Sequence[tuple[int, float]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectory",
) -> dict[str, Any]:
    """Fail-closed ADV-047 guard requiring min_{i<j} |x_i - x_j| > tol across distinct seeds."""
    if tol < 0.0 or not math.isfinite(float(tol)):
        raise ValueError(f"uniqueness tolerance must be finite and >= 0, got {tol!r}")

    items: list[tuple[int, float]]
    if isinstance(seed_values, Mapping):
        items = sorted((int(k), float(v)) for k, v in seed_values.items())
    else:
        items = sorted((int(k), float(v)) for k, v in seed_values)

    collisions: list[dict[str, Any]] = []
    min_diff: float | None = None
    for i in range(len(items)):
        seed_a, val_a = items[i]
        for j in range(i + 1, len(items)):
            seed_b, val_b = items[j]
            if seed_a == seed_b:
                continue
            diff = abs(val_a - val_b)
            if min_diff is None or diff < min_diff:
                min_diff = diff
            if not math.isfinite(diff) or diff <= tol:
                collisions.append(
                    {
                        "seed_a": seed_a,
                        "seed_b": seed_b,
                        "value_a": val_a,
                        "value_b": val_b,
                        "abs_diff": diff,
                    }
                )

    return {
        "label": str(label),
        "n_seeds": len(items),
        "tol": float(tol),
        "min_pairwise_abs_diff": min_diff,
        "n_collisions": len(collisions),
        "collisions": collisions,
        "passed": len(collisions) == 0,
    }


def check_pairwise_vector_uniqueness(
    seed_vectors: Mapping[int, Sequence[float]] | Sequence[tuple[int, Sequence[float]]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectory_vector",
) -> dict[str, Any]:
    """Fail-closed ADV-047 guard requiring min_{i<j} ||v_i - v_j||_inf > tol across distinct seeds."""
    if tol < 0.0 or not math.isfinite(float(tol)):
        raise ValueError(f"uniqueness tolerance must be finite and >= 0, got {tol!r}")

    items: list[tuple[int, np.ndarray]]
    if isinstance(seed_vectors, Mapping):
        items = sorted(
            (int(k), np.asarray(v, dtype=np.float64)) for k, v in seed_vectors.items()
        )
    else:
        items = sorted(
            (int(k), np.asarray(v, dtype=np.float64)) for k, v in seed_vectors
        )

    collisions: list[dict[str, Any]] = []
    min_linf: float | None = None
    for i in range(len(items)):
        seed_a, vec_a = items[i]
        for j in range(i + 1, len(items)):
            seed_b, vec_b = items[j]
            if seed_a == seed_b:
                continue
            linf = float(np.max(np.abs(vec_a - vec_b))) if vec_a.size else 0.0
            if min_linf is None or linf < min_linf:
                min_linf = linf
            if not math.isfinite(linf) or linf <= tol:
                collisions.append(
                    {
                        "seed_a": seed_a,
                        "seed_b": seed_b,
                        "linf_diff": linf,
                    }
                )

    return {
        "label": str(label),
        "n_seeds": len(items),
        "tol": float(tol),
        "min_pairwise_linf_diff": min_linf,
        "n_collisions": len(collisions),
        "collisions": collisions,
        "passed": len(collisions) == 0,
    }


def check_cross_condition_same_seed_uniqueness(
    by_condition: Mapping[str, Sequence[Mapping[str, Any]]],
    metric_keys: Sequence[str] = F2B_METRIC_KEYS,
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
) -> dict[str, Any]:
    """Fail-closed ADV-047 guard rejecting identical same-seed vectors across distinct conditions."""
    if tol < 0.0 or not math.isfinite(float(tol)):
        raise ValueError(f"uniqueness tolerance must be finite and >= 0, got {tol!r}")

    cond_names = sorted(by_condition.keys())
    cond_seed_vecs: dict[str, dict[int, np.ndarray]] = {}
    for cid in cond_names:
        seed_map: dict[int, np.ndarray] = {}
        for row in by_condition[cid]:
            seed_map[int(row["seed"])] = np.asarray(
                [float(row[k]) for k in metric_keys], dtype=np.float64
            )
        cond_seed_vecs[cid] = seed_map

    collisions: list[dict[str, Any]] = []
    min_linf: float | None = None
    checked = 0
    for i in range(len(cond_names)):
        cid_a = cond_names[i]
        map_a = cond_seed_vecs[cid_a]
        for j in range(i + 1, len(cond_names)):
            cid_b = cond_names[j]
            map_b = cond_seed_vecs[cid_b]
            for seed in sorted(set(map_a).intersection(map_b)):
                checked += 1
                linf = float(np.max(np.abs(map_a[seed] - map_b[seed])))
                if min_linf is None or linf < min_linf:
                    min_linf = linf
                if not math.isfinite(linf) or linf <= tol:
                    collisions.append(
                        {
                            "condition_a": cid_a,
                            "condition_b": cid_b,
                            "seed": seed,
                            "linf_diff": linf,
                        }
                    )

    return {
        "tol": float(tol),
        "n_shared_pairs_checked": checked,
        "min_cross_condition_linf_diff": min_linf,
        "n_collisions": len(collisions),
        "collisions": collisions,
        "passed": len(collisions) == 0,
    }


def _stable_metric_seed(base_seed: int, cond_id: str, metric_key: str) -> int:
    digest = hashlib.sha256(f"{base_seed}:{cond_id}:{metric_key}".encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "little") % (2**31 - 1)


def _summarize_f2b_metric_bounded(
    vals: np.ndarray,
    *,
    metric_key: str,
    cond_id: str = "",
    alpha: float = 0.05,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20262599,
) -> dict[str, Any]:
    """Compute domain-respecting 95% CIs for Wave F2b microscopy metrics (ADV-049).

    - ``[0, 1]`` proportions (``F2B_PROPORTION_METRICS``): exact Wilson score interval
      when observations are binary ``{0, 1}`` (including degenerate all-0 / all-1),
      or seeded logit-bootstrap strictly inside ``[0, 1]`` for continuous proportions.
    - Non-negative / positive ratios & depths (``F2B_POSITIVE_METRICS``): seeded
      log-bootstrap when all observations are strictly positive (guaranteeing
      ``ci95_low > 0``), or seeded percentile bootstrap clamped at ``>= 0`` when zeros
      occur.
    - Bounded correlations (``spat03_morans_i``): seeded percentile bootstrap in ``[-1, 1]``.
    - Signed log2FC metrics: seeded percentile bootstrap.
    """
    arr = np.asarray(vals, dtype=np.float64)
    n = int(arr.size)
    if n < 1 or not np.all(np.isfinite(arr)):
        raise ValueError(f"Bounded CI requires >= 1 finite value for {metric_key!r}")
    if n_bootstrap < 200:
        raise ValueError(f"n_bootstrap must be >= 200, got {n_bootstrap}")

    mean_v = float(np.mean(arr))
    sd_v = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    med_v = float(np.median(arr))
    q_lo = 100.0 * (alpha / 2.0)
    q_hi = 100.0 * (1.0 - alpha / 2.0)
    rng = np.random.default_rng(_stable_metric_seed(bootstrap_seed, cond_id, metric_key))

    if metric_key in F2B_PROPORTION_METRICS:
        if float(np.min(arr)) < -1.0e-12 or float(np.max(arr)) > 1.0 + 1.0e-12:
            raise ValueError(
                f"Proportion metric {metric_key!r} has out-of-[0,1] values: "
                f"[{float(np.min(arr))}, {float(np.max(arr))}]"
            )
        clipped = np.clip(arr, 0.0, 1.0)
        is_binary = bool(np.all((clipped <= 1.0e-12) | (clipped >= 1.0 - 1.0e-12)))
        if is_binary:
            count = int(np.sum(clipped >= 0.5))
            wilson = _wilson_proportion_interval(count, n, alpha=alpha)
            ci_low = float(wilson["ci_low"])
            ci_high = float(wilson["ci_high"])
            ci_method = "wilson"
        elif n == 1:
            ci_low = float(clipped[0])
            ci_high = float(clipped[0])
            ci_method = "logit_bootstrap"
        else:
            draws = clipped[rng.integers(0, n, size=(n_bootstrap, n))]
            boot_means = np.mean(draws, axis=1)
            eps = 1.0e-12
            p_safe = np.clip(boot_means, eps, 1.0 - eps)
            logits = np.log(p_safe / (1.0 - p_safe))
            l_lo, l_hi = np.percentile(logits, [q_lo, q_hi])
            ci_low = float(1.0 / (1.0 + math.exp(-float(l_lo))))
            ci_high = float(1.0 / (1.0 + math.exp(-float(l_hi))))
            if float(np.min(boot_means)) <= eps and ci_low <= 2.0 * eps:
                ci_low = 0.0
            if float(np.max(boot_means)) >= 1.0 - eps and ci_high >= 1.0 - 2.0 * eps:
                ci_high = 1.0
            ci_low = max(0.0, min(1.0, ci_low))
            ci_high = max(ci_low, min(1.0, ci_high))
            ci_method = "logit_bootstrap"
    elif metric_key in F2B_POSITIVE_METRICS:
        if float(np.min(arr)) < -1.0e-12:
            raise ValueError(
                f"Positive metric {metric_key!r} has negative value {float(np.min(arr))!r}"
            )
        nonneg = np.maximum(arr, 0.0)
        if n == 1:
            ci_low = float(nonneg[0])
            ci_high = float(nonneg[0])
            ci_method = "log_bootstrap" if float(nonneg[0]) > 0.0 else "percentile_bootstrap"
        elif bool(np.all(nonneg > 0.0)):
            draws = nonneg[rng.integers(0, n, size=(n_bootstrap, n))]
            boot_means = np.mean(draws, axis=1)
            log_means = np.log(boot_means)
            l_lo, l_hi = np.percentile(log_means, [q_lo, q_hi])
            ci_low = float(math.exp(float(l_lo)))
            ci_high = float(math.exp(float(l_hi)))
            ci_method = "log_bootstrap"
        else:
            draws = nonneg[rng.integers(0, n, size=(n_bootstrap, n))]
            boot_means = np.mean(draws, axis=1)
            b_lo, b_hi = np.percentile(boot_means, [q_lo, q_hi])
            ci_low = max(0.0, float(b_lo))
            ci_high = max(ci_low, float(b_hi))
            ci_method = "percentile_bootstrap"
    elif metric_key in F2B_CORRELATION_METRICS:
        if n == 1:
            ci_low = max(-1.0, min(1.0, mean_v))
            ci_high = ci_low
        else:
            draws = arr[rng.integers(0, n, size=(n_bootstrap, n))]
            boot_means = np.mean(draws, axis=1)
            b_lo, b_hi = np.percentile(boot_means, [q_lo, q_hi])
            ci_low = max(-1.0, min(1.0, float(b_lo)))
            ci_high = max(ci_low, min(1.0, float(b_hi)))
        ci_method = "percentile_bootstrap"
    else:
        if n == 1:
            ci_low = mean_v
            ci_high = mean_v
        else:
            draws = arr[rng.integers(0, n, size=(n_bootstrap, n))]
            boot_means = np.mean(draws, axis=1)
            b_lo, b_hi = np.percentile(boot_means, [q_lo, q_hi])
            ci_low = float(b_lo)
            ci_high = float(b_hi)
        ci_method = "percentile_bootstrap"

    return {
        "mean": mean_v,
        "sd": sd_v,
        "median": med_v,
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "ci_method": ci_method,
    }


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
            lo = stats_row.get("ci95_low")
            hi = stats_row.get("ci95_high")
            if lo is None or hi is None:
                continue
            n_checked += 1
            lo_f = float(lo)
            hi_f = float(hi)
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
            elif mkey in F2B_POSITIVE_METRICS:
                if lo_f < 0.0:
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
        trusted = validate_input_path(readout)
        payload = json.loads(trusted.read_text(encoding="utf-8"))
    else:
        payload = dict(readout)

    per_arm = payload.get("per_arm_scores")
    if not isinstance(per_arm, list) or not per_arm:
        raise ValueError("recompute_f2b_bounded_cis requires non-empty 'per_arm_scores'")

    legacy_summaries = payload.get("condition_summaries") or {}
    legacy_audit = audit_f2b_ci_bounds(legacy_summaries)

    by_condition: dict[str, list[Mapping[str, Any]]] = {}
    for row in per_arm:
        cond_id = str(row["condition_id"])
        by_condition.setdefault(cond_id, []).append(row)

    bounded_summaries: dict[str, dict[str, Any]] = {}
    within_checks: dict[str, dict[str, Any]] = {}
    for cond_id, rows in sorted(by_condition.items()):
        stats_block: dict[str, dict[str, Any]] = {}
        for mkey in F2B_METRIC_KEYS:
            vals = np.asarray([float(r[mkey]) for r in rows], dtype=np.float64)
            stats_block[mkey] = _summarize_f2b_metric_bounded(
                vals,
                metric_key=mkey,
                cond_id=cond_id,
                alpha=alpha,
                n_bootstrap=n_bootstrap,
                bootstrap_seed=bootstrap_seed,
            )
        bounded_summaries[cond_id] = {"n": len(rows), "metrics": stats_block}
        within_checks[cond_id] = check_pairwise_vector_uniqueness(
            [
                (int(r["seed"]), [float(r[m]) for m in F2B_METRIC_KEYS])
                for r in rows
            ],
            tol=uniqueness_tol,
            label=f"f2b:{cond_id}",
        )

    bounded_audit = audit_f2b_ci_bounds(bounded_summaries)
    cross_check = check_cross_condition_same_seed_uniqueness(
        by_condition, F2B_METRIC_KEYS, tol=uniqueness_tol
    )

    return sanitize_for_json(
        {
            "n_arms": len(per_arm),
            "n_bootstrap": int(n_bootstrap),
            "bootstrap_seed": int(bootstrap_seed),
            "alpha": float(alpha),
            "legacy_ci_audit": legacy_audit,
            "bounded_ci_audit": bounded_audit,
            "condition_summaries": bounded_summaries,
            "pairwise_uniqueness": {
                "within_condition": within_checks,
                "cross_condition_same_seed": cross_check,
                "passed": bool(
                    cross_check["passed"]
                    and all(c["passed"] for c in within_checks.values())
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


def evaluate_f2a_patch_table(
    *,
    patch_table: Mapping[str, Any] | str | Path | None = None,
    results_dir: str | Path | None = None,
    t_unit_patch_json: str | Path | None = None,
    wave_f0_signoff: str | Path | None = None,
    git_sha: str | None = None,
    ecr_archival_tag: str | None = None,
    coupled_takeover_check: Sequence[dict[str, Any]] | None = None,
    require_coupled_takeover_check: bool = False,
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
            require_coupled_takeover_check=require_coupled_takeover_check,
            schema_path=schema_path,
            output_path=output_patch_table_path,
        )
        return sanitize_for_json({"wave": "F2a", **gate_report})

    if isinstance(patch_table, (str, Path)):
        trusted = validate_input_path(patch_table)
        table_dict = json.loads(trusted.read_text(encoding="utf-8"))
    else:
        table_dict = dict(patch_table)  # type: ignore[arg-type]

    gate_report = validate_patch_table_v2_locked(
        table_dict,
        schema_path=schema_path,
        coupled_takeover_check=coupled_takeover_check,
        require_coupled_takeover_check=require_coupled_takeover_check,
        raise_on_failure=False,
    )
    return sanitize_for_json({"wave": "F2a", **gate_report})


def evaluate_f2b_spat_microscopy(
    records: Sequence[Mapping[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    require_all_targets: bool = True,
    min_seeds_per_condition: int = 10,
    max_clip_ratio: float = MAX_CLIP_TO_FLUX_RATIO,
    spat08_min_gt_ratio: float = 1.0,
    spat09_min_distal_exclusion_frac: float = 0.80,
    spat03_min_seeded_morans_i: float = 0.05,
    rng_seed: int = 20262599,
    n_bootstrap: int = 2000,
    alpha: float = 0.05,
    require_pairwise_uniqueness: bool = True,
    uniqueness_tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
) -> dict[str, Any]:
    """Score F2b C++ Layer-2 lean-snapshot microscopy outputs for SPAT-08/09/03."""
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

    failures: list[str] = []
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

    condition_summaries: dict[str, dict[str, Any]] = {}
    within_uniqueness: dict[str, dict[str, Any]] = {}
    for cond_id, rows in sorted(by_condition.items()):
        n_cond = len(rows)
        if n_cond < min_seeds_per_condition:
            failures.append(
                f"condition {cond_id}: n={n_cond} < required min_seeds_per_condition={min_seeds_per_condition}"
            )
        stats_block: dict[str, dict[str, Any]] = {}
        for mkey in F2B_METRIC_KEYS:
            vals = np.asarray([float(r[mkey]) for r in rows], dtype=np.float64)
            stats_block[mkey] = _summarize_f2b_metric_bounded(
                vals,
                metric_key=mkey,
                cond_id=cond_id,
                alpha=alpha,
                n_bootstrap=n_bootstrap,
                bootstrap_seed=rng_seed,
            )
        condition_summaries[cond_id] = {"n": n_cond, "metrics": stats_block}

        within_chk = check_pairwise_vector_uniqueness(
            [
                (int(r["seed"]), [float(r[m]) for m in F2B_METRIC_KEYS])
                for r in rows
            ],
            tol=uniqueness_tol,
            label=f"f2b:{cond_id}",
        )
        within_uniqueness[cond_id] = within_chk
        if require_pairwise_uniqueness and not within_chk["passed"]:
            failures.append(
                f"ADV-047 pairwise seed collision in {cond_id}: "
                f"{within_chk['n_collisions']} pair(s) with L_inf <= {uniqueness_tol:.1e} "
                f"(min_diff={within_chk['min_pairwise_linf_diff']!r})"
            )

    cross_uniqueness = check_cross_condition_same_seed_uniqueness(
        by_condition, F2B_METRIC_KEYS, tol=uniqueness_tol
    )
    if require_pairwise_uniqueness and not cross_uniqueness["passed"]:
        failures.append(
            f"ADV-047 cross-condition same-seed collision: "
            f"{cross_uniqueness['n_collisions']} pair(s) with L_inf <= {uniqueness_tol:.1e} "
            f"(min_diff={cross_uniqueness['min_cross_condition_linf_diff']!r})"
        )

    ci_bounds_audit = audit_f2b_ci_bounds(condition_summaries)
    if not ci_bounds_audit["passed"]:
        failures.append(
            f"ADV-049 F2b CI domain violation: {ci_bounds_audit['n_violations']} out-of-bounds CI(s)"
        )

    # Target-level checks + Holm-Bonferroni family-wise adjustment across contrasts
    raw_pvalues: dict[str, float] = {}
    target_gates: dict[str, Any] = {}

    # SPAT-08: outer > inner stratification across healthy conditions
    spat08_conds = [c for c in condition_summaries if "healthy" in c]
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
        target_gates["SPAT-08"] = {
            "evaluated": True,
            "conditions": spat08_conds,
            "mean_gt_outer_inner_ratio": mean_ratio,
            "mean_gt_log2fc": float(np.mean(log2fcs)),
            "p_raw": p_spat08,
            "passed": spat08_ok,
        }
    elif require_all_targets:
        failures.append("SPAT-08 not evaluated: missing healthy microscopy condition(s)")
        target_gates["SPAT-08"] = {"evaluated": False, "passed": False}

    # SPAT-09: distal inner mucus clearance (fraction outside inner 50 um)
    if "spat08_09_healthy_distal" in condition_summaries:
        dist_rows = by_condition["spat08_09_healthy_distal"]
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
        target_gates["SPAT-09"] = {
            "evaluated": True,
            "condition": "spat08_09_healthy_distal",
            "mean_frac_outside_inner_50um": mean_excl,
            "mean_sterile_inner_mucus_depth_um": float(
                np.mean([float(r["spat09_sterile_inner_mucus_depth_um"]) for r in dist_rows])
            ),
            "passed": spat09_ok,
        }
    elif require_all_targets:
        failures.append("SPAT-09 not evaluated: missing condition 'spat08_09_healthy_distal'")
        target_gates["SPAT-09"] = {"evaluated": False, "passed": False}

    # SPAT-03: 2D lattice clustering (local-seeded vs well-mixed null Moran's I)
    if (
        "spat03_lattice_local_seeded" in condition_summaries
        and "spat03_lattice_well_mixed_null" in condition_summaries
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
        target_gates["SPAT-03"] = {
            "evaluated": True,
            "mean_seeded_morans_i": mean_seeded,
            "mean_well_mixed_null_morans_i": mean_null,
            "p_raw": p_spat03,
            "passed": spat03_ok,
        }
    elif require_all_targets:
        failures.append(
            "SPAT-03 not evaluated: missing 'spat03_lattice_local_seeded' or "
            "'spat03_lattice_well_mixed_null'"
        )
        target_gates["SPAT-03"] = {"evaluated": False, "passed": False}

    holm_adjusted = _holm_stepdown_adjust(raw_pvalues)
    for target_key, p_label in (
        ("SPAT-08", "SPAT-08_outer_enrichment"),
        ("SPAT-03", "SPAT-03_seeded_vs_null_morans_i"),
    ):
        if target_key in target_gates and p_label in holm_adjusted:
            target_gates[target_key]["p_holm"] = holm_adjusted[p_label]

    return sanitize_for_json(
        {
            "wave": "F2b",
            "passed": len(failures) == 0,
            "n_arms": len(per_arm_scores),
            "require_all_targets": bool(require_all_targets),
            "lean_snapshot_record_bytes": {
                "agent_record_bytes": AGENT_RECORD_DTYPE.itemsize,
                "lattice_patch_record_bytes": LATTICE_PATCH_DTYPE.itemsize,
            },
            "condition_summaries": condition_summaries,
            "ci_bounds_audit": ci_bounds_audit,
            "pairwise_uniqueness": {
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
    )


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
) -> dict[str, Any]:
    """Evaluate Tier-2 ``n = 20`` paired ``B4 v2`` ``ColE2`` producer vs ``kill_null`` arms."""
    if not records:
        raise ValueError("evaluate_f2c_b4_v2 requires paired producer and kill_null arm records")

    failures: list[str] = []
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
        "f_c_producer": check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r["f_c_producer"])) for r in paired_rows],
            tol=uniqueness_tol,
            label="f2c:f_c_producer",
        ),
        "f_c_kill_null": check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r["f_c_kill_null"])) for r in paired_rows],
            tol=uniqueness_tol,
            label="f2c:f_c_kill_null",
        ),
        "delta_f_c": check_pairwise_trajectory_uniqueness(
            [(int(r["seed"]), float(r["delta_f_c"])) for r in paired_rows],
            tol=uniqueness_tol,
            label="f2c:delta_f_c",
        ),
    }
    uniqueness_passed = all(c["passed"] for c in uniqueness_checks.values())
    if require_pairwise_uniqueness and not uniqueness_passed:
        for metric_name, chk in uniqueness_checks.items():
            if not chk["passed"]:
                failures.append(
                    f"ADV-047 pairwise trajectory collision on {metric_name}: "
                    f"{chk['n_collisions']} distinct-seed pair(s) with |x_i - x_j| <= "
                    f"{uniqueness_tol:.1e} (min_diff={chk['min_pairwise_abs_diff']!r})"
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
            "pairwise_uniqueness": {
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
    "F2B_METRIC_KEYS",
    "F2B_POSITIVE_METRICS",
    "F2B_PROPORTION_METRICS",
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
