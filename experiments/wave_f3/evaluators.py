"""Held-out evaluation, demographic-null comparison, and prelaunch verification for Wave F3.

Wires directly into PR-C2 Layer-3 forward operators:
- ``export_layer3_stool_lineages``
- ``score_long07_dual_taylor_law``
- ``convert_depth_resolved_mucus_16s``
- ``score_tr12_turnover_gradient``
- ``score_host_eco01_porcine_amova``
- ``score_kin_col09_sos_induction_fraction``
- ``score_kin_col10_csr_dynamics``
- ``score_kin_col11_luminal_toxin_persistence``

All proportion confidence intervals use Wilson score, Clopper-Pearson exact Beta,
or logit-transformed bootstrap estimators strictly bounded inside ``[0, 1]``
(zero Wald CIs outside ``[0, 1]``).
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import beta as beta_dist
from scipy.stats import norm, ttest_rel, wilcoxon
from scipy.stats import t as student_t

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

from gut_ibm_tools.forward_ops.capabilities import build_forward_ops_capability_summary
from gut_ibm_tools.forward_ops.detection import apply_sequencing_relative_abundance_lod
from gut_ibm_tools.forward_ops.hierarchy import (
    HierarchySpec,
    apply_amplicon_sequencing_to_hierarchy,
    export_layer3_stool_lineages,
    hierarchical_detection_summary,
    score_long07_dual_taylor_law,
    split_hierarchical_scoring,
)
from gut_ibm_tools.forward_ops.layer3_ecology_ops import (
    score_host_eco01_porcine_amova,
    score_kin_col09_sos_induction_fraction,
    score_kin_col10_csr_dynamics,
    score_kin_col11_luminal_toxin_persistence,
    score_tr12_turnover_gradient,
)
from gut_ibm_tools.forward_ops.units import (
    AssayQuantity,
    AssayUnit,
    SampleMatrix,
    TargetScope,
    convert_16s_operon_copies,
    convert_depth_resolved_mucus_16s,
    convert_whole_microbiome_relative_abundance,
)
from gut_ibm_tools.path_utils import validate_input_path
from gut_ibm_tools.pellet_observation import (
    PelletAssayConfig,
    analytical_detection_probability,
    censor_pellet_sample,
)
from wave_f3 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    EXCLUDED_LITERATURE,
    EXCLUDED_POSITIVE_CONTROLS,
    EXIT_GATE_MIN_NULL_WINS,
    EXIT_GATE_MIN_SCORED_TARGETS,
    EXIT_GATE_TOTAL_TARGETS,
    F3D_PAIRED_SEEDS_PER_CELL,
    F3D_TOST_MARGIN_LOG10,
    LEDGER_CONSERVATION_MAX_REL_ERR,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_BIO_DT_S,
    PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    WAVE_F3_CORE_TOTAL_ARMS,
    WAVE_F3_SUB_WAVES,
    WAVE_F3D_SUB_WAVES,
)
from wave_f3.configs import (
    BENCHMARK_PARTITION_SPECS,
    DIAGNOSTIC_UNCOUPLED_BENCHMARKS,
    ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS,
    F3D_ALL_CELL_IDS,
    F3D_HUMAN_CELL_ORDER,
    F3D_HUMAN_SEED_BASE,
    F3D_MURINE_CELL_ORDER,
    F3D_MURINE_SEED_BASE,
    PATCH_TABLE_V2_STRATUM_SUPPLY_MODES,
    TRAIN_CALIBRATION_BENCHMARKS,
    UPSTREAM_QUARANTINED_TRAIN_BENCHMARKS,
    WaveF3ArmSpec,
    assert_no_per_benchmark_overrides,
)
from wave_f3.manifests import (
    VALID_T_UNIT_CALIBRATED_STATUSES,
    assert_no_quarantined_constants,
    verify_manifest_ecr_image,
)

# ---------------------------------------------------------------------------
# Bounded [0, 1] proportion confidence intervals (zero Wald CIs outside [0, 1])
# ---------------------------------------------------------------------------


def assert_ci_in_unit_interval(ci_low: float, ci_high: float, label: str = "") -> None:
    """Fail closed if a proportion CI escapes [0, 1] or is non-finite/inverted."""
    prefix = f"{label}: " if label else ""
    if not (math.isfinite(ci_low) and math.isfinite(ci_high)):
        raise ValueError(f"{prefix}CI bounds must be finite; got ({ci_low}, {ci_high})")
    if ci_low < 0.0 or ci_high > 1.0 or ci_low > ci_high:
        raise ValueError(
            f"{prefix}Proportion CI ({ci_low}, {ci_high}) violates [0, 1] boundary invariant"
        )


def wilson_score_interval(
    successes: float,
    n: int,
    *,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Wilson score confidence interval strictly bounded inside [0, 1]."""
    if n <= 0:
        raise ValueError(f"n must be > 0; got {n}")
    if successes < 0.0 or successes > float(n):
        raise ValueError(f"successes ({successes}) must lie in [0, {n}]")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1); got {alpha}")

    p_hat = float(successes) / float(n)
    z = float(norm.ppf(1.0 - alpha / 2.0))
    z2 = z * z
    denom = 1.0 + z2 / float(n)
    center = (p_hat + z2 / (2.0 * float(n))) / denom
    half = (z * math.sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * float(n))) / float(n))) / denom
    ci_low = 0.0 if successes <= 0.0 else max(0.0, center - half)
    ci_high = 1.0 if successes >= float(n) else min(1.0, center + half)
    assert_ci_in_unit_interval(ci_low, ci_high, label="wilson")
    return {
        "method": "wilson",
        "estimate": p_hat,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "successes": float(successes),
        "n": int(n),
        "alpha": float(alpha),
    }


def clopper_pearson_interval(
    successes: int,
    n: int,
    *,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Exact Clopper-Pearson Beta quantile CI strictly bounded inside [0, 1]."""
    if n <= 0:
        raise ValueError(f"n must be > 0; got {n}")
    if successes < 0 or successes > n:
        raise ValueError(f"successes ({successes}) must be an integer in [0, {n}]")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1); got {alpha}")

    p_hat = float(successes) / float(n)
    ci_low = (
        0.0
        if successes == 0
        else float(beta_dist.ppf(alpha / 2.0, successes, n - successes + 1))
    )
    ci_high = (
        1.0
        if successes == n
        else float(beta_dist.ppf(1.0 - alpha / 2.0, successes + 1, n - successes))
    )
    ci_low = max(0.0, min(1.0, ci_low))
    ci_high = max(0.0, min(1.0, ci_high))
    assert_ci_in_unit_interval(ci_low, ci_high, label="clopper_pearson")
    return {
        "method": "clopper_pearson",
        "estimate": p_hat,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "successes": int(successes),
        "n": int(n),
        "alpha": float(alpha),
    }


def logit_bootstrap_ci(
    values: Sequence[float] | np.ndarray,
    *,
    n_bootstrap: int = 2000,
    alpha: float = 0.05,
    seed: int = 20280301,
    eps: float = 1.0e-6,
) -> dict[str, Any]:
    """Logit-scale percentile bootstrap CI mapped back to [0, 1] via expit."""
    arr = np.asarray(values, dtype=float)
    if arr.ndim != 1 or arr.size == 0:
        raise ValueError("values must be a non-empty 1-D sequence of proportions")
    if not np.all(np.isfinite(arr)):
        raise ValueError("values must be finite")
    if np.any(arr < 0.0) or np.any(arr > 1.0):
        raise ValueError("values must lie within [0, 1]")
    if n_bootstrap < 100:
        raise ValueError(f"n_bootstrap must be >= 100; got {n_bootstrap}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1); got {alpha}")

    mean_est = float(np.mean(arr))
    if arr.size == 1 or math.isclose(float(np.ptp(arr)), 0.0, abs_tol=1.0e-15):
        ci_low = max(0.0, min(1.0, mean_est))
        ci_high = ci_low
        assert_ci_in_unit_interval(ci_low, ci_high, label="logit_bootstrap")
        return {
            "method": "logit_bootstrap",
            "estimate": mean_est,
            "ci_low": ci_low,
            "ci_high": ci_high,
            "n": int(arr.size),
            "n_bootstrap": int(n_bootstrap),
            "alpha": float(alpha),
        }

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_bootstrap, arr.size))
    boot_means = np.mean(arr[idx], axis=1)
    clipped = np.clip(boot_means, eps, 1.0 - eps)
    logits = np.log(clipped / (1.0 - clipped))
    q_low, q_high = np.quantile(logits, [alpha / 2.0, 1.0 - alpha / 2.0])
    ci_low = max(0.0, min(1.0, float(1.0 / (1.0 + math.exp(-float(q_low))))))
    ci_high = max(0.0, min(1.0, float(1.0 / (1.0 + math.exp(-float(q_high))))))
    assert_ci_in_unit_interval(ci_low, ci_high, label="logit_bootstrap")
    return {
        "method": "logit_bootstrap",
        "estimate": mean_est,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "n": int(arr.size),
        "n_bootstrap": int(n_bootstrap),
        "alpha": float(alpha),
    }


# ---------------------------------------------------------------------------
# Paired mechanistic vs. matched 3-parameter demographic-null comparison
# ---------------------------------------------------------------------------


def _gaussian_bic(errors: np.ndarray, k_params: int) -> float:
    n = int(errors.size)
    rss = float(np.sum(errors * errors))
    sigma2 = max(rss / float(n), 1.0e-18)
    return float(n * math.log(sigma2) + float(k_params) * math.log(float(n)))


def compare_mechanistic_vs_demographic_null(
    mechanistic_errors: Sequence[float] | np.ndarray,
    null_errors: Sequence[float] | np.ndarray,
    *,
    k_mechanistic: int = 8,
    k_null: int = 3,
    alpha: float = 0.05,
    delta_bic_threshold: float = -10.0,
    primary_test: str = "wilcoxon",
) -> dict[str, Any]:
    """Compare paired mechanistic vs. 3-parameter demographic-null residual errors.

    Lower absolute error indicates better fit. Uses one prespecified primary test
    (``wilcoxon``, ``paired_t``, or Bonferroni-adjusted ``bonferroni_min``) to avoid
    post-hoc test-selection Type-I error inflation. Mechanistic beats null when mean
    absolute error improves AND either ``gate_p_value < alpha`` OR
    ``delta_bic = BIC_mech - BIC_null <= delta_bic_threshold`` (default ``-10.0``).
    """
    if primary_test not in {"wilcoxon", "paired_t", "bonferroni_min"}:
        raise ValueError(
            f"primary_test must be 'wilcoxon', 'paired_t', or 'bonferroni_min', got {primary_test!r}"
        )
    mech = np.asarray(mechanistic_errors, dtype=float)
    null = np.asarray(null_errors, dtype=float)
    if mech.ndim != 1 or null.ndim != 1 or mech.size != null.size:
        raise ValueError("mechanistic_errors and null_errors must be equal-length 1-D arrays")
    if mech.size < 2:
        raise ValueError(f"At least 2 paired replicates required; got {mech.size}")
    if not (np.all(np.isfinite(mech)) and np.all(np.isfinite(null))):
        raise ValueError("Error arrays must contain finite values")

    abs_mech = np.abs(mech)
    abs_null = np.abs(null)
    improvement = abs_null - abs_mech
    mean_imp = float(np.mean(improvement))

    nonzero = improvement[np.abs(improvement) > 1.0e-15]
    if nonzero.size == 0:
        wilcoxon_p = 1.0
        t_p = 1.0
    else:
        _, w_p = wilcoxon(improvement, alternative="greater", zero_method="wilcox")
        wilcoxon_p = float(w_p)
        if float(np.std(improvement, ddof=1)) > 0.0:
            t_res = ttest_rel(abs_null, abs_mech, alternative="greater")
            t_p = float(t_res.pvalue)
        else:
            t_p = 0.0 if mean_imp > 0.0 else 1.0

    bic_mech = _gaussian_bic(mech, k_mechanistic)
    bic_null = _gaussian_bic(null, k_null)
    delta_bic = float(bic_mech - bic_null)

    bonferroni_min_p = min(1.0, 2.0 * min(wilcoxon_p, t_p))
    if primary_test == "wilcoxon":
        p_gate = wilcoxon_p
    elif primary_test == "paired_t":
        p_gate = t_p
    else:
        p_gate = bonferroni_min_p
    beats_null = bool(mean_imp > 0.0 and (p_gate < alpha or delta_bic <= delta_bic_threshold))

    return {
        "n_pairs": int(mech.size),
        "mean_abs_error_mechanistic": float(np.mean(abs_mech)),
        "mean_abs_error_null": float(np.mean(abs_null)),
        "mean_abs_error_improvement": mean_imp,
        "primary_test": primary_test,
        "wilcoxon_p_value": wilcoxon_p,
        "paired_t_p_value": t_p,
        "bonferroni_min_p_value": bonferroni_min_p,
        "gate_p_value": p_gate,
        "p_value": p_gate,
        "bic_mechanistic": bic_mech,
        "bic_null": bic_null,
        "delta_bic": delta_bic,
        "k_mechanistic": int(k_mechanistic),
        "k_null": int(k_null),
        "beats_demographic_null": beats_null,
    }



# ---------------------------------------------------------------------------
# Fail-closed pairwise trajectory-uniqueness guard (distinct seeds)
# ---------------------------------------------------------------------------


def audit_pairwise_trajectory_ties(
    trajectories: Mapping[Any, Sequence[float] | np.ndarray | float]
    | Sequence[tuple[Any, Sequence[float] | np.ndarray | float]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectories",
    boundary_values: Sequence[float] = (0.0,),
    max_nonboundary_cluster_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Audit distinct-seed scalar/vector output ties without discarding replicates.

    Isolated discrete initialization-class ties and ties at declared absorbing
    boundaries are valid telemetry.  Only an excessive connected non-boundary
    duplicate-output cluster is treated as structural collapse.
    """
    return audit_pairwise_output_ties(
        trajectories,
        tol=tol,
        label=label,
        boundary_values=boundary_values,
        max_nonboundary_cluster_fraction=max_nonboundary_cluster_fraction,
    )


def assert_pairwise_trajectory_uniqueness(
    trajectories: Mapping[Any, Sequence[float] | np.ndarray | float]
    | Sequence[tuple[Any, Sequence[float] | np.ndarray | float]],
    *,
    tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    label: str = "trajectories",
    boundary_values: Sequence[float] = (0.0,),
    max_nonboundary_cluster_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Fail closed only for structural duplicate-output collapse.

    The historical name is retained for callers; scalar ties themselves are no
    longer treated as proof of PRNG/config aliasing when execution provenance is
    independent.
    """
    audit = audit_pairwise_trajectory_ties(
        trajectories,
        tol=tol,
        label=label,
        boundary_values=boundary_values,
        max_nonboundary_cluster_fraction=max_nonboundary_cluster_fraction,
    )
    if not audit["passed"]:
        raise ValueError(
            f"{label}: structural duplicate-output collapse — "
            f"{'; '.join(audit['failure_reasons'])}"
        )
    return audit


# ---------------------------------------------------------------------------
# Finite-pick binomial 1%-LOD & 1-cell/sliver left-censoring operators
# ---------------------------------------------------------------------------


def apply_one_cell_per_sliver_left_censoring(
    cell_counts: Sequence[float] | np.ndarray,
    *,
    min_cells_per_sliver: float = 1.0,
    sliver_volume_ml: float | None = None,
    censor_fill_value: float = 0.0,
) -> dict[str, Any]:
    """Apply explicit 1-cell/sliver left-censoring to continuous or discrete sliver cell counts.

    Counts strictly below ``min_cells_per_sliver`` (default ``1.0`` cell/sliver)
    are left-censored to ``censor_fill_value`` (default ``0.0``), preserving the
    distinction between true absence (``raw == 0``) and positive sub-threshold
    left-censored sliver abundances (``0 < raw < min_cells_per_sliver``).
    """
    if not math.isfinite(min_cells_per_sliver) or min_cells_per_sliver <= 0.0:
        raise ValueError(f"min_cells_per_sliver must be finite and > 0; got {min_cells_per_sliver!r}")
    if not math.isfinite(censor_fill_value) or censor_fill_value < 0.0:
        raise ValueError(f"censor_fill_value must be finite and >= 0; got {censor_fill_value!r}")
    if sliver_volume_ml is not None and (not math.isfinite(sliver_volume_ml) or sliver_volume_ml <= 0.0):
        raise ValueError(f"sliver_volume_ml must be finite and > 0; got {sliver_volume_ml!r}")

    raw = np.asarray(cell_counts, dtype=np.float64)
    if raw.size == 0 or not np.all(np.isfinite(raw)) or np.any(raw < 0.0):
        raise ValueError("cell_counts must be non-empty, finite, and non-negative")

    detected_mask = raw >= min_cells_per_sliver
    below_lod_mask = ~detected_mask
    left_censored_mask = (raw > 0.0) & below_lod_mask
    observed = np.where(detected_mask, raw, censor_fill_value)

    out: dict[str, Any] = {
        "operator": "one_cell_per_sliver_left_censoring",
        "censoring_threshold_cells_per_sliver": float(min_cells_per_sliver),
        "censor_fill_value": float(censor_fill_value),
        "n_slivers": int(raw.size),
        "n_detected": int(np.sum(detected_mask)),
        "n_below_lod": int(np.sum(below_lod_mask)),
        "n_left_censored": int(np.sum(left_censored_mask)),
        "left_censored_fraction": float(np.mean(left_censored_mask)),
        "raw_counts": raw.tolist(),
        "observed_counts": observed.tolist(),
        "detected_mask": detected_mask.tolist(),
        "left_censored_mask": left_censored_mask.tolist(),
        "below_lod_mask": below_lod_mask.tolist(),
    }
    if sliver_volume_ml is not None:
        out["sliver_volume_ml"] = float(sliver_volume_ml)
        out["concentration_lod_cells_per_ml"] = float(min_cells_per_sliver / sliver_volume_ml)
    return out


def apply_finite_pick_binomial_lod(
    true_fractions: Sequence[float] | np.ndarray,
    *,
    n_picks: int = 36,
    lod_fraction: float = 0.01,
    min_positive_picks: int = 1,
    seed: int = 20280301,
) -> dict[str, Any]:
    """Apply finite-pick binomial sampling plus 1%-LOD censoring via existing forward_ops helpers.

    Reuses ``gut_ibm_tools.pellet_observation.analytical_detection_probability`` and
    ``gut_ibm_tools.forward_ops.detection.apply_sequencing_relative_abundance_lod``.
    """
    if n_picks < 1:
        raise ValueError(f"n_picks must be >= 1; got {n_picks}")
    if not (0.0 <= lod_fraction < 1.0):
        raise ValueError(f"lod_fraction must lie in [0, 1); got {lod_fraction!r}")
    if min_positive_picks < 1 or min_positive_picks > n_picks:
        raise ValueError(
            f"min_positive_picks must lie in [1, {n_picks}]; got {min_positive_picks}"
        )

    p = np.asarray(true_fractions, dtype=np.float64).ravel()
    if p.size == 0 or not np.all(np.isfinite(p)) or np.any(p < 0.0) or np.any(p > 1.0):
        raise ValueError("true_fractions must be non-empty, finite, and within [0, 1]")

    # Minimum picks needed to satisfy BOTH min_positive_picks and observed fraction >= lod_fraction
    min_picks_for_lod = max(min_positive_picks, math.ceil(lod_fraction * float(n_picks) - 1.0e-12))
    min_picks_for_lod = min(n_picks, max(1, min_picks_for_lod))
    det_probs = analytical_detection_probability(
        p, n_draws=n_picks, min_positive_draws=min_picks_for_lod
    )

    rng = np.random.default_rng(seed)
    sampled_picks = rng.binomial(n_picks, p).astype(np.int64)
    sampled_fracs = sampled_picks.astype(np.float64) / float(n_picks)
    seq_outcome = apply_sequencing_relative_abundance_lod(
        sampled_fracs,
        lod_fraction=lod_fraction,
        renormalize=False,
    )
    detected_mask = (sampled_picks >= min_positive_picks) & seq_outcome.detected_mask
    observed_fracs = np.where(detected_mask, seq_outcome.observed_values, 0.0)
    false_extinction_mask = (p > 0.0) & (~detected_mask)
    n_det = int(np.sum(detected_mask))

    return {
        "operator": "finite_pick_binomial_lod",
        "forward_ops_reused": [
            "gut_ibm_tools.pellet_observation.analytical_detection_probability",
            "gut_ibm_tools.forward_ops.detection.apply_sequencing_relative_abundance_lod",
        ],
        "n_samples": int(p.size),
        "n_picks": int(n_picks),
        "lod_fraction": float(lod_fraction),
        "min_positive_picks": int(min_positive_picks),
        "min_picks_for_lod": int(min_picks_for_lod),
        "true_fractions": p.tolist(),
        "analytical_detection_prob": det_probs.tolist(),
        "expected_detection_rate": float(np.mean(det_probs)),
        "sampled_positive_picks": sampled_picks.tolist(),
        "observed_fractions": observed_fracs.tolist(),
        "detected_mask": detected_mask.tolist(),
        "false_extinction_mask": false_extinction_mask.tolist(),
        "n_detected": n_det,
        "n_false_extinctions": int(np.sum(false_extinction_mask)),
        "observed_detection_wilson": wilson_score_interval(n_det, int(p.size)),
    }


# ---------------------------------------------------------------------------
# Pillar evaluators wired into PR-C2 forward_ops
# ---------------------------------------------------------------------------


def evaluate_pillar2_mucus(
    pillar2_inputs: Mapping[str, Any],
) -> dict[str, Any]:
    """Evaluate Pillar 2 mucosal stratification & biopsy/qPCR benchmarks via forward_ops."""
    results: dict[str, Any] = {}

    if "MUC-16S-05" in pillar2_inputs:
        rec = pillar2_inputs["MUC-16S-05"]
        conv = convert_depth_resolved_mucus_16s(
            rec["inner_cells"],
            rec["outer_cells"],
            rec["flora_inner"],
            rec["flora_outer"],
            operon_copy_number=float(rec.get("operon_copy_number", 7.0)),
            flora_operon_copy_number=float(rec.get("flora_operon_copy_number", 4.2)),
            label="MUC-16S-05",
        )
        ratio = float(np.mean(conv["superficial_to_deep_ratio"].value))
        deep_pct = float(np.mean(conv["deep_relative_abundance_percent"].value))
        sup_pct = float(np.mean(conv["superficial_relative_abundance_percent"].value))
        muc05_entry: dict[str, Any] = {
            "partition": BENCHMARK_PARTITION_SPECS["MUC-16S-05"]["partition"],
            "deep_relative_abundance_percent": deep_pct,
            "superficial_relative_abundance_percent": sup_pct,
            "superficial_to_deep_ratio": ratio,
            "scored_valid": bool(math.isfinite(ratio) and ratio > 1.0),
            "forward_operator": "convert_depth_resolved_mucus_16s",
        }
        if "sliver_cell_counts" in rec:
            muc05_entry["one_cell_per_sliver_left_censoring"] = (
                apply_one_cell_per_sliver_left_censoring(
                    rec["sliver_cell_counts"],
                    min_cells_per_sliver=float(rec.get("min_cells_per_sliver", 1.0)),
                    sliver_volume_ml=rec.get("sliver_volume_ml"),
                )
            )
        results["MUC-16S-05"] = muc05_entry

    for bench_id in ("MUC-QPCR-02", "MUC-QPCR-03"):
        if bench_id not in pillar2_inputs:
            continue
        rec = pillar2_inputs[bench_id]
        qty = AssayQuantity(
            value=np.asarray(rec["cells_per_ml"], dtype=float),
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
            label=bench_id,
        )
        converted = convert_16s_operon_copies(
            qty,
            copies_per_genome=float(rec.get("copies_per_genome", 7.0)),
            target_unit=AssayUnit.QPCR_COPIES_PER_MG,
            label=bench_id,
        )
        val_mean = float(np.mean(converted.value))
        results[bench_id] = {
            "partition": BENCHMARK_PARTITION_SPECS[bench_id]["partition"],
            "qpcr_copies_per_mg_mean": val_mean,
            "scored_valid": bool(math.isfinite(val_mean) and val_mean > 0.0),
            "forward_operator": "convert_16s_operon_copies",
        }

    if "MUC-16S-01" in pillar2_inputs:
        rec = pillar2_inputs["MUC-16S-01"]
        focal_q = AssayQuantity(
            value=np.asarray(rec["focal_cells_per_ml"], dtype=float),
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
            label="MUC-16S-01_focal",
        )
        bg_q = AssayQuantity(
            value=np.asarray(rec["background_cells_per_ml"], dtype=float),
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
            label="MUC-16S-01_bg",
        )
        rel = convert_whole_microbiome_relative_abundance(focal_q, bg_q, label="MUC-16S-01")
        rel_pct = float(np.mean(rel.value))
        results["MUC-16S-01"] = {
            "partition": BENCHMARK_PARTITION_SPECS["MUC-16S-01"]["partition"],
            "relative_abundance_percent_mean": rel_pct,
            "scored_valid": bool(math.isfinite(rel_pct) and 0.0 < rel_pct < 100.0),
            "forward_operator": "convert_whole_microbiome_relative_abundance",
        }

    return results


def evaluate_pillar3_hosts(
    pillar3_inputs: Mapping[str, Any],
) -> dict[str, Any]:
    """Evaluate Pillar 3 cross-host turnover (TR-12) and porcine AMOVA (HOST-ECO-01)."""
    results: dict[str, Any] = {}

    if "TR-12" in pillar3_inputs:
        rec = pillar3_inputs["TR-12"]
        tr_out = score_tr12_turnover_gradient(
            rec["host_transit_h"],
            rec["producer_frequencies"],
            empirical_switch_tau_h=float(rec.get("empirical_switch_tau_h", 3.96)),
        )
        results["TR-12"] = {
            "partition": BENCHMARK_PARTITION_SPECS["TR-12"]["partition"],
            **tr_out,
            "scored_valid": bool(
                math.isfinite(float(tr_out["spearman_rho"]))
                and float(tr_out["spearman_rho"]) > 0.0
            ),
            "forward_operator": "score_tr12_turnover_gradient",
        }

    if "HOST-ECO-01" in pillar3_inputs:
        rec = pillar3_inputs["HOST-ECO-01"]
        amova = score_host_eco01_porcine_amova(
            rec["regional_strain_counts"],
            region_names=tuple(rec.get("region_names", ("cecum", "transverse", "descending"))),
            producer_indices=(
                tuple(rec["producer_indices"]) if rec.get("producer_indices") is not None else None
            ),
            empirical_amova_target_pct=float(rec.get("empirical_amova_target_pct", 25.3)),
        )
        results["HOST-ECO-01"] = {
            "partition": BENCHMARK_PARTITION_SPECS["HOST-ECO-01"]["partition"],
            **amova,
            "scored_valid": bool(
                math.isfinite(float(amova["regional_amova_variance_pct"]))
                and float(amova["regional_amova_variance_pct"]) > 0.0
            ),
            "forward_operator": "score_host_eco01_porcine_amova",
        }

    return results


def evaluate_stool_lineage_checkpoints(
    checkpoint_paths: np.ndarray,
    *,
    mode: str = "window",
    aggregate_by: str = "lineage",
    n_reads: int = 10000,
    lod_fraction: float = 0.01,
    focal_indices: tuple[int, ...] = (0,),
    seed: int = 20280303,
) -> dict[str, Any]:
    """Export Layer-3 v4 /stool/ HDF5 checkpoints and run hierarchical amplicon scoring."""
    arr = np.asarray(checkpoint_paths, dtype=object)
    if arr.ndim != 3:
        raise ValueError(
            f"checkpoint_paths must have shape (n_cages, mice_per_cage, replicates); got {arr.shape}"
        )
    unit = AssayUnit.LINEAGE_FRACTION if aggregate_by == "lineage" else AssayUnit.STRAIN_FRACTION
    scope = (
        TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE
        if aggregate_by == "lineage"
        else TargetScope.STRAIN_WITHIN_E_COLI
    )
    spec = HierarchySpec(
        n_cages=int(arr.shape[0]),
        mice_per_cage=int(arr.shape[1]),
        replicates_per_mouse=int(arr.shape[2]),
        matrix=SampleMatrix.FECES,
        sample_kind="fecal_pellet",
        unit=unit,
        target_scope=scope,
    )
    exported = export_layer3_stool_lineages(
        arr,
        spec,
        mode=mode,
        aggregate_by=aggregate_by,
        allow_partial_v3_history=False,
    )
    rng = np.random.default_rng(seed)
    observations = apply_amplicon_sequencing_to_hierarchy(
        exported["samples"],
        n_reads=n_reads,
        lod_fraction=lod_fraction,
        rng=rng,
    )
    if scope == TargetScope.STRAIN_WITHIN_E_COLI:
        scoring: dict[str, Any] = split_hierarchical_scoring(
            observations, focal_indices=focal_indices
        )
        scoring_op = "split_hierarchical_scoring"
    else:
        summary = hierarchical_detection_summary(observations)
        scoring = {k: np.asarray(v).tolist() for k, v in summary.items()}
        scoring_op = "hierarchical_detection_summary"
    return {
        "lineage_or_strain_ids": list(exported["lineage_ids"]),
        "n_samples": len(exported["samples"]),
        "mode": mode,
        "aggregate_by": aggregate_by,
        "hierarchical_scoring": scoring,
        "forward_operators": [
            "export_layer3_stool_lineages",
            "apply_amplicon_sequencing_to_hierarchy",
            scoring_op,
        ],
    }


COL07_DECLARED_PERSISTENCE_THRESHOLD: float = 0.01  # C >= 1% LOD per benchmark_partition_manifest.json
COL07_REQUIRED_ENDPOINT_DAY: float = 84.0
COL07_PAIRWISE_JSD_START_DAY: float = 7.0


def _dominant_csr_index(c_val: float, s_val: float, r_val: float) -> int | None:
    """Return dominant phenotype index (0=C, 1=S, 2=R), or None if total is near zero."""
    total = c_val + s_val + r_val
    if not math.isfinite(total) or total <= 1.0e-12:
        return None
    if c_val >= s_val and c_val >= r_val:
        return 0
    if s_val >= r_val:
        return 1
    return 2


def _jsd_bits_pair(p_vec: tuple[float, float, float], q_vec: tuple[float, float, float]) -> float:
    """Base-2 Jensen-Shannon divergence (bits in [0, 1]) between two 3-phenotype distributions."""
    p_sum = p_vec[0] + p_vec[1] + p_vec[2]
    q_sum = q_vec[0] + q_vec[1] + q_vec[2]
    if p_sum <= 1.0e-12 or q_sum <= 1.0e-12:
        return 0.0
    jsd = 0.0
    for pv, qv in zip(p_vec, q_vec, strict=True):
        pn = max(0.0, pv / p_sum)
        qn = max(0.0, qv / q_sum)
        m = 0.5 * (pn + qn)
        if pn > 0.0 and m > 0.0:
            jsd += 0.5 * pn * math.log2(pn / m)
        if qn > 0.0 and m > 0.0:
            jsd += 0.5 * qn * math.log2(qn / m)
    return max(0.0, min(1.0, jsd))


def _mean_pairwise_jsd_step(host_vecs: Sequence[tuple[float, float, float]]) -> float | None:
    """Mean pairwise base-2 JSD (bits) across all host pairs at one timepoint."""
    n_h = len(host_vecs)
    if n_h < 2:
        return None
    total = 0.0
    n_pairs = 0
    for i in range(n_h):
        for j in range(i + 1, n_h):
            total += _jsd_bits_pair(host_vecs[i], host_vecs[j])
            n_pairs += 1
    return total / float(n_pairs) if n_pairs > 0 else None


def _read_final_cage_summary(
    csv_path: str | Path,
    *,
    expected_min_day: float = COL07_REQUIRED_ENDPOINT_DAY,
    jsd_start_day: float = COL07_PAIRWISE_JSD_START_DAY,
) -> dict[str, float | int]:
    """Read cage_timeseries.csv and compute endpoint, cyclic transition, and JSD metrics."""
    p = validate_input_path(str(csv_path))
    last_row: dict[str, str] | None = None
    cage_prev_dom: int | None = None
    cage_dom_transitions = 0
    last_step_seen: int | None = None
    host_prev_dom: dict[int, int] = {}
    host_dom_transitions = 0
    step_day: float = 0.0
    step_host_vecs: list[tuple[float, float, float]] = []
    jsd_samples: list[float] = []

    def _flush_step_jsd() -> None:
        if step_day >= jsd_start_day - 1.0e-9 and len(step_host_vecs) >= 2:
            val = _mean_pairwise_jsd_step(step_host_vecs)
            if val is not None:
                jsd_samples.append(val)

    with p.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            last_row = row
            step = int(float(row["step"]))
            day = float(row["day"])
            host_id = int(float(row["host_id"]))
            if last_step_seen is not None and step != last_step_seen:
                _flush_step_jsd()
                step_host_vecs = []
            if last_step_seen != step:
                last_step_seen = step
                step_day = day
                c_dom = _dominant_csr_index(
                    float(row["cage_c_frac"]),
                    float(row["cage_s_frac"]),
                    float(row["cage_r_frac"]),
                )
                if c_dom is not None:
                    if cage_prev_dom is not None and c_dom != cage_prev_dom:
                        cage_dom_transitions += 1
                    cage_prev_dom = c_dom
            h_vec = (
                float(row["host_c_frac"]),
                float(row["host_s_frac"]),
                float(row["host_r_frac"]),
            )
            step_host_vecs.append(h_vec)
            h_dom = _dominant_csr_index(*h_vec)
            if h_dom is not None:
                prev_h = host_prev_dom.get(host_id)
                if prev_h is not None and h_dom != prev_h:
                    host_dom_transitions += 1
                host_prev_dom[host_id] = h_dom

    _flush_step_jsd()
    if last_row is None:
        raise ValueError(f"Empty cage_timeseries.csv: {p}")
    ledger_ok = int(float(last_row["cage_ledger_ok"]))
    if ledger_ok != 1:
        raise ValueError(f"Cage ledger closure failed in {p}: cage_ledger_ok={ledger_ok}")
    n_hosts = int(float(last_row["n_hosts"]))
    if n_hosts < 2:
        raise ValueError(
            f"Coupled multi-host cage requires n_hosts >= 2 in {p}; got n_hosts={n_hosts}"
        )
    final_day = float(last_row["day"])
    if not math.isfinite(final_day) or final_day < float(expected_min_day) - 1.0e-6:
        raise ValueError(
            f"Cage telemetry {p} ended early at day={final_day:.6f} "
            f"(required endpoint day >= {float(expected_min_day):.6f})"
        )
    mean_jsd = float(np.mean(jsd_samples)) if jsd_samples else 0.0
    return {
        "day": final_day,
        "cage_c_frac": float(last_row["cage_c_frac"]),
        "cage_s_frac": float(last_row["cage_s_frac"]),
        "cage_r_frac": float(last_row["cage_r_frac"]),
        "cage_csr_coexistence": int(float(last_row["cage_csr_coexistence"])),
        "cage_coprophagy_events_cum": int(float(last_row["cage_coprophagy_events_cum"])),
        "n_hosts": n_hosts,
        "cage_dom_transitions_0_84d": int(cage_dom_transitions),
        "host_dom_transitions_sum_0_84d": int(host_dom_transitions),
        "mean_pairwise_jsd_7_84d_bits": mean_jsd,
    }


def _evaluate_col07_transparent(
    rec: Mapping[str, Any],
    *,
    n_bootstrap: int = 2000,
    seed: int = 20280304,
) -> dict[str, Any]:
    """Evaluate coupled multi-host COL-07 cages (day-84 C-strain >= 1% LOD & C-S-R coexistence)."""
    coex_flags: list[int] | None = None
    copro_events: list[int] | None = None
    cage_dom_trans: list[int] | None = None
    host_dom_trans: list[int] | None = None
    pairwise_jsd_bits: list[float] | None = None
    coupled_provenance_verified = False
    n_hosts_per_cage = 1

    if "cage_timeseries_paths" in rec:
        paths = list(rec["cage_timeseries_paths"])
        if not paths:
            raise ValueError("COL-07 cage_timeseries_paths must be non-empty")
        min_day = float(rec.get("expected_endpoint_day", COL07_REQUIRED_ENDPOINT_DAY))
        jsd_day = float(rec.get("jsd_start_day", COL07_PAIRWISE_JSD_START_DAY))
        summaries = [
            _read_final_cage_summary(
                p, expected_min_day=min_day, jsd_start_day=jsd_day
            )
            for p in paths
        ]
        day84_c_fracs = np.asarray([float(s["cage_c_frac"]) for s in summaries], dtype=float)
        coex_flags = [int(s["cage_csr_coexistence"]) for s in summaries]
        copro_events = [int(s["cage_coprophagy_events_cum"]) for s in summaries]
        cage_dom_trans = [int(s["cage_dom_transitions_0_84d"]) for s in summaries]
        host_dom_trans = [int(s["host_dom_transitions_sum_0_84d"]) for s in summaries]
        pairwise_jsd_bits = [float(s["mean_pairwise_jsd_7_84d_bits"]) for s in summaries]
        n_hosts_per_cage = int(summaries[0]["n_hosts"])
        coupled_provenance_verified = True
    else:
        day84_c_fracs = np.asarray(rec["day84_c_fractions"], dtype=float)
        if "cage_csr_coexistence_flags" in rec:
            coex_flags = [int(v) for v in rec["cage_csr_coexistence_flags"]]
        if "coprophagy_events_per_cage" in rec:
            copro_events = [int(v) for v in rec["coprophagy_events_per_cage"]]
        if "cage_dom_transitions_per_cage" in rec:
            cage_dom_trans = [int(v) for v in rec["cage_dom_transitions_per_cage"]]
        if "host_dom_transitions_sum_per_cage" in rec:
            host_dom_trans = [int(v) for v in rec["host_dom_transitions_sum_per_cage"]]
        if "mean_pairwise_jsd_7_84d_bits_per_cage" in rec:
            pairwise_jsd_bits = [float(v) for v in rec["mean_pairwise_jsd_7_84d_bits_per_cage"]]
        n_hosts_per_cage = int(rec.get("n_hosts_per_cage", 1))
        if (
            bool(rec.get("cohousing_coupled_verified", False))
            and n_hosts_per_cage >= 2
            and coex_flags is not None
            and len(coex_flags) == int(day84_c_fracs.size)
            and copro_events is not None
            and len(copro_events) == int(day84_c_fracs.size)
        ):
            coupled_provenance_verified = True

    threshold = float(rec.get("persistence_threshold", COL07_DECLARED_PERSISTENCE_THRESHOLD))
    persisted = int(np.sum(day84_c_fracs >= threshold))
    n_cohorts = int(day84_c_fracs.size)

    wilson = wilson_score_interval(persisted, n_cohorts)
    clopper = clopper_pearson_interval(persisted, n_cohorts)
    logit_ci = logit_bootstrap_ci(day84_c_fracs, n_bootstrap=n_bootstrap, seed=seed)
    n_colony_picks = int(rec.get("n_colony_picks", 36))
    finite_pick_lod = apply_finite_pick_binomial_lod(
        day84_c_fracs,
        n_picks=n_colony_picks,
        lod_fraction=threshold,
        seed=seed,
    )

    spec = BENCHMARK_PARTITION_SPECS["COL-07"]
    eligible = bool(
        coupled_provenance_verified
        and bool(spec["cohousing_coupling_implemented"])
        and "COL-07" in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS
    )
    eval_status = (
        "COUPLED_MULTIHOST_COHOUSING_CAGE_ENGINE"
        if eligible
        else "LEGACY_UNCOUPLED_FRACTIONS_DIAGNOSTIC_ONLY"
    )
    disclosure = (
        "Coupled multi-host fecal-oral coprophagy cage engine active (MultiHostCageDriver); "
        "promoted to active held-out exit-gate benchmark while transparently retaining "
        "source_depth='Abstract-Only (Paywalled)' for Kirkup & Riley 2004 Nature."
        if eligible
        else "Legacy fractions-only input without verified multi-host cage provenance; "
        "kept diagnostic-only and excluded from the held-out exit-gate tally."
    )
    out: dict[str, Any] = {
        "partition": spec["partition"],
        "source_depth": spec["source_depth"],
        "cohousing_coupling_implemented": bool(coupled_provenance_verified),
        "eligible_for_exit_gate": eligible,
        "evaluation_status": eval_status,
        "n_cohorts": n_cohorts,
        "n_hosts_per_cage": n_hosts_per_cage,
        "day84_c_persisted_count": persisted,
        "persistence_threshold": threshold,
        "persistence_rate_wilson": wilson,
        "persistence_rate_clopper_pearson": clopper,
        "day84_c_fraction_logit_bootstrap": logit_ci,
        "finite_pick_binomial_lod": finite_pick_lod,
        "colb_negative_control_status": EXCLUDED_LITERATURE["WS2A-ColB-FepA"],
        "transparent_failure_disclosure": bool(persisted == 0),
        "transparent_cohousing_disclosure": disclosure,
        "scored_valid": bool(n_cohorts > 0 and np.all(np.isfinite(day84_c_fracs))),
    }
    if coex_flags is not None and len(coex_flags) == n_cohorts:
        k_coex = int(sum(1 for v in coex_flags if v > 0))
        out["cage_csr_coexistence_count"] = k_coex
        out["cage_csr_coexistence_wilson"] = wilson_score_interval(k_coex, n_cohorts)
    if copro_events is not None:
        out["coprophagy_events_total"] = int(sum(copro_events))
        out["coprophagy_events_per_cage"] = copro_events
    if cage_dom_trans is not None and len(cage_dom_trans) == n_cohorts:
        out["cage_dom_transitions_per_cage"] = cage_dom_trans
        out["cage_dom_transitions_mean"] = float(np.mean(cage_dom_trans))
    if host_dom_trans is not None and len(host_dom_trans) == n_cohorts:
        out["host_dom_transitions_sum_per_cage"] = host_dom_trans
        out["host_dom_transitions_sum_mean"] = float(np.mean(host_dom_trans))
    if pairwise_jsd_bits is not None and len(pairwise_jsd_bits) == n_cohorts:
        for jsd_v in pairwise_jsd_bits:
            if not math.isfinite(jsd_v) or jsd_v < -1.0e-12 or jsd_v > 1.0 + 1.0e-12:
                raise ValueError(
                    f"COL-07 mean_pairwise_jsd_7_84d_bits must lie in [0, 1], got {jsd_v!r}"
                )
        out["mean_pairwise_jsd_7_84d_bits_per_cage"] = pairwise_jsd_bits
        out["mean_pairwise_jsd_7_84d_bits_mean"] = float(np.mean(pairwise_jsd_bits))
    if "day84_csr_cell_counts" in rec:
        pellet_cfg = PelletAssayConfig(
            n_draws=n_colony_picks,
            lod_fraction=threshold,
            hosts_per_cage=max(1, n_hosts_per_cage),
        )
        pellet_rng = np.random.default_rng(seed + 17)
        censored_cages = [
            censor_pellet_sample(counts, config=pellet_cfg, rng=pellet_rng)
            for counts in rec["day84_csr_cell_counts"]
        ]
        out["pellet_multinomial_censoring"] = {
            "n_cages": len(censored_cages),
            "n_draws": n_colony_picks,
            "lod_fraction": threshold,
            "c_detected_count": int(sum(1 for c in censored_cages if bool(c["detected_mask"][0]))),
            "c_false_extinction_count": int(
                sum(1 for c in censored_cages if bool(c["false_extinction_mask"][0]))
            ),
        }
    if "sliver_cell_counts" in rec:
        out["one_cell_per_sliver_left_censoring"] = apply_one_cell_per_sliver_left_censoring(
            rec["sliver_cell_counts"],
            min_cells_per_sliver=float(rec.get("min_cells_per_sliver", 1.0)),
            sliver_volume_ml=rec.get("sliver_volume_ml"),
        )
    return out


def evaluate_pillar4_longitudinal_and_kin(
    pillar4_inputs: Mapping[str, Any],
    *,
    n_bootstrap: int = 2000,
    seed: int = 20280305,
) -> dict[str, Any]:
    """Evaluate Pillar 4 longitudinal, kinetic, and COL-07 benchmarks via forward_ops."""
    results: dict[str, Any] = {}

    if "LONG-07" in pillar4_inputs:
        rec = pillar4_inputs["LONG-07"]
        dual = score_long07_dual_taylor_law(
            rec["abundance_matrix"],
            min_positive_timepoints=int(rec.get("min_positive_timepoints", 5)),
        )
        results["LONG-07"] = {
            "partition": BENCHMARK_PARTITION_SPECS["LONG-07"]["partition"],
            "dual_taylor_law": dual,
            "dual_reporting_present": bool(
                "absolute" in dual
                and "simplex" in dual
                and "delta_slope_simplex_minus_absolute" in dual
            ),
            "scored_valid": bool(
                math.isfinite(float(dual["absolute"]["slope_beta"]))
                and math.isfinite(float(dual["simplex"]["slope_beta"]))
            ),
            "forward_operator": "score_long07_dual_taylor_law",
        }

    for stool_bench in ("LONG-01", "LONG-02", "LONG-04", "LONG-06", "LONG-08"):
        if stool_bench not in pillar4_inputs:
            continue
        rec = pillar4_inputs[stool_bench]
        entry: dict[str, Any] = {
            "partition": BENCHMARK_PARTITION_SPECS[stool_bench]["partition"],
        }
        if "checkpoint_paths" in rec:
            stool_res = evaluate_stool_lineage_checkpoints(
                np.asarray(rec["checkpoint_paths"], dtype=object),
                mode=str(rec.get("mode", "window")),
                aggregate_by=str(rec.get("aggregate_by", "lineage")),
                n_reads=int(rec.get("n_reads", 10000)),
                seed=seed,
            )
            entry["stool_export"] = stool_res
            entry["forward_operator"] = "export_layer3_stool_lineages"
        if "persistence_proportions" in rec:
            props = np.asarray(rec["persistence_proportions"], dtype=float)
            entry["proportion_logit_bootstrap"] = logit_bootstrap_ci(
                props, n_bootstrap=n_bootstrap, seed=seed
            )
            successes = int(np.sum(props >= float(rec.get("persistence_threshold", 0.05))))
            entry["persistence_wilson"] = wilson_score_interval(successes, int(props.size))
            entry["finite_pick_binomial_lod"] = apply_finite_pick_binomial_lod(
                props,
                n_picks=int(rec.get("n_colony_picks", 100)),
                lod_fraction=float(rec.get("lod_fraction", 0.01)),
                seed=seed,
            )
        if "sliver_cell_counts" in rec:
            entry["one_cell_per_sliver_left_censoring"] = apply_one_cell_per_sliver_left_censoring(
                rec["sliver_cell_counts"],
                min_cells_per_sliver=float(rec.get("min_cells_per_sliver", 1.0)),
                sliver_volume_ml=rec.get("sliver_volume_ml"),
            )
        entry["scored_valid"] = bool(
            "stool_export" in entry or "proportion_logit_bootstrap" in entry
        )
        results[stool_bench] = entry

    if "KIN-COL-09" in pillar4_inputs:
        rec = pillar4_inputs["KIN-COL-09"]
        k09 = score_kin_col09_sos_induction_fraction(
            rec["sos_lysis_deaths"],
            rec.get("producer_cell_seconds"),
            producer_cells=rec.get("producer_cells"),
            dt_s=rec.get("dt_s"),
            basal_sos_rate_per_s=float(rec.get("basal_sos_rate_per_s", 1.0e-6)),
        )
        results["KIN-COL-09"] = {
            "partition": BENCHMARK_PARTITION_SPECS["KIN-COL-09"]["partition"],
            **k09,
            "scored_valid": bool(math.isfinite(float(k09["per_hour_lysed_fraction"]))),
            "forward_operator": "score_kin_col09_sos_induction_fraction",
        }

    if "KIN-COL-10" in pillar4_inputs:
        rec = pillar4_inputs["KIN-COL-10"]
        k10 = score_kin_col10_csr_dynamics(
            rec["time_days"],
            rec["c_cells"],
            rec["s_cells"],
            rec["r_cells"],
            target_window_days=tuple(rec.get("target_window_days", (180.0, 210.0))),
        )
        results["KIN-COL-10"] = {
            "partition": BENCHMARK_PARTITION_SPECS["KIN-COL-10"]["partition"],
            **k10,
            "scored_valid": bool(
                math.isfinite(float(k10["terminal_c_fraction"]))
                and math.isfinite(float(k10["terminal_r_over_rs"]))
            ),
            "forward_operator": "score_kin_col10_csr_dynamics",
        }

    if "KIN-COL-11" in pillar4_inputs:
        rec = pillar4_inputs["KIN-COL-11"]
        k11 = score_kin_col11_luminal_toxin_persistence(
            rec["time_s"],
            rec["lumen_toxin_mol_m3"],
            empirical_min_half_life_min=float(rec.get("empirical_min_half_life_min", 45.0)),
        )
        results["KIN-COL-11"] = {
            "partition": BENCHMARK_PARTITION_SPECS["KIN-COL-11"]["partition"],
            **k11,
            "scored_valid": bool(math.isfinite(float(k11["half_life_min"]))),
            "forward_operator": "score_kin_col11_luminal_toxin_persistence",
        }

    if "COL-07" in pillar4_inputs:
        results["COL-07"] = _evaluate_col07_transparent(
            pillar4_inputs["COL-07"], n_bootstrap=n_bootstrap, seed=seed
        )

    return results


def evaluate_purge_protocol(
    purge_inputs: Mapping[str, Any],
) -> dict[str, Any]:
    """Evaluate lumen-only, coordinated mucosal flush, and mechanical-only purge control arms."""
    results: dict[str, Any] = {}
    partition = BENCHMARK_PARTITION_SPECS["PurgeProtocol"]["partition"]
    arm_keys = (
        "lumen_only",
        "coordinated_mucosal_flush",
        "mechanical_only_purge_control",
        "PURGE-LUMEN-ONLY",
        "PURGE-MUCOSAL-FLUSH",
        "PURGE-MECHANICAL-ONLY-CONTROL",
    )
    for arm_key in arm_keys:
        if arm_key not in purge_inputs:
            continue
        rec = purge_inputs[arm_key]
        rebound = np.asarray(rec["rebound_indicators"], dtype=int)
        n = int(rebound.size)
        k = int(np.sum(rebound > 0))
        entry: dict[str, Any] = {
            "partition": partition,
            "rebound_wilson": wilson_score_interval(k, n),
            "rebound_clopper_pearson": clopper_pearson_interval(k, n),
            "scored_valid": bool(n > 0),
        }
        if "mechanical" in arm_key.lower():
            entry["control_role"] = "mechanical_only_purge_negative_control"
            entry["eligible_for_exit_gate"] = False
        if "sliver_cell_counts" in rec:
            entry["one_cell_per_sliver_left_censoring"] = apply_one_cell_per_sliver_left_censoring(
                rec["sliver_cell_counts"],
                min_cells_per_sliver=float(rec.get("min_cells_per_sliver", 1.0)),
                sliver_volume_ml=rec.get("sliver_volume_ml"),
            )
        results[arm_key] = entry

    coord_key = next(
        (k for k in ("coordinated_mucosal_flush", "PURGE-MUCOSAL-FLUSH") if k in results),
        None,
    )
    ctrl_key = next(
        (k for k in ("mechanical_only_purge_control", "PURGE-MECHANICAL-ONLY-CONTROL") if k in results),
        None,
    )
    if coord_key is not None and ctrl_key is not None:
        coord_est = float(results[coord_key]["rebound_wilson"]["estimate"])
        ctrl_est = float(results[ctrl_key]["rebound_wilson"]["estimate"])
        results["coordinated_vs_mechanical_control"] = {
            "partition": "negative_control_diagnostic",
            "eligible_for_exit_gate": False,
            "coordinated_rebound_rate": coord_est,
            "mechanical_control_rebound_rate": ctrl_est,
            "rebound_rate_delta_coord_minus_ctrl": coord_est - ctrl_est,
            "scored_valid": True,
        }
    return results


def _collect_all_unit_interval_cis(obj: Any, path: str = "") -> list[tuple[str, float, float]]:
    found: list[tuple[str, float, float]] = []
    if isinstance(obj, Mapping):
        if "ci_low" in obj and "ci_high" in obj and obj.get("method") in {
            "wilson",
            "clopper_pearson",
            "logit_bootstrap",
        }:
            found.append((path, float(obj["ci_low"]), float(obj["ci_high"])))
        for k, v in obj.items():
            found.extend(_collect_all_unit_interval_cis(v, f"{path}.{k}" if path else str(k)))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            found.extend(_collect_all_unit_interval_cis(item, f"{path}[{idx}]"))
    return found


def evaluate_wave_f3_suite(
    suite_inputs: Mapping[str, Any],
    *,
    arm_specs: Sequence[WaveF3ArmSpec] | None = None,
    n_bootstrap: int = 2000,
    seed: int = 20280301,
    require_execution_provenance: bool = False,
) -> dict[str, Any]:
    """Run full Wave F3 evaluation across pillars, null baselines, and Cycle 8 exit gate."""
    for excluded_id in EXCLUDED_POSITIVE_CONTROLS:
        for section in ("pillar2", "pillar3", "pillar4", "paired_null_errors"):
            if excluded_id in suite_inputs.get(section, {}):
                raise ValueError(
                    f"Excluded negative control {excluded_id!r} cannot be scored as a positive control"
                )
    if arm_specs is not None:
        assert_no_per_benchmark_overrides(arm_specs)

    execution_records = suite_inputs.get("execution_records") or []
    execution_independence = audit_execution_independence(
        execution_records,
        label="wave_f3_suite",
        require_provenance=require_execution_provenance,
        expected_record_count=WAVE_F3_CORE_TOTAL_ARMS if require_execution_provenance else None,
    )
    if not execution_independence["passed"]:
        raise ValueError(
            "wave_f3_suite execution-independence audit failed: "
            + "; ".join(execution_independence["failures"])
        )

    trajectory_uniqueness_audit: dict[str, Any] = {}
    for group_name, group_trajs in suite_inputs.get("seed_trajectories", {}).items():
        trajectory_uniqueness_audit[str(group_name)] = assert_pairwise_trajectory_uniqueness(
            group_trajs,
            tol=PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
            label=f"wave_f3:{group_name}",
        )

    p2 = evaluate_pillar2_mucus(suite_inputs.get("pillar2", {}))
    p3 = evaluate_pillar3_hosts(suite_inputs.get("pillar3", {}))
    p4 = evaluate_pillar4_longitudinal_and_kin(
        suite_inputs.get("pillar4", {}), n_bootstrap=n_bootstrap, seed=seed
    )
    purge = evaluate_purge_protocol(suite_inputs.get("purge", {}))

    all_scored: dict[str, dict[str, Any]] = {}
    all_scored.update(p2)
    all_scored.update(p3)
    all_scored.update(p4)
    all_scored.update(purge)

    forbidden_train_or_quarantined = (
        set(TRAIN_CALIBRATION_BENCHMARKS) | set(UPSTREAM_QUARANTINED_TRAIN_BENCHMARKS)
    )
    for bench_id, rec in suite_inputs.get("additional_heldout_targets", {}).items():
        if bench_id in forbidden_train_or_quarantined:
            raise ValueError(
                f"Train or upstream-quarantined benchmark {bench_id!r} cannot be placed in additional_heldout_targets"
            )
        if bench_id in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(
                f"Excluded benchmark {bench_id!r} cannot be scored as positive control"
            )
        if bench_id in DIAGNOSTIC_UNCOUPLED_BENCHMARKS:
            raise ValueError(
                f"Diagnostic-only benchmark {bench_id!r} (pending co-housing engine) cannot enter additional_heldout_targets"
            )
        if bench_id not in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS:
            raise ValueError(
                f"Unknown or ineligible benchmark {bench_id!r} is not in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS"
            )
        all_scored[bench_id] = {
            "partition": "held_out_frozen_validation",
            **dict(rec),
            "scored_valid": bool(rec.get("scored_valid", False)),
        }

    null_comparisons: dict[str, dict[str, Any]] = {}
    for bench_id, pair in suite_inputs.get("paired_null_errors", {}).items():
        if bench_id in forbidden_train_or_quarantined:
            raise ValueError(
                f"Train or upstream-quarantined benchmark {bench_id!r} cannot count toward out-of-sample demographic-null wins"
            )
        if bench_id in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(
                f"Excluded benchmark {bench_id!r} cannot count toward out-of-sample demographic-null wins"
            )
        if bench_id in DIAGNOSTIC_UNCOUPLED_BENCHMARKS:
            raise ValueError(
                f"Diagnostic-only benchmark {bench_id!r} (pending co-housing engine) cannot count toward demographic-null wins"
            )
        if bench_id not in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS:
            raise ValueError(
                f"Unknown or ineligible benchmark {bench_id!r} is not in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS"
            )
        if bench_id in all_scored and not bool(all_scored[bench_id].get("eligible_for_exit_gate", True)):
            raise ValueError(
                f"Benchmark {bench_id!r} lacks verified coupled-cage provenance and cannot count toward held-out null wins"
            )
        null_comparisons[bench_id] = compare_mechanistic_vs_demographic_null(
            pair["mechanistic_errors"],
            pair["null_errors"],
            k_mechanistic=int(pair.get("k_mechanistic", 8)),
            k_null=int(pair.get("k_null", 3)),
            primary_test=str(pair.get("primary_test", "wilcoxon")),
        )

    ci_checks = _collect_all_unit_interval_cis(all_scored)
    for label, lo, hi in ci_checks:
        assert_ci_in_unit_interval(lo, hi, label=label)

    heldout_valid_ids = sorted(
        bid
        for bid, rec in all_scored.items()
        if bid in ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS
        and rec.get("partition") == "held_out_frozen_validation"
        and bool(rec.get("scored_valid"))
        and bool(rec.get("eligible_for_exit_gate", True))
    )
    train_diagnostic_ids = sorted(
        bid
        for bid, rec in all_scored.items()
        if rec.get("partition") == "train_calibration_fit"
    )
    null_win_ids = sorted(
        bid for bid, comp in null_comparisons.items() if bool(comp["beats_demographic_null"])
    )

    long07_dual_ok = bool(p4.get("LONG-07", {}).get("dual_reporting_present", False))
    col07_reported = "COL-07" in p4

    exit_gate_passed = bool(
        len(heldout_valid_ids) >= EXIT_GATE_MIN_SCORED_TARGETS
        and len(null_win_ids) >= EXIT_GATE_MIN_NULL_WINS
        and long07_dual_ok
        and col07_reported
    )

    return {
        "schema_version": "wave_f3_evaluation_v1",
        "per_benchmark_cost_override_prohibited": True,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_literature": dict(EXCLUDED_LITERATURE),
        "excluded_positive_controls": list(EXCLUDED_POSITIVE_CONTROLS),
        "forward_ops_capabilities": build_forward_ops_capability_summary(),
        "pillar2_mucus": p2,
        "pillar3_hosts": p3,
        "pillar4_longitudinal_and_kin": p4,
        "purge_protocol": purge,
        "paired_demographic_null_comparisons": null_comparisons,
        "execution_independence": execution_independence,
        "trajectory_uniqueness_audit": trajectory_uniqueness_audit,
        "proportion_ci_audit": {
            "n_intervals_audited": len(ci_checks),
            "n_outside_unit_interval": 0,
            "all_within_unit_interval": True,
        },
        "exit_gate": {
            "scored_valid_heldout_count": len(heldout_valid_ids),
            "scored_valid_heldout_ids": heldout_valid_ids,
            "train_diagnostic_ids_excluded_from_heldout": train_diagnostic_ids,
            "required_min_scored_targets": EXIT_GATE_MIN_SCORED_TARGETS,
            "portfolio_total_targets": EXIT_GATE_TOTAL_TARGETS,
            "heldout_null_wins_count": len(null_win_ids),
            "heldout_null_win_ids": null_win_ids,
            "required_min_null_wins": EXIT_GATE_MIN_NULL_WINS,
            "long07_dual_absolute_simplex_reported": long07_dual_ok,
            "col07_transparent_day84_reported": col07_reported,
            "passed": exit_gate_passed,
        },
    }


# ---------------------------------------------------------------------------
# Fail-closed prelaunch manifest validator
# ---------------------------------------------------------------------------


def _load_and_validate_arm_prelaunch(
    arm_entry: Mapping[str, Any],
    sub_wave: str,
    config_root: Path,
    *,
    require_calibrated: bool,
) -> WaveF3ArmSpec:
    rel_cfg = str(arm_entry["relative_config_path"])
    cfg_path = validate_input_path(str(config_root / rel_cfg))
    raw = cfg_path.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw, context=f"arm config {rel_cfg}")

    expected_sha = arm_entry.get("config_sha256")
    if expected_sha:
        actual_sha = hashlib.sha256(raw.encode("utf-8")).hexdigest()
        if actual_sha != expected_sha:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} SHA-256 mismatch: expected {expected_sha}, got {actual_sha}"
            )

    cfg = json.loads(raw)
    if "time" in cfg:
        raise ValueError(
            f"Arm {arm_entry['arm_id']} uses unsupported nested 'time' object (expected flat 'bio_dt'/'total_time')"
        )
    if "live_patches" in cfg.get("layer3", {}):
        raise ValueError(
            f"Arm {arm_entry['arm_id']} sets unsupported key 'layer3.live_patches'"
        )
    validate_campaign_numerics(cfg, campaign=f"wave_f3:{sub_wave}")

    bio_dt = float(cfg["bio_dt"])
    if bio_dt > MAX_BIO_DT_S or bio_dt <= 0.0:
        raise ValueError(f"Arm {arm_entry['arm_id']} bio_dt={bio_dt} violates 0 < bio_dt <= {MAX_BIO_DT_S} s")

    l3 = cfg["layer3"]
    if require_calibrated:
        if l3.get("t_unit_recalibration_status") not in VALID_T_UNIT_CALIBRATED_STATUSES:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} t_unit_recalibration_status="
                f"{l3.get('t_unit_recalibration_status')!r} is not calibrated post-Wave F1"
            )
        if l3.get("prophage_recalibration_status") != "CALIBRATED_POST_WAVE_F4":
            raise ValueError(
                f"Arm {arm_entry['arm_id']} prophage_recalibration_status="
                f"{l3.get('prophage_recalibration_status')!r} is not CALIBRATED_POST_WAVE_F4"
            )

    cohousing_n_hosts = int(l3.get("cohousing_n_hosts", 1))
    if cohousing_n_hosts < 1:
        raise ValueError(
            f"Arm {arm_entry['arm_id']} cohousing_n_hosts={cohousing_n_hosts} must be >= 1"
        )
    copro_rate = float(l3.get("coprophagy_transfer_rate_per_day", 0.0))
    if cohousing_n_hosts > 1 or copro_rate > 0.0:
        hl_raw = l3.get("coprophagy_pellet_halflife_h")
        if hl_raw is None or not math.isfinite(float(hl_raw)) or float(hl_raw) <= 0.0:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} requires finite layer3.coprophagy_pellet_halflife_h > 0, "
                f"got {hl_raw!r}"
            )
    if cohousing_n_hosts > 1:
        host_strains = l3.get("cohousing_initial_host_strains")
        if host_strains is not None and len(host_strains) != cohousing_n_hosts:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} cohousing_initial_host_strains length "
                f"({len(host_strains)}) != cohousing_n_hosts ({cohousing_n_hosts})"
            )

    if "patch_table_v2_stratum_supply_mode" in l3:
        supply_mode = l3["patch_table_v2_stratum_supply_mode"]
        if supply_mode not in PATCH_TABLE_V2_STRATUM_SUPPLY_MODES:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} invalid patch_table_v2_stratum_supply_mode="
                f"{supply_mode!r}; expected one of {PATCH_TABLE_V2_STRATUM_SUPPLY_MODES}"
            )
    if "patch_table_v2_mc_replicate_seed" in l3:
        mc_seed = l3["patch_table_v2_mc_replicate_seed"]
        if isinstance(mc_seed, bool) or not isinstance(mc_seed, int) or mc_seed < 0:
            raise ValueError(
                f"Arm {arm_entry['arm_id']} patch_table_v2_mc_replicate_seed must be a "
                f"non-negative integer, got {mc_seed!r}"
            )
    if "patch_table_v2_t_unit_scale" in l3:
        t_scale = l3["patch_table_v2_t_unit_scale"]
        if (
            isinstance(t_scale, bool)
            or not isinstance(t_scale, (int, float))
            or not math.isfinite(float(t_scale))
            or float(t_scale) < 0.0
        ):
            raise ValueError(
                f"Arm {arm_entry['arm_id']} patch_table_v2_t_unit_scale must be finite and >= 0, "
                f"got {t_scale!r}"
            )

    return WaveF3ArmSpec(
        arm_id=str(arm_entry["arm_id"]),
        sub_wave=sub_wave,
        benchmark_id=str(arm_entry["benchmark_id"]),
        model_variant=str(arm_entry["model_variant"]),
        partition=str(arm_entry["partition"]),
        host_preset=str(arm_entry["host_preset"]),
        seed=int(arm_entry["seed"]),
        config=cfg,
        target_ids=tuple(arm_entry.get("target_ids", ())),
        metadata=dict(arm_entry.get("metadata", {})),
    )


def _validate_sub_wave_structural_contracts(
    arm_specs: Sequence[WaveF3ArmSpec],
    sub_wave: str,
    manifest: Mapping[str, Any],
) -> None:
    """Verify PR-D structural invariants across F3b_purge_controls, F3c, and F3d."""
    expected_biosafety = dict(BIOSAFETY_SCOPE_BOUNDARIES)
    f3d_cells = (manifest.get("f3d_campaign_summary") or {}).get("cells") or {}

    for spec in arm_specs:
        cfg = spec.config
        arm_id = spec.arm_id
        if cfg.get("_prophage_biosafety_scope_boundaries") != expected_biosafety:
            raise ValueError(
                f"Arm {arm_id} biosafety scope boundaries must equal canonical 4-key contract"
            )
        strains_list = cfg.get("initial_strains", [])
        any_lysogen = any(bool(s.get("is_lysogen", False)) for s in strains_list)
        if sub_wave == "F3c_global_sensitivity":
            lhs_params = spec.metadata.get("lhs_parameters") or spec.metadata.get("lhs_draw") or {}
            if not any_lysogen and "prophage_inducible_hazard_per_s" in lhs_params:
                raise ValueError(
                    f"Non-lysogenic F3c arm {arm_id} perturbs dead knob 'prophage_inducible_hazard_per_s'"
                )
        elif sub_wave == "F3b_purge_controls":
            if spec.model_variant != "purge_protocol_control":
                raise ValueError(
                    f"Arm {arm_id} in F3b_purge_controls must have model_variant='purge_protocol_control'"
                )
            purge_cfg = cfg.get("layer3", {}).get("purge") or {}
            if purge_cfg.get("protocol") != "coordinated_mucosal_flush":
                raise ValueError(
                    f"Arm {arm_id} mechanical purge control must use protocol='coordinated_mucosal_flush'"
                )
            f_post = float(purge_cfg.get("f_ecoli_post_purge", 1.0))
            if not math.isfinite(f_post) or not math.isclose(f_post, -1.0, abs_tol=1.0e-12):
                raise ValueError(
                    f"Arm {arm_id} mechanical-only purge control must hold "
                    f"f_ecoli_post_purge == -1.0 (retention sentinel; got {f_post!r})"
                )
        elif sub_wave in WAVE_F3D_SUB_WAVES:
            if spec.model_variant != "lysogen_hazard_sweep":
                raise ValueError(
                    f"Arm {arm_id} in {sub_wave} must have model_variant='lysogen_hazard_sweep'"
                )
            target_strains = [s for s in strains_list if int(s.get("type", -1)) == 1]
            if not target_strains or not all(bool(s.get("is_lysogen", False)) for s in target_strains):
                raise ValueError(
                    f"Arm {arm_id} in {sub_wave} must set is_lysogen=true on target strain (type==1)"
                )
            cell_id = str(spec.metadata.get("f3d_cell_id", ""))
            if cell_id not in f3d_cells:
                raise ValueError(f"Arm {arm_id} references unknown F3d cell_id {cell_id!r}")
            expected_h = float(f3d_cells[cell_id]["hazard_per_s"])
            actual_h = float(cfg["layer3"].get("prophage_inducible_hazard_per_s", math.nan))
            if not math.isclose(actual_h, expected_h, rel_tol=1.0e-9, abs_tol=1.0e-18):
                raise ValueError(
                    f"Arm {arm_id} ({cell_id}) hazard {actual_h!r} != expected {expected_h!r}"
                )
            handoff = cfg.get("_prophage_hazard_handoff_provenance") or {}
            if handoff.get("f3d_cell_id") != cell_id:
                raise ValueError(f"Arm {arm_id} provenance f3d_cell_id mismatch")
            if not handoff.get("f4b_artifact_sha256") or not handoff.get("f4a_artifact_sha256"):
                raise ValueError(f"Arm {arm_id} missing locked F4b/F4a artifact SHA-256 provenance")


def _validate_prophage_handoff_propagation(
    arm_specs: Sequence[WaveF3ArmSpec],
    sub_wave: str,
    provenance: Mapping[str, Any],
    *,
    manifest: Mapping[str, Any] | None = None,
) -> None:
    """Verify the locked F4b/F4a scalar/components and biosafety boundary in every arm config."""
    nominal = float(provenance.get("prophage_inducible_hazard_per_s", math.nan))
    components = dict(provenance.get("prophage_hazard_components") or {})
    expected_biosafety = dict(BIOSAFETY_SCOPE_BOUNDARIES)
    expected_sha = provenance.get("prophage_artifact_sha256")
    f3d_cells = ((manifest or {}).get("f3d_campaign_summary") or {}).get("cells") or {}

    for spec in arm_specs:
        cfg = spec.config
        arm_id = spec.arm_id
        if cfg.get("_prophage_biosafety_scope_boundaries") != expected_biosafety:
            raise ValueError(f"Arm {arm_id} biosafety scope boundaries do not match the F4b handoff")
        handoff = cfg.get("_prophage_hazard_handoff_provenance")
        if not isinstance(handoff, Mapping):
            raise TypeError(f"Arm {arm_id} missing _prophage_hazard_handoff_provenance")
        if handoff.get("artifact_sha256") != expected_sha:
            raise ValueError(f"Arm {arm_id} prophage artifact SHA-256 does not match the locked handoff")
        if handoff.get("status") != "CALIBRATED_POST_WAVE_F4":
            raise ValueError(f"Arm {arm_id} prophage handoff status is not CALIBRATED_POST_WAVE_F4")
        if handoff.get("layer3_scalar_source") != "h_total_1pM_per_s":
            raise ValueError(f"Arm {arm_id} must consume h_total_1pM_per_s as the Layer-3 scalar")
        if sub_wave not in WAVE_F3D_SUB_WAVES and handoff.get("b12_shielded_1uM_components_directly_consumed") is not False:
            raise ValueError(f"Arm {arm_id} must not directly consume B12-shielded 1uM components")
        component_keys = (
            "h_nuclease_1pM_per_s",
            "h_total_1pM_per_s",
            "b12_shielded_h_nuclease_1uM_per_s",
        )
        handoff_component_keys = {
            "h_nuclease_1pM_per_s": "h_nuclease_1pM_per_s",
            "h_total_1pM_per_s": "h_total_1pM_per_s",
            "b12_shielded_h_nuclease_1uM_per_s": "h_nuclease_1uM_per_s",
        }
        for config_key in component_keys:
            source_key = handoff_component_keys[config_key]
            if handoff.get(config_key) != components.get(source_key):
                raise ValueError(
                    f"Arm {arm_id} prophage component {config_key} does not match the locked handoff"
                )

        hazard = float(cfg["layer3"].get("prophage_inducible_hazard_per_s", math.nan))
        if not math.isfinite(hazard) or hazard < 0.0:
            raise ValueError(f"Arm {arm_id} prophage hazard must be finite and >= 0")
        if spec.model_variant == "demographic_null":
            if hazard > 0.0:
                raise ValueError(f"Arm {arm_id} demographic-null hazard must be exactly zero")
        elif sub_wave in WAVE_F3D_SUB_WAVES:
            cell_id = str(spec.metadata.get("f3d_cell_id", ""))
            expected_h = float(f3d_cells[cell_id]["hazard_per_s"])
            if not math.isclose(hazard, expected_h, rel_tol=1.0e-9, abs_tol=1.0e-18):
                raise ValueError(
                    f"Arm {arm_id} F3d hazard {hazard!r} != expected {expected_h!r} for {cell_id}"
                )
        elif sub_wave == "F3c_global_sensitivity":
            # Non-lysogenic F3c arms must hold prophage_inducible_hazard_per_s fixed at nominal
            # (dead knob stripped per ADV-050).
            if not math.isclose(hazard, nominal, rel_tol=1.0e-12, abs_tol=1.0e-20):
                raise ValueError(
                    f"Arm {arm_id} non-lysogenic F3c hazard {hazard!r} drifted from nominal {nominal!r}"
                )
        elif not math.isclose(hazard, nominal, rel_tol=1.0e-12, abs_tol=1.0e-20):
            raise ValueError(
                f"Arm {arm_id} prophage hazard {hazard!r} does not exactly propagate "
                f"h_total_1pM_per_s={nominal!r}"
            )


def _assert_branch_c_ecr_compatibility(
    manifest_name: str,
    arm_specs: Sequence[WaveF3ArmSpec],
    ecr_res: Mapping[str, Any],
) -> None:
    """Reject live-verified pre-Branch-C ECR images when arms emit Branch C parser keys."""
    if not ecr_res.get("verified") or ecr_res.get("branch_c_compatible"):
        return
    branch_c_keys = (
        "patch_table_v2_stratum_supply_mode",
        "patch_table_v2_t_unit_scale",
        "patch_table_v2_mc_replicate_seed",
    )
    uses_branch_c_keys = any(
        any(k in arm.config.get("layer3", {}) for k in branch_c_keys)
        for arm in arm_specs
    )
    if uses_branch_c_keys:
        raise ValueError(
            f"Manifest {manifest_name} emits Branch C layer3.patch_table_v2_* keys but ECR image "
            f"{ecr_res.get('image')!r} lacks a >= release-v2.2.0-<sha> archival tag "
            f"(found archival_tags={ecr_res.get('archival_tags')!r})"
        )


def validate_f3_prelaunch(
    manifest_path: str | Path,
    *,
    config_root: str | Path | None = None,
    require_calibrated: bool = True,
    allow_synthetic_patch_table: bool = False,
    skip_aws: bool = True,
    ecr_client: Any = None,
) -> dict[str, Any]:
    """Fail-closed prelaunch verification of a Wave F3 sub-wave manifest and arm JSONs."""
    mpath = validate_input_path(str(manifest_path))
    raw_manifest = mpath.read_text(encoding="utf-8")
    assert_no_quarantined_constants(raw_manifest, context=f"manifest {mpath.name}")
    manifest = json.loads(raw_manifest)

    sub_wave = str(manifest.get("sub_wave", ""))
    if sub_wave not in WAVE_F3_SUB_WAVES:
        raise ValueError(f"Unknown Wave F3 sub_wave {sub_wave!r}")

    total_arms = int(manifest.get("total_arms", -1))
    arms = list(manifest.get("arms", []))
    if total_arms != len(arms):
        raise ValueError(f"Manifest total_arms={total_arms} does not match len(arms)={len(arms)}")
    if total_arms <= 0 or total_arms > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} has {total_arms} arms; ceiling is {MAX_ARMS_PER_SUB_WAVE}"
        )

    if manifest.get("per_benchmark_cost_override_prohibited") is not True:
        raise ValueError("Manifest must declare per_benchmark_cost_override_prohibited=true")

    if manifest.get("biosafety_scope_boundaries") != dict(BIOSAFETY_SCOPE_BOUNDARIES):
        raise ValueError("Manifest biosafety_scope_boundaries does not match frozen contract")

    bio_dt_s = float(manifest.get("bio_dt_s", math.inf))
    if not math.isfinite(bio_dt_s) or bio_dt_s <= 0.0 or bio_dt_s > MAX_BIO_DT_S:
        raise ValueError(f"Manifest bio_dt_s={bio_dt_s} violates (0, {MAX_BIO_DT_S}] s")

    for excluded_id in EXCLUDED_POSITIVE_CONTROLS:
        if excluded_id in manifest.get("benchmark_arm_counts", {}):
            raise ValueError(f"Excluded control {excluded_id!r} present in manifest")

    prov = manifest.get("calibration_provenance", {})
    synthetic_table_allowed = bool(
        allow_synthetic_patch_table
        and prov.get("patch_table_v2_selftest") is True
        and prov.get("patch_table_v2_validation_passed") is True
        and prov.get("t_unit_recalibration_status") in VALID_T_UNIT_CALIBRATED_STATUSES
        and prov.get("prophage_recalibration_status") == "CALIBRATED_POST_WAVE_F4"
    )
    if require_calibrated:
        if manifest.get("ready_for_launch") is not True and not synthetic_table_allowed:
            raise ValueError("Manifest ready_for_launch is False; calibrated provenance required")
        if prov.get("dry_run_fixture") or (
            prov.get("production_status") == "NOT_FOR_PRODUCTION" and not synthetic_table_allowed
        ):
            raise ValueError("Manifest uses NOT_FOR_PRODUCTION dry-run fixture; blocked for launch")

    ecr_meta = manifest.get("ecr_image")
    ecr_uri = ecr_meta.get("image") if isinstance(ecr_meta, Mapping) else ecr_meta
    ecr_res = verify_manifest_ecr_image(
        ecr_uri,
        ecr=ecr_client,
        skip_aws=skip_aws,
    )

    root = Path(config_root) if config_root is not None else mpath.parent
    arm_specs = [
        _load_and_validate_arm_prelaunch(
            arm, sub_wave, root, require_calibrated=require_calibrated
        )
        for arm in arms
    ]
    _validate_sub_wave_structural_contracts(arm_specs, sub_wave, manifest)
    if prov.get("dry_run_fixture") is not True:
        _validate_prophage_handoff_propagation(arm_specs, sub_wave, prov, manifest=manifest)
    assert_no_per_benchmark_overrides(arm_specs)
    _assert_branch_c_ecr_compatibility(mpath.name, arm_specs, ecr_res)

    return {
        "valid": True,
        "sub_wave": sub_wave,
        "total_arms": total_arms,
        "bio_dt_s": bio_dt_s,
        "ready_for_launch": bool(manifest.get("ready_for_launch", False)),
        "ecr_verification": ecr_res,
        "per_benchmark_cost_override_prohibited": True,
        "biosafety_scope_boundaries_verified": True,
        "quarantine_scan_clean": True,
        "synthetic_patch_table_allowed": synthetic_table_allowed,
    }
# ---------------------------------------------------------------------------
# Wave F3d Host-Matched Lysogen Campaign Evaluator (220 arms, 11 cells x 20)
# ---------------------------------------------------------------------------


F3D_PRESPECIFIED_CONTRASTS: tuple[tuple[str, str, str, str], ...] = (
    # (contrast_id, block, treatment_cell_id, reference_cell_id)
    ("D1_1pM_vs_ctrl_0", "D1_human_90d", "D1_f4b_1pM_unshielded", "D1_ctrl_0"),
    ("D1_1uM_vs_ctrl_0", "D1_human_90d", "D1_f4b_1uM_shielded", "D1_ctrl_0"),
    ("D1_1pM_vs_1uM_shielding", "D1_human_90d", "D1_f4b_1pM_unshielded", "D1_f4b_1uM_shielded"),
    ("D2_murine_1pM_vs_ctrl_0", "D2_murine_30d", "D2_f4a_murine_1pM_unshielded", "D2_ctrl_0"),
    ("D2_murine_1uM_vs_ctrl_0", "D2_murine_30d", "D2_f4a_murine_1uM_shielded", "D2_ctrl_0"),
    (
        "D2_murine_1pM_vs_1uM_shielding",
        "D2_murine_30d",
        "D2_f4a_murine_1pM_unshielded",
        "D2_f4a_murine_1uM_shielded",
    ),
    (
        "D2_murine_1pM_vs_human_1pM_scale_gap",
        "D2_murine_30d",
        "D2_f4a_murine_1pM_unshielded",
        "D2_human_1pM_comparator",
    ),
    (
        "D2_human_1pM_comparator_vs_ctrl_0",
        "D2_murine_30d",
        "D2_human_1pM_comparator",
        "D2_ctrl_0",
    ),
    ("D3_pro04_5x_vs_ctrl_0", "D3_human_pro04_90d", "D3_pro04_5x", "D1_ctrl_0"),
    ("D3_pro04_11x_vs_ctrl_0", "D3_human_pro04_90d", "D3_pro04_11x", "D1_ctrl_0"),
    ("D3_pro04_5x_vs_D1_1pM", "D3_human_pro04_90d", "D3_pro04_5x", "D1_f4b_1pM_unshielded"),
    ("D3_pro04_11x_vs_D1_1pM", "D3_human_pro04_90d", "D3_pro04_11x", "D1_f4b_1pM_unshielded"),
    ("D4_ci95_low_vs_D1_1pM", "D4_human_ci95_90d", "D4_f4b_ci95_low", "D1_f4b_1pM_unshielded"),
    ("D4_ci95_high_vs_D1_1pM", "D4_human_ci95_90d", "D4_f4b_ci95_high", "D1_f4b_1pM_unshielded"),
    ("D4_ci95_high_vs_ci95_low", "D4_human_ci95_90d", "D4_f4b_ci95_high", "D4_f4b_ci95_low"),
)


def _holm_bonferroni_adjust(p_values: Sequence[float]) -> list[float]:
    """Step-down Holm-Bonferroni family-wise error rate adjustment."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(float(p) for p in p_values), key=lambda kv: kv[1])
    adjusted = [0.0] * m
    running_max = 0.0
    for rank, (orig_idx, p_val) in enumerate(indexed):
        val = min(1.0, max(0.0, p_val) * float(m - rank))
        running_max = max(running_max, val)
        adjusted[orig_idx] = min(1.0, running_max)
    return adjusted


def _paired_difference_and_tost(
    treat_by_seed: Mapping[int, float],
    ref_by_seed: Mapping[int, float],
    *,
    tost_margin_log10: float = F3D_TOST_MARGIN_LOG10,
    alpha: float = 0.05,
    label: str = "",
) -> dict[str, Any]:
    """Paired two-sided difference tests (t + Wilcoxon) and paired TOST (+/- margin log10)."""
    treat_seeds = sorted(treat_by_seed.keys())
    ref_seeds = sorted(ref_by_seed.keys())
    if treat_seeds != ref_seeds:
        raise ValueError(
            f"{label}: paired seed mismatch between treatment ({len(treat_seeds)} seeds) "
            f"and reference ({len(ref_seeds)} seeds)"
        )
    n = len(treat_seeds)
    if n < 2:
        raise ValueError(f"{label}: at least 2 paired seeds required; got {n}")

    x_t = np.asarray([float(treat_by_seed[s]) for s in treat_seeds], dtype=np.float64)
    x_r = np.asarray([float(ref_by_seed[s]) for s in ref_seeds], dtype=np.float64)
    diff = x_t - x_r
    if not np.all(np.isfinite(diff)):
        raise ValueError(f"{label}: non-finite paired differences encountered")

    mean_diff = float(np.mean(diff))
    median_diff = float(np.median(diff))
    sd_diff = float(np.std(diff, ddof=1))
    se_diff = sd_diff / math.sqrt(float(n))
    df = n - 1

    t_crit_95 = float(student_t.ppf(1.0 - alpha / 2.0, df))
    t_crit_90 = float(student_t.ppf(1.0 - alpha, df))
    ci95 = [mean_diff - t_crit_95 * se_diff, mean_diff + t_crit_95 * se_diff]
    ci90 = [mean_diff - t_crit_90 * se_diff, mean_diff + t_crit_90 * se_diff]

    nonzero = diff[np.abs(diff) > 1.0e-15]
    if nonzero.size == 0:
        p_wilcoxon = 1.0
    else:
        _, w_p = wilcoxon(nonzero, alternative="two-sided", zero_method="wilcox")
        p_wilcoxon = float(w_p)

    if se_diff <= 1.0e-15:
        p_t_two_sided = 1.0 if abs(mean_diff) <= 1.0e-15 else 0.0
        t_lower = math.inf if mean_diff > -tost_margin_log10 else -math.inf
        t_upper = -math.inf if mean_diff < tost_margin_log10 else math.inf
        p_lower = 0.0 if mean_diff > -tost_margin_log10 else 1.0
        p_upper = 0.0 if mean_diff < tost_margin_log10 else 1.0
    else:
        t_res = ttest_rel(x_t, x_r, alternative="two-sided")
        p_t_two_sided = float(t_res.pvalue)
        t_lower = (mean_diff + tost_margin_log10) / se_diff
        t_upper = (mean_diff - tost_margin_log10) / se_diff
        p_lower = float(1.0 - student_t.cdf(t_lower, df))
        p_upper = float(student_t.cdf(t_upper, df))

    tost_p = max(p_lower, p_upper)
    equiv_unadj = bool(tost_p < alpha)

    return {
        "n_pairs": n,
        "paired_seeds": treat_seeds,
        "mean_treatment_log10": float(np.mean(x_t)),
        "mean_reference_log10": float(np.mean(x_r)),
        "mean_diff_log10": mean_diff,
        "median_diff_log10": median_diff,
        "sd_diff_log10": sd_diff,
        "se_diff_log10": se_diff,
        "ci95_diff_log10": ci95,
        "ci90_diff_log10": ci90,
        "p_two_sided_paired_t": p_t_two_sided,
        "p_two_sided_wilcoxon": p_wilcoxon,
        "tost_margin_log10": float(tost_margin_log10),
        "tost_t_lower": float(t_lower) if math.isfinite(t_lower) else None,
        "tost_t_upper": float(t_upper) if math.isfinite(t_upper) else None,
        "tost_p_lower": p_lower,
        "tost_p_upper": p_upper,
        "tost_p_value": tost_p,
        "equivalent_within_tost_unadjusted": equiv_unadj,
    }


def _extract_f3d_endpoint_log10(arm_rec: Mapping[str, Any], *, label: str) -> float:
    for key in ("target_endpoint_log10", "lysogen_final_log10_cfu", "endpoint_log10_abundance"):
        if key in arm_rec and arm_rec[key] is not None:
            val = float(arm_rec[key])
            if not math.isfinite(val):
                raise ValueError(f"{label}: {key} must be finite, got {val!r}")
            return val
    raise ValueError(
        f"{label}: missing endpoint log10 field "
        "(expected 'target_endpoint_log10', 'lysogen_final_log10_cfu', or 'endpoint_log10_abundance')"
    )


_F3D_PRESCRIBED_SEEDS_BY_CELL: dict[str, frozenset[int]] = {
    **{
        cid: frozenset(range(F3D_HUMAN_SEED_BASE, F3D_HUMAN_SEED_BASE + F3D_PAIRED_SEEDS_PER_CELL))
        for cid in F3D_HUMAN_CELL_ORDER
    },
    **{
        cid: frozenset(range(F3D_MURINE_SEED_BASE, F3D_MURINE_SEED_BASE + F3D_PAIRED_SEEDS_PER_CELL))
        for cid in F3D_MURINE_CELL_ORDER
    },
}


def _verify_optional_biosafety_scope(
    raw_boundaries: Any,
    *,
    expected: dict[str, Any],
    error_message: str,
) -> bool:
    """Validate optional biosafety_scope_boundaries; return True only when present and verified."""
    if raw_boundaries is None:
        return False
    if not isinstance(raw_boundaries, Mapping) or dict(raw_boundaries) != expected:
        raise ValueError(error_message)
    return True


def _assess_f3d_complete_design(
    cell_summaries: Mapping[str, Any],
    endpoints_by_cell: Mapping[str, Mapping[int, float]],
    total_arms_evaluated: int,
) -> tuple[bool, bool, bool]:
    """Return (complete_220_arm_design, exact_11_cell_roster, exact_prescribed_20_seed_sets)."""
    exact_cell_roster = set(cell_summaries.keys()) == set(F3D_ALL_CELL_IDS)
    exact_prescribed_seeds = exact_cell_roster and all(
        set(endpoints_by_cell[cid].keys()) == _F3D_PRESCRIBED_SEEDS_BY_CELL[cid]
        for cid in F3D_ALL_CELL_IDS
    )
    expected_total_arms = len(F3D_ALL_CELL_IDS) * F3D_PAIRED_SEEDS_PER_CELL
    complete_220_arm_design = bool(
        exact_cell_roster and exact_prescribed_seeds and total_arms_evaluated == expected_total_arms
    )
    return complete_220_arm_design, exact_cell_roster, exact_prescribed_seeds


def evaluate_wave_f3d_lysogen(
    f3d_inputs: Mapping[str, Any],
    *,
    tost_margin_log10: float = F3D_TOST_MARGIN_LOG10,
    alpha: float = 0.05,
    ledger_tol: float = LEDGER_CONSERVATION_MAX_REL_ERR,
    uniqueness_tol: float = PAIRWISE_TRAJECTORY_UNIQUENESS_TOL,
    require_execution_provenance: bool = False,
    require_complete_design: bool = False,
    expected_seeds_per_cell: int | None = None,
) -> dict[str, Any]:
    """Fail-closed evaluator for the 220-arm host-matched Wave F3d Lysogen Campaign.

    Asserts on every arm/cell:
    1. ``ChainLedger`` conservation relative error ``<= 1e-12``.
    2. Exactly ``0`` prophage lytic deaths routed into colicin bursts.
    3. Non-zero ``prophage_lytic_deaths_cum > 0`` whenever ``hazard_per_s > 0``
       and exactly ``0`` whenever ``hazard_per_s == 0``.
    4. Active lysogen strain flag (``is_lysogen is True``) and canonical 4-key
       ``biosafety_scope_boundaries`` serialization.
    5. Execution independence plus replicate output-tie audits across distinct seeds
       within every cell.  Isolated discrete-state and absorbing-boundary ties are
       telemetry; excessive non-boundary duplicate fractions fail closed.

    Computes paired Holm-Bonferroni adjusted two-sided difference tests and
    paired TOST (``+/- 0.398 log10``) equivalence contrasts across ``1 pM`` vs
    ``1 uM`` vs ``0.0`` (D1 human and D2 murine), murine vs human cross-host
    scale gap (D2), ``PRO-04`` secondary-amplification brackets (D3), and
    ``F4b`` ``CI95`` uncertainty bounds (D4).
    """
    if (
        require_complete_design
        and expected_seeds_per_cell is not None
        and int(expected_seeds_per_cell) != F3D_PAIRED_SEEDS_PER_CELL
    ):
        raise ValueError(
            f"require_complete_design=True conflicts with expected_seeds_per_cell="
            f"{expected_seeds_per_cell}; complete Wave F3d design requires exactly "
            f"{F3D_PAIRED_SEEDS_PER_CELL} prescribed seeds per cell"
        )

    cells_raw = f3d_inputs.get("cells")
    if not isinstance(cells_raw, Mapping) or not cells_raw:
        raise ValueError("f3d_inputs must contain a non-empty 'cells' mapping")

    if require_complete_design:
        missing_cells = [cid for cid in F3D_ALL_CELL_IDS if cid not in cells_raw]
        if missing_cells:
            raise ValueError(f"Wave F3d complete design missing cells: {missing_cells}")

    expected_biosafety = dict(BIOSAFETY_SCOPE_BOUNDARIES)
    campaign_biosafety_verified = _verify_optional_biosafety_scope(
        f3d_inputs.get("biosafety_scope_boundaries"),
        expected=expected_biosafety,
        error_message="f3d_inputs.biosafety_scope_boundaries does not match canonical 4-key contract",
    )

    for cell_id, records in cells_raw.items():
        if not isinstance(records, Sequence) or isinstance(records, (str, bytes)):
            raise TypeError(f"F3d cell {cell_id!r} must contain a sequence of arm records")
    flat_records = [rec for records in cells_raw.values() for rec in records]
    execution_independence = audit_execution_independence(
        flat_records,
        label="wave_f3d_lysogen",
        require_provenance=require_execution_provenance,
        expected_record_count=(
            11 * F3D_PAIRED_SEEDS_PER_CELL
            if require_execution_provenance and require_complete_design
            else None
        ),
    )
    cell_summaries: dict[str, Any] = {}
    endpoints_by_cell: dict[str, dict[int, float]] = {}
    total_arms_evaluated = 0
    n_arms_biosafety_verified = 0
    max_ledger_err = 0.0
    total_burst_routed = 0

    for cell_id, records in cells_raw.items():
        if not isinstance(records, Sequence) or isinstance(records, (str, bytes)) or len(records) < 2:
            raise ValueError(f"F3d cell {cell_id!r} must contain at least 2 arm records")
        if expected_seeds_per_cell is not None and len(records) != int(expected_seeds_per_cell):
            raise ValueError(
                f"F3d cell {cell_id!r} has {len(records)} arms; expected {expected_seeds_per_cell}"
            )

        seed_endpoints: dict[int, float] = {}
        seed_trajectories: dict[int, np.ndarray] = {}
        lytic_deaths_list: list[float] = []
        ledger_errs: list[float] = []
        hazards: list[float] = []
        sliver_audits: list[dict[str, Any]] = []

        for idx, rec in enumerate(records):
            label = f"F3d:{cell_id}[{idx}]"
            if not isinstance(rec, Mapping):
                raise TypeError(f"{label}: arm record must be a mapping")
            seed = int(rec["seed"])
            if seed in seed_endpoints:
                raise ValueError(f"{label}: duplicate seed {seed} in cell {cell_id!r}")

            if rec.get("is_lysogen") is not True:
                raise ValueError(f"{label}: Wave F3d arm must have is_lysogen=True")

            if _verify_optional_biosafety_scope(
                rec.get("biosafety_scope_boundaries"),
                expected=expected_biosafety,
                error_message=f"{label}: arm biosafety_scope_boundaries mismatch",
            ):
                n_arms_biosafety_verified += 1

            hazard = float(rec["hazard_per_s"])
            if not math.isfinite(hazard) or hazard < 0.0:
                raise ValueError(f"{label}: hazard_per_s must be finite and >= 0, got {hazard!r}")
            hazards.append(hazard)

            ledger_key = (
                "ledger_conservation_rel_err"
                if "ledger_conservation_rel_err" in rec
                else "chain_ledger_rel_err"
            )
            if ledger_key not in rec:
                raise ValueError(
                    f"{label}: missing ChainLedger conservation error field "
                    "('ledger_conservation_rel_err' or 'chain_ledger_rel_err')"
                )
            ledger_err = float(rec[ledger_key])
            if not math.isfinite(ledger_err) or ledger_err < 0.0 or ledger_err > ledger_tol:
                raise ValueError(
                    f"{label}: ChainLedger conservation error {ledger_err!r} violates <= {ledger_tol:.1e}"
                )
            ledger_errs.append(ledger_err)
            max_ledger_err = max(max_ledger_err, ledger_err)

            if "prophage_deaths_routed_to_colicin_bursts" not in rec:
                raise ValueError(f"{label}: missing 'prophage_deaths_routed_to_colicin_bursts'")
            burst_routed = float(rec["prophage_deaths_routed_to_colicin_bursts"])
            if not math.isfinite(burst_routed) or abs(burst_routed) > 0.0:
                raise ValueError(
                    f"{label}: prophage deaths routed into colicin bursts must be 0, got {burst_routed!r}"
                )
            total_burst_routed += int(burst_routed)

            if "prophage_lytic_deaths_cum" not in rec:
                raise ValueError(f"{label}: missing 'prophage_lytic_deaths_cum'")
            lytic_deaths = float(rec["prophage_lytic_deaths_cum"])
            if not math.isfinite(lytic_deaths) or lytic_deaths < 0.0:
                raise ValueError(
                    f"{label}: prophage_lytic_deaths_cum must be finite and >= 0, got {lytic_deaths!r}"
                )
            hazard_is_zero = math.isclose(hazard, 0.0, abs_tol=1.0e-18)
            if not hazard_is_zero and lytic_deaths <= 0.0:
                raise ValueError(
                    f"{label}: active lysogen hazard h={hazard:.3e} > 0 requires "
                    f"prophage_lytic_deaths_cum > 0, got {lytic_deaths!r}"
                )
            if hazard_is_zero and not math.isclose(lytic_deaths, 0.0, abs_tol=1.0e-12):
                raise ValueError(
                    f"{label}: control hazard h=0 requires prophage_lytic_deaths_cum == 0, "
                    f"got {lytic_deaths!r}"
                )
            lytic_deaths_list.append(lytic_deaths)

            endpoint_val = _extract_f3d_endpoint_log10(rec, label=label)
            seed_endpoints[seed] = endpoint_val

            traj_raw = rec.get("trajectory", [endpoint_val])
            seed_trajectories[seed] = np.asarray(traj_raw, dtype=np.float64)

            if "sliver_cell_counts" in rec:
                sliver_audits.append(
                    apply_one_cell_per_sliver_left_censoring(
                        rec["sliver_cell_counts"],
                        min_cells_per_sliver=float(rec.get("min_cells_per_sliver", 1.0)),
                    )
                )

            total_arms_evaluated += 1

        # Verify uniform hazard across replicates within one cell
        h_ref = hazards[0]
        if any(not math.isclose(h, h_ref, rel_tol=1.0e-9, abs_tol=1.0e-18) for h in hazards):
            raise ValueError(f"F3d cell {cell_id!r} has inconsistent hazards across replicates")

        uniqueness = assert_pairwise_trajectory_uniqueness(
            seed_trajectories,
            tol=uniqueness_tol,
            label=f"F3d:{cell_id}",
        )

        ep_vals = np.asarray(list(seed_endpoints.values()), dtype=np.float64)
        cell_summary: dict[str, Any] = {
            "n_arms": len(records),
            "hazard_per_s": h_ref,
            "endpoint_log10_mean": float(np.mean(ep_vals)),
            "endpoint_log10_sd": float(np.std(ep_vals, ddof=1)),
            "endpoint_log10_median": float(np.median(ep_vals)),
            "prophage_lytic_deaths_cum_mean": float(np.mean(lytic_deaths_list)),
            "prophage_lytic_deaths_cum_min": float(np.min(lytic_deaths_list)),
            "prophage_lytic_deaths_cum_max": float(np.max(lytic_deaths_list)),
            "max_ledger_conservation_rel_err": float(max(ledger_errs)),
            "prophage_deaths_routed_to_colicin_bursts_total": 0,
            "trajectory_uniqueness": uniqueness,
        }
        if sliver_audits:
            cell_summary["one_cell_per_sliver_left_censoring_summary"] = {
                "n_arms_audited": len(sliver_audits),
                "total_left_censored_slivers": int(sum(a["n_left_censored"] for a in sliver_audits)),
            }
        cell_summaries[str(cell_id)] = cell_summary
        endpoints_by_cell[str(cell_id)] = seed_endpoints

    # Compute prespecified paired contrasts with Holm-Bonferroni + TOST (+/- 0.398 log10)
    raw_contrasts: list[tuple[str, str, str, str, dict[str, Any]]] = []
    for contrast_id, block, treat_id, ref_id in F3D_PRESPECIFIED_CONTRASTS:
        if treat_id in endpoints_by_cell and ref_id in endpoints_by_cell:
            res = _paired_difference_and_tost(
                endpoints_by_cell[treat_id],
                endpoints_by_cell[ref_id],
                tost_margin_log10=tost_margin_log10,
                alpha=alpha,
                label=contrast_id,
            )
            raw_contrasts.append((contrast_id, block, treat_id, ref_id, res))

    # Apply Holm-Bonferroni adjustment across the evaluated contrast family
    adj_t = _holm_bonferroni_adjust([c[4]["p_two_sided_paired_t"] for c in raw_contrasts])
    adj_w = _holm_bonferroni_adjust([c[4]["p_two_sided_wilcoxon"] for c in raw_contrasts])
    adj_tost = _holm_bonferroni_adjust([c[4]["tost_p_value"] for c in raw_contrasts])

    contrasts_out: dict[str, Any] = {}
    for idx, (contrast_id, block, treat_id, ref_id, res) in enumerate(raw_contrasts):
        p_t_holm = adj_t[idx]
        p_w_holm = adj_w[idx]
        p_tost_holm = adj_tost[idx]
        contrasts_out[contrast_id] = {
            "block": block,
            "treatment_cell_id": treat_id,
            "reference_cell_id": ref_id,
            **res,
            "p_paired_t_holm": p_t_holm,
            "p_wilcoxon_holm": p_w_holm,
            "tost_p_holm": p_tost_holm,
            "significant_difference_holm": bool(p_t_holm < alpha),
            "significant_wilcoxon_holm": bool(p_w_holm < alpha),
            "equivalent_within_tost_holm": bool(p_tost_holm < alpha),
        }

    complete_220_arm_design, exact_cell_roster, exact_prescribed_seeds = _assess_f3d_complete_design(
        cell_summaries,
        endpoints_by_cell,
        total_arms_evaluated,
    )
    all_arms_biosafety_verified = (
        total_arms_evaluated > 0 and n_arms_biosafety_verified == total_arms_evaluated
    )
    biosafety_scope_boundaries_ok = bool(
        campaign_biosafety_verified or all_arms_biosafety_verified
    )
    biosafety_status = "verified" if biosafety_scope_boundaries_ok else "unverified_missing"
    biosafety_out = dict(BIOSAFETY_SCOPE_BOUNDARIES) if biosafety_scope_boundaries_ok else None
    design_ok = complete_220_arm_design if require_complete_design else True
    passed = bool(
        design_ok and biosafety_scope_boundaries_ok and execution_independence["passed"]
    )

    return {
        "schema_version": "wave_f3d_lysogen_evaluation.v1",
        "passed": passed,
        "execution_independence": execution_independence,
        "total_arms_evaluated": total_arms_evaluated,
        "n_cells_evaluated": len(cell_summaries),
        "complete_220_arm_design": complete_220_arm_design,
        "human_cells_present": [c for c in F3D_HUMAN_CELL_ORDER if c in cell_summaries],
        "murine_cells_present": [c for c in F3D_MURINE_CELL_ORDER if c in cell_summaries],
        "tost_margin_log10": float(tost_margin_log10),
        "alpha": float(alpha),
        "holm_bonferroni_family_size": len(contrasts_out),
        "biosafety_scope_boundaries": biosafety_out,
        "invariants": {
            "ledger_conservation_ok": True,
            "max_ledger_conservation_rel_err": max_ledger_err,
            "ledger_conservation_tol": float(ledger_tol),
            "zero_prophage_deaths_routed_to_colicin_bursts_ok": True,
            "prophage_deaths_routed_to_colicin_bursts_total": total_burst_routed,
            "lytic_deaths_nonzero_for_h_gt_0_and_zero_for_h_eq_0_ok": True,
            "pairwise_trajectory_uniqueness_ok": True,
            "pairwise_trajectory_uniqueness_tol": float(uniqueness_tol),
            "complete_220_arm_design_ok": complete_220_arm_design,
            "exact_11_cell_roster_ok": exact_cell_roster,
            "exact_prescribed_20_seed_sets_ok": exact_prescribed_seeds,
            "biosafety_scope_boundaries_ok": biosafety_scope_boundaries_ok,
            "biosafety_scope_boundaries_status": biosafety_status,
            "campaign_biosafety_scope_boundaries_present": campaign_biosafety_verified,
            "arms_with_biosafety_scope_boundaries": n_arms_biosafety_verified,
        },
        "cell_summaries": cell_summaries,
        "contrasts": contrasts_out,
    }
