"""Fail-closed prelaunch validator and statistical evaluators for Cycle 7 Wave F1."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from collections.abc import Sequence
from itertools import pairwise
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import norm, wilcoxon
from scipy.stats import t as student_t

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from adv023_physics_canary.physics_pins import validate_locked_physics_pins
from campaign_numerics import (
    validate_campaign_numerics,
    validate_hdf5_species_conservation,
)
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.forward_ops.layer3_ecology_ops import (
    score_col04_paired_advantage,
    score_tr12_turnover_gradient,
)
from gut_ibm_tools.path_utils import validate_input_path

from wave_f1 import (
    ALLOWED_BIO_DT_S,
    BIOSAFETY_SCOPE_BOUNDARIES,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_ARMS_PER_SUB_WAVE,
    SIGNED_WAVE_F0_BIO_DT_POLICY,
    WAVE_F1_SUB_WAVES,
    WAVE_F1C_SUB_WAVES,
    cpu_hour_ceiling_for_sub_wave,
)
from wave_f1.configs import (
    build_f1a_core_configs,
    build_f1a_groupb_configs,
    build_f1b_configs,
    locked_bio_dt_for_dilution,
)
from wave_f1.manifests import (
    ESTIMATED_HOURS_PER_24H_ARM,
    F1C_MEASURED_ANALOG_HOURS_PER_ARM,
    assert_no_quarantined_constants,
    sanitize_for_json,
)

DEFAULT_MAX_CLIP_RATIO = 1.0e-4
COL05_MIN_KILL_FRACTION = 0.40
COL06_COEXISTENCE_MIN_FRACTION = 0.01


def wilson_ci(successes: int, total: int, *, alpha: float = 0.05) -> dict[str, float]:
    """Compute exact Wilson score interval strictly bounded in ``[0.0, 1.0]``."""
    if total <= 0:
        raise ValueError(f"total must be positive for Wilson CI, got {total}")
    if successes < 0 or successes > total:
        raise ValueError(f"successes ({successes}) must lie in [0, {total}]")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")

    p_hat = successes / float(total)
    z = float(norm.ppf(1.0 - alpha / 2.0))
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p_hat + z2 / (2.0 * total)) / denom
    half = (z / denom) * math.sqrt((p_hat * (1.0 - p_hat) / total) + (z2 / (4.0 * total * total)))
    return {
        "proportion": float(p_hat),
        "ci_low": float(max(0.0, min(p_hat, center - half))),
        "ci_high": float(min(1.0, max(p_hat, center + half))),
        "method": "wilson",
        "alpha": float(alpha),
        "successes": int(successes),
        "n": int(total),
    }


def bootstrap_ci(
    values: Sequence[float] | np.ndarray,
    *,
    stat: str = "median",
    n_boot: int = 2000,
    seed: int = 20270911,
    alpha: float = 0.05,
) -> dict[str, float]:
    """Compute deterministic seeded percentile bootstrap CI."""
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim != 1 or arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError("values must be a non-empty 1D array of finite numbers")
    if stat not in {"median", "mean"}:
        raise ValueError(f"stat must be 'median' or 'mean', got {stat!r}")
    if n_boot < 200:
        raise ValueError(f"n_boot must be >= 200, got {n_boot}")

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_boot, arr.size))
    samples = arr[idx]
    boot_stats = np.median(samples, axis=1) if stat == "median" else np.mean(samples, axis=1)
    point = float(np.median(arr)) if stat == "median" else float(np.mean(arr))
    lo, hi = (
        float(x)
        for x in np.percentile(boot_stats, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    )
    return {
        "estimate": point,
        "ci_low": lo,
        "ci_high": hi,
        "method": f"bootstrap_{stat}",
        "alpha": float(alpha),
        "n": int(arr.size),
    }


def holm_bonferroni_adjust(p_values: Sequence[float]) -> list[float]:
    """Apply step-down Holm-Bonferroni family-wise error correction."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(float(p) for p in p_values), key=lambda pair: pair[1])
    adjusted = [0.0] * m
    running_max = 0.0
    for rank, (orig_idx, p_val) in enumerate(indexed):
        val = min(1.0, max(running_max, p_val * float(m - rank)))
        running_max = val
        adjusted[orig_idx] = val
    return adjusted


def tost_equivalence(
    deltas: Sequence[float] | np.ndarray,
    *,
    delta_low: float = -0.15,
    delta_high: float = 0.15,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Two one-sided t-tests (TOST) for equivalence within ``[delta_low, delta_high]``."""
    arr = np.asarray(deltas, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2 or not np.all(np.isfinite(arr)):
        raise ValueError("TOST requires at least 2 finite paired observations")
    if delta_low >= delta_high:
        raise ValueError("delta_low must be strictly less than delta_high")

    n = int(arr.size)
    df = n - 1
    mean_val = float(np.mean(arr))
    sd_val = float(np.std(arr, ddof=1))
    se_val = sd_val / math.sqrt(n)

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
        p_low = float(1.0 - student_t.cdf(t_low, df=df))
        p_high = float(student_t.cdf(t_high, df=df))
        t_crit90 = float(student_t.ppf(1.0 - alpha, df=df))
        ci90_low = mean_val - t_crit90 * se_val
        ci90_high = mean_val + t_crit90 * se_val
        inside = max(p_low, p_high) < alpha

    return {
        "n": n,
        "mean": mean_val,
        "sd": sd_val,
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


def _paired_two_sided_pvalue(deltas: np.ndarray) -> float:
    nonzero = deltas[np.abs(deltas) > 1.0e-15]
    if nonzero.size == 0:
        return 1.0
    try:
        res = wilcoxon(nonzero, alternative="two-sided", zero_method="wilcox")
        return float(res.pvalue)
    except ValueError:
        return 1.0


def _expected_manifest_bio_dt(
    manifest: dict[str, Any],
    cfg: dict[str, Any],
) -> float:
    """Expected arm bio_dt under the manifest's signed policy or scalar override."""
    policy = manifest.get("bio_dt_policy")
    if policy == SIGNED_WAVE_F0_BIO_DT_POLICY:
        dilution_per_h = float(cfg.get("culture.dilution_rate", 0.0)) * 3600.0
        return locked_bio_dt_for_dilution(dilution_per_h)
    manifest_dt = manifest.get("bio_dt_s")
    if manifest_dt is None:
        raise ValueError(f"Manifest bio_dt_policy={policy!r} without scalar bio_dt_s")
    return float(manifest_dt)


def validate_f1_prelaunch(
    manifest: dict[str, Any],
    *,
    config_root: str | Path | None = None,
    require_config_root: bool = False,
    ecr: Any | None = None,
    skip_aws: bool = False,
    allow_pending_wave_f0_lock: bool = True,
) -> dict[str, Any]:
    """Fail-closed prelaunch gate for a Wave F1 sub-wave manifest.

    Checks fractional ceiling (<= 150 arms), ``biosafety_scope_boundaries``,
    ``bio_dt`` allowlist, quarantine grep, excluded controls, per-arm numeric
    and physics pin compliance (when ``config_root`` is supplied), and
    ``ecr_guard.verify_archival_ecr_image()`` on any non-``--skip-aws`` launch.
    """
    sub_wave = manifest.get("sub_wave")
    if sub_wave not in WAVE_F1_SUB_WAVES + WAVE_F1C_SUB_WAVES:
        raise ValueError(f"Unknown Wave F1 sub_wave: {sub_wave!r}")

    arms = manifest.get("arms")
    if not isinstance(arms, list) or not arms:
        raise ValueError("Manifest must contain a non-empty 'arms' list")

    total_arms = int(manifest.get("total_arms", -1))
    if total_arms != len(arms):
        raise ValueError(f"Manifest total_arms={total_arms} != len(arms)={len(arms)}")
    if total_arms > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} total_arms={total_arms} exceeds ceiling {MAX_ARMS_PER_SUB_WAVE}"
        )

    biosafety = manifest.get("biosafety_scope_boundaries")
    if biosafety != BIOSAFETY_SCOPE_BOUNDARIES:
        raise ValueError(
            f"Manifest missing exact ADV-035 biosafety_scope_boundaries: "
            f"expected {BIOSAFETY_SCOPE_BOUNDARIES!r}, got {biosafety!r}"
        )

    manifest_bio_dt = manifest.get("bio_dt_s")
    if manifest_bio_dt is not None and float(manifest_bio_dt) not in ALLOWED_BIO_DT_S:
        raise ValueError(f"Manifest bio_dt_s={manifest_bio_dt!r} not in {ALLOWED_BIO_DT_S}")
    policy = manifest.get("bio_dt_policy")
    if policy not in {SIGNED_WAVE_F0_BIO_DT_POLICY, "explicit_scalar_override"}:
        raise ValueError(f"Manifest bio_dt_policy={policy!r} is not recognized")
    estimated_cpu = float(manifest.get("compute", {}).get("estimated_cpu_hours", math.inf))
    cpu_ceiling = cpu_hour_ceiling_for_sub_wave(str(sub_wave))
    if not math.isfinite(estimated_cpu) or estimated_cpu > cpu_ceiling:
        raise ValueError(
            f"Sub-wave {sub_wave} estimated_cpu_hours={estimated_cpu} exceeds "
            f"ceiling {cpu_ceiling}"
        )

    pending_lock = bool(manifest.get("pending_wave_f0_lock", True))
    if not allow_pending_wave_f0_lock:
        if pending_lock:
            raise ValueError(
                "Manifest has pending_wave_f0_lock=True; use the signed PR #613 regime lock before launch"
            )
        if policy != SIGNED_WAVE_F0_BIO_DT_POLICY:
            raise ValueError(
                f"Manifest bio_dt_policy={policy!r} is an explicit override, not the signed PR #613 regime lock"
            )

    assert_no_quarantined_constants(
        json.dumps(manifest, sort_keys=True),
        context=f"manifest:{sub_wave}",
    )

    if require_config_root and config_root is None:
        raise ValueError(
            "Prelaunch validation requires config_root to verify arm config checksums and bio_dt"
        )

    measured_cpu_hours = 0.0
    for entry in arms:
        if entry.get("benchmark_id") in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(
                f"Excluded positive control {entry.get('benchmark_id')!r} present in manifest"
            )
        if config_root is not None:
            cfg_path = validate_input_path(Path(config_root) / entry["relative_config_path"])
            cfg_bytes = cfg_path.read_bytes()
            expected_sha = str(entry.get("config_sha256", ""))
            actual_sha = hashlib.sha256(cfg_bytes).hexdigest()
            if not expected_sha or actual_sha != expected_sha:
                raise ValueError(
                    f"{entry['arm_id']}: config checksum mismatch "
                    f"(expected {expected_sha!r}, got {actual_sha!r})"
                )
            cfg_text = cfg_bytes.decode("utf-8")
            assert_no_quarantined_constants(cfg_text, context=entry["arm_id"])
            cfg = json.loads(cfg_text)
            total_time_raw = cfg.get("total_time")
            total_time = float(total_time_raw) if isinstance(total_time_raw, (int, float)) else math.nan
            arm_dt = float(cfg.get("bio_dt", math.nan))
            if arm_dt not in ALLOWED_BIO_DT_S:
                raise ValueError(f"{entry['arm_id']}: bio_dt={cfg.get('bio_dt')!r} not allowed")
            if sub_wave in WAVE_F1C_SUB_WAVES:
                measured_cpu_hours += F1C_MEASURED_ANALOG_HOURS_PER_ARM[str(entry["benchmark_id"])]
            else:
                measured_cpu_hours += (
                    (60.0 / arm_dt)
                    * (total_time / 86400.0)
                    * ESTIMATED_HOURS_PER_24H_ARM
                )
            expected_dt = _expected_manifest_bio_dt(manifest, cfg)
            if not math.isclose(arm_dt, expected_dt, rel_tol=0.0, abs_tol=1.0e-12):
                raise ValueError(
                    f"{entry['arm_id']}: arm bio_dt={arm_dt} != expected policy bio_dt={expected_dt}"
                )
            validate_locked_physics_pins(cfg, physical_regime="vitro")
            validate_campaign_numerics(cfg, f"Wave F1 prelaunch {entry['arm_id']}")

    if config_root is not None:
        measured_cpu_hours = round(measured_cpu_hours, 3)
        if not math.isfinite(measured_cpu_hours) or measured_cpu_hours > cpu_ceiling:
            raise ValueError(
                f"Sub-wave {sub_wave} recomputed estimated_cpu_hours={measured_cpu_hours} exceeds "
                f"ceiling {cpu_ceiling}"
            )
        if not math.isclose(measured_cpu_hours, estimated_cpu, rel_tol=0.0, abs_tol=0.001):
            raise ValueError(
                f"Sub-wave {sub_wave} recorded estimated_cpu_hours={estimated_cpu} does not match "
                f"recomputed value {measured_cpu_hours}"
            )
        estimated_cpu = measured_cpu_hours

    ecr_section = manifest.get("ecr_image") or {}
    image = ecr_section.get("image")
    if not skip_aws:
        if not image:
            raise ValueError("Prelaunch validation requires canonical ECR image@sha256 URI")
        if ecr is None:
            raise ValueError("Live ECR client required for verify_archival_ecr_image when skip_aws=False")
        ecr_result = verify_archival_ecr_image(ecr, str(image))
    elif image:
        repo, digest = parse_canonical_ecr_image(str(image))
        ecr_result = {"image": str(image), "repository": repo, "digest": digest, "skipped_live_ecr": True}
    else:
        ecr_result = {"image": None, "skipped_live_ecr": True}

    return {
        "passed": True,
        "sub_wave": sub_wave,
        "total_arms": total_arms,
        "bio_dt_s": manifest_bio_dt,
        "bio_dt_policy": policy,
        "estimated_cpu_hours": estimated_cpu,
        "pending_wave_f0_lock": pending_lock,
        "biosafety_scope_boundaries": dict(biosafety),
        "ecr_verification": ecr_result,
    }


def inspect_arm_hdf5(
    h5_path: str | Path,
    *,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
) -> dict[str, Any]:
    path = validate_input_path(h5_path)
    failures: list[str] = []
    try:
        validate_hdf5_species_conservation(path, max_clip_ratio=max_clip_ratio)
        conservation_ok = True
    except ValueError as exc:
        conservation_ok = False
        failures.append(str(exc))

    with h5py.File(path, "r") as handle:
        term = -1
        if (
            "run_provenance" in handle
            and "termination_reason_code" in handle["run_provenance"]
        ):
            term = int(np.array(handle["run_provenance"]["termination_reason_code"]).item())
        if term != 0:
            failures.append(f"termination_reason_code={term} != 0")

        if "summary" not in handle:
            failures.append("missing /summary group")
            return {
                "path": str(path),
                "conservation_ok": conservation_ok,
                "termination_reason_code": term,
                "initial_n_by_type": [],
                "final_n_by_type": [],
                "final_n_total": 0,
                "failures": failures,
            }

        summary = handle["summary"]
        steps = sorted(
            [k for k in summary if k.startswith("step_")],
            key=lambda name: int(name.removeprefix("step_")),
        )
        step_numbers = [int(name.removeprefix("step_")) for name in steps]
        first_step = step_numbers[0] if step_numbers else None
        final_step = step_numbers[-1] if step_numbers else None
        missing_rows = 0
        nonuniform_stride = False
        if not step_numbers:
            failures.append("missing /summary step rows")
        else:
            strides = [right - left for left, right in pairwise(step_numbers)]
            nonuniform_stride = len(set(strides)) > 1
            if first_step != 0:
                failures.append(f"summary_first_step={first_step} != 0")
            if any(stride <= 0 for stride in strides) or nonuniform_stride:
                failures.append("summary step rows are not a single increasing uniform stride")
            termination_step = -1
            if (
                "run_provenance" in handle
                and "termination_step" in handle["run_provenance"]
            ):
                termination_step = int(np.array(handle["run_provenance"]["termination_step"]).item())
                if final_step != termination_step:
                    failures.append(f"summary_final_step={final_step} != termination_step={termination_step}")

        if steps:
            first = summary[steps[0]]
            last = summary[steps[-1]]
            init_types = [int(x) for x in first["n_by_type"][()]] if "n_by_type" in first else []
            final_types = [int(x) for x in last["n_by_type"][()]] if "n_by_type" in last else []
            final_total = int(np.array(last["n_total"]).item()) if "n_total" in last else sum(final_types)
        else:
            init_types = []
            final_types = []
            final_total = 0

    return {
        "path": str(path),
        "conservation_ok": conservation_ok,
        "termination_reason_code": term,
        "summary_first_step": first_step,
        "summary_final_step": final_step,
        "summary_missing_rows": missing_rows,
        "initial_n_by_type": init_types,
        "final_n_by_type": final_types,
        "final_n_total": final_total,
        "failures": failures,
    }


def _strain_count(n_by_type: list[int], type_id: int) -> float:
    return float(n_by_type[type_id]) if len(n_by_type) > type_id else 0.0


def _check_wave_completeness(
    inspected: list[dict[str, Any]],
    expected_arm_ids: Sequence[str],
    wave_label: str,
) -> tuple[dict[str, Any], list[str]]:
    """Fail-closed check for missing, duplicate, or unexpected wave arm IDs."""
    expected_list = [str(aid) for aid in expected_arm_ids]
    expected_set = set(expected_list)
    seen_counts: dict[str, int] = {}
    for row in inspected:
        aid = str(row.get("arm_id", ""))
        seen_counts[aid] = seen_counts.get(aid, 0) + 1

    duplicates = sorted(aid for aid, cnt in seen_counts.items() if cnt > 1)
    seen_set = set(seen_counts)
    missing = sorted(expected_set - seen_set)
    unexpected = sorted(seen_set - expected_set)

    failures: list[str] = []
    if duplicates:
        failures.append(f"{wave_label}: duplicate arm_id(s): {duplicates[:5]}")
    if missing:
        failures.append(
            f"{wave_label}: incomplete wave — missing {len(missing)} expected arm(s): {missing[:5]}"
        )
    if unexpected:
        failures.append(
            f"{wave_label}: unexpected arm_id(s) not in expected wave: {unexpected[:5]}"
        )

    completeness = {
        "expected_arm_count": len(expected_set),
        "evaluated_unique_arm_count": len(seen_set & expected_set),
        "missing_arm_count": len(missing),
        "duplicate_arm_ids": duplicates,
        "unexpected_arm_ids": unexpected,
        "wave_complete": len(failures) == 0,
    }
    return completeness, failures


def evaluate_f1a(
    arm_records: Sequence[dict[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20270921,
) -> dict[str, Any]:
    """Fail-closed evaluator for Wave F1a (COL-01 B12, hetero60, TR-12, Group B)."""
    failures: list[str] = []
    inspected: list[dict[str, Any]] = []

    for rec in arm_records:
        if rec.get("benchmark_id") in EXCLUDED_POSITIVE_CONTROLS:
            failures.append(f"excluded control {rec.get('benchmark_id')!r} cannot be evaluated")
            continue
        info = inspect_arm_hdf5(rec["h5_path"], max_clip_ratio=max_clip_ratio)
        row = {**rec, **info}
        inspected.append(row)
        if info["failures"]:
            failures.append(f"{rec.get('arm_id', info['path'])}: {'; '.join(info['failures'])}")

    # 1. COL-01 paired invader abundance contrast across B12 levels
    col01_rows = [r for r in inspected if r.get("benchmark_id") == "COL-01"]
    col01_by_b12: dict[str, dict[str, dict[int, float]]] = {}
    for r in col01_rows:
        b12_lbl = str(r.get("b12_label", "unknown"))
        trt = str(r.get("treatment"))
        seed = int(r["seed"])
        inv_count = max(1.0, _strain_count(r["final_n_by_type"], 2))
        col01_by_b12.setdefault(b12_lbl, {}).setdefault(trt, {})[seed] = inv_count

    col01_summary: dict[str, Any] = {}
    b12_order = sorted(col01_by_b12.keys())
    raw_pvals: list[float] = []
    for lbl in b12_order:
        prod_map = col01_by_b12[lbl].get("cole2_producer", {})
        null_map = col01_by_b12[lbl].get("kill_null", {})
        shared_seeds = sorted(set(prod_map) & set(null_map))
        if shared_seeds:
            deltas = np.array(
                [math.log10(prod_map[s] / null_map[s]) for s in shared_seeds],
                dtype=np.float64,
            )
            pval = _paired_two_sided_pvalue(deltas)
            raw_pvals.append(pval)
            col01_summary[lbl] = {
                "statistical_tier": "tier1",
                "n_pairs": len(shared_seeds),
                "bootstrap_log10_ci95": bootstrap_ci(
                    deltas, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed
                ),
                "positive_advantage_wilson_ci95": wilson_ci(
                    int(np.sum(deltas > 0.0)), len(shared_seeds)
                ),
                "raw_p_value": pval,
            }
    holm_pvals = holm_bonferroni_adjust(raw_pvals)
    for lbl, adj_p in zip([k for k in b12_order if k in col01_summary], holm_pvals, strict=True):
        col01_summary[lbl]["holm_p_value"] = adj_p

    # 2. TR-12 turnover gradient via layer3_ecology_ops.score_tr12_turnover_gradient
    tr12_coupled = [
        r
        for r in inspected
        if r.get("benchmark_id") == "TR-12"
        and r.get("treatment") == "cole2_producer"
        and bool(r.get("washout_coupled", True))
    ]
    tr12_by_d: dict[float, list[float]] = {}
    for r in tr12_coupled:
        d_val = float(r["dilution_per_h"])
        n_prod = _strain_count(r["final_n_by_type"], 1)
        n_sens = _strain_count(r["final_n_by_type"], 2)
        tot = n_prod + n_sens
        if tot > 0.0:
            tr12_by_d.setdefault(d_val, []).append(n_prod / tot)

    tr12_result: dict[str, Any] | None = None
    if len(tr12_by_d) >= 3:
        sorted_d = sorted(tr12_by_d.keys())
        transit_h = [1.0 / d for d in sorted_d]
        mean_freqs = [float(np.mean(tr12_by_d[d])) for d in sorted_d]
        tr12_result = score_tr12_turnover_gradient(transit_h, mean_freqs)
        tr12_result["per_dilution_mean_producer_freq"] = {
            f"{d}": float(np.mean(tr12_by_d[d])) for d in sorted_d
        }

    # 3. Group B low-Fe sensitivity summary
    groupb_rows = [
        r
        for r in inspected
        if str(r.get("benchmark_id", "")).startswith("GROUPB-")
    ]
    groupb_summary: dict[str, Any] = {}
    for r in groupb_rows:
        key = f"{r['benchmark_id']}:{r.get('sensitivity_bound', 'default')}:{r['treatment']}"
        n_prod = _strain_count(r["final_n_by_type"], 1)
        n_sens = _strain_count(r["final_n_by_type"], 2)
        frac = n_prod / (n_prod + n_sens) if (n_prod + n_sens) > 0.0 else math.nan
        groupb_summary.setdefault(key, []).append(frac)

    groupb_stats = {
        k: {
            "statistical_tier": "tier1",
            "n": len(vals),
            "producer_fraction_ci95": bootstrap_ci(
                vals, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed
            ),
        }
        for k, vals in groupb_summary.items()
        if vals and all(math.isfinite(v) for v in vals)
    }

    if expected_arm_ids is None:
        expected_ids = [
            a.arm_id for a in (*build_f1a_core_configs(), *build_f1a_groupb_configs())
        ]
    else:
        expected_ids = list(expected_arm_ids)
    completeness, comp_failures = _check_wave_completeness(inspected, expected_ids, "F1a")
    failures.extend(comp_failures)

    return sanitize_for_json(
        {
            "sub_wave": "F1a",
            "passed": len(failures) == 0 and completeness["wave_complete"] and len(inspected) > 0,
            "n_arms_evaluated": len(inspected),
            "completeness": completeness,
            "all_arms_conservation_ok": all(r["conservation_ok"] for r in inspected) and bool(inspected),
            "all_arms_horizon_reached": (
                all(r["termination_reason_code"] == 0 for r in inspected) and bool(inspected)
            ),
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "col01_b12_titration": col01_summary,
            "tr12_turnover_gradient": tr12_result,
            "groupb_low_fe_sensitivity": groupb_stats,
            "failures": failures,
        }
    )


def evaluate_f1b(
    arm_records: Sequence[dict[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20270931,
    col04_tost_bounds: tuple[float, float] = (-0.15, 0.15),
) -> dict[str, Any]:
    """Fail-closed evaluator for Wave F1b (COL-04 Tier-2/Tier-1, COL-05, COL-06)."""
    failures: list[str] = []
    inspected: list[dict[str, Any]] = []

    for rec in arm_records:
        info = inspect_arm_hdf5(rec["h5_path"], max_clip_ratio=max_clip_ratio)
        row = {**rec, **info}
        inspected.append(row)
        if info["failures"]:
            failures.append(f"{rec.get('arm_id', info['path'])}: {'; '.join(info['failures'])}")

    # 1. COL-04 closed-batch paired producer vs kill_null
    col04_rows = [r for r in inspected if r.get("benchmark_id") == "COL-04"]
    col04_grouped: dict[str, dict[str, dict[int, float]]] = {}
    col04_tiers: dict[str, str] = {}
    for r in col04_rows:
        lbl = str(r.get("founder_label", "unknown"))
        trt = str(r.get("treatment"))
        seed = int(r["seed"])
        col04_tiers[lbl] = str(r.get("statistical_tier", r.get("tier", "tier1")))
        prod_count = max(1.0, _strain_count(r["final_n_by_type"], 1))
        col04_grouped.setdefault(lbl, {}).setdefault(trt, {})[seed] = prod_count

    col04_summary: dict[str, Any] = {}
    founder_keys = sorted(col04_grouped.keys())
    raw_pvals: list[float] = []
    p_keys: list[str] = []
    for lbl in founder_keys:
        prod_map = col04_grouped[lbl].get("cole2_producer", {})
        null_map = col04_grouped[lbl].get("kill_null", {})
        shared_seeds = sorted(set(prod_map) & set(null_map))
        if not shared_seeds:
            continue
        prod_arr = np.array([prod_map[s] for s in shared_seeds], dtype=np.float64)
        null_arr = np.array([null_map[s] for s in shared_seeds], dtype=np.float64)
        scored = score_col04_paired_advantage(prod_arr, null_arr)
        deltas = np.asarray(scored["paired_log10_decades"], dtype=np.float64)
        pval = _paired_two_sided_pvalue(deltas)
        raw_pvals.append(pval)
        p_keys.append(lbl)

        tier = "tier2" if lbl in {"0p5pct", "1p0pct"} else col04_tiers.get(lbl, "tier1")
        entry: dict[str, Any] = {
            "statistical_tier": tier,
            "n_pairs": len(shared_seeds),
            "median_log10_decades": scored["median_log10_decades"],
            "mean_log10_decades": scored["mean_log10_decades"],
            "discrepancy_log10_decades": scored["discrepancy_log10_decades"],
            "bootstrap_log10_ci95": bootstrap_ci(
                deltas, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed
            ),
            "positive_advantage_wilson_ci95": wilson_ci(
                int(np.sum(deltas > 0.0)), len(shared_seeds)
            ),
            "raw_p_value": pval,
        }
        if lbl == "0p5pct" and len(shared_seeds) >= 2:
            entry["tost_equivalence"] = tost_equivalence(
                deltas,
                delta_low=col04_tost_bounds[0],
                delta_high=col04_tost_bounds[1],
            )
        col04_summary[lbl] = entry

    for lbl, adj_p in zip(p_keys, holm_bonferroni_adjust(raw_pvals), strict=True):
        col04_summary[lbl]["holm_p_value"] = adj_p

    # 2. COL-05 30-min exogenous ColE2 filtrate kill
    col05_rows = [r for r in inspected if r.get("benchmark_id") == "COL-05"]
    col05_summary: dict[str, Any] | None = None
    if col05_rows:
        kill_fracs: list[float] = []
        for r in col05_rows:
            n0 = _strain_count(r["initial_n_by_type"], 1)
            n_end = _strain_count(r["final_n_by_type"], 1)
            if n0 > 0.0:
                kill_fracs.append(max(0.0, min(1.0, (n0 - n_end) / n0)))
        if kill_fracs:
            col05_summary = {
                "statistical_tier": "tier1",
                "n": len(kill_fracs),
                "kill_fraction_ci95": bootstrap_ci(
                    kill_fracs, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed
                ),
                "exceeds_40pct_kill_wilson_ci95": wilson_ci(
                    sum(1 for k in kill_fracs if k >= COL05_MIN_KILL_FRACTION),
                    len(kill_fracs),
                ),
            }

    # 3. COL-06 2D lattice C-S-R coexistence (static_2d vs mixed_control)
    col06_rows = [r for r in inspected if r.get("benchmark_id") == "COL-06"]
    col06_summary: dict[str, Any] = {}
    for regime in ("static_2d", "mixed_control"):
        subset = [r for r in col06_rows if r.get("treatment") == regime]
        if not subset:
            continue
        coexist_hits = 0
        for r in subset:
            c = _strain_count(r["final_n_by_type"], 1)
            s = _strain_count(r["final_n_by_type"], 2)
            res = _strain_count(r["final_n_by_type"], 3)
            tot = c + s + res
            if tot > 0.0 and min(c, s, res) / tot >= COL06_COEXISTENCE_MIN_FRACTION:
                coexist_hits += 1
        col06_summary[regime] = {
            "statistical_tier": "tier1",
            "n": len(subset),
            "coexistence_wilson_ci95": wilson_ci(coexist_hits, len(subset)),
        }

    if expected_arm_ids is None:
        expected_ids = [a.arm_id for a in build_f1b_configs()]
    else:
        expected_ids = list(expected_arm_ids)
    completeness, comp_failures = _check_wave_completeness(inspected, expected_ids, "F1b")
    failures.extend(comp_failures)

    return sanitize_for_json(
        {
            "sub_wave": "F1b",
            "passed": len(failures) == 0 and completeness["wave_complete"] and len(inspected) > 0,
            "n_arms_evaluated": len(inspected),
            "completeness": completeness,
            "all_arms_conservation_ok": all(r["conservation_ok"] for r in inspected) and bool(inspected),
            "all_arms_horizon_reached": (
                all(r["termination_reason_code"] == 0 for r in inspected) and bool(inspected)
            ),
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "col04_closed_batch": col04_summary,
            "col05_exogenous_filtrate": col05_summary,
            "col06_2d_lattice": col06_summary,
            "failures": failures,
        }
    )
