"""Fail-closed post-Wave-F1 T_unit_patch bootstrap calibration module.

Consumes Track D F1a HDF5 readouts across >= 6 calibration arms spanning B12
titration and hetero60 spatial heterogeneity, fits ``T_unit_patch_mol_m3`` and
``spatial_hetero_overlap`` via deterministic seeded bootstrap (``B >= 2000``),
evaluates ``btub_log_rmse``, and emits a provenance-complete versioned JSON
calibration artifact.

Promotion gate (all required; otherwise fail-closed ``REJECTED_GATE_FAILED``):
- ``n_calibration_arms >= 6``
- ``100%`` of arms pass ``validate_hdf5_species_conservation()`` (``clip/flux <= 1e-4``, 0 negative O2)
- ``100%`` of arms have ``termination_reason_code == 0`` (``horizon_reached``)
- ``ci95_ratio = ci95_high / ci95_low <= 1.5``
- ``btub_log_rmse <= 0.15``
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import validate_hdf5_species_conservation
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

from wave_f1.manifests import dumps_strict_json, sanitize_for_json

REFIT_SCHEMA_VERSION = "wave_f1_t_unit_patch_refit.v1"
STATUS_CALIBRATED = "CALIBRATED_POST_WAVE_F1"
STATUS_REJECTED = "REJECTED_GATE_FAILED"

MIN_CALIBRATION_ARMS = 6
MIN_BOOTSTRAP_RESAMPLES = 2000
MAX_CI95_RATIO = 1.5
MAX_BTUB_LOG_RMSE = 0.15
DEFAULT_MAX_CLIP_RATIO = 1.0e-4

# Verified BtuB / ColE2 biophysical constants (data/patch_table_v2_schema_v2.json).
K_KILL_MAX_PER_S = 1.0e-3  # 3.6 h^-1
KD_COLE2_BTUB_MOL_M3 = 5.0e-7  # 0.5 nM
KD_B12_BTUB_MOL_M3 = 1.0e-6  # 1.0 nM

LOG10_T_MIN = -12.0
LOG10_T_MAX = -1.0


@dataclass(frozen=True)
class CalibrationArmSpec:
    """Input descriptor for one Wave F1a calibration arm HDF5 output."""

    arm_id: str
    h5_path: Path
    b12_conc_mol_m3: float
    producer_type_id: int
    sensitive_type_id: int
    t_start_s: float
    calibration_role: str = "btub_b12_titration"
    t_end_s: float | None = None


def predict_well_mixed_kill_rate_per_h(
    t_unit_patch_mol_m3: np.ndarray | float,
    b12_conc_mol_m3: np.ndarray | float,
    producer_fraction: np.ndarray | float = 0.5,
    *,
    k_kill_max_per_s: float = K_KILL_MAX_PER_S,
    kd_cole2_mol_m3: float = KD_COLE2_BTUB_MOL_M3,
    kd_b12_mol_m3: float = KD_B12_BTUB_MOL_M3,
) -> np.ndarray:
    """Predict hourly BtuB-mediated ColE2 kill rate from ``T_unit_patch`` and ``[B12]``."""
    t_val = np.asarray(t_unit_patch_mol_m3, dtype=np.float64)
    b12 = np.asarray(b12_conc_mol_m3, dtype=np.float64)
    f_prod = np.asarray(producer_fraction, dtype=np.float64)
    t_eff = f_prod * t_val
    ratio_col = t_eff / kd_cole2_mol_m3
    ratio_b12 = b12 / kd_b12_mol_m3
    theta = ratio_col / (1.0 + ratio_col + ratio_b12)
    return 3600.0 * k_kill_max_per_s * theta


def _sorted_step_names(group: h5py.Group) -> list[str]:
    names = [k for k in group if k.startswith("step_")]
    return sorted(names, key=lambda n: int(n.removeprefix("step_")))


def _read_scalar(group: h5py.Group, key: str, default: float = math.nan) -> float:
    if key not in group:
        return default
    return float(np.array(group[key]).item())


def _portable_h5_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def _file_sha256(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def extract_calibration_arm_observation(
    arm: CalibrationArmSpec,
    *,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
) -> dict[str, Any]:
    """Extract conservation status, termination code, kill rate, and producer fraction."""
    path = validate_input_path(arm.h5_path)
    sha256 = _file_sha256(path)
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
            return _empty_arm_observation(arm, path, sha256, conservation_ok, term, failures)

        summary = handle["summary"]
        step_names = _sorted_step_names(summary)
        rows: list[dict[str, Any]] = []
        for name in step_names:
            grp = summary[name]
            t_s = _read_scalar(grp, "time")
            n_by_type = [int(x) for x in grp["n_by_type"][()]] if "n_by_type" in grp else []
            events = grp.get("events")
            cum_kills = (
                _read_scalar(events, "cumulative_mortality_colicin", 0.0)
                if events is not None
                else 0.0
            )
            rows.append({"time_s": t_s, "n_by_type": n_by_type, "cum_kills": cum_kills})

    t_start = float(arm.t_start_s)
    t_end = arm.t_end_s if arm.t_end_s is not None else (rows[-1]["time_s"] if rows else 0.0)
    window = [r for r in rows if t_start <= r["time_s"] <= t_end]
    if len(window) < 2:
        failures.append(f"fewer than 2 summary points in window [{t_start}, {t_end}]")
        return _empty_arm_observation(arm, path, sha256, conservation_ok, term, failures)

    prod_counts = [
        float(r["n_by_type"][arm.producer_type_id])
        if len(r["n_by_type"]) > arm.producer_type_id
        else 0.0
        for r in window
    ]
    sens_counts = [
        float(r["n_by_type"][arm.sensitive_type_id])
        if len(r["n_by_type"]) > arm.sensitive_type_id
        else 0.0
        for r in window
    ]
    mean_prod = float(np.mean(prod_counts))
    mean_sens = float(np.mean(sens_counts))
    total_ps = mean_prod + mean_sens
    f_prod = mean_prod / total_ps if total_ps > 0.0 else math.nan

    dt_h = (window[-1]["time_s"] - window[0]["time_s"]) / 3600.0
    delta_kills = window[-1]["cum_kills"] - window[0]["cum_kills"]
    if dt_h <= 0.0 or mean_sens <= 0.0 or delta_kills <= 0.0 or not math.isfinite(f_prod) or f_prod <= 0.0:
        failures.append(
            f"invalid kill-rate window: dt_h={dt_h:.4g}, mean_sens={mean_sens:.4g}, "
            f"delta_kills={delta_kills:.4g}, f_prod={f_prod:.4g}"
        )
        k_obs = math.nan
    else:
        k_obs = float(delta_kills / (dt_h * mean_sens))

    return {
        "arm_id": arm.arm_id,
        "calibration_role": arm.calibration_role,
        "h5_path": _portable_h5_path(path),
        "sha256": sha256,
        "b12_conc_mol_m3": float(arm.b12_conc_mol_m3),
        "conservation_ok": conservation_ok,
        "termination_reason_code": term,
        "producer_fraction": f_prod,
        "mean_sensitive_cells": mean_sens,
        "k_obs_per_h": k_obs,
        "failures": failures,
    }


def _empty_arm_observation(
    arm: CalibrationArmSpec,
    path: Path,
    sha256: str,
    conservation_ok: bool,
    term: int,
    failures: list[str],
) -> dict[str, Any]:
    return {
        "arm_id": arm.arm_id,
        "calibration_role": arm.calibration_role,
        "h5_path": _portable_h5_path(path),
        "sha256": sha256,
        "b12_conc_mol_m3": float(arm.b12_conc_mol_m3),
        "conservation_ok": conservation_ok,
        "termination_reason_code": term,
        "producer_fraction": math.nan,
        "mean_sensitive_cells": math.nan,
        "k_obs_per_h": math.nan,
        "failures": failures,
    }


def _fit_log10_t_unit_batch(
    b12_mat: np.ndarray,
    f_prod_mat: np.ndarray,
    log10_k_obs_mat: np.ndarray,
) -> np.ndarray:
    """Vectorized coarse-to-fine log10(T_unit_patch) minimizer across B resamples.

    Input shapes: ``(B, N)``. Returns ``(B,)`` optimal ``log10(T_unit_patch)``
    achieving <= 1e-6 log10 precision without per-resample Python loops.
    """
    n_batch = b12_mat.shape[0]
    lo = np.full(n_batch, LOG10_T_MIN, dtype=np.float64)
    hi = np.full(n_batch, LOG10_T_MAX, dtype=np.float64)

    for n_grid in (401, 81, 81, 41):
        # grid shape: (B, n_grid)
        u = np.linspace(0.0, 1.0, n_grid, dtype=np.float64)[None, :]
        log10_grid = lo[:, None] + (hi - lo)[:, None] * u
        t_grid = np.power(10.0, log10_grid)[:, :, None]  # (B, n_grid, 1)

        k_pred = predict_well_mixed_kill_rate_per_h(
            t_grid,
            b12_mat[:, None, :],
            f_prod_mat[:, None, :],
        )
        resid = np.log10(np.maximum(k_pred, 1.0e-30)) - log10_k_obs_mat[:, None, :]
        mse = np.mean(resid * resid, axis=2)  # (B, n_grid)
        best_idx = np.argmin(mse, axis=1)

        step = (hi - lo) / float(n_grid - 1)
        best_val = log10_grid[np.arange(n_batch), best_idx]
        lo = np.maximum(LOG10_T_MIN, best_val - 1.5 * step)
        hi = np.minimum(LOG10_T_MAX, best_val + 1.5 * step)

    return 0.5 * (lo + hi)


def _compute_log_rmse(
    t_unit_mol_m3: float,
    b12_vals: np.ndarray,
    f_prod_vals: np.ndarray,
    k_obs_vals: np.ndarray,
) -> float:
    k_pred = predict_well_mixed_kill_rate_per_h(t_unit_mol_m3, b12_vals, f_prod_vals)
    diff = np.log10(np.maximum(k_obs_vals, 1.0e-30)) - np.log10(np.maximum(k_pred, 1.0e-30))
    return float(np.sqrt(np.mean(diff * diff)))


def fit_t_unit_patch_from_arms(
    arms: Sequence[CalibrationArmSpec],
    *,
    n_bootstrap: int = MIN_BOOTSTRAP_RESAMPLES,
    bootstrap_seed: int = 20270901,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    upstream_git_sha: str | None = None,
    ecr_archival_image: str | None = None,
    ecr_archival_tags: Sequence[str] | None = None,
    input_manifest_sha256: str | None = None,
    output_json_path: str | Path | None = None,
) -> dict[str, Any]:
    """Fit ``T_unit_patch`` and ``spatial_hetero_overlap`` with fail-closed gates."""
    if n_bootstrap < MIN_BOOTSTRAP_RESAMPLES:
        raise ValueError(
            f"n_bootstrap must be >= {MIN_BOOTSTRAP_RESAMPLES}, got {n_bootstrap}"
        )

    observations = [
        extract_calibration_arm_observation(arm, max_clip_ratio=max_clip_ratio)
        for arm in arms
    ]
    gate_failures: list[str] = []

    n_total = len(observations)
    conservation_failures = [o["arm_id"] for o in observations if not o["conservation_ok"]]
    if conservation_failures:
        gate_failures.append(
            f"conservation gate failed on {len(conservation_failures)} arm(s): "
            + ", ".join(conservation_failures[:5])
        )

    term_failures = [
        o["arm_id"] for o in observations if o["termination_reason_code"] != 0
    ]
    if term_failures:
        gate_failures.append(
            f"non-zero termination_reason_code on {len(term_failures)} arm(s): "
            + ", ".join(term_failures[:5])
        )

    unusable_arms = [o["arm_id"] for o in observations if o["failures"]]
    if unusable_arms:
        gate_failures.append(
            f"unusable calibration observations on {len(unusable_arms)} arm(s): "
            + ", ".join(unusable_arms[:5])
        )

    btub_arms = [
        o
        for o in observations
        if o["calibration_role"] != "spatial_hetero_overlap"
        and not o["failures"]
        and math.isfinite(o["k_obs_per_h"])
        and o["k_obs_per_h"] > 0.0
        and math.isfinite(o["producer_fraction"])
        and o["producer_fraction"] > 0.0
    ]
    hetero_arms = [
        o
        for o in observations
        if o["calibration_role"] == "spatial_hetero_overlap"
        and not o["failures"]
        and math.isfinite(o["k_obs_per_h"])
        and o["k_obs_per_h"] > 0.0
        and math.isfinite(o["producer_fraction"])
        and o["producer_fraction"] > 0.0
    ]
    n_usable = len(btub_arms) + len(hetero_arms)
    if n_usable < MIN_CALIBRATION_ARMS:
        gate_failures.append(
            f"insufficient usable calibration arms: {n_usable} < {MIN_CALIBRATION_ARMS} "
            f"(supplied {n_total})"
        )

    if len(btub_arms) < 2:
        gate_failures.append(
            f"fewer than 2 valid BtuB titration arms for T_unit_patch fit (got {len(btub_arms)})"
        )
        t_point: float | None = None
        t_median: float | None = None
        ci95_low: float | None = None
        ci95_high: float | None = None
        ci95_ratio: float | None = None
        btub_log_rmse: float | None = None
        spatial_overlap = None
    else:
        b12_arr = np.array([o["b12_conc_mol_m3"] for o in btub_arms], dtype=np.float64)
        f_prod_arr = np.array([o["producer_fraction"] for o in btub_arms], dtype=np.float64)
        k_obs_arr = np.array([o["k_obs_per_h"] for o in btub_arms], dtype=np.float64)
        log10_k_arr = np.log10(k_obs_arr)

        point_log10 = float(
            _fit_log10_t_unit_batch(
                b12_arr[None, :],
                f_prod_arr[None, :],
                log10_k_arr[None, :],
            )[0]
        )
        t_point = float(10.0**point_log10)

        rng = np.random.default_rng(bootstrap_seed)
        indices = rng.integers(0, len(btub_arms), size=(n_bootstrap, len(btub_arms)))
        boot_log10 = _fit_log10_t_unit_batch(
            b12_arr[indices],
            f_prod_arr[indices],
            log10_k_arr[indices],
        )
        boot_t = np.power(10.0, boot_log10)
        ci95_low, t_median, ci95_high = (
            float(x) for x in np.percentile(boot_t, [2.5, 50.0, 97.5])
        )
        ci95_ratio = float(ci95_high / ci95_low) if ci95_low > 0.0 else math.inf
        btub_log_rmse = _compute_log_rmse(t_median, b12_arr, f_prod_arr, k_obs_arr)

        if not math.isfinite(ci95_ratio) or ci95_ratio > MAX_CI95_RATIO:
            gate_failures.append(
                f"bootstrap 95% CI ratio {ci95_ratio:.4f} exceeds {MAX_CI95_RATIO}"
            )
        if not math.isfinite(btub_log_rmse) or btub_log_rmse > MAX_BTUB_LOG_RMSE:
            gate_failures.append(
                f"btub_log_rmse {btub_log_rmse:.4f} exceeds {MAX_BTUB_LOG_RMSE}"
            )

        if hetero_arms:
            h_b12 = np.array([o["b12_conc_mol_m3"] for o in hetero_arms], dtype=np.float64)
            h_fprod = np.array([o["producer_fraction"] for o in hetero_arms], dtype=np.float64)
            h_kobs = np.array([o["k_obs_per_h"] for o in hetero_arms], dtype=np.float64)
            h_kpred = predict_well_mixed_kill_rate_per_h(t_median, h_b12, h_fprod)
            ratios = h_kobs / np.maximum(h_kpred, 1.0e-30)
            h_idx = rng.integers(0, len(ratios), size=(n_bootstrap, len(ratios)))
            h_boot = np.median(ratios[h_idx], axis=1)
            h_lo, h_med, h_hi = (
                float(x) for x in np.percentile(h_boot, [2.5, 50.0, 97.5])
            )
            spatial_overlap = {
                "n_hetero60_arms": len(hetero_arms),
                "median": h_med,
                "ci95_low": h_lo,
                "ci95_high": h_hi,
            }
        else:
            spatial_overlap = None

    gate_passed = len(gate_failures) == 0
    status = STATUS_CALIBRATED if gate_passed else STATUS_REJECTED

    artifact: dict[str, Any] = {
        "schema_version": REFIT_SCHEMA_VERSION,
        "t_unit_recalibration_status": status,
        "gate_passed": gate_passed,
        "gate_thresholds": {
            "min_calibration_arms": MIN_CALIBRATION_ARMS,
            "min_bootstrap_resamples": MIN_BOOTSTRAP_RESAMPLES,
            "max_ci95_ratio": MAX_CI95_RATIO,
            "max_btub_log_rmse": MAX_BTUB_LOG_RMSE,
            "max_clip_ratio": max_clip_ratio,
        },
        "n_arms_total": n_total,
        "n_usable_calibration_arms": n_usable,
        "n_btub_fit_arms": len(btub_arms),
        "n_hetero60_arms": len(hetero_arms),
        "all_arms_conservation_ok": len(conservation_failures) == 0 and n_total > 0,
        "all_arms_horizon_reached": len(term_failures) == 0 and n_total > 0,
        "t_unit_patch_mol_m3": {
            "point_estimate": t_point,
            "median": t_median,
            "ci95_low": ci95_low,
            "ci95_high": ci95_high,
            "ci95_ratio": ci95_ratio,
        },
        "btub_log_rmse": btub_log_rmse,
        "spatial_hetero_overlap": spatial_overlap,
        "bootstrap": {
            "n_resamples": int(n_bootstrap),
            "seed": int(bootstrap_seed),
        },
        "provenance": {
            "upstream_git_sha": upstream_git_sha,
            "ecr_archival_image": ecr_archival_image,
            "ecr_archival_tags": list(ecr_archival_tags) if ecr_archival_tags else [],
            "input_manifest_sha256": input_manifest_sha256,
            "arm_input_sha256s": {o["arm_id"]: o["sha256"] for o in observations},
        },
        "arms": observations,
        "gate_failures": gate_failures,
    }

    sanitized = sanitize_for_json(artifact)
    if output_json_path is not None:
        write_text_file(
            output_json_path,
            dumps_strict_json(sanitized),
            allow_external=True,
        )
    return sanitized


def load_calibration_arms_from_index(index_path: str | Path) -> tuple[list[CalibrationArmSpec], str]:
    """Load calibration arm specs from a JSON index and return ``(specs, index_sha256)``."""
    resolved = validate_input_path(index_path)
    raw_text = resolved.read_text(encoding="utf-8")
    index_sha = hashlib.sha256(raw_text.encode("utf-8")).hexdigest()
    payload = json.loads(raw_text)
    entries = payload.get("arms", payload) if isinstance(payload, dict) else payload
    specs: list[CalibrationArmSpec] = []
    required = ("producer_type_id", "sensitive_type_id", "t_start_s")
    for item in entries:
        missing = [field for field in required if item.get(field) is None]
        if missing:
            raise ValueError(
                f"calibration index entry {item.get('arm_id', '<missing>')!r} is missing explicit "
                + ", ".join(missing)
            )
        declared_h5_path = Path(item["h5_path"])
        h5_path = declared_h5_path if declared_h5_path.is_absolute() else REPO_ROOT / declared_h5_path
        specs.append(
            CalibrationArmSpec(
                arm_id=str(item["arm_id"]),
                h5_path=h5_path,
                b12_conc_mol_m3=float(item["b12_conc_mol_m3"]),
                calibration_role=str(item.get("calibration_role", "btub_b12_titration")),
                producer_type_id=int(item["producer_type_id"]),
                sensitive_type_id=int(item["sensitive_type_id"]),
                t_start_s=float(item["t_start_s"]),
                t_end_s=float(item["t_end_s"]) if item.get("t_end_s") is not None else None,
            )
        )
    return specs, index_sha
