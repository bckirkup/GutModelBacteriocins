"""Fail-closed gate evaluators for Wave F0 (gates F0-1 through F0-6).

Implements the exact estimators and acceptance criteria from:
- docs/stage0/WAVE_F0_VERIFICATION_PROTOCOL.md (§3, §3.1)
- docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md (§2, §3)
"""

from __future__ import annotations

import math
import re
import sys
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
from gut_ibm_tools.path_utils import validate_input_path

from wave_f0.run_f0_2_sigterm_parity import compare_f0_2_parity

PO2_MMHG_PER_MOL_M3 = 42.0 / 0.055
F0_1_FMM_REL_L2_MAX = 1.0e-10
F0_1_GPU_PARITY_REL_L2_MAX = 1.0e-12
F0_1_DTN_RATIO_FLAG_THRESHOLD = 1.20
F0_3_DRIFT_MAX = 0.05
F0_3_MIN_FUNDING_SCALE = 0.90
F0_3_STEADY_START_S = 172800.0  # 48 h
F0_3_STEADY_END_S = 259200.0  # 72 h
F0_4_S3_PULSE_TIME_S = 28800.0  # 8 h
F0_4_S3_TAIL_START_S = 216000.0  # 60 h
F0_4_S3_TAIL_END_S = 259200.0  # 72 h
TRACK_D_STRAIN1_TYPE_ID = 1
TRACK_D_STRAIN2_TYPE_ID = 2
F0_5_STEADY_START_S = 43200.0  # 12 h
F0_5_STEADY_END_S = 86400.0  # 24 h
F0_5_EXPECTED_SNAPSHOTS = 13
F0_5_APICAL_MIN_MMHG = 4.0
F0_5_APICAL_MAX_MMHG = 10.0
F0_5_LUMINAL_MAX_MMHG = 1.0
F0_6_MIN_ATTENUATION = 0.95
F0_6_UNIT_MIN_ATTENUATION = 0.99
F0_6_MAX_RECONCILIATION_ERR = 0.05

_CMAKE_ADD_TEST_CALL_RE = re.compile(r"\bgutibm_add_test\s*\(([^)]*)\)", re.DOTALL)
_CMAKE_SET_PROPS_CALL_RE = re.compile(r"\bset_tests_properties\s*\(([^)]*)\)", re.DOTALL)
_CMAKE_LABELS_RE = re.compile(r'\bLABELS\s+"([^"]*)"')


def _strip_cmake_comments(text: str) -> str:
    return "\n".join(line.split("#", 1)[0] for line in text.splitlines())


def _has_gpu_label(call_body: str) -> bool:
    match = _CMAKE_LABELS_RE.search(call_body)
    if match is None:
        return False
    return "gpu" in [tok.strip() for tok in match.group(1).split(";")]


def discover_gpu_labelled_tests(cmake_path: str | Path | None = None) -> list[str]:
    """Discover all GPU-labelled CTest names dynamically from tests/CMakeLists.txt."""
    path = Path(cmake_path) if cmake_path is not None else (REPO_ROOT / "tests" / "CMakeLists.txt")
    cleaned = _strip_cmake_comments(validate_input_path(path).read_text(encoding="utf-8"))
    found: set[str] = set()
    for pattern in (_CMAKE_ADD_TEST_CALL_RE, _CMAKE_SET_PROPS_CALL_RE):
        for match in pattern.finditer(cleaned):
            body = match.group(1).strip()
            if not body or not _has_gpu_label(body):
                continue
            target = body.split()[0].strip('"')
            if target and not target.startswith("${"):
                found.add(target)
    return sorted(found)


def _compute_f0_1_timing(
    wall_dtn_s: float,
    wall_o2_off_s: float,
    steps: int,
) -> tuple[float, float, float, list[str]]:
    errors: list[str] = []
    dtn_ok = steps > 0 and math.isfinite(wall_dtn_s) and wall_dtn_s > 0.0
    off_ok = steps > 0 and math.isfinite(wall_o2_off_s) and wall_o2_off_s > 0.0
    if not dtn_ok:
        errors.append(f"invalid wall_dtn_s={wall_dtn_s!r} or steps={steps!r}")
    if not off_ok:
        errors.append(f"invalid wall_o2_off_s={wall_o2_off_s!r} or steps={steps!r}")
    if not (dtn_ok and off_ok):
        return math.nan, math.nan, math.nan, errors
    t_step_dtn = wall_dtn_s / float(steps)
    t_step_o2_off = wall_o2_off_s / float(steps)
    return t_step_dtn, t_step_o2_off, t_step_dtn / t_step_o2_off, errors


def evaluate_f0_1(
    *,
    gpu_tests_passed: int,
    gpu_tests_total: int,
    manifest_check_passed: bool,
    gpu_fmm_parity_rel_l2: float,
    cpu_vs_gpu_parity_max_rel_l2: float,
    nan_or_negative_excursions: int,
    wall_dtn_s: float,
    wall_o2_off_s: float,
    steps: int = 50,
    expected_gpu_test_count: int | None = None,
) -> dict[str, Any]:
    """Evaluate Gate F0-1: Tesla T4 GPU device parity & 50-step O2 timing ratio."""
    failures: list[str] = []
    if expected_gpu_test_count is None:
        expected_gpu_test_count = len(discover_gpu_labelled_tests())

    if expected_gpu_test_count <= 0:
        failures.append("expected_gpu_test_count must be positive")
    if gpu_tests_total != expected_gpu_test_count:
        failures.append(
            f"gpu_tests_total={gpu_tests_total} != expected_gpu_test_count={expected_gpu_test_count}"
        )
    if gpu_tests_passed != gpu_tests_total:
        failures.append(f"gpu_tests_passed={gpu_tests_passed} < gpu_tests_total={gpu_tests_total}")
    if not manifest_check_passed:
        failures.append("tests/test_gpu_target_manifest.sh did not pass")
    if not math.isfinite(gpu_fmm_parity_rel_l2) or gpu_fmm_parity_rel_l2 > F0_1_FMM_REL_L2_MAX:
        failures.append(
            f"gpu_fmm_parity rel_l2={gpu_fmm_parity_rel_l2:.3e} > {F0_1_FMM_REL_L2_MAX:.1e}"
        )
    if (
        not math.isfinite(cpu_vs_gpu_parity_max_rel_l2)
        or cpu_vs_gpu_parity_max_rel_l2 > F0_1_GPU_PARITY_REL_L2_MAX
    ):
        failures.append(
            f"cpu_vs_gpu_parity_max_rel_l2={cpu_vs_gpu_parity_max_rel_l2:.3e} "
            f"> {F0_1_GPU_PARITY_REL_L2_MAX:.1e}"
        )
    if nan_or_negative_excursions != 0:
        failures.append(f"nan_or_negative_excursions={nan_or_negative_excursions} != 0")

    t_step_dtn, t_step_o2_off, ratio, timing_errors = _compute_f0_1_timing(
        wall_dtn_s, wall_o2_off_s, steps
    )
    failures.extend(timing_errors)

    flag_isolation = bool(math.isfinite(ratio) and ratio > F0_1_DTN_RATIO_FLAG_THRESHOLD)
    return {
        "gate": "F0-1",
        "passed": len(failures) == 0,
        "gpu_tests_passed": gpu_tests_passed,
        "gpu_tests_total": gpu_tests_total,
        "expected_gpu_test_count": expected_gpu_test_count,
        "manifest_check_passed": manifest_check_passed,
        "gpu_fmm_parity_rel_l2": gpu_fmm_parity_rel_l2,
        "cpu_vs_gpu_parity_max_rel_l2": cpu_vs_gpu_parity_max_rel_l2,
        "nan_or_negative_excursions": nan_or_negative_excursions,
        "steps": steps,
        "t_step_dtn_s": t_step_dtn,
        "t_step_o2_off_s": t_step_o2_off,
        "dtn_to_o2_off_ratio": ratio,
        "flag_pre_wave_f1_gpu_isolation": flag_isolation,
        "failures": failures,
    }


def evaluate_f0_2(
    pairs: list[tuple[Any, ...]],
    *,
    expected_seeds: tuple[int, ...] = (20261201, 20261202),
    rel_l2_tol: float = 1.0e-12,
) -> dict[str, Any]:
    """Evaluate Gate F0-2 across all paired seeds."""
    failures: list[str] = []
    pair_results: list[dict[str, Any]] = []
    seen_seeds: set[int] = set()

    for pair in pairs:
        if len(pair) == 3:
            seed, ctrl_h5, resumed_h5 = pair
            phase1_h5 = None
        elif len(pair) == 4:
            seed, ctrl_h5, resumed_h5, phase1_h5 = pair
        else:
            raise ValueError(f"F0-2 pair tuples must have arity 3 or 4, got {len(pair)}")
        seen_seeds.add(int(seed))
        res = compare_f0_2_parity(
            ctrl_h5,
            resumed_h5,
            phase1_h5=phase1_h5,
            rel_l2_tol=rel_l2_tol,
        )
        res["seed"] = int(seed)
        pair_results.append(res)
        if not res["passed"]:
            failures.append(f"seed {seed}: {'; '.join(res['failures'])}")

    missing = sorted(set(expected_seeds) - seen_seeds)
    if missing:
        failures.append(f"missing required F0-2 seeds: {missing}")

    return {
        "gate": "F0-2",
        "passed": len(failures) == 0,
        "pair_count": len(pair_results),
        "pairs": pair_results,
        "failures": failures,
    }


def _sorted_steps(group: h5py.Group) -> list[str]:
    names = [k for k in group if k.startswith("step_")]
    return sorted(names, key=lambda n: int(n.removeprefix("step_")))


def _read_scalar(group: h5py.Group, key: str, default: float = 0.0) -> float:
    if key not in group:
        return default
    return float(np.array(group[key]).item())


def _read_termination_code(handle: h5py.File) -> int:
    if "run_provenance" not in handle or "termination_reason_code" not in handle["run_provenance"]:
        return -1
    return int(np.array(handle["run_provenance"]["termination_reason_code"]).item())


def _extract_step_funding_min(grp: h5py.Group) -> float | None:
    funding_min: float | None = None

    def observe(value: float) -> None:
        nonlocal funding_min
        funding_min = value if funding_min is None else min(funding_min, value)

    flux = grp.get("nutrient_flux")
    if flux is not None:
        for key in ("delivery_rationing_factor_interval", "delivery_rationing_factor_cumulative"):
            if key not in flux:
                continue
            vals = np.asarray(flux[key][()], dtype=np.float64)
            finite = vals[np.isfinite(vals)]
            if finite.size > 0:
                observe(float(np.min(finite)))
    delivery = grp.get("delivery")
    if delivery is not None and "funding_scale" in delivery:
        f_val = float(np.array(delivery["funding_scale"]).item())
        if math.isfinite(f_val):
            observe(f_val)
    return funding_min


def _extract_summary_row(name: str, grp: h5py.Group) -> dict[str, Any]:
    n_total = int(
        np.array(grp["n_total"]).item()
        if "n_total" in grp
        else np.array(grp["num_agents"]).item()
    )
    n_by_type = [int(x) for x in grp["n_by_type"][()]] if "n_by_type" in grp else [n_total]
    events = grp.get("events")
    chem = grp.get("chem")
    return {
        "step": int(name.removeprefix("step_")),
        "time_s": _read_scalar(grp, "time", default=math.nan),
        "n_total": n_total,
        "n_by_type": n_by_type,
        "mean_carbon": _read_scalar(chem, "mean_carbon", math.nan) if chem is not None else math.nan,
        "cumulative_mortality_colicin": (
            _read_scalar(events, "cumulative_mortality_colicin", 0.0) if events is not None else 0.0
        ),
        "cumulative_mortality_lysis": (
            _read_scalar(events, "cumulative_mortality_lysis", 0.0) if events is not None else 0.0
        ),
        "min_funding_scale": _extract_step_funding_min(grp),
    }


def _extract_summary_series(handle: h5py.File) -> list[dict[str, Any]]:
    if "summary" not in handle:
        raise ValueError("HDF5 missing /summary group")
    summary = handle["summary"]
    return [_extract_summary_row(name, summary[name]) for name in _sorted_steps(summary)]


def _compute_window_kill_rate(
    rows: list[dict[str, Any]],
    t_start: float,
    t_end: float,
    *,
    sensitive_type_id: int = TRACK_D_STRAIN2_TYPE_ID,
) -> float | None:
    window = [r for r in rows if t_start <= r["time_s"] <= t_end]
    if len(window) < 2:
        return None
    sens = [
        float(r["n_by_type"][sensitive_type_id]) if len(r["n_by_type"]) > sensitive_type_id else 0.0
        for r in window
    ]
    mean_sens = float(np.mean(sens))
    if mean_sens <= 0.0:
        return None
    delta_kills = window[-1]["cumulative_mortality_colicin"] - window[0]["cumulative_mortality_colicin"]
    duration_h = (t_end - t_start) / 3600.0
    return float(delta_kills / (duration_h * mean_sens))


def _evaluate_f0_3_single_arm(
    d_per_h: float,
    bio_dt_s: float,
    seed: int,
    h5_path: str | Path,
) -> dict[str, Any]:
    path = validate_input_path(h5_path)
    failures: list[str] = []
    try:
        validate_hdf5_species_conservation(path)
        conservation_ok = True
    except ValueError as exc:
        conservation_ok = False
        failures.append(str(exc))

    with h5py.File(path, "r") as handle:
        term = _read_termination_code(handle)
        rows = _extract_summary_series(handle)

    if term == 1:
        failures.append("DysbiosisGuard halt (termination_reason_code=1)")
    elif term != 0:
        failures.append(f"did not reach horizon (termination_reason_code={term})")

    steady = [r for r in rows if F0_3_STEADY_START_S <= r["time_s"] <= F0_3_STEADY_END_S]
    if not steady:
        failures.append("no summary rows in [48 h, 72 h] steady-state window")
        n_star = math.nan
        r_kill = None
    else:
        n_star = float(np.mean([r["n_total"] for r in steady]))
        r_kill = _compute_window_kill_rate(rows, F0_3_STEADY_START_S, F0_3_STEADY_END_S)
        missing_funding_steps = [r["step"] for r in steady if r["min_funding_scale"] is None]
        if missing_funding_steps:
            failures.append(
                "missing funding telemetry in steady-state window at step(s) "
                + str(missing_funding_steps[:5])
            )
    r_kill_0_24 = _compute_window_kill_rate(rows, 0.0, 86400.0)
    funding_values = [r["min_funding_scale"] for r in rows if r["min_funding_scale"] is not None]
    min_funding = min(funding_values, default=math.nan)

    return {
        "dilution_per_h": d_per_h,
        "bio_dt_s": bio_dt_s,
        "seed": seed,
        "path": str(path),
        "termination_reason_code": term,
        "conservation_ok": conservation_ok,
        "n_star": n_star,
        "r_kill_per_h": r_kill,
        "r_kill_0_24_per_h": r_kill_0_24,
        "min_funding_scale": min_funding,
        "failures": failures,
    }


def _relative_drift(val: float, ref: float, floor: float) -> float:
    return abs(val - ref) / max(abs(ref), floor)


def _aggregate_f0_3_cells(arm_rows: list[dict[str, Any]]) -> dict[tuple[float, float], dict[str, Any]]:
    cells: dict[tuple[float, float], list[dict[str, Any]]] = {}
    for row in arm_rows:
        cells.setdefault((row["dilution_per_h"], row["bio_dt_s"]), []).append(row)

    cell_stats: dict[tuple[float, float], dict[str, Any]] = {}
    for key, grp in cells.items():
        r_kills = [r["r_kill_per_h"] for r in grp if r["r_kill_per_h"] is not None]
        r_fallback = [r["r_kill_0_24_per_h"] for r in grp if r["r_kill_0_24_per_h"] is not None]
        funding_values = [r["min_funding_scale"] for r in grp if r["min_funding_scale"] is not None]
        cell_stats[key] = {
            "n_star_mean": float(np.mean([r["n_star"] for r in grp])),
            "r_kill_mean": float(np.mean(r_kills)) if r_kills else None,
            "r_kill_0_24_mean": float(np.mean(r_fallback)) if r_fallback else None,
            "min_funding_scale": float(min(funding_values)) if funding_values else math.nan,
        }
    return cell_stats


def _evaluate_f0_3_dilution_triad(
    d_val: float,
    cell_stats: dict[tuple[float, float], dict[str, Any]],
) -> tuple[dict[str, float | None] | None, float | None, float | None, list[str]]:
    failures: list[str] = []
    ref = cell_stats.get((d_val, 5.0))
    c15 = cell_stats.get((d_val, 15.0))
    c60 = cell_stats.get((d_val, 60.0))
    if ref is None or c15 is None or c60 is None:
        return None, None, None, [f"D={d_val}: incomplete bio_dt triad (require 60, 15, 5 s)"]

    n_drift_60 = _relative_drift(c60["n_star_mean"], ref["n_star_mean"], 1.0)
    n_drift_15 = _relative_drift(c15["n_star_mean"], ref["n_star_mean"], 1.0)
    if n_drift_60 > F0_3_DRIFT_MAX:
        failures.append(f"D={d_val}: N* drift(60s vs 5s)={n_drift_60:.4f} > {F0_3_DRIFT_MAX}")
    if n_drift_15 > F0_3_DRIFT_MAX:
        failures.append(f"D={d_val}: N* drift(15s vs 5s)={n_drift_15:.4f} > {F0_3_DRIFT_MAX}")

    ref_k = ref["r_kill_mean"] if ref["r_kill_mean"] is not None else ref["r_kill_0_24_mean"]
    k15 = c15["r_kill_mean"] if c15["r_kill_mean"] is not None else c15["r_kill_0_24_mean"]
    k60 = c60["r_kill_mean"] if c60["r_kill_mean"] is not None else c60["r_kill_0_24_mean"]
    k_drift_60 = _relative_drift(k60, ref_k, 1.0e-12) if (ref_k is not None and k60 is not None) else None
    k_drift_15 = _relative_drift(k15, ref_k, 1.0e-12) if (ref_k is not None and k15 is not None) else None
    if ref["r_kill_mean"] is None:
        failures.append(f"D={d_val}: missing reference kill rate at bio_dt=5s")
    if c60["r_kill_mean"] is None:
        failures.append(f"D={d_val}: missing kill rate at bio_dt=60s")
    if c15["r_kill_mean"] is None:
        failures.append(f"D={d_val}: missing kill rate at bio_dt=15s")

    summary = {
        "n_star_drift_60_vs_5": n_drift_60,
        "n_star_drift_15_vs_5": n_drift_15,
        "r_kill_drift_60_vs_5": k_drift_60,
        "r_kill_drift_15_vs_5": k_drift_15,
    }
    return summary, k_drift_60, k_drift_15, failures


def evaluate_f0_3(
    arms: list[tuple[float, float, int, str | Path]],
    *,
    expected_total_arms: int = 27,
) -> dict[str, Any]:
    """Evaluate Gate F0-3: 27-run Track D bio_dt convergence sweep."""
    failures: list[str] = []
    arm_rows = [_evaluate_f0_3_single_arm(d, dt, seed, path) for d, dt, seed, path in arms]
    if len(arm_rows) != expected_total_arms:
        failures.append(f"expected {expected_total_arms} runs, got {len(arm_rows)}")

    for row in arm_rows:
        if row["failures"]:
            failures.append(
                f"D={row['dilution_per_h']} dt={row['bio_dt_s']} s={row['seed']}: "
                + "; ".join(row["failures"])
            )

    cell_stats = _aggregate_f0_3_cells(arm_rows)
    dilutions = sorted({key[0] for key in cell_stats})
    drift_summary: dict[str, dict[str, float | None]] = {}
    max_kill_drift_60 = 0.0
    max_kill_drift_15 = 0.0

    for d_val in dilutions:
        summary, k60, k15, triad_fails = _evaluate_f0_3_dilution_triad(d_val, cell_stats)
        failures.extend(triad_fails)
        if summary is None:
            continue
        drift_summary[f"{d_val}"] = summary
        if k60 is not None:
            max_kill_drift_60 = max(max_kill_drift_60, k60)
        if k15 is not None:
            max_kill_drift_15 = max(max_kill_drift_15, k15)

    if max_kill_drift_60 <= F0_3_DRIFT_MAX:
        locked_bio_dt = 60.0
    elif max_kill_drift_15 <= F0_3_DRIFT_MAX:
        locked_bio_dt = 15.0
    else:
        locked_bio_dt = 5.0
        failures.append(
            f"kill-rate drift exceeds {F0_3_DRIFT_MAX:.0%} at both 60 s ({max_kill_drift_60:.4f}) "
            f"and 15 s ({max_kill_drift_15:.4f})"
        )

    for d_val in dilutions:
        locked_cell = cell_stats.get((d_val, locked_bio_dt))
        if locked_cell is not None and locked_cell["min_funding_scale"] < F0_3_MIN_FUNDING_SCALE:
            failures.append(
                f"D={d_val} at locked bio_dt={locked_bio_dt}s: "
                f"min_funding_scale={locked_cell['min_funding_scale']:.4f} < {F0_3_MIN_FUNDING_SCALE}"
            )

    return {
        "gate": "F0-3",
        "passed": len(failures) == 0,
        "arm_count": len(arm_rows),
        "locked_bio_dt_s": locked_bio_dt,
        "drift_summary": drift_summary,
        "arms": arm_rows,
        "failures": failures,
    }


def _tail_log_drift_per_h(rows: list[dict[str, Any]], t_start: float, t_end: float) -> float:
    tail = [r for r in rows if t_start <= r["time_s"] <= t_end and r["n_total"] > 0]
    if len(tail) < 2:
        return math.nan
    t_h = np.array([r["time_s"] / 3600.0 for r in tail], dtype=np.float64)
    y = np.log(np.array([float(r["n_total"]) for r in tail], dtype=np.float64))
    t_centered = t_h - np.mean(t_h)
    denom = float(np.dot(t_centered, t_centered))
    if denom <= 0.0:
        return math.nan
    return float(np.dot(t_centered, y - np.mean(y)) / denom)


def _evaluate_smoke_s3(
    rows: list[dict[str, Any]],
    metrics: dict[str, Any],
) -> list[str]:
    failures: list[str] = []
    # Simulation::step injects pulse at step_count == 480 (after step_480 summary at t == 8 h).
    pre = [r for r in rows if r["time_s"] <= F0_4_S3_PULSE_TIME_S]
    post = [r for r in rows if r["time_s"] > F0_4_S3_PULSE_TIME_S]
    if not pre or not post:
        return ["S3 missing pre-pulse (<= 8h) or post-pulse (> 8h) summary rows around t=8h"]
    at_8h = pre[-1]
    first_post = post[0]
    res_8h = (
        at_8h["n_by_type"][TRACK_D_STRAIN1_TYPE_ID]
        if len(at_8h["n_by_type"]) > TRACK_D_STRAIN1_TYPE_ID
        else 0
    )
    pre_inv_max = max(
        r["n_by_type"][TRACK_D_STRAIN2_TYPE_ID]
        if len(r["n_by_type"]) > TRACK_D_STRAIN2_TYPE_ID
        else 0
        for r in pre
    )
    post_inv = (
        first_post["n_by_type"][TRACK_D_STRAIN2_TYPE_ID]
        if len(first_post["n_by_type"]) > TRACK_D_STRAIN2_TYPE_ID
        else 0
    )
    drift = _tail_log_drift_per_h(rows, F0_4_S3_TAIL_START_S, F0_4_S3_TAIL_END_S)
    metrics.update(
        {
            "resident_at_8h": res_8h,
            "pre_pulse_invader_max": pre_inv_max,
            "post_pulse_invader": post_inv,
            "tail_drift_60_72h_per_h": drift,
        }
    )
    if not (1200 <= res_8h <= 2600):
        failures.append(f"S3 resident at 8h={res_8h} outside [1200, 2600]")
    if pre_inv_max != 0:
        failures.append(f"S3 invader count nonzero before 8h (max={pre_inv_max})")
    if not (5 <= post_inv <= 15):
        failures.append(f"S3 post-pulse invader count={post_inv} not near 10")
    if not math.isfinite(drift) or abs(drift) > 0.01:
        failures.append(f"S3 abs(tail_drift(60..72h))={abs(drift):.5f} > 0.01 h^-1")
    return failures


def _evaluate_smoke_specific(
    smoke_id: str,
    rows: list[dict[str, Any]],
) -> tuple[dict[str, Any], list[str]]:
    final = rows[-1]
    metrics: dict[str, Any] = {
        "final_total_agents": final["n_total"],
        "final_mean_carbon": final["mean_carbon"],
    }
    failures: list[str] = []

    if smoke_id == "S1":
        if not (2500 <= final["n_total"] <= 6500):
            failures.append(f"S1 final_total_agents={final['n_total']} outside [2500, 6500]")
        if not math.isfinite(final["mean_carbon"]) or final["mean_carbon"] >= 0.05:
            failures.append(f"S1 final_mean_carbon={final['mean_carbon']:.4g} >= 0.05 mol/m^3")
    elif smoke_id == "S2":
        if not (1000 <= final["n_total"] <= 2600):
            failures.append(f"S2 final_total_agents={final['n_total']} outside [1000, 2600]")
    elif smoke_id == "S3":
        failures.extend(_evaluate_smoke_s3(rows, metrics))
    elif smoke_id == "S4":
        lyses = final["cumulative_mortality_lysis"]
        kills = final["cumulative_mortality_colicin"]
        metrics.update({"cumulative_mortality_lysis": lyses, "cumulative_mortality_colicin": kills})
        if lyses <= 0.0:
            failures.append("S4 requires nonzero ColE2 lyses")
        if kills <= 0.0:
            failures.append("S4 requires nonzero toxin kills")
    else:
        failures.append(f"unknown Track D smoke_id: {smoke_id!r}")

    return metrics, failures


def evaluate_f0_4(smokes: dict[str, str | Path]) -> dict[str, Any]:
    """Evaluate Gate F0-4: Track D S1..S4 smokes."""
    failures: list[str] = []
    smoke_results: dict[str, dict[str, Any]] = {}

    for smoke_id in ("S1", "S2", "S3", "S4"):
        if smoke_id not in smokes:
            failures.append(f"missing required smoke {smoke_id}")
            continue
        path = validate_input_path(smokes[smoke_id])
        smoke_fails: list[str] = []
        try:
            validate_hdf5_species_conservation(path)
            conservation_ok = True
        except ValueError as exc:
            conservation_ok = False
            smoke_fails.append(str(exc))

        with h5py.File(path, "r") as handle:
            term = _read_termination_code(handle)
            rows = _extract_summary_series(handle)

        if term == 1:
            smoke_fails.append(f"{smoke_id}: DysbiosisGuard halt")
        elif term != 0:
            smoke_fails.append(f"{smoke_id}: termination_reason_code={term} != 0")

        metrics, specific_fails = _evaluate_smoke_specific(smoke_id, rows)
        smoke_fails.extend(specific_fails)
        smoke_results[smoke_id] = {
            "path": str(path),
            "passed": len(smoke_fails) == 0,
            "termination_reason_code": term,
            "conservation_ok": conservation_ok,
            "metrics": metrics,
            "failures": smoke_fails,
        }
        failures.extend(smoke_fails)

    return {
        "gate": "F0-4",
        "passed": len(failures) == 0,
        "smokes": smoke_results,
        "failures": failures,
    }


def _resolve_grid_step_time(
    summary: h5py.Group | None,
    g_step: h5py.Group,
    step_name: str,
) -> float:
    if summary is not None and step_name in summary and "time" in summary[step_name]:
        return float(np.array(summary[step_name]["time"]).item())
    if "time" in g_step.attrs:
        return float(g_step.attrs["time"])
    return float(int(step_name.removeprefix("step_"))) * 60.0


def _scan_f0_5_oxygen_grids(
    handle: h5py.File,
) -> tuple[list[float], list[float], int, list[str]]:
    apical_means: list[float] = []
    luminal_means: list[float] = []
    negative_voxels = 0
    failures: list[str] = []
    summary = handle.get("summary")
    grid = handle["grid"]

    for step_name in _sorted_steps(grid):
        g_step = grid[step_name]
        if "oxygen" not in g_step:
            continue
        arr = np.asarray(g_step["oxygen"][()], dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            failures.append(f"non-finite oxygen grid at {step_name}")
            continue
        negative_voxels += int(np.count_nonzero(arr < 0.0))
        step_time = _resolve_grid_step_time(summary, g_step, step_name)
        if F0_5_STEADY_START_S <= step_time <= F0_5_STEADY_END_S:
            if arr.ndim != 3 or arr.shape[0] < 2:
                failures.append(f"unexpected oxygen grid shape {arr.shape} at {step_name}")
                continue
            # HDF5Writer::write_grid_layer writes (nz, ny, nx): axis 0 is iz.
            apical_means.append(float(np.mean(arr[0, :, :])) * PO2_MMHG_PER_MOL_M3)
            luminal_means.append(float(np.mean(arr[-1, :, :])) * PO2_MMHG_PER_MOL_M3)

    return apical_means, luminal_means, negative_voxels, failures


def _evaluate_f0_5_single_seed(seed: int, h5_path: str | Path) -> dict[str, Any]:
    path = validate_input_path(h5_path)
    failures: list[str] = []
    try:
        validate_hdf5_species_conservation(path)
        conservation_ok = True
    except ValueError as exc:
        conservation_ok = False
        failures.append(str(exc))

    with h5py.File(path, "r") as handle:
        term = _read_termination_code(handle)
        if term != 0:
            failures.append(f"termination_reason_code={term} != 0")
        if "grid" not in handle:
            failures.append("missing /grid group for O2 steady-state estimator")
            return {
                "seed": seed,
                "path": str(path),
                "passed": False,
                "conservation_ok": conservation_ok,
                "steady_snapshot_count": 0,
                "apical_po2_mmhg": math.nan,
                "luminal_po2_mmhg": math.nan,
                "negative_o2_voxels": 0,
                "failures": failures,
            }
        apical_means, luminal_means, negative_voxels, scan_fails = _scan_f0_5_oxygen_grids(handle)
        failures.extend(scan_fails)

    if negative_voxels > 0:
        failures.append(f"detected {negative_voxels} negative O2 voxel(s)")
    if len(apical_means) < F0_5_EXPECTED_SNAPSHOTS:
        failures.append(
            f"steady-state O2 snapshot count={len(apical_means)} < {F0_5_EXPECTED_SNAPSHOTS}"
        )

    apical_po2 = float(np.mean(apical_means)) if apical_means else math.nan
    luminal_po2 = float(np.mean(luminal_means)) if luminal_means else math.nan

    if not math.isfinite(apical_po2) or not (F0_5_APICAL_MIN_MMHG <= apical_po2 <= F0_5_APICAL_MAX_MMHG):
        failures.append(
            f"apical pO2={apical_po2:.4f} mmHg outside [{F0_5_APICAL_MIN_MMHG}, {F0_5_APICAL_MAX_MMHG}]"
        )
    if not math.isfinite(luminal_po2) or luminal_po2 > F0_5_LUMINAL_MAX_MMHG:
        failures.append(f"luminal pO2={luminal_po2:.4f} mmHg > {F0_5_LUMINAL_MAX_MMHG}")

    return {
        "seed": seed,
        "path": str(path),
        "passed": len(failures) == 0,
        "conservation_ok": conservation_ok,
        "steady_snapshot_count": len(apical_means),
        "apical_po2_mmhg": apical_po2,
        "luminal_po2_mmhg": luminal_po2,
        "negative_o2_voxels": negative_voxels,
        "failures": failures,
    }


def evaluate_f0_5(
    arms: list[tuple[int, str | Path]],
    *,
    expected_seeds: tuple[int, ...] = tuple(range(20261201, 20261211)),
) -> dict[str, Any]:
    """Evaluate Gate F0-5: 10-seed siderophore & O2 conservation canary."""
    failures: list[str] = []
    results = [_evaluate_f0_5_single_seed(seed, path) for seed, path in arms]
    seen_seeds = {r["seed"] for r in results}
    missing = sorted(set(expected_seeds) - seen_seeds)
    if missing:
        failures.append(f"missing required F0-5 seeds: {missing}")

    for row in results:
        if not row["passed"]:
            failures.append(f"seed {row['seed']}: {'; '.join(row['failures'])}")

    return {
        "gate": "F0-5",
        "passed": len(failures) == 0,
        "arm_count": len(results),
        "arms": results,
        "failures": failures,
    }


def _extract_f0_6_arm_telemetry(h5_path: str | Path) -> dict[str, float]:
    path = validate_input_path(h5_path)
    validate_hdf5_species_conservation(path)
    with h5py.File(path, "r") as handle:
        term = _read_termination_code(handle)
        if "summary" not in handle:
            raise ValueError(f"{path}: missing /summary group")
        summary = handle["summary"]
        steps = _sorted_steps(summary)
        if not steps:
            raise ValueError(f"{path}: empty /summary group")
        events = summary[steps[-1]].get("events")
        if events is None:
            raise ValueError(f"{path}: missing /summary/{steps[-1]}/events")

        nuc_exp = _read_scalar(events, "cumulative_prophage_nuclease_expected_events", 0.0)
        ind_sec = _read_scalar(events, "cumulative_prophage_inducible_bacterium_seconds", 0.0)
        if "cumulative_prophage_expected_events_total" in events:
            pro_exp_tot = _read_scalar(events, "cumulative_prophage_expected_events_total", 0.0)
        else:
            pro_exp_tot = (
                _read_scalar(events, "cumulative_prophage_spontaneous_expected_events", 0.0)
                + nuc_exp
                + _read_scalar(events, "cumulative_prophage_ros_expected_events", 0.0)
                + _read_scalar(events, "cumulative_prophage_exogenous_expected_events", 0.0)
            )
        pro_obs = _read_scalar(events, "cumulative_prophage_inductions", 0.0)

        sos_sec = _read_scalar(events, "cumulative_sos_eligible_bacterium_seconds", 0.0)
        if "cumulative_sos_expected_events_total" in events:
            sos_exp_tot = _read_scalar(events, "cumulative_sos_expected_events_total", 0.0)
        else:
            sos_exp_tot = (
                _read_scalar(events, "cumulative_sos_basal_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_post_division_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_nuclease_cross_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_ros_expected_events", 0.0)
            )
        sos_obs = _read_scalar(events, "cumulative_sos_inductions", 0.0)

    return {
        "termination_reason_code": float(term),
        "prophage_nuclease_expected": nuc_exp,
        "prophage_inducible_seconds": ind_sec,
        "prophage_expected_total": pro_exp_tot,
        "prophage_observed": pro_obs,
        "sos_eligible_seconds": sos_sec,
        "sos_expected_total": sos_exp_tot,
        "sos_observed": sos_obs,
    }


def _evaluate_f0_6_pair(
    seed: int,
    low: dict[str, float],
    high: dict[str, float],
) -> tuple[dict[str, Any], int, list[str]]:
    failures: list[str] = []
    silent = 0
    if int(low["termination_reason_code"]) != 0:
        failures.append(f"seed {seed} 1pM: termination_reason_code={int(low['termination_reason_code'])} != 0")
    if int(high["termination_reason_code"]) != 0:
        failures.append(f"seed {seed} 1uM: termination_reason_code={int(high['termination_reason_code'])} != 0")

    if low["prophage_inducible_seconds"] <= 0.0 or high["prophage_inducible_seconds"] <= 0.0:
        failures.append(f"seed {seed}: non-positive prophage_inducible_bacterium_seconds")
        h_low, h_high, atten = math.nan, math.nan, math.nan
    else:
        h_low = low["prophage_nuclease_expected"] / low["prophage_inducible_seconds"]
        h_high = high["prophage_nuclease_expected"] / high["prophage_inducible_seconds"]
        if h_low <= 0.0:
            silent += 1
            failures.append(f"seed {seed} 1pM: silent 0.0 h_nuclease with positive exposure")
            atten = math.nan
        else:
            atten = 1.0 - (h_high / h_low)
            if atten < F0_6_MIN_ATTENUATION:
                failures.append(f"seed {seed}: attenuation={atten:.4f} < {F0_6_MIN_ATTENUATION}")

    if low["sos_eligible_seconds"] > 0.0 and low["sos_expected_total"] <= 0.0:
        silent += 1
        failures.append(f"seed {seed} 1pM: silent 0.0 SOS expected events with positive exposure")

    row = {
        "seed": seed,
        "h_nuclease_1pM": h_low,
        "h_nuclease_1uM": h_high,
        "attenuation": atten,
    }
    return row, silent, failures


def evaluate_f0_6(
    pairs: list[tuple[int, str | Path, str | Path]],
    *,
    expected_seeds: tuple[int, ...] = tuple(range(20261201, 20261206)),
    unit_test_attenuation: float | None = None,
) -> dict[str, Any]:
    """Evaluate Gate F0-6: n=5 paired 1 pM vs 1 uM B12 shielding & telemetry reconciliation."""
    failures: list[str] = []
    pair_rows: list[dict[str, Any]] = []
    seen_seeds: set[int] = set()

    if unit_test_attenuation is not None and (
        not math.isfinite(unit_test_attenuation) or unit_test_attenuation < F0_6_UNIT_MIN_ATTENUATION
    ):
        failures.append(
            f"unit_test_attenuation={unit_test_attenuation:.6f} < {F0_6_UNIT_MIN_ATTENUATION}"
        )

    sum_nuc_1pm = 0.0
    sum_sec_1pm = 0.0
    sum_nuc_1um = 0.0
    sum_sec_1um = 0.0
    sum_pro_obs_1pm = 0.0
    sum_pro_exp_1pm = 0.0
    sum_sos_obs_1pm = 0.0
    sum_sos_exp_1pm = 0.0
    silent_zero_hazard_arms = 0

    for seed, path_1pm, path_1um in pairs:
        seen_seeds.add(seed)
        try:
            low = _extract_f0_6_arm_telemetry(path_1pm)
            high = _extract_f0_6_arm_telemetry(path_1um)
        except ValueError as exc:
            failures.append(f"seed {seed}: {exc}")
            continue
        row, silent, pair_fails = _evaluate_f0_6_pair(seed, low, high)
        pair_rows.append(row)
        silent_zero_hazard_arms += silent
        failures.extend(pair_fails)

        sum_nuc_1pm += low["prophage_nuclease_expected"]
        sum_sec_1pm += low["prophage_inducible_seconds"]
        sum_nuc_1um += high["prophage_nuclease_expected"]
        sum_sec_1um += high["prophage_inducible_seconds"]
        sum_pro_obs_1pm += low["prophage_observed"]
        sum_pro_exp_1pm += low["prophage_expected_total"]
        sum_sos_obs_1pm += low["sos_observed"]
        sum_sos_exp_1pm += low["sos_expected_total"]

    missing = sorted(set(expected_seeds) - seen_seeds)
    if missing:
        failures.append(f"missing required F0-6 seeds: {missing}")

    if sum_sec_1pm > 0.0 and sum_sec_1um > 0.0 and sum_nuc_1pm > 0.0:
        pooled_h_1pm = sum_nuc_1pm / sum_sec_1pm
        pooled_h_1um = sum_nuc_1um / sum_sec_1um
        pooled_attenuation = 1.0 - (pooled_h_1um / pooled_h_1pm)
        if pooled_attenuation < F0_6_MIN_ATTENUATION:
            failures.append(
                f"pooled attenuation={pooled_attenuation:.4f} < {F0_6_MIN_ATTENUATION}"
            )
    else:
        pooled_h_1pm = math.nan
        pooled_h_1um = math.nan
        pooled_attenuation = math.nan
        failures.append("unable to compute pooled h_nuclease attenuation (zero denominator or numerator)")

    prophage_recon_err = abs(sum_pro_obs_1pm - sum_pro_exp_1pm) / max(sum_pro_exp_1pm, 1.0)
    sos_recon_err = abs(sum_sos_obs_1pm - sum_sos_exp_1pm) / max(sum_sos_exp_1pm, 1.0)
    if prophage_recon_err > F0_6_MAX_RECONCILIATION_ERR:
        failures.append(
            f"pooled prophage telemetry reconciliation error={prophage_recon_err:.4f} "
            f"> {F0_6_MAX_RECONCILIATION_ERR}"
        )
    if sos_recon_err > F0_6_MAX_RECONCILIATION_ERR:
        failures.append(
            f"pooled SOS telemetry reconciliation error={sos_recon_err:.4f} "
            f"> {F0_6_MAX_RECONCILIATION_ERR}"
        )

    return {
        "gate": "F0-6",
        "passed": len(failures) == 0,
        "pair_count": len(pair_rows),
        "pairs": pair_rows,
        "pooled_h_nuclease_1pM": pooled_h_1pm,
        "pooled_h_nuclease_1uM": pooled_h_1um,
        "pooled_attenuation": pooled_attenuation,
        "prophage_reconciliation_error": prophage_recon_err,
        "sos_reconciliation_error": sos_recon_err,
        "silent_zero_hazard_arms": silent_zero_hazard_arms,
        "unit_test_attenuation": unit_test_attenuation,
        "failures": failures,
    }
