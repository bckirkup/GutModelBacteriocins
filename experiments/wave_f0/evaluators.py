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
from scipy.stats import poisson, ttest_rel

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import validate_hdf5_species_conservation
from gut_ibm_tools.hdf5_reader import normalize_scalar_array
from gut_ibm_tools.path_utils import validate_input_path

from wave_f0.run_f0_2_sigterm_parity import compare_f0_2_parity

PO2_MMHG_PER_MOL_M3 = 42.0 / 0.055
F0_1_FMM_REL_L2_MAX = 1.0e-10
F0_1_GPU_PARITY_REL_L2_MAX = 1.0e-12
F0_1_DTN_RATIO_FLAG_THRESHOLD = 1.20
F0_3_DRIFT_MAX = 0.05
F0_3_PAIRED_P_MIN = 0.05
F0_3_EXPECTED_DILUTION_COUNT = 3
F0_3_EXPECTED_SEED_COUNT = 3
F0_3_REQUIRED_BIO_DT_S = (5.0, 15.0, 60.0)
F0_3_NONCARBON_MIN_FUNDING_SCALE = 0.99
CARBON_DELIVERED_DRIFT_MAX = 0.02
CARBON_REFERENCE_RATIONED_FRAC_MAX = 0.15
F0_3_ACTIVE_END_S = 86400.0  # 24 h
F0_3_MIN_ACTIVE_TYPE2_CELLS = 20.0
F0_3_SINGLE_LOCK_SELECTION = "single"
F0_3_REGIME_LOCK_SELECTION = "regime_stratified"
F0_3_LOW_D_LOCK_LABEL = "low_D"
F0_3_HIGH_D_LOCK_LABEL = "high_D"
F0_3_ACTIVE_BIO_DT_LOCK_SELECTION = F0_3_REGIME_LOCK_SELECTION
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
F0_6_POISSON_P_MIN = 0.01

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
    return float(normalize_scalar_array(np.array(group[key]), label=f"{group.name}/{key}"))


def _read_termination_code(handle: h5py.File) -> int:
    if "run_provenance" not in handle or "termination_reason_code" not in handle["run_provenance"]:
        return -1
    return int(normalize_scalar_array(np.array(handle["run_provenance"]["termination_reason_code"])))


def _decode_species_names(raw: Any) -> list[str]:
    names: list[str] = []
    for item in raw:
        if isinstance(item, (bytes, bytearray)):
            names.append(bytes(item).split(b"\x00", 1)[0].decode("utf-8"))
        elif isinstance(item, str):
            names.append(item.split("\x00", 1)[0])
        elif hasattr(item, "ndim") and item.ndim >= 1:
            names.append(
                bytes(int(c) & 0xFF for c in item.ravel())
                .split(b"\x00", 1)[0]
                .decode("utf-8")
            )
        else:
            names.append(str(item).split("\x00", 1)[0])
    return names


def _species_names(flux: h5py.Group, width: int) -> list[str]:
    if "species_names" in flux:
        names = _decode_species_names(flux["species_names"][()])
        if len(names) >= width:
            return names[:width]
    return [f"species_{idx}" for idx in range(width)]


def _rationing_width(flux: h5py.Group) -> int:
    width = 0
    for key in ("delivery_rationing_factor_interval", "delivery_rationing_factor_cumulative"):
        if key in flux:
            width = max(width, int(np.asarray(flux[key][()]).size))
    if width == 0 and "uptake_demand_cumulative" in flux:
        width = int(np.asarray(flux["uptake_demand_cumulative"][()]).size)
    return width


def _merge_rationing_funding(
    flux: h5py.Group,
    names: list[str],
    funding: dict[str, float],
) -> None:
    for key in ("delivery_rationing_factor_interval", "delivery_rationing_factor_cumulative"):
        if key not in flux:
            continue
        vals = np.asarray(flux[key][()], dtype=np.float64).ravel()
        for idx, value in enumerate(vals[: len(names)]):
            if math.isfinite(value):
                species = names[idx]
                funding[species] = min(float(value), funding.get(species, math.inf))


def _merge_legacy_scalar_funding(
    grp: h5py.Group,
    names: list[str],
    funding: dict[str, float],
) -> None:
    delivery = grp.get("delivery")
    if delivery is None or "funding_scale" not in delivery or not names:
        return
    scalar = float(
        normalize_scalar_array(
            np.array(delivery["funding_scale"]),
            label=f"{delivery.name}/funding_scale",
        )
    )
    if math.isfinite(scalar):
        for species in names:
            funding[species] = min(scalar, funding.get(species, math.inf))


def _extract_carbon_ledgers(
    flux: h5py.Group,
    names: list[str],
    telemetry: dict[str, Any],
) -> None:
    if "carbon" not in names:
        return
    carbon_idx = names.index("carbon")
    for source_key, target_key in (
        ("delivery_reduction_cumulative", "carbon_delivery_reduction_cumulative"),
        ("uptake_demand_cumulative", "carbon_uptake_demand_cumulative"),
    ):
        if source_key not in flux:
            continue
        vals = np.asarray(flux[source_key][()], dtype=np.float64).ravel()
        if carbon_idx < vals.size and math.isfinite(vals[carbon_idx]):
            telemetry[target_key] = float(vals[carbon_idx])


def _extract_step_delivery_telemetry(grp: h5py.Group) -> dict[str, Any]:
    """Extract per-species funding minima and carbon cumulative rationing ledgers."""
    telemetry: dict[str, Any] = {
        "funding_scale_by_species": {},
        "carbon_delivery_reduction_cumulative": None,
        "carbon_uptake_demand_cumulative": None,
    }
    flux = grp.get("nutrient_flux")
    if flux is None:
        return telemetry

    width = _rationing_width(flux)
    names = _species_names(flux, width) if width > 0 else []
    funding = telemetry["funding_scale_by_species"]
    _merge_rationing_funding(flux, names, funding)
    _merge_legacy_scalar_funding(grp, names, funding)
    _extract_carbon_ledgers(flux, names, telemetry)
    return telemetry

def _extract_summary_row(name: str, grp: h5py.Group) -> dict[str, Any]:
    n_total = int(
        normalize_scalar_array(np.array(grp["n_total"]))
        if "n_total" in grp
        else normalize_scalar_array(np.array(grp["num_agents"]))
    )
    n_by_type = [int(x) for x in grp["n_by_type"][()]] if "n_by_type" in grp else [n_total]
    events = grp.get("events")
    chem = grp.get("chem")
    delivery_telemetry = _extract_step_delivery_telemetry(grp)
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
        **delivery_telemetry,
    }


def _extract_summary_series(handle: h5py.File) -> list[dict[str, Any]]:
    if "summary" not in handle:
        raise ValueError("HDF5 missing /summary group")
    summary = handle["summary"]
    return [_extract_summary_row(name, summary[name]) for name in _sorted_steps(summary)]


def _type_count(row: dict[str, Any], type_id: int) -> float:
    return float(row["n_by_type"][type_id]) if len(row["n_by_type"]) > type_id else 0.0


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
    sens = [_type_count(r, sensitive_type_id) for r in window]
    mean_sens = float(np.mean(sens))
    if mean_sens <= 0.0:
        return None
    delta_kills = window[-1]["cumulative_mortality_colicin"] - window[0]["cumulative_mortality_colicin"]
    duration_h = (t_end - t_start) / 3600.0
    return float(delta_kills / (duration_h * mean_sens))


def _compute_active_coexistence_kill_rate(
    rows: list[dict[str, Any]],
) -> tuple[float | None, float, int]:
    """Primary F0-3 active-coexistence estimator over [0, 24 h]."""
    window = [r for r in rows if 0.0 <= r["time_s"] <= F0_3_ACTIVE_END_S]
    if len(window) < 2:
        return None, 0.0, len(window)
    type2 = [_type_count(r, TRACK_D_STRAIN2_TYPE_ID) for r in window]
    mean_type2 = float(np.mean(type2))
    if mean_type2 < F0_3_MIN_ACTIVE_TYPE2_CELLS:
        return None, mean_type2, len(window)
    delta_kills = window[-1]["cumulative_mortality_colicin"] - window[0]["cumulative_mortality_colicin"]
    duration_h = F0_3_ACTIVE_END_S / 3600.0
    return float(delta_kills / (duration_h * mean_type2)), mean_type2, len(window)


def _carbon_rationed_fraction(rows: list[dict[str, Any]]) -> tuple[float, bool]:
    """Final cumulative domain-wide carbon rationed fraction."""
    for row in reversed(rows):
        demand = row["carbon_uptake_demand_cumulative"]
        reduction = row["carbon_delivery_reduction_cumulative"]
        if demand is None or reduction is None:
            continue
        if demand < 0.0 or reduction < 0.0:
            return math.inf, False
        if demand <= 0.0:
            return math.inf, True
        return float(reduction / demand), True
    return math.nan, False


def _collect_noncarbon_funding_minima(
    rows: list[dict[str, Any]],
    species: list[str],
    failures: list[str],
) -> dict[str, float]:
    minima: dict[str, float] = {}
    for name in species:
        if name == "carbon":
            continue
        values = [
            row["funding_scale_by_species"][name]
            for row in rows
            if name in row["funding_scale_by_species"]
        ]
        if not values:
            failures.append(f"missing funding telemetry for non-carbon species {name}")
            continue
        if len(values) != len(rows):
            failures.append(
                f"incomplete funding telemetry for non-carbon species {name}: "
                f"{len(values)}/{len(rows)} steps"
            )
            continue
        minima[name] = float(min(values))
        if minima[name] < F0_3_NONCARBON_MIN_FUNDING_SCALE:
            failures.append(
                f"non-carbon species {name}: min_funding_scale={minima[name]:.4f} "
                f"< {F0_3_NONCARBON_MIN_FUNDING_SCALE:.2f}"
            )
    return minima


def _carbon_cumulative_ledgers(rows: list[dict[str, Any]]) -> tuple[float, float, bool]:
    """Final cumulative carbon demand/reduction pair over the run horizon."""
    for row in reversed(rows):
        demand = row["carbon_uptake_demand_cumulative"]
        reduction = row["carbon_delivery_reduction_cumulative"]
        if demand is None or reduction is None:
            continue
        return float(demand), float(reduction), True
    return math.nan, math.nan, False


def _validate_carbon_rationing(rows: list[dict[str, Any]], failures: list[str]) -> float:
    carbon_fraction, carbon_present = _carbon_rationed_fraction(rows)
    if not carbon_present:
        failures.append("missing carbon delivery_reduction/uptake_demand cumulative telemetry")
    elif not math.isfinite(carbon_fraction) or carbon_fraction < 0.0:
        failures.append(f"invalid carbon rationed fraction={carbon_fraction:.4f}")
    return carbon_fraction


def _validate_f0_3_delivery_telemetry(
    rows: list[dict[str, Any]],
    failures: list[str],
) -> tuple[float, float]:
    missing_steps = [r["step"] for r in rows if not r["funding_scale_by_species"]]
    if missing_steps:
        failures.append(
            "missing funding telemetry (per-species) at step(s) " + str(missing_steps[:5])
        )
        return math.nan, math.nan

    species = sorted({name for row in rows for name in row["funding_scale_by_species"]})
    if "carbon" not in species:
        failures.append("missing carbon species in delivery rationing telemetry")
    noncarbon_minima = _collect_noncarbon_funding_minima(rows, species, failures)
    noncarbon_min = min(noncarbon_minima.values(), default=math.nan)
    if len(noncarbon_minima) != 10:
        failures.append(
            f"expected 10 non-carbon species funding entries, got {len(noncarbon_minima)}"
        )
    carbon_fraction = _validate_carbon_rationing(rows, failures)
    return noncarbon_min, carbon_fraction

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
        n_star = math.nan
    else:
        n_star = float(np.mean([r["n_total"] for r in steady]))
    r_kill_48_72 = _compute_window_kill_rate(rows, F0_3_STEADY_START_S, F0_3_STEADY_END_S)
    r_kill_active, mean_type2_active, active_rows = _compute_active_coexistence_kill_rate(rows)
    if active_rows < 2:
        failures.append("fewer than two summary rows in [0 h, 24 h] active-coexistence window")
    elif mean_type2_active < F0_3_MIN_ACTIVE_TYPE2_CELLS:
        failures.append(
            f"mean_type2_0_24h={mean_type2_active:.2f} < {F0_3_MIN_ACTIVE_TYPE2_CELLS:.1f}"
        )
    elif r_kill_active is None:
        failures.append("missing active-coexistence kill rate in [0 h, 24 h]")

    noncarbon_min, carbon_fraction = _validate_f0_3_delivery_telemetry(rows, failures)
    carbon_demand, carbon_reduction, carbon_ledgers_present = _carbon_cumulative_ledgers(rows)
    if not carbon_ledgers_present:
        carbon_delivered = math.nan
    else:
        carbon_delivered = carbon_demand - carbon_reduction
        if not math.isfinite(carbon_delivered) or carbon_delivered < 0.0:
            failures.append(f"invalid net delivered carbon cumulative={carbon_delivered:.6e}")
    all_funding = [
        value
        for row in rows
        for value in row["funding_scale_by_species"].values()
    ]

    return {
        "dilution_per_h": d_per_h,
        "bio_dt_s": bio_dt_s,
        "seed": seed,
        "path": str(path),
        "termination_reason_code": term,
        "conservation_ok": conservation_ok,
        "n_star": n_star,
        "r_kill_per_h": r_kill_active,
        "r_kill_0_24_per_h": r_kill_active,
        "r_kill_48_72_per_h": r_kill_48_72,
        "mean_type2_0_24h": mean_type2_active,
        "min_funding_scale": min(all_funding, default=math.nan),
        "noncarbon_min_funding_scale": noncarbon_min,
        "carbon_rationed_fraction": carbon_fraction,
        "carbon_uptake_demand_cumulative": carbon_demand,
        "carbon_delivery_reduction_cumulative": carbon_reduction,
        "carbon_delivered_cumulative": carbon_delivered,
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
        r_diag = [r["r_kill_48_72_per_h"] for r in grp if r["r_kill_48_72_per_h"] is not None]
        funding_values = [
            r["noncarbon_min_funding_scale"]
            for r in grp
            if r["noncarbon_min_funding_scale"] is not None and math.isfinite(r["noncarbon_min_funding_scale"])
        ]
        carbon_values = [
            r["carbon_rationed_fraction"]
            for r in grp
            if r["carbon_rationed_fraction"] is not None and math.isfinite(r["carbon_rationed_fraction"])
        ]
        delivered_values = [
            r["carbon_delivered_cumulative"]
            for r in grp
            if r.get("carbon_delivered_cumulative") is not None
            and math.isfinite(r["carbon_delivered_cumulative"])
        ]
        cell_stats[key] = {
            "n_star_mean": float(np.mean([r["n_star"] for r in grp])),
            "r_kill_mean": float(np.mean(r_kills)) if r_kills else None,
            "r_kill_48_72_mean": float(np.mean(r_diag)) if r_diag else None,
            "noncarbon_min_funding_scale": float(min(funding_values)) if funding_values else math.nan,
            "carbon_rationed_fraction_max": float(max(carbon_values)) if carbon_values else math.nan,
            "carbon_delivered_mean": float(np.mean(delivered_values)) if delivered_values else math.nan,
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
    if not math.isfinite(n_drift_60) or n_drift_60 > F0_3_DRIFT_MAX:
        failures.append(f"D={d_val}: N* drift(60s vs 5s)={n_drift_60:.4f} outside finite <= {F0_3_DRIFT_MAX}")
    if not math.isfinite(n_drift_15) or n_drift_15 > F0_3_DRIFT_MAX:
        failures.append(f"D={d_val}: N* drift(15s vs 5s)={n_drift_15:.4f} outside finite <= {F0_3_DRIFT_MAX}")

    ref_k = ref["r_kill_mean"]
    k15 = c15["r_kill_mean"]
    k60 = c60["r_kill_mean"]
    k_drift_60 = _relative_drift(k60, ref_k, 1.0e-12) if (ref_k is not None and k60 is not None) else None
    k_drift_15 = _relative_drift(k15, ref_k, 1.0e-12) if (ref_k is not None and k15 is not None) else None
    if k_drift_60 is None or not math.isfinite(k_drift_60):
        failures.append(f"D={d_val}: missing active kill rate drift at bio_dt=60s")
        k_drift_60 = None
    if k_drift_15 is None or not math.isfinite(k_drift_15):
        failures.append(f"D={d_val}: missing active kill rate drift at bio_dt=15s")
        k_drift_15 = None

    summary = {
        "n_star_drift_60_vs_5": n_drift_60,
        "n_star_drift_15_vs_5": n_drift_15,
        "r_kill_drift_60_vs_5": k_drift_60,
        "r_kill_drift_15_vs_5": k_drift_15,
    }
    return summary, k_drift_60, k_drift_15, failures


def _select_bio_dt_from_drifts(
    rows: list[tuple[float, float | None, float | None]],
) -> tuple[float, float, float, bool]:
    """Choose coarsest admissible bio_dt from (D, drift60, drift15) rows."""
    if not rows:
        return math.nan, math.inf, math.inf, True
    max60 = max((r[1] for r in rows if r[1] is not None), default=math.inf)
    max15 = max((r[2] for r in rows if r[2] is not None), default=math.inf)
    if max60 <= F0_3_DRIFT_MAX:
        return 60.0, max60, max15, False
    if max15 <= F0_3_DRIFT_MAX:
        return 15.0, max60, max15, False
    return 5.0, max60, max15, True


def _lock_row(
    rows: list[tuple[float, float | None, float | None]],
) -> dict[str, Any]:
    locked, max60, max15, unresolved = _select_bio_dt_from_drifts(rows)
    return {
        "dilutions_per_h": [r[0] for r in rows],
        "locked_bio_dt_s": locked,
        "max_r_kill_drift_60_vs_5": max60,
        "max_r_kill_drift_15_vs_5": max15,
        "unresolved_at_5s": unresolved,
    }


def _paired_rows_by_dilution(
    arm_rows: list[dict[str, Any]],
) -> dict[float, list[dict[float, dict[str, Any]]]]:
    """Group complete 60/15/5 s triads by dilution and seed for paired tests."""
    grouped: dict[tuple[float, int], dict[float, dict[str, Any]]] = {}
    for row in arm_rows:
        grouped.setdefault((row["dilution_per_h"], row["seed"]), {})[row["bio_dt_s"]] = row
    by_d: dict[float, list[dict[float, dict[str, Any]]]] = {}
    for (d_val, _seed), triad in grouped.items():
        if all(dt in triad for dt in (5.0, 15.0, 60.0)):
            by_d.setdefault(d_val, []).append(triad)
    return by_d


def _paired_t_test(candidate: list[float], reference: list[float]) -> tuple[float, float]:
    """Two-sided paired t-test with an exact-zero-difference safeguard."""
    if len(candidate) != len(reference) or len(candidate) < 2:
        return math.nan, math.nan
    cand = np.asarray(candidate, dtype=np.float64)
    ref = np.asarray(reference, dtype=np.float64)
    if not (np.all(np.isfinite(cand)) and np.all(np.isfinite(ref))):
        return math.nan, math.nan
    diffs = cand - ref
    if np.allclose(diffs, 0.0, rtol=0.0, atol=1.0e-15):
        return 0.0, 1.0
    if np.allclose(diffs, diffs[0], rtol=0.0, atol=1.0e-15):
        return math.copysign(math.inf, float(diffs[0])), 0.0
    result = ttest_rel(cand, ref)
    return float(result.statistic), float(result.pvalue)


def _paired_candidate_convergence(
    dilutions: list[float],
    paired_by_d: dict[float, list[dict[float, dict[str, Any]]]],
    candidate_dt: float,
) -> dict[str, Any]:
    """Pooled paired-seed active-killing convergence for one candidate timestep."""
    candidate: list[float] = []
    reference: list[float] = []
    rel_drifts: list[float] = []
    missing: list[str] = []
    pair_count = 0
    for d_val in dilutions:
        triads = paired_by_d.get(d_val, [])
        if not triads:
            missing.append(f"D={d_val}: no complete paired-seed triad")
            continue
        for triad in triads:
            ref_val = triad[5.0]["r_kill_per_h"]
            cand_val = triad[candidate_dt]["r_kill_per_h"]
            if ref_val is None or cand_val is None:
                missing.append(f"D={d_val} seed={triad[5.0]['seed']}: missing paired kill rate")
                continue
            candidate.append(float(cand_val))
            reference.append(float(ref_val))
            rel_drifts.append((float(cand_val) - float(ref_val)) / max(abs(float(ref_val)), 1.0e-12))
            pair_count += 1

    t_stat, p_value = _paired_t_test(candidate, reference)
    pooled_mean = float(np.mean(rel_drifts)) if rel_drifts else math.nan
    reference_total = sum(reference)
    ratio_of_means = (
        float(sum(candidate) / reference_total - 1.0)
        if candidate and reference and abs(reference_total) > 1.0e-15
        else math.nan
    )
    admissible = (
        not missing
        and pair_count >= 2
        and math.isfinite(pooled_mean)
        and abs(pooled_mean) <= F0_3_DRIFT_MAX
        and math.isfinite(p_value)
        and p_value >= F0_3_PAIRED_P_MIN
    )
    return {
        "candidate_bio_dt_s": float(candidate_dt),
        "pair_count": pair_count,
        "pooled_mean_rel_drift": pooled_mean,
        "ratio_of_means_rel_drift": ratio_of_means,
        "paired_t": t_stat,
        "paired_ttest_p": p_value,
        "missing": missing,
        "admissible": admissible,
    }


def _select_regime_bio_dt(
    rows: list[tuple[float, float | None, float | None]],
    paired_by_d: dict[float, list[dict[float, dict[str, Any]]]],
) -> tuple[float, bool, dict[str, Any]]:
    """Choose the coarsest regime timestep admissible by pooled paired evidence."""
    dilutions = [row[0] for row in rows]
    conv60 = _paired_candidate_convergence(dilutions, paired_by_d, 60.0)
    conv15 = _paired_candidate_convergence(dilutions, paired_by_d, 15.0)
    if conv60["admissible"]:
        locked, unresolved = 60.0, False
    elif conv15["admissible"]:
        locked, unresolved = 15.0, False
    else:
        locked, unresolved = 5.0, True
    return locked, unresolved, {"60": conv60, "15": conv15}


def _regime_lock_row(
    rows: list[tuple[float, float | None, float | None]],
    paired_by_d: dict[float, list[dict[float, dict[str, Any]]]],
) -> dict[str, Any]:
    base = _lock_row(rows)
    locked, unresolved, convergence = _select_regime_bio_dt(rows, paired_by_d)
    base.update(
        {
            "locked_bio_dt_s": locked,
            "unresolved_at_5s": unresolved,
            "paired_kill_convergence": convergence,
            "selection_basis": "pooled_paired_r_kill_0_24_per_h",
        }
    )
    return base


def _build_bio_dt_lock_schema(
    drift_rows: dict[float, tuple[float | None, float | None]],
    arm_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    all_rows = [(d, vals[0], vals[1]) for d, vals in sorted(drift_rows.items())]
    low_rows = [row for row in all_rows if row[0] <= 0.1]
    high_rows = [row for row in all_rows if row[0] > 0.1]
    paired_by_d = _paired_rows_by_dilution(arm_rows)
    return {
        "schema_version": "wave_f0_bio_dt_lock.v1",
        "selection_status": "locked_from_signed_27of27_wave_f0",
        "active_selection": F0_3_ACTIVE_BIO_DT_LOCK_SELECTION,
        "single": _lock_row(all_rows),
        F0_3_REGIME_LOCK_SELECTION: {
            F0_3_LOW_D_LOCK_LABEL: {
                "criterion": "D <= 0.1 h^-1",
                **_regime_lock_row(low_rows, paired_by_d),
            },
            F0_3_HIGH_D_LOCK_LABEL: {
                "criterion": "D > 0.1 h^-1 (calibrated at D in {0.4, 0.6} h^-1)",
                **_regime_lock_row(high_rows, paired_by_d),
            },
        },
    }

def _regime_lock_for_dilution(lock_schema: dict[str, Any], d_val: float) -> float:
    if lock_schema.get("active_selection") != F0_3_REGIME_LOCK_SELECTION:
        return float(lock_schema[F0_3_SINGLE_LOCK_SELECTION]["locked_bio_dt_s"])
    regimes = lock_schema[F0_3_REGIME_LOCK_SELECTION]
    if d_val <= 0.1:
        return float(regimes[F0_3_LOW_D_LOCK_LABEL]["locked_bio_dt_s"])
    if d_val > 0.1:
        return float(regimes[F0_3_HIGH_D_LOCK_LABEL]["locked_bio_dt_s"])
    return float(lock_schema[F0_3_SINGLE_LOCK_SELECTION]["locked_bio_dt_s"])


def _append_f0_3_matrix_failures(arm_rows: list[dict[str, Any]], failures: list[str]) -> None:
    """Require the canonical complete dilution x bio_dt x seed matrix without duplicates."""
    seen: set[tuple[float, float, int]] = set()
    duplicated: set[tuple[float, float, int]] = set()
    seeds_by_d_dt: dict[float, dict[float, set[int]]] = {}
    for row in arm_rows:
        key = (float(row["dilution_per_h"]), float(row["bio_dt_s"]), int(row["seed"]))
        if key in seen:
            duplicated.add(key)
        seen.add(key)
        seeds_by_d_dt.setdefault(key[0], {}).setdefault(key[1], set()).add(key[2])

    for d_val, dt_val, seed in sorted(duplicated):
        failures.append(f"duplicate F0-3 arm cell D={d_val} bio_dt={dt_val}s seed={seed}")

    if len(seeds_by_d_dt) != F0_3_EXPECTED_DILUTION_COUNT:
        failures.append(
            f"expected {F0_3_EXPECTED_DILUTION_COUNT} F0-3 dilution regimes, got {len(seeds_by_d_dt)}"
        )

    for d_val, by_dt in sorted(seeds_by_d_dt.items()):
        seed_union = set().union(*by_dt.values()) if by_dt else set()
        if len(seed_union) != F0_3_EXPECTED_SEED_COUNT:
            failures.append(
                f"D={d_val}: expected {F0_3_EXPECTED_SEED_COUNT} distinct paired seeds, "
                f"got {len(seed_union)}"
            )
        for dt_val in F0_3_REQUIRED_BIO_DT_S:
            missing = sorted(seed_union - by_dt.get(dt_val, set()))
            if missing:
                failures.append(f"D={d_val} bio_dt={dt_val}s missing paired seeds {missing}")


def _append_f0_3_arm_failures(arm_rows: list[dict[str, Any]], failures: list[str]) -> None:
    for row in arm_rows:
        if row["failures"]:
            failures.append(
                f"D={row['dilution_per_h']} dt={row['bio_dt_s']} s={row['seed']}: "
                + "; ".join(row["failures"])
            )


def _evaluate_f0_3_drift_cells(
    dilutions: list[float],
    cell_stats: dict[tuple[float, float], dict[str, Any]],
    failures: list[str],
) -> tuple[dict[str, dict[str, float | None]], dict[float, tuple[float | None, float | None]]]:
    drift_summary: dict[str, dict[str, float | None]] = {}
    drift_rows: dict[float, tuple[float | None, float | None]] = {}
    for d_val in dilutions:
        summary, k60, k15, triad_fails = _evaluate_f0_3_dilution_triad(d_val, cell_stats)
        failures.extend(triad_fails)
        if summary is not None:
            drift_summary[f"{d_val}"] = summary
            drift_rows[d_val] = (k60, k15)
    return drift_summary, drift_rows


def _append_unresolved_lock_failures(lock_schema: dict[str, Any], failures: list[str]) -> None:
    if lock_schema.get("active_selection") == F0_3_REGIME_LOCK_SELECTION:
        checks = (
            (F0_3_LOW_D_LOCK_LABEL, lock_schema[F0_3_REGIME_LOCK_SELECTION][F0_3_LOW_D_LOCK_LABEL]),
            (F0_3_HIGH_D_LOCK_LABEL, lock_schema[F0_3_REGIME_LOCK_SELECTION][F0_3_HIGH_D_LOCK_LABEL]),
        )
    else:
        checks = ((F0_3_SINGLE_LOCK_SELECTION, lock_schema[F0_3_SINGLE_LOCK_SELECTION]),)
    for mode_label, lock_row in checks:
        if lock_row["unresolved_at_5s"]:
            failures.append(
                f"{mode_label}: pooled paired active kill-rate evidence admits neither 60 s "
                f"nor 15 s (max cell drifts {lock_row['max_r_kill_drift_60_vs_5']:.4f}/"
                f"{lock_row['max_r_kill_drift_15_vs_5']:.4f})"
            )


def _validate_locked_cell(
    d_val: float,
    regime_lock: float,
    locked_cell: dict[str, Any],
    failures: list[str],
) -> None:
    noncarbon_min = locked_cell["noncarbon_min_funding_scale"]
    if not math.isfinite(noncarbon_min) or noncarbon_min < F0_3_NONCARBON_MIN_FUNDING_SCALE:
        failures.append(
            f"D={d_val} at locked bio_dt={regime_lock}s: non-carbon "
            f"min_funding_scale={noncarbon_min:.4f} < {F0_3_NONCARBON_MIN_FUNDING_SCALE:.2f}"
        )


def _validate_f0_3_regime_locks(
    dilutions: list[float],
    cell_stats: dict[tuple[float, float], dict[str, Any]],
    lock_schema: dict[str, Any],
    failures: list[str],
) -> None:
    for d_val in dilutions:
        regime_lock = _regime_lock_for_dilution(lock_schema, d_val)
        locked_cell = cell_stats.get((d_val, regime_lock))
        if locked_cell is None:
            failures.append(f"D={d_val}: no cell at regime-locked bio_dt={regime_lock}s")
            continue
        _validate_locked_cell(d_val, regime_lock, locked_cell, failures)


def _validate_f0_3_carbon_reference(
    d_val: float,
    ref: dict[str, Any],
    failures: list[str],
) -> tuple[float, float] | None:
    ref_delivered = ref["carbon_delivered_mean"]
    ref_raw = ref["carbon_rationed_fraction_max"]
    if not math.isfinite(ref_raw) or ref_raw > CARBON_REFERENCE_RATIONED_FRAC_MAX:
        failures.append(
            f"D={d_val} reference bio_dt=5s raw carbon rationed fraction="
            f"{ref_raw:.4f} > {CARBON_REFERENCE_RATIONED_FRAC_MAX:.2f}"
        )
    if not math.isfinite(ref_delivered) or ref_delivered <= 0.0:
        failures.append(
            f"D={d_val}: invalid reference net delivered carbon={ref_delivered:.6e}"
        )
        return None
    return ref_delivered, ref_raw


def _f0_3_carbon_cell_entry(
    d_val: float,
    dt_val: float,
    cell: dict[str, Any],
    ref_delivered: float,
    failures: list[str],
) -> tuple[dict[str, float], float | None]:
    delivered = cell["carbon_delivered_mean"]
    drift = (delivered - ref_delivered) / ref_delivered if math.isfinite(delivered) else math.nan
    if not math.isfinite(drift) or abs(drift) > CARBON_DELIVERED_DRIFT_MAX:
        failures.append(
            f"D={d_val} bio_dt={dt_val}s net delivered carbon drift={drift:.4%} "
            f"outside +/-{CARBON_DELIVERED_DRIFT_MAX:.0%}"
        )
    entry = {
        "delivered_mean": delivered,
        "signed_rel_drift_vs_5s": drift,
        "raw_rationed_fraction_max_diagnostic": cell["carbon_rationed_fraction_max"],
    }
    return entry, drift if math.isfinite(drift) else None


def _validate_f0_3_carbon_timesteps(
    d_val: float,
    ref_delivered: float,
    cell_stats: dict[tuple[float, float], dict[str, Any]],
    failures: list[str],
) -> tuple[dict[str, dict[str, float]], float]:
    entries: dict[str, dict[str, float]] = {}
    finite_drifts: list[float] = []
    for dt_val in (5.0, 15.0, 60.0):
        cell = cell_stats.get((d_val, dt_val))
        if cell is None:
            failures.append(f"D={d_val}: missing carbon cell at bio_dt={dt_val}s")
            continue
        entry, drift = _f0_3_carbon_cell_entry(d_val, dt_val, cell, ref_delivered, failures)
        entries[f"{dt_val:g}"] = entry
        if drift is not None:
            finite_drifts.append(abs(drift))
    return entries, max(finite_drifts, default=0.0)


def _validate_f0_3_carbon_convergence(
    dilutions: list[float],
    cell_stats: dict[tuple[float, float], dict[str, Any]],
    failures: list[str],
) -> tuple[dict[str, Any], float]:
    """Validate net delivered carbon convergence against the 5 s reference."""
    summary: dict[str, Any] = {}
    max_abs_drift = 0.0
    for d_val in dilutions:
        ref = cell_stats.get((d_val, 5.0))
        if ref is None:
            failures.append(f"D={d_val}: missing carbon reference cell at bio_dt=5s")
            continue
        reference = _validate_f0_3_carbon_reference(d_val, ref, failures)
        if reference is None:
            continue
        ref_delivered, ref_raw = reference
        entries, d_max_drift = _validate_f0_3_carbon_timesteps(
            d_val, ref_delivered, cell_stats, failures
        )
        max_abs_drift = max(max_abs_drift, d_max_drift)
        summary[f"{d_val}"] = {
            "reference_delivered_mean": ref_delivered,
            "reference_raw_rationed_fraction_max": ref_raw,
            "by_bio_dt_s": entries,
        }
    return summary, max_abs_drift


def _evaluate_f0_3_rows(
    arm_rows: list[dict[str, Any]],
    *,
    expected_total_arms: int,
) -> dict[str, Any]:
    """Evaluate the shared F0-3 gate logic from normalized per-arm metrics."""
    failures: list[str] = []
    if len(arm_rows) != expected_total_arms:
        failures.append(f"expected {expected_total_arms} runs, got {len(arm_rows)}")

    _append_f0_3_matrix_failures(arm_rows, failures)
    _append_f0_3_arm_failures(arm_rows, failures)
    cell_stats = _aggregate_f0_3_cells(arm_rows)
    dilutions = sorted({key[0] for key in cell_stats})
    drift_summary, drift_rows = _evaluate_f0_3_drift_cells(dilutions, cell_stats, failures)
    carbon_summary, max_carbon_drift = _validate_f0_3_carbon_convergence(
        dilutions, cell_stats, failures
    )
    lock_schema = _build_bio_dt_lock_schema(drift_rows, arm_rows)
    _append_unresolved_lock_failures(lock_schema, failures)
    _validate_f0_3_regime_locks(dilutions, cell_stats, lock_schema, failures)

    regime_locks = lock_schema[F0_3_REGIME_LOCK_SELECTION]
    noncarbon_values = [
        row["noncarbon_min_funding_scale"]
        for row in arm_rows
        if row.get("noncarbon_min_funding_scale") is not None
        and math.isfinite(row["noncarbon_min_funding_scale"])
    ]
    return {
        "gate": "F0-3",
        "passed": len(failures) == 0,
        "arm_count": len(arm_rows),
        "locked_bio_dt_s": {
            F0_3_LOW_D_LOCK_LABEL: float(regime_locks[F0_3_LOW_D_LOCK_LABEL]["locked_bio_dt_s"]),
            F0_3_HIGH_D_LOCK_LABEL: float(regime_locks[F0_3_HIGH_D_LOCK_LABEL]["locked_bio_dt_s"]),
        },
        "single_diagnostic_locked_bio_dt_s": float(lock_schema[F0_3_SINGLE_LOCK_SELECTION]["locked_bio_dt_s"]),
        "bio_dt_lock": lock_schema,
        "carbon_reference_rationed_frac_max": CARBON_REFERENCE_RATIONED_FRAC_MAX,
        "carbon_delivered_drift_max": CARBON_DELIVERED_DRIFT_MAX,
        "max_carbon_delivered_abs_drift": max_carbon_drift,
        "carbon_delivered_convergence": carbon_summary,
        "noncarbon_min_funding_scale": min(noncarbon_values, default=math.nan),
        "drift_summary": drift_summary,
        "arms": arm_rows,
        "failures": failures,
    }


def evaluate_f0_3(
    arms: list[tuple[float, float, int, str | Path]],
    *,
    expected_total_arms: int = 27,
) -> dict[str, Any]:
    """Evaluate Gate F0-3: 27-run Track D bio_dt convergence sweep."""
    arm_rows = [_evaluate_f0_3_single_arm(d, dt, seed, path) for d, dt, seed, path in arms]
    return _evaluate_f0_3_rows(arm_rows, expected_total_arms=expected_total_arms)


def _offline_noncarbon_interval_funding(
    rationing: dict[str, Any],
) -> tuple[float, list[str]]:
    """Infer interval non-carbon funding only when cumulative zero reduction proves it."""
    reduction = float(rationing.get("max_non_carbon_delivery_reduction_cumulative", math.nan))
    demand = float(rationing.get("max_non_carbon_uptake_demand_cumulative", math.nan))
    if not (math.isfinite(reduction) and math.isfinite(demand)) or reduction < 0.0 or demand < 0.0:
        return math.nan, ["invalid non-carbon cumulative delivery ledger in signed diagnostics"]
    if reduction <= 0.0:
        return 1.0, []
    return math.nan, [
        (
            "positive cumulative non-carbon delivery reduction cannot prove the worst "
            "reporting-interval funding scale offline"
        )
    ]


def evaluate_f0_3_signed_diagnostics(
    payload: dict[str, Any],
    *,
    expected_total_arms: int = 27,
) -> dict[str, Any]:
    """Re-evaluate F0-3 from the committed signed 27/27 diagnostics metrics.

    This offline path uses the measured per-arm metrics in
    ``wave_f0_failure_diagnostics.json``; it does not require the large HDF5
    artifacts to be present locally.
    """
    diagnostics = payload.get("f0_3_enriched_diagnostics", payload)
    arm_rows: list[dict[str, Any]] = []
    for arm in diagnostics.get("arms", []):
        rationing = arm["rationing_0_72h"]
        demand = float(rationing["carbon_uptake_demand_cumulative"])
        reduction = float(rationing["carbon_delivery_reduction_cumulative"])
        noncarbon_min, noncarbon_failures = _offline_noncarbon_interval_funding(rationing)
        kill_rate = arm.get("early_0_24h", {}).get("r_kill_per_h")
        arm_rows.append(
            {
                "dilution_per_h": float(arm["dilution_per_h"]),
                "bio_dt_s": float(arm["bio_dt_s"]),
                "seed": int(arm["seed"]),
                "path": arm.get("h5_path"),
                "termination_reason_code": 0,
                "conservation_ok": True,
                "n_star": float(arm["n_star_48_72h"]),
                "r_kill_per_h": None if kill_rate is None else float(kill_rate),
                "r_kill_0_24_per_h": None if kill_rate is None else float(kill_rate),
                "r_kill_48_72_per_h": None,
                "mean_type2_0_24h": float(arm.get("early_0_24h", {}).get("mean_type2", math.nan)),
                "min_funding_scale": noncarbon_min,
                "noncarbon_min_funding_scale": noncarbon_min,
                "carbon_rationed_fraction": float(rationing["carbon_rationed_fraction"]),
                "carbon_uptake_demand_cumulative": demand,
                "carbon_delivery_reduction_cumulative": reduction,
                "carbon_delivered_cumulative": demand - reduction,
                "failures": noncarbon_failures,
            }
        )
    result = _evaluate_f0_3_rows(arm_rows, expected_total_arms=expected_total_arms)
    missing = diagnostics.get("missing_canonical_indices", [])
    if missing:
        result["passed"] = False
        result["failures"].append(f"missing canonical F0-3 arm indices in signed diagnostics: {missing}")
    result["offline_source_schema"] = diagnostics.get("schema")
    return result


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
        return float(normalize_scalar_array(np.array(summary[step_name]["time"])))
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


def exact_two_sided_poisson(observed: float, expected: float) -> dict[str, float | bool]:
    """Central doubled-tail exact Poisson goodness-of-fit statistic.

    The count must be integer-valued.  ``z`` is a diagnostic mean/sqrt(mean)
    score; the gate itself is the exact two-sided p-value, not the Gaussian z.
    """
    observed_f = float(observed)
    expected_f = float(expected)
    if not math.isfinite(observed_f) or not math.isfinite(expected_f) or expected_f < 0.0:
        raise ValueError(f"invalid Poisson test input observed={observed}, expected={expected}")
    if not observed_f.is_integer():
        raise ValueError(f"Poisson observed count is not integer-valued: {observed}")
    k = int(observed_f)
    if k < 0:
        raise ValueError(f"Poisson observed count is negative: {observed}")
    expected = expected_f
    if expected <= 0.0:
        p_value = 1.0 if k == 0 else 0.0
        z_score = 0.0 if k == 0 else math.inf
    else:
        lower = float(poisson.cdf(k, expected))
        upper = float(poisson.sf(k - 1, expected))
        p_value = min(1.0, 2.0 * min(lower, upper))
        z_score = (float(k) - expected) / math.sqrt(expected)
    return {
        "observed": float(k),
        "expected": float(expected),
        "z_score": float(z_score),
        "p_value": float(p_value),
        "passed": bool(p_value >= F0_6_POISSON_P_MIN),
    }


def _arm_poisson_tests(seed: int, dose: str, telemetry: dict[str, float]) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    for condition, observed_key, expected_key in (
        ("prophage", "prophage_observed", "prophage_expected_total"),
        ("sos", "sos_observed", "sos_expected_total"),
    ):
        label = f"seed {seed} {dose} {condition}"
        try:
            result = exact_two_sided_poisson(telemetry[observed_key], telemetry[expected_key])
        except ValueError as exc:
            failures.append(f"{label}: {exc}")
            continue
        rows.append({"seed": seed, "dose": dose, "condition": condition, **result})
        if not result["passed"]:
            failures.append(
                f"{label}: exact two-sided Poisson p={result['p_value']:.6g} "
                f"< {F0_6_POISSON_P_MIN} (z={result['z_score']:+.3f}, "
                f"observed={result['observed']:.0f}, expected={result['expected']:.4f})"
            )
    return rows, failures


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


def _pooled_poisson_rows(
    totals: dict[tuple[str, str], dict[str, float]],
) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    for (dose, condition), total in sorted(totals.items()):
        label = f"pooled {dose} {condition}"
        try:
            result = exact_two_sided_poisson(total["observed"], total["expected"])
        except ValueError as exc:
            failures.append(f"{label}: {exc}")
            continue
        rows.append({"seed": None, "dose": dose, "condition": condition, "pooled": True, **result})
        if not result["passed"]:
            failures.append(
                f"{label}: exact two-sided Poisson p={result['p_value']:.6g} "
                f"< {F0_6_POISSON_P_MIN} (z={result['z_score']:+.3f}, "
                f"observed={result['observed']:.0f}, expected={result['expected']:.4f})"
            )
    return rows, failures


def _accumulate_f0_6_poisson(
    seed: int,
    low: dict[str, float],
    high: dict[str, float],
    totals: dict[tuple[str, str], dict[str, float]],
) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    for dose, telemetry in (("1pM", low), ("1uM", high)):
        dose_rows, dose_failures = _arm_poisson_tests(seed, dose, telemetry)
        rows.extend(dose_rows)
        failures.extend(dose_failures)
        for condition in ("prophage", "sos"):
            totals[(dose, condition)]["observed"] += telemetry[f"{condition}_observed"]
            totals[(dose, condition)]["expected"] += telemetry[f"{condition}_expected_total"]
    return rows, failures


def _evaluate_f0_6_telemetry_pairs(
    telemetry_pairs: list[tuple[int, dict[str, float], dict[str, float]]],
    *,
    expected_seeds: tuple[int, ...],
    unit_test_attenuation: float | None,
    initial_failures: list[str] | None = None,
    additional_seen_seeds: set[int] | None = None,
) -> dict[str, Any]:
    failures: list[str] = list(initial_failures or [])
    pair_rows: list[dict[str, Any]] = []
    per_arm_poisson_rows: list[dict[str, Any]] = []
    seen_seeds: set[int] = set(additional_seen_seeds or set())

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
    silent_zero_hazard_arms = 0
    totals: dict[tuple[str, str], dict[str, float]] = {
        (dose, condition): {"observed": 0.0, "expected": 0.0}
        for dose in ("1pM", "1uM")
        for condition in ("prophage", "sos")
    }

    for seed, low, high in telemetry_pairs:
        seen_seeds.add(seed)
        row, silent, pair_fails = _evaluate_f0_6_pair(seed, low, high)
        pair_rows.append(row)
        silent_zero_hazard_arms += silent
        failures.extend(pair_fails)

        poisson_rows, poisson_fails = _accumulate_f0_6_poisson(seed, low, high, totals)
        per_arm_poisson_rows.extend(poisson_rows)
        failures.extend(poisson_fails)

        sum_nuc_1pm += low["prophage_nuclease_expected"]
        sum_sec_1pm += low["prophage_inducible_seconds"]
        sum_nuc_1um += high["prophage_nuclease_expected"]
        sum_sec_1um += high["prophage_inducible_seconds"]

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

    pooled_poisson_rows, pooled_fails = _pooled_poisson_rows(totals)
    failures.extend(pooled_fails)
    poisson_tests = {
        "method": "central doubled-tail exact two-sided Poisson",
        "minimum_p_value": F0_6_POISSON_P_MIN,
        "per_arm": per_arm_poisson_rows,
        "pooled": pooled_poisson_rows,
    }

    return {
        "gate": "F0-6",
        "passed": len(failures) == 0,
        "pair_count": len(pair_rows),
        "pairs": pair_rows,
        "pooled_h_nuclease_1pM": pooled_h_1pm,
        "pooled_h_nuclease_1uM": pooled_h_1um,
        "pooled_attenuation": pooled_attenuation,
        "poisson_tests": poisson_tests,
        "silent_zero_hazard_arms": silent_zero_hazard_arms,
        "unit_test_attenuation": unit_test_attenuation,
        "failures": failures,
    }


def evaluate_f0_6(
    pairs: list[tuple[int, str | Path, str | Path]],
    *,
    expected_seeds: tuple[int, ...] = tuple(range(20261201, 20261206)),
    unit_test_attenuation: float | None = None,
) -> dict[str, Any]:
    """Evaluate Gate F0-6: n=5 paired 1 pM vs 1 uM B12 shielding & exact count goodness-of-fit."""
    telemetry_pairs: list[tuple[int, dict[str, float], dict[str, float]]] = []
    extraction_failures: list[str] = []
    attempted_seeds: set[int] = set()
    for seed, path_1pm, path_1um in pairs:
        attempted_seeds.add(seed)
        try:
            low = _extract_f0_6_arm_telemetry(path_1pm)
            high = _extract_f0_6_arm_telemetry(path_1um)
        except ValueError as exc:
            extraction_failures.append(f"seed {seed}: {exc}")
            continue
        telemetry_pairs.append((seed, low, high))
    return _evaluate_f0_6_telemetry_pairs(
        telemetry_pairs,
        expected_seeds=expected_seeds,
        unit_test_attenuation=unit_test_attenuation,
        initial_failures=extraction_failures,
        additional_seen_seeds=attempted_seeds,
    )


def _f0_6_signed_arm_metrics(arm: dict[str, Any]) -> dict[str, float]:
    return {
        "termination_reason_code": float(arm["termination_reason_code"]),
        "prophage_nuclease_expected": float(arm["cumulative_prophage_nuclease_expected_events"]),
        "prophage_inducible_seconds": float(arm["cumulative_prophage_inducible_bacterium_seconds"]),
        "prophage_expected_total": float(arm["cumulative_prophage_expected_events_total"]),
        "prophage_observed": float(arm["cumulative_prophage_inductions"]),
        "sos_eligible_seconds": float(arm["cumulative_sos_eligible_bacterium_seconds"]),
        "sos_expected_total": float(arm["cumulative_sos_expected_events_total"]),
        "sos_observed": float(arm["cumulative_sos_inductions"]),
    }


def evaluate_f0_6_signed_diagnostics(
    payload: dict[str, Any],
    *,
    expected_seeds: tuple[int, ...] = tuple(range(20261201, 20261206)),
) -> dict[str, Any]:
    """Re-evaluate F0-6 from committed signed diagnostics without HDF5 artifacts."""
    f0_6 = payload.get("f0_6", payload)
    telemetry = f0_6["detailed_telemetry"]
    by_seed_dose: dict[tuple[int, str], dict[str, float]] = {}
    for arm in telemetry["arms"]:
        by_seed_dose[(int(arm["seed"]), str(arm["concentration_label"]))] = _f0_6_signed_arm_metrics(arm)
    pairs: list[tuple[int, dict[str, float], dict[str, float]]] = []
    failures: list[str] = []
    for seed in sorted({key[0] for key in by_seed_dose}):
        low = by_seed_dose.get((seed, "1pM"))
        high = by_seed_dose.get((seed, "1uM"))
        if low is None or high is None:
            failures.append(f"seed {seed}: incomplete signed 1pM/1uM telemetry pair")
            continue
        pairs.append((seed, low, high))
    result = _evaluate_f0_6_telemetry_pairs(
        pairs,
        expected_seeds=expected_seeds,
        unit_test_attenuation=float(telemetry["unit_test_attenuation"]),
        initial_failures=failures,
    )
    result["offline_source_schema"] = payload.get("schema")
    return result
