#!/usr/bin/env python3
"""Zero-AWS local Gates L1-L3 for the PR #636 Layer-1 mechanisms.

The harness uses the locally built implementation binary directly (never Docker,
AWS, ECR, or production manifests), applies the PR #632 exposed-stratum carbon
z-gradient and A5 anoxic-parity corrections, and writes an incremental JSON
ledger.  Existing complete HDF5 outputs may be reused only when their config
bytes match exactly.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from gut_ibm_tools.path_utils import (
    prepare_output_file,
    validate_input_path,
    write_json_file,
    write_text_file,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
for path in (str(REPO_ROOT), str(EXPERIMENTS_DIR)):
    if path not in sys.path:
        sys.path.insert(0, path)

from wave_f2.configs import _normalize_ptv2_job_config

import experiments.wave_f2.diagnostics.f2a_physics_ablation.run_f2a_physics_ablation as ablation

PATCH_AREA_MM2 = 0.09
PACKING_WARNING_PER_MM2 = 65000.0
STATIONARY_SLOPE_PER_H = 0.05
HORIZON_S = 86400.0
SUMMARY_INTERVAL_STEPS = 60  # hourly at bio_dt=60 s
CENTRAL_LAMBDA_RET_M = 30.0e-6
CENTRAL_PROBE_RADIUS_M = 3.0e-6
U_RET_VALUES = (1.0e-8, 3.0e-8, 1.0e-7, 3.0e-7)
PHI_ARREST_VALUES = (0.14, 0.25, 0.50)
L1_STRATA = ("Crypt", "ExposedDistal")
L1_REGIMES = ("anoxic", "tissue_robin_healthy_dtn")
L1_SUPPLIES = (0.25, 4.0)
ALL_STRATA = ("Crypt", "ExposedProximal", "ExposedDistal")
ALL_REGIMES = (
    "anoxic",
    "tissue_robin_healthy_dtn",
    "tissue_robin_antibiotic_dtn",
    "tissue_robin_inflamed_dtn",
)
ALL_SUPPLIES = (0.25, 0.5, 1.0, 2.0, 4.0)
MIDPOINT_SUPPLIES = (0.35, 0.71, 1.41, 2.83)
TAIL_STRUCTURES = (
    (15.0e-6, 3.0e-6),
    (60.0e-6, 3.0e-6),
    (30.0e-6, 2.0e-6),
    (30.0e-6, 5.0e-6),
)
CANARY_SEEDS = tuple(range(20262101, 20262121))


def load_ptv2_module() -> Any:
    import importlib.util

    path = REPO_ROOT / "scripts" / "generate_patch_table_v2_campaign.py"
    spec = importlib.util.spec_from_file_location("generate_patch_table_v2_campaign", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def supply_label(sm: float) -> str:
    return str(sm).replace(".", "p")


def coeff_label(value: float) -> str:
    return f"{value:.0e}".replace("+", "").replace("-", "m")


def base_config(stratum: str, regime: str, supply_mult: float, seed: int) -> dict[str, Any]:
    mod = load_ptv2_module()
    raw = mod._build_demographic_job(
        stratum,
        mod.GEOMETRY_STRATA[stratum],
        regime,
        mod.OXYGEN_REGIMES[regime],
        supply_mult,
        seed,
    )
    cfg = _normalize_ptv2_job_config(raw, bio_dt_s=60.0)
    if stratum.startswith("Exposed"):
        cfg["carbon_z_gradient"] = False
    if regime == "anoxic":
        cfg.update(
            {
                "oxygen.enabled": True,
                "oxygen.epithelial_conc": 0.0,
                "oxygen.luminal_boundary_conc": 0.0,
                "oxygen.z_gradient": False,
                "oxygen.metabolic_switch_enabled": True,
                "oxygen.q_consumption": 0.0,
                "oxygen.q_maintenance": 0.0,
                "oxygen.vbf_sink": 0.0,
            }
        )
    cfg["closure.enforce_reaction_clip"] = True
    cfg["closure.all_species_clip_to_flux_max"] = 1.0e-4
    cfg["closure.reaction_clip_tolerance_fraction"] = 1.0e-4
    return cfg


def apply_mechanisms(
    cfg: dict[str, Any],
    *,
    u_ret: float,
    phi_arrest: float,
    lambda_ret_m: float = CENTRAL_LAMBDA_RET_M,
    probe_radius_m: float = CENTRAL_PROBE_RADIUS_M,
) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    # This legacy matrix intentionally exercises the old retention + 3-D
    # volume-arrest mechanism pair.  The amended demographic base config now
    # carries the successor adhesion + projected-2d pair, which is mutually
    # exclusive with both legacy mechanisms in the strict C++ parser.
    for key in list(out):
        if (
            key == "mucosal_adhesion"
            or key.startswith("mucosal_adhesion.")
            or key == "space_limited_growth"
            or key.startswith("space_limited_growth.")
        ):
            del out[key]
    out.update(
        {
            "mucosal_retention.enabled": True,
            "mucosal_retention.inward_velocity_m_per_s": u_ret,
            "mucosal_retention.depth_m": lambda_ret_m,
            "space_limited_growth.enabled": True,
            "space_limited_growth.probe_radius_m": probe_radius_m,
            "space_limited_growth.arrest_volume_fraction": phi_arrest,
        }
    )
    return out


def configure_output(cfg: dict[str, Any], cell_id: str) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    out["total_time"] = HORIZON_S
    out["hdf5.enabled"] = True
    out["hdf5_file"] = f"{cell_id}.h5"
    out["hdf5.schedule.summary"] = SUMMARY_INTERVAL_STEPS
    out["hdf5.schedule.agents"] = 0
    out["hdf5.schedule.grid"] = 0
    out["hdf5.schedule.lineage"] = 0
    out["hdf5.schedule.genome"] = 0
    out["hdf5.schedule.provenance"] = 0
    return out


def serialize_config(cfg: dict[str, Any]) -> str:
    ordered: dict[str, Any] = {}
    if "oxygen.preset" in cfg:
        ordered["oxygen.preset"] = cfg["oxygen.preset"]
    for key in sorted(cfg):
        if key != "oxygen.preset":
            ordered[key] = cfg[key]
    return json.dumps(ordered, indent=2, sort_keys=False, allow_nan=False) + "\n"


def config_sha(cfg_text: str) -> str:
    return hashlib.sha256(cfg_text.encode()).hexdigest()


def complete_hdf5(path: Path) -> bool:
    return ablation._is_complete_hdf5(path)


def complete_horizon_hdf5(path: Path) -> bool:
    if not complete_hdf5(path):
        return False
    try:
        metrics = ablation.extract_hdf5_metrics(path)
    except (OSError, KeyError, ValueError):
        return False
    return metrics.get("termination_cause") == "horizon_reached"

def decode_scalar(value: Any) -> Any:
    arr = np.asarray(value)
    if arr.shape == ():
        return arr.item()
    return arr[0]


def max_clip_ratio(handle: h5py.File) -> tuple[float, bool]:
    max_ratio = 0.0
    strict_zero_violation = False
    for step_name in handle["summary"]:
        grp = handle["summary"][step_name]
        flux = grp.get("nutrient_flux")
        if flux is None or "reaction_clip_interval" not in flux:
            continue
        clip = np.asarray(flux["reaction_clip_interval"][()], dtype=float)
        scale = np.full_like(clip, 1.0e-18)
        for name in (
            "boundary_interval",
            "gradient_source_interval",
            "vbf_source_interval",
            "vbf_sink_interval",
            "agent_uptake_interval",
            "uptake_demand_interval",
            "maintenance_interval",
        ):
            if name in flux:
                vals = np.abs(np.asarray(flux[name][()], dtype=float))
                n = min(len(scale), len(vals))
                scale[:n] = np.maximum(scale[:n], vals[:n])
        ratio = np.abs(clip) / scale
        if len(ratio):
            max_ratio = max(max_ratio, float(np.max(ratio)))
        names = np.asarray(flux["species_names"][()]) if "species_names" in flux else np.empty((0, 0), dtype="S1")
        strict_zero_names = {"oxygen", "carbon", "carbon2", "siderophore", "iron", "ferric_enterobactin", "virion"}
        for idx in range(names.shape[0]):
            species_name = names[idx].tobytes().decode(errors="ignore").strip("\x00 ").lower()
            if species_name in strict_zero_names and idx < len(clip) and abs(float(clip[idx])) > 0.0:
                strict_zero_violation = True
    return max_ratio, strict_zero_violation


def extend_metrics(h5_path: Path) -> dict[str, Any]:
    metrics = ablation.extract_hdf5_metrics(h5_path)
    with h5py.File(h5_path, "r") as handle:
        summary = handle["summary"]
        last = summary[max(summary.keys())]
        chem = last.get("chem")
        negative_o2 = 0
        if chem is not None and "negative_o2_excursions_cumulative" in chem:
            negative_o2 = int(decode_scalar(chem["negative_o2_excursions_cumulative"]))
        cumulative_immigration = int(decode_scalar(last["events"]["cumulative_immigrations"]))
        clip_ratio, strict_zero_violation = max_clip_ratio(handle)
    mu = metrics.get("mu_gross_per_s")
    shed = metrics.get("shed_rate_per_s")
    finite_nonnegative_rates = (
        mu is not None
        and shed is not None
        and math.isfinite(float(mu))
        and math.isfinite(float(shed))
        and float(mu) >= 0.0
        and float(shed) >= 0.0
    )
    metrics.update(
        {
            "negative_o2_excursions": negative_o2,
            "cumulative_immigrations": cumulative_immigration,
            "max_clip_to_flux_ratio": clip_ratio,
            "strict_zero_clip_violation": strict_zero_violation,
            "finite_nonnegative_rates": finite_nonnegative_rates,
        }
    )
    return metrics


def prepare_external_directory(path: Path) -> Path:
    """Validate and create an external output directory via path_utils."""
    prepare_output_file(path / ".directory-probe")
    return path


def run_cell(
    workdir: Path,
    cell: dict[str, Any],
    binary: Path,
    *,
    reuse: bool,
    binary_sha256: str,
) -> dict[str, Any]:
    cell_id = str(cell["cell_id"])
    input_path = workdir / f"{cell_id}.json"
    h5_path = workdir / f"{cell_id}.h5"
    stdout_path = workdir / f"{cell_id}.stdout.txt"
    stderr_path = workdir / f"{cell_id}.stderr.txt"
    binary_sha_path = workdir / f"{cell_id}.binary.sha256"
    cfg_text = serialize_config(cell["config"])
    can_reuse = (
        reuse
        and input_path.exists()
        and input_path.read_text() == cfg_text
        and binary_sha_path.exists()
        and binary_sha_path.read_text().strip() == binary_sha256
        and complete_horizon_hdf5(h5_path)
    )
    timed_out = False
    if can_reuse:
        rc = 0
        wall_s = 0.0
        reused = True
    else:
        write_text_file(input_path, cfg_text, allow_external=True)
        # Remove any stale artifact from a prior run of this cell id before
        # executing: a failed or timed-out rerun must never leave a complete
        # HDF5 that a later resume could mistake for output of the new inputs.
        h5_path.unlink(missing_ok=True)
        mpiexec = os.environ.get("GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra")
        cmd = [mpiexec, "-n", "1", str(binary), str(input_path)]
        env = os.environ.copy()
        hwloc = Path.home() / ".config/gutibm/minimal_hwloc.xml"
        if hwloc.exists():
            env["HWLOC_XMLFILE"] = str(hwloc)
        start = time.monotonic()
        try:
            proc = subprocess.run(
                cmd,
                cwd=workdir,
                env=env,
                text=True,
                capture_output=True,
                timeout=7200,
                check=False,
            )
            stdout = proc.stdout
            stderr = proc.stderr
            rc = proc.returncode
        except subprocess.TimeoutExpired as exc:
            timed_out = True
            stdout = exc.stdout or ""
            stderr = exc.stderr or ""
            if isinstance(stdout, bytes):
                stdout = stdout.decode(errors="replace")
            if isinstance(stderr, bytes):
                stderr = stderr.decode(errors="replace")
            stderr += "\nlocal verification cell timed out after 7200 s\n"
            rc = 124
        wall_s = time.monotonic() - start
        reused = False
        write_text_file(stdout_path, stdout, allow_external=True)
        write_text_file(stderr_path, stderr, allow_external=True)
        write_text_file(binary_sha_path, binary_sha256 + "\n", allow_external=True)

    row: dict[str, Any] = {
        key: cell[key]
        for key in (
            "cell_id", "gate", "stratum", "oxygen_regime", "supply_mult", "seed",
            "u_ret", "phi_arrest", "lambda_ret_m", "probe_radius_m",
        )
        if key in cell
    }
    row.update(
        {
            "config_sha256": config_sha(cfg_text),
            "binary_sha256": binary_sha256,
            "returncode": rc,
            "wall_time_s": round(wall_s, 3),
            "reused": reused,
        }
    )
    if rc != 0 or not complete_hdf5(h5_path):
        stderr = stderr_path.read_text() if stderr_path.exists() else ""
        is_timeout = timed_out or "local verification cell timed out after 7200 s" in stderr
        row.update(
            {
                "termination_cause": "timeout_7200s" if is_timeout else "startup_error",
                "error": ablation._extract_error_line(stderr),
                "stationary_positive": False,
                "cell_pass": False,
                "failure_reasons": (
                    ["timeout_7200s"] if is_timeout else ["startup_or_output_error"]
                ),
            }
        )
        return row

    row.update(extend_metrics(h5_path))
    reasons = acceptance_failure_reasons(row)
    row["failure_reasons"] = reasons
    row["cell_pass"] = not reasons
    return row


def acceptance_failure_reasons(row: dict[str, Any]) -> list[str]:
    reasons: list[str] = []
    if row.get("termination_cause") != "horizon_reached":
        reasons.append("horizon_not_reached")
    if row.get("final_n") is None or int(row["final_n"]) < 20:
        reasons.append("final_population_below_20")
    if row.get("k_micro_cells") is None or float(row["k_micro_cells"]) < 20.0:
        reasons.append("terminal_window_mean_below_20")
    slope = row.get("terminal_window_log_slope_per_h")
    if slope is None or not math.isfinite(float(slope)) or abs(float(slope)) > STATIONARY_SLOPE_PER_H:
        reasons.append("nonstationary_terminal_window")
    k_micro = row.get("k_micro_per_mm2")
    if k_micro is None or float(k_micro) >= PACKING_WARNING_PER_MM2:
        reasons.append("packing_warning_or_missing_k")
    if not row.get("finite_nonnegative_rates"):
        reasons.append("invalid_growth_or_shedding_statistics")
    if int(row.get("negative_o2_excursions", 1)) != 0:
        reasons.append("negative_o2_excursions")
    if float(row.get("max_clip_to_flux_ratio", 1.0)) > 1.0e-4:
        reasons.append("clip_flux_above_1e_4")
    if int(row.get("cumulative_immigrations", 1)) != 0:
        reasons.append("nonzero_immigration")
    return reasons


def make_cell(
    *,
    gate: str,
    stratum: str,
    regime: str,
    supply_mult: float,
    seed: int,
    u_ret: float,
    phi_arrest: float,
    lambda_ret_m: float = CENTRAL_LAMBDA_RET_M,
    probe_radius_m: float = CENTRAL_PROBE_RADIUS_M,
) -> dict[str, Any]:
    cfg = base_config(stratum, regime, supply_mult, seed)
    cfg = apply_mechanisms(
        cfg,
        u_ret=u_ret,
        phi_arrest=phi_arrest,
        lambda_ret_m=lambda_ret_m,
        probe_radius_m=probe_radius_m,
    )
    cell_id = (
        f"{gate}_{stratum}_{regime}_s{supply_label(supply_mult)}_seed{seed}"
        f"_u{coeff_label(u_ret)}_p{supply_label(phi_arrest)}"
        f"_l{round(lambda_ret_m * 1e6)}_r{round(probe_radius_m * 1e6)}"
    )
    cell_id = cell_id.replace("tissue_robin_", "tr_")
    cfg = configure_output(cfg, cell_id)
    return {
        "cell_id": cell_id,
        "gate": gate,
        "stratum": stratum,
        "oxygen_regime": regime,
        "supply_mult": supply_mult,
        "seed": seed,
        "u_ret": u_ret,
        "phi_arrest": phi_arrest,
        "lambda_ret_m": lambda_ret_m,
        "probe_radius_m": probe_radius_m,
        "config": cfg,
    }


def build_l1_cells() -> list[dict[str, Any]]:
    return [
        make_cell(
            gate="l1",
            stratum=stratum,
            regime=regime,
            supply_mult=sm,
            seed=20262001,
            u_ret=u_ret,
            phi_arrest=phi,
        )
        for u_ret in U_RET_VALUES
        for phi in PHI_ARREST_VALUES
        for stratum in L1_STRATA
        for regime in L1_REGIMES
        for sm in L1_SUPPLIES
    ]


def inv_a2_rows(
    rows: list[dict[str, Any]],
    keys: tuple[str, ...] = ("u_ret", "phi_arrest"),
    *,
    exposed_stratum: str = "ExposedDistal",
) -> list[dict[str, Any]]:
    indexed = {}
    for row in rows:
        key = tuple(row.get(k) for k in keys) + (
            row["stratum"], row["oxygen_regime"], float(row["supply_mult"]), int(row["seed"])
        )
        indexed[key] = row
    out = []
    contexts = sorted({
        tuple(row.get(k) for k in keys) + (row["oxygen_regime"], float(row["supply_mult"]), int(row["seed"]))
        for row in rows
    })
    for context in contexts:
        prefix, regime, sm, seed = context[:len(keys)], context[len(keys)], context[len(keys) + 1], context[len(keys) + 2]
        crypt_key = tuple(prefix) + ("Crypt", regime, sm, seed)
        exposed_key = tuple(prefix) + (exposed_stratum, regime, sm, seed)
        crypt = indexed.get(crypt_key)
        exposed = indexed.get(exposed_key)
        status = "pass"
        if crypt is None or exposed is None:
            status = "missing_cell"
        elif crypt.get("k_micro_per_mm2") is None or exposed.get("k_micro_per_mm2") is None:
            status = "unevaluable"
        elif float(exposed["k_micro_per_mm2"]) + 1.0e-9 < float(crypt["k_micro_per_mm2"]):
            status = "violation"
        out.append(
            {
                "context": list(context),
                "oxygen_regime": regime,
                "supply_mult": sm,
                "seed": seed,
                "crypt_k_micro_per_mm2": None if crypt is None else crypt.get("k_micro_per_mm2"),
                "exposed_k_micro_per_mm2": None if exposed is None else exposed.get("k_micro_per_mm2"),
                "status": status,
            }
        )
    return out


def reevaluate_row_acceptance(row: dict[str, Any]) -> dict[str, Any]:
    if row.get("returncode") == 0 and row.get("termination_cause") != "startup_error":
        reasons = acceptance_failure_reasons(row)
        row["failure_reasons"] = reasons
        row["cell_pass"] = not reasons
    return row


def l3_canary_row_pass(row: dict[str, Any]) -> bool:
    slope = row.get("terminal_window_log_slope_per_h")
    k_micro = row.get("k_micro_per_mm2")
    return (
        row.get("termination_cause") == "horizon_reached"
        and row.get("final_n") is not None
        and int(row["final_n"]) >= 20
        and row.get("k_micro_cells") is not None
        and float(row["k_micro_cells"]) >= 20.0
        and slope is not None
        and math.isfinite(float(slope))
        and abs(float(slope)) <= STATIONARY_SLOPE_PER_H
        and k_micro is not None
        and float(k_micro) < PACKING_WARNING_PER_MM2
    )


def summarize_l3_canary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    gate_rows = [row for row in rows if row.get("gate") == "l3_canary"]
    return {
        "cell_count": len(gate_rows),
        "passing_cell_count": sum(1 for row in gate_rows if l3_canary_row_pass(row)),
        "all_pass": bool(gate_rows) and all(l3_canary_row_pass(row) for row in gate_rows),
        "criterion": "RFC horizon/positivity/stationarity/packing canary subset",
    }


def summarize_l2_inv_a2(rows: list[dict[str, Any]]) -> dict[str, Any]:
    primary = [row for row in rows if row.get("gate") == "l2"]
    out = {}
    all_pass = bool(primary)
    for exposed in ("ExposedProximal", "ExposedDistal"):
        comparisons = inv_a2_rows(primary, exposed_stratum=exposed)
        statuses = [row["status"] for row in comparisons]
        pass_count = sum(1 for status in statuses if status == "pass")
        out[exposed] = {
            "comparison_count": len(comparisons),
            "pass_count": pass_count,
            "all_pass": len(comparisons) == 20 and pass_count == 20,
            "comparisons": comparisons,
        }
        all_pass = all_pass and out[exposed]["all_pass"]
    out["all_pass"] = all_pass
    return out


def endpoint_supply_response(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    primary = [row for row in rows if row.get("gate") == "l2"]
    out = []
    contexts = sorted({
        (row["stratum"], row["oxygen_regime"], int(row["seed"]))
        for row in primary
    })
    indexed = {
        (row["stratum"], row["oxygen_regime"], int(row["seed"]), float(row["supply_mult"])): row
        for row in primary
    }
    for stratum, regime, seed in contexts:
        low = indexed.get((stratum, regime, seed, 0.25))
        high = indexed.get((stratum, regime, seed, 4.0))
        low_k = None if low is None else low.get("k_micro_per_mm2")
        high_k = None if high is None else high.get("k_micro_per_mm2")
        ratio = None
        if low_k is not None and high_k is not None and float(low_k) > 0.0:
            ratio = float(high_k) / float(low_k)
        out.append({
            "stratum": stratum,
            "oxygen_regime": regime,
            "seed": seed,
            "k_s0p25_per_mm2": low_k,
            "k_s4p0_per_mm2": high_k,
            "endpoint_ratio_s4_over_s0p25": ratio,
            "endpoint_monotone_increasing": None if ratio is None else bool(ratio >= 1.0),
        })
    return out

def write_ledger(path: Path, rows: list[dict[str, Any]], extra: dict[str, Any]) -> None:
    payload = {
        "schema": "wave_f2_layer1_l1_l3_local_verification_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "rows": rows,
        **extra,
    }
    write_json_file(path, payload, indent=2, allow_external=True)


def execute_cells(
    cells: list[dict[str, Any]],
    *,
    workdir: Path,
    binary: Path,
    ledger: Path,
    workers: int,
    reuse: bool,
    prior_rows: list[dict[str, Any]],
    extra: dict[str, Any],
) -> list[dict[str, Any]]:
    binary_sha256 = hashlib.sha256(binary.read_bytes()).hexdigest()
    prior_by_key = {
        (row.get("cell_id"), row.get("config_sha256")): row
        for row in prior_rows
        if row.get("binary_sha256") == binary_sha256
    }
    rows = []
    cells_to_run = []
    for cell in cells:
        probe_text = serialize_config(cell["config"])
        key = (str(cell["cell_id"]), config_sha(probe_text))
        prior_row = prior_by_key.get(key)
        if (
            reuse
            and prior_row is not None
            and prior_row.get("returncode") == 0
            and prior_row.get("termination_cause") == "horizon_reached"
        ):
            rows.append(reevaluate_row_acceptance(copy.deepcopy(prior_row)))
        else:
            cells_to_run.append(cell)
    skipped = len(rows)
    if skipped:
        print(f"[resume] reusing {skipped} complete ledger rows", flush=True)
    prepare_external_directory(workdir)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(
                run_cell,
                workdir,
                cell,
                binary,
                reuse=reuse,
                binary_sha256=binary_sha256,
            ): cell
            for cell in cells_to_run
        }
        for future in concurrent.futures.as_completed(futures):
            row = future.result()
            rows.append(row)
            write_ledger(ledger, merge_stage_rows(prior_rows, rows), extra)
            print(
                f"[{row['gate']}] {row['cell_id']}: pass={row.get('cell_pass')} "
                f"cause={row.get('termination_cause')} wall={row.get('wall_time_s')}s",
                flush=True,
            )
    return rows


def analyze_l1(rows: list[dict[str, Any]]) -> dict[str, Any]:
    l1 = [row for row in rows if row.get("gate") == "l1"]
    inv_rows = inv_a2_rows(l1)
    pairs = []
    for u_idx, u_ret in enumerate(U_RET_VALUES):
        for p_idx, phi in enumerate(PHI_ARREST_VALUES):
            pair_rows = [
                row for row in l1
                if math.isclose(float(row["u_ret"]), u_ret)
                and math.isclose(float(row["phi_arrest"]), phi)
            ]
            cells_pass = bool(pair_rows) and all(row.get("cell_pass") for row in pair_rows)
            pair_inv_rows = inv_a2_rows(pair_rows)
            pair_inv_by_context = {
                (row["oxygen_regime"], float(row["supply_mult"])): row["status"]
                for row in pair_inv_rows
            }
            inv_statuses = [
                pair_inv_by_context.get((regime, sm), "missing_cell")
                for regime in L1_REGIMES
                for sm in L1_SUPPLIES
            ]
            inv_pass = all(status == "pass" for status in inv_statuses)
            pairs.append(
                {
                    "u_ret": u_ret,
                    "phi_arrest": phi,
                    "u_index": u_idx,
                    "phi_index": p_idx,
                    "cell_count": len(pair_rows),
                    "passing_cell_count": sum(1 for row in pair_rows if row.get("cell_pass")),
                    "all_cells_pass": cells_pass,
                    "inv_a2_statuses": inv_statuses,
                    "inv_a2_pass": inv_pass,
                    "candidate_pass": cells_pass and inv_pass,
                }
            )
    passing = {(p["u_index"], p["phi_index"]) for p in pairs if p["candidate_pass"]}
    components: list[set[tuple[int, int]]] = []
    unseen = set(passing)
    while unseen:
        start = unseen.pop()
        comp = {start}
        stack = [start]
        while stack:
            node = stack.pop()
            x, y = node
            for nb in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
                if nb in unseen:
                    unseen.remove(nb)
                    comp.add(nb)
                    stack.append(nb)
        components.append(comp)
    components.sort(key=len, reverse=True)
    largest = components[0] if components else set()
    plateau_pass = len(largest) >= 3
    selected = None
    if plateau_pass:
        def score(pair: tuple[int, int]) -> tuple[int, float, int, int]:
            x, y = pair
            neighbors = sum((nb in largest) for nb in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)))
            center_distance = abs(x - 1.5) + abs(y - 1.0)
            return (neighbors, -center_distance, -x, -y)
        chosen = max(largest, key=score)
        selected = next(
            p for p in pairs if (p["u_index"], p["phi_index"]) == chosen
        )
    return {
        "u_ret_values": list(U_RET_VALUES),
        "phi_arrest_values": list(PHI_ARREST_VALUES),
        "coefficient_pairs": pairs,
        "inv_a2_comparisons": inv_rows,
        "passing_component_sizes": sorted((len(c) for c in components), reverse=True),
        "largest_contiguous_plateau_size": len(largest),
        "plateau_pass": plateau_pass,
        "selected_coefficients": (
            None if selected is None
            else {
                "u_ret": selected["u_ret"],
                "phi_arrest": selected["phi_arrest"],
                "lambda_ret_m": CENTRAL_LAMBDA_RET_M,
                "probe_radius_m": CENTRAL_PROBE_RADIUS_M,
            }
        ),
        "selection_rule": (
            "largest edge-connected passing component in the widened 4x3 grid; "
            "size >=3 required; center-most pair with the most passing edge neighbors selected"
        ),
    }


def build_l2_cells(selected: dict[str, Any]) -> list[dict[str, Any]]:
    cells = [
        make_cell(
            gate="l2",
            stratum=stratum,
            regime=regime,
            supply_mult=sm,
            seed=20262001,
            u_ret=float(selected["u_ret"]),
            phi_arrest=float(selected["phi_arrest"]),
        )
        for stratum in ALL_STRATA
        for regime in ALL_REGIMES
        for sm in ALL_SUPPLIES
    ]
    cells.extend(
        make_cell(
            gate="l2_midpoint",
            stratum="ExposedProximal",
            regime="tissue_robin_healthy_dtn",
            supply_mult=sm,
            seed=20262001,
            u_ret=float(selected["u_ret"]),
            phi_arrest=float(selected["phi_arrest"]),
        )
        for sm in MIDPOINT_SUPPLIES
    )
    return cells


def build_tail_cells(selected: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        make_cell(
            gate="l2_tail",
            stratum=stratum,
            regime=regime,
            supply_mult=sm,
            seed=20262001,
            u_ret=float(selected["u_ret"]),
            phi_arrest=float(selected["phi_arrest"]),
            lambda_ret_m=lambda_ret,
            probe_radius_m=probe_radius,
        )
        for lambda_ret, probe_radius in TAIL_STRUCTURES
        for stratum in L1_STRATA
        for regime in L1_REGIMES
        for sm in L1_SUPPLIES
    ]


def build_l3_cells(selected: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        make_cell(
            gate="l3_canary",
            stratum="ExposedDistal",
            regime="anoxic",
            supply_mult=0.25,
            seed=seed,
            u_ret=float(selected["u_ret"]),
            phi_arrest=float(selected["phi_arrest"]),
        )
        for seed in CANARY_SEEDS
    ]


def merge_stage_rows(
    prior_rows: list[dict[str, Any]],
    stage_rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Merge newly executed stage rows without dropping rows from earlier gates."""
    merged = {
        (row.get("cell_id"), row.get("config_sha256")): copy.deepcopy(row)
        for row in prior_rows
    }
    for row in stage_rows:
        merged[(row.get("cell_id"), row.get("config_sha256"))] = copy.deepcopy(row)
    return list(merged.values())


def summarize_gate(rows: list[dict[str, Any]], gate: str) -> dict[str, Any]:
    gate_rows = [row for row in rows if row.get("gate") == gate]
    failure_counts: dict[str, int] = {}
    for row in gate_rows:
        for reason in row.get("failure_reasons", ["unprocessed"]):
            failure_counts[reason] = failure_counts.get(reason, 0) + 1
    return {
        "cell_count": len(gate_rows),
        "passing_cell_count": sum(1 for row in gate_rows if row.get("cell_pass")),
        "all_pass": bool(gate_rows) and all(row.get("cell_pass") for row in gate_rows),
        "failure_counts": dict(sorted(failure_counts.items())),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--no-reuse", action="store_true")
    parser.add_argument("--stage", choices=("l1", "all"), default="l1")
    args = parser.parse_args()

    extra: dict[str, Any] = {
        "binary": str(args.binary),
        "binary_sha256": hashlib.sha256(args.binary.read_bytes()).hexdigest(),
        "horizon_s": HORIZON_S,
        "acceptance": {
            "packing_warning_per_mm2": PACKING_WARNING_PER_MM2,
            "stationary_abs_dlnN_dt_per_h": STATIONARY_SLOPE_PER_H,
            "patch_area_mm2": PATCH_AREA_MM2,
            "terminal_window_start_s": ablation.TERMINAL_WINDOW_START_S,
        },
    }
    # Canonicalize CLI paths up front: the simulator runs with cwd=workdir, so
    # relative config/binary paths would otherwise resolve one directory too
    # deep, and unvalidated CLI paths must not reach filesystem operations.
    # The ledger is deliberately NOT resolve()d: write_json_file's overwrite
    # guard must see the operator-supplied path itself so a symlinked ledger
    # in a shared directory is refused rather than silently followed.
    args.workdir = args.workdir.resolve()
    args.binary = validate_input_path(args.binary)

    rows: list[dict[str, Any]] = []
    if args.ledger.exists() and not args.no_reuse:
        try:
            prior = json.loads(validate_input_path(args.ledger).read_text())
            rows = list(prior.get("rows", []))
        except json.JSONDecodeError:
            rows = []
    write_ledger(args.ledger, rows, extra)

    print(f"[l1] executing {len(build_l1_cells())} arms", flush=True)
    rows = execute_cells(
        build_l1_cells(),
        workdir=args.workdir,
        binary=args.binary.resolve(),
        ledger=args.ledger,
        workers=args.workers,
        reuse=not args.no_reuse,
        prior_rows=rows,
        extra=extra,
    )
    rows = [reevaluate_row_acceptance(row) for row in rows]
    l1_analysis = analyze_l1(rows)
    extra["l1_analysis"] = l1_analysis
    write_ledger(args.ledger, rows, extra)
    print(json.dumps({"l1_plateau_pass": l1_analysis["plateau_pass"], "selected": l1_analysis["selected_coefficients"]}, indent=2), flush=True)

    if args.stage == "l1" or not l1_analysis["plateau_pass"]:
        return 0 if l1_analysis["plateau_pass"] else 1

    selected = l1_analysis["selected_coefficients"]
    assert selected is not None
    for label, builder in (
        ("l2", build_l2_cells),
        ("l2_tail", build_tail_cells),
        ("l3", build_l3_cells),
    ):
        cells = builder(selected)
        print(f"[{label}] executing {len(cells)} arms", flush=True)
        stage_rows = execute_cells(
            cells,
            workdir=args.workdir,
            binary=args.binary.resolve(),
            ledger=args.ledger,
            workers=args.workers,
            reuse=not args.no_reuse,
            prior_rows=rows,
            extra=extra,
        )
        rows = merge_stage_rows(rows, stage_rows)
        extra[f"{label}_summary"] = summarize_gate(rows, "l2_midpoint" if label == "l2" else label)
        if label == "l2":
            rows = [reevaluate_row_acceptance(row) for row in rows]
            extra["l2_primary_summary"] = summarize_gate(rows, "l2")
            extra["l2_midpoint_summary"] = summarize_gate(rows, "l2_midpoint")
            extra["l2_inv_a2"] = summarize_l2_inv_a2(rows)
            extra["l2_endpoint_supply_response"] = endpoint_supply_response(rows)
        if label == "l3":
            extra["l3_canary_summary"] = summarize_l3_canary(rows)
        write_ledger(args.ledger, rows, extra)

    overall = {
        "l1": bool(l1_analysis["plateau_pass"]),
        "l2_primary": extra.get("l2_primary_summary", {}).get("all_pass", False),
        "l2_midpoints": extra.get("l2_midpoint_summary", {}).get("all_pass", False),
        "l2_inv_a2": extra.get("l2_inv_a2", {}).get("all_pass", False),
        "l3_canary": extra.get("l3_canary_summary", {}).get("all_pass", False),
    }
    overall["all_l1_l3_pass"] = all(overall.values())
    extra["overall_l1_l3"] = overall
    write_ledger(args.ledger, rows, extra)
    print(json.dumps(overall, indent=2), flush=True)
    return 0 if overall["all_l1_l3_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
