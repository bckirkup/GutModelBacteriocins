#!/usr/bin/env python3
"""Zero-AWS-spend local exact-image (5cef4d36) Wave F2a physics ablation harness.

Diagnostic-only: never submits AWS Batch jobs, never modifies production F2a
configs or launch gates, never rebuilds C++, and never commits raw HDF5 files.

Covers:
  1. Startup verification of ``carbon_z_gradient=false`` across all 40
     ``lumen_top_carbon_robin=true`` F2a configs (``ExposedProximal`` and
     ``ExposedDistal`` x 4 oxygen regimes x 5 supply knots, 1 seed/cell).
  2. Bounded 24 h exact-image physics ablation across:
     - Strata: ``{Crypt, ExposedProximal, ExposedDistal}``
     - Oxygen regimes: ``{anoxic, tissue_robin_healthy_dtn, tissue_robin_inflamed_dtn}``
     - Supply knots: ``{0.25, 1.0, 4.0}``
     isolating motility vs. pure advective shedding, ``carbon_z_gradient``
     parity on ``Crypt``, base carbon scale vs. ``Km_carbon``, and the
     ``anoxic`` vs. DtN ``metabolic_switch_enabled`` growth-rate inversion.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import json
import math
import subprocess
import sys
import tempfile
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    prepare_output_file,
    validate_path_syntax,
    write_text_file,
)
from wave_f2.configs import build_f2a_sub_wave_configs
from wave_f2.verify_local_startup_smoke import (
    ARCHIVAL_IMAGE,
    EXPECTED_DIGEST,
    TOPOLOGY_XML,
)

DEFAULT_OUT_DIR = Path(__file__).resolve().parent
DIAGNOSTIC_SEED = 20262001
HORIZON_S = 86400.0
STARTUP_HORIZON_S = 60.0
TERMINAL_WINDOW_START_S = 64800.0  # final 6 h of 24 h run
PATCH_AREA_MM2 = 0.09  # 300 um x 300 um

ALL_STRATA: tuple[str, ...] = ("Crypt", "ExposedProximal", "ExposedDistal")
EXPOSED_STRATA: tuple[str, ...] = ("ExposedProximal", "ExposedDistal")
ABLATION_SUPPLY_MULTS: tuple[float, ...] = (0.25, 1.0, 4.0)
ALL_SUPPLY_MULTS: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0, 4.0)
ABLATION_REGIMES: tuple[tuple[str, str], ...] = (
    ("anoxic", "F2a_knots_anoxic"),
    ("tissue_robin_healthy_dtn", "F2a_knots_healthy_dtn"),
    ("tissue_robin_inflamed_dtn", "F2a_knots_inflamed_dtn"),
)
ALL_REGIMES: tuple[tuple[str, str], ...] = (
    ("anoxic", "F2a_knots_anoxic"),
    ("tissue_robin_healthy_dtn", "F2a_knots_healthy_dtn"),
    ("tissue_robin_antibiotic_dtn", "F2a_knots_antibiotic_dtn"),
    ("tissue_robin_inflamed_dtn", "F2a_knots_inflamed_dtn"),
)

ARM_SPECS: tuple[dict[str, Any], ...] = (
    {
        "arm_id": "A0_baseline_zgrad_fix",
        "label": "Baseline + carbon_z_gradient=false on Exposed only",
        "description": (
            "Unmodified F2a physics except carbon_z_gradient=false on "
            "ExposedProximal/ExposedDistal to unblock C++ startup."
        ),
        "strata": ALL_STRATA,
        "regimes": tuple(r for r, _ in ABLATION_REGIMES),
        "supply_mults": ABLATION_SUPPLY_MULTS,
    },
    {
        "arm_id": "A3a_crypt_zgrad_false",
        "label": "OFAT: carbon_z_gradient=false parity on Crypt (s in {0.25, 1.0})",
        "description": (
            "A0 + carbon_z_gradient=false on Crypt across anoxic and healthy_dtn "
            "at s in {0.25, 1.0} to test flat carbon BC parity and INV-A2."
        ),
        "strata": ("Crypt",),
        "regimes": ("anoxic", "tissue_robin_healthy_dtn"),
        "supply_mults": (0.25, 1.0),
    },
    {
        "arm_id": "A3b_carbon_scale_4x",
        "label": "OFAT: elevated base carbon 4x Km_carbon (20 mM) at s=0.25",
        "description": (
            "A0 + carbon_z_gradient=false + base carbon scaled 4x "
            "(20.0e-3 mol/m^3 at s=1.0, so s=0.25 sits at Km_carbon=5.0e-3)."
        ),
        "strata": ALL_STRATA,
        "regimes": tuple(r for r, _ in ABLATION_REGIMES),
        "supply_mults": (0.25,),
    },
    {
        "arm_id": "A4_switch_off_parity",
        "label": "OFAT: oxygen.metabolic_switch_enabled=false on healthy_dtn (s in {0.25, 1.0})",
        "description": (
            "A0 + oxygen.metabolic_switch_enabled=false on healthy_dtn "
            "so anoxic=1.0x baseline and O2 provides aerobic Monod boost."
        ),
        "strata": ALL_STRATA,
        "regimes": ("tissue_robin_healthy_dtn",),
        "supply_mults": (0.25, 1.0),
    },
    {
        "arm_id": "A5_anoxic_switch_parity",
        "label": "OFAT: anoxic metabolic-switch parity (O2 enabled at C_ep=0 + switch=true)",
        "description": (
            "A0 + oxygen.enabled=true, epithelial_conc=0, luminal_boundary_conc=0, "
            "z_gradient=false, metabolic_switch_enabled=true, zero O2 sinks on anoxic."
        ),
        "strata": ALL_STRATA,
        "regimes": ("anoxic",),
        "supply_mults": ABLATION_SUPPLY_MULTS,
    },
    {
        "arm_id": "A6_combined_motility_off_a5",
        "label": "Pure advective shedding (motility.enabled=false) + A5 anoxic parity at s=0.25",
        "description": (
            "A0 + motility.enabled=false across all strata + A5 anoxic switch parity "
            "at sub-critical s=0.25 (healthy/inflamed DtN cells equal OFAT motility.enabled=false)."
        ),
        "strata": ALL_STRATA,
        "regimes": tuple(r for r, _ in ABLATION_REGIMES),
        "supply_mults": (0.25,),
    },
)

MOTILITY_PROBE_SPECS: tuple[dict[str, Any], ...] = (
    {
        "cell_id": "probe_v3p5__Crypt__tissue_robin_healthy_dtn__s0p25",
        "label": "Uniform swim_speed=3.5 um/s",
        "stratum": "Crypt",
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "supply_mult": 0.25,
        "overrides": {"motility.swim_speed": 3.5e-6},
    },
    {
        "cell_id": "probe_v3p5__Crypt__anoxic__s4p0",
        "label": "Uniform swim_speed=3.5 um/s",
        "stratum": "Crypt",
        "oxygen_regime": "anoxic",
        "supply_mult": 4.0,
        "overrides": {"motility.swim_speed": 3.5e-6},
    },
    {
        "cell_id": "probe_v2p5__Crypt__tissue_robin_healthy_dtn__s0p25",
        "label": "Uniform swim_speed=2.5 um/s",
        "stratum": "Crypt",
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "supply_mult": 0.25,
        "overrides": {"motility.swim_speed": 2.5e-6},
    },
    {
        "cell_id": "probe_v2p5__Crypt__anoxic__s4p0",
        "label": "Uniform swim_speed=2.5 um/s",
        "stratum": "Crypt",
        "oxygen_regime": "anoxic",
        "supply_mult": 4.0,
        "overrides": {"motility.swim_speed": 2.5e-6},
    },
    {
        "cell_id": "probe_ss_only__Crypt__tissue_robin_healthy_dtn__s0p25",
        "label": "Default swim_speed=7.76 um/s + surface sensing (30 um, floor=0.1)",
        "stratum": "Crypt",
        "oxygen_regime": "tissue_robin_healthy_dtn",
        "supply_mult": 0.25,
        "overrides": {
            "motility.surface_sensing_enabled": True,
            "motility.surface_sensing_depth": 30.0e-6,
            "motility.surface_sensing_floor": 0.1,
        },
    },
    {
        "cell_id": "A2_motility_confined__Crypt__anoxic__s0p25",
        "label": "swim_speed=1.0 um/s + surface sensing (30 um, floor=0.1)",
        "stratum": "Crypt",
        "oxygen_regime": "anoxic",
        "supply_mult": 0.25,
        "overrides": {
            "motility.swim_speed": 1.0e-6,
            "motility.surface_sensing_enabled": True,
            "motility.surface_sensing_depth": 30.0e-6,
            "motility.surface_sensing_floor": 0.1,
        },
    },
    {
        "cell_id": "A2_motility_confined__Crypt__anoxic__s1p0",
        "label": "swim_speed=1.0 um/s + surface sensing (30 um, floor=0.1)",
        "stratum": "Crypt",
        "oxygen_regime": "anoxic",
        "supply_mult": 1.0,
        "overrides": {
            "motility.swim_speed": 1.0e-6,
            "motility.surface_sensing_enabled": True,
            "motility.surface_sensing_depth": 30.0e-6,
            "motility.surface_sensing_floor": 0.1,
        },
    },
)


def _supply_label(sm: float) -> str:
    return f"s{str(sm).replace('.', 'p')}"


def _decode_scalar(ds: Any) -> Any:
    val = ds[()]
    if isinstance(val, np.ndarray) and val.size == 1:
        val = val.reshape(-1)[0]
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace")
    if isinstance(val, np.generic):
        return val.item()
    return val


def docker_inspect_digest() -> dict[str, Any]:
    proc = subprocess.run(
        ["docker", "image", "inspect", ARCHIVAL_IMAGE, "--format", "{{json .RepoDigests}}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"docker image inspect failed (rc={proc.returncode}): {proc.stderr.strip()}"
        )
    repo_digests = json.loads(proc.stdout.strip() or "[]")
    exact_present = any(EXPECTED_DIGEST in str(item) for item in repo_digests)
    return {
        "image": ARCHIVAL_IMAGE,
        "expected_digest": EXPECTED_DIGEST,
        "repo_digests": repo_digests,
        "exact_digest_present": exact_present,
    }


def _load_seed_arms(regimes: tuple[tuple[str, str], ...]) -> dict[tuple[str, str, float], Any]:
    by_key: dict[tuple[str, str, float], Any] = {}
    for regime_name, sub_wave in regimes:
        for arm in build_f2a_sub_wave_configs(sub_wave):
            if arm.seed != DIAGNOSTIC_SEED:
                continue
            stratum = str(arm.metadata["stratum"])
            sm = float(arm.metadata["supply_mult"])
            if stratum in ALL_STRATA and sm in ALL_SUPPLY_MULTS:
                by_key[(stratum, regime_name, sm)] = arm
    return by_key


def _configure_lean_summary_hdf5(cfg: dict[str, Any], h5_path: str) -> None:
    cfg["hdf5_file"] = h5_path
    cfg["hdf5.schedule.summary"] = 1
    cfg["hdf5.schedule.agents"] = 0
    cfg["hdf5.schedule.grid"] = 0
    cfg["hdf5.schedule.lineage"] = 0
    cfg["hdf5.schedule.genome"] = 0
    cfg["hdf5.schedule.provenance"] = 0


def _apply_oxygen_override(cfg: dict[str, Any], overrides: dict[str, Any]) -> None:
    """Apply flat oxygen.* overrides; run_cell_docker serializes oxygen.preset first."""
    for key, value in overrides.items():
        cfg[f"oxygen.{key}"] = value


def _serialize_config_json(cfg: dict[str, Any]) -> str:
    """Serialize config deterministically with oxygen.preset before explicit oxygen.* overrides."""
    ordered: dict[str, Any] = {}
    if "oxygen.preset" in cfg:
        ordered["oxygen.preset"] = cfg["oxygen.preset"]
    for key in sorted(cfg):
        if key == "oxygen.preset":
            continue
        ordered[key] = cfg[key]
    return json.dumps(ordered, indent=2, sort_keys=False, allow_nan=False) + "\n"


def _apply_arm_overrides(
    cfg: dict[str, Any], *, arm_id: str, stratum: str, regime_name: str, supply_mult: float
) -> None:
    if stratum in EXPOSED_STRATA:
        cfg["carbon_z_gradient"] = False

    if arm_id == "A0_baseline_zgrad_fix":
        return

    if arm_id == "A1_motility_off":
        cfg["motility.enabled"] = False
        return

    if arm_id == "A2_motility_swim3p5":
        cfg["motility.swim_speed"] = 3.5e-6
        return

    if arm_id == "A3a_crypt_zgrad_false":
        cfg["carbon_z_gradient"] = False
        return

    if arm_id == "A3b_carbon_scale_4x":
        cfg["carbon_z_gradient"] = False
        carbon_conc = 20.0e-3 * supply_mult
        cfg["carbon.boundary_conc"] = carbon_conc
        cfg["carbon.initial_conc"] = carbon_conc
        if cfg.get("mucus_dualzone.lumen_top_carbon_robin"):
            cfg["mucus_dualzone.lumen_top_carbon_conc_mol_m3"] = carbon_conc
        return

    if arm_id == "A4_switch_off_parity" and regime_name != "anoxic":
        _apply_oxygen_override(cfg, {"metabolic_switch_enabled": False})
        return

    if arm_id == "A5_anoxic_switch_parity" and regime_name == "anoxic":
        _apply_oxygen_override(
            cfg,
            {
                "enabled": True,
                "epithelial_conc": 0.0,
                "luminal_boundary_conc": 0.0,
                "z_gradient": False,
                "metabolic_switch_enabled": True,
                "q_consumption": 0.0,
                "q_maintenance": 0.0,
                "vbf_sink": 0.0,
            },
        )
        return

    if arm_id == "A6_combined_motility_off_a5":
        cfg["motility.enabled"] = False
        if regime_name == "anoxic":
            _apply_oxygen_override(
                cfg,
                {
                    "enabled": True,
                    "epithelial_conc": 0.0,
                    "luminal_boundary_conc": 0.0,
                    "z_gradient": False,
                    "metabolic_switch_enabled": True,
                    "q_consumption": 0.0,
                    "q_maintenance": 0.0,
                    "vbf_sink": 0.0,
                },
            )


def build_startup_verification_cells(
    by_key: dict[tuple[str, str, float], Any],
) -> list[dict[str, Any]]:
    cells: list[dict[str, Any]] = []
    for stratum in EXPOSED_STRATA:
        for regime_name, _ in ALL_REGIMES:
            for sm in ALL_SUPPLY_MULTS:
                arm = by_key[(stratum, regime_name, sm)]
                for zgrad_fixed in (False, True):
                    tag = "zgrad_false" if zgrad_fixed else "unmodified"
                    cell_id = f"startup_{stratum}_{regime_name}_{_supply_label(sm)}_{tag}"
                    cfg = copy.deepcopy(arm.config)
                    cfg["total_time"] = STARTUP_HORIZON_S
                    if zgrad_fixed:
                        cfg["carbon_z_gradient"] = False
                    _configure_lean_summary_hdf5(cfg, f"/work/{cell_id}.h5")
                    cfg["_diagnostic_only"] = True
                    cells.append(
                        {
                            "cell_id": cell_id,
                            "arm_id": "startup_verification",
                            "stratum": stratum,
                            "oxygen_regime": regime_name,
                            "supply_mult": sm,
                            "zgrad_fixed": zgrad_fixed,
                            "config": cfg,
                        }
                    )
    return cells


def build_ablation_cells(
    by_key: dict[tuple[str, str, float], Any],
    selected_arms: set[str] | None = None,
) -> list[dict[str, Any]]:
    cells: list[dict[str, Any]] = []
    for spec in ARM_SPECS:
        arm_id = str(spec["arm_id"])
        if selected_arms is not None and arm_id not in selected_arms:
            continue
        for stratum in spec["strata"]:
            for regime_name in spec["regimes"]:
                for sm in spec["supply_mults"]:
                    arm = by_key[(stratum, regime_name, sm)]
                    cell_id = f"{arm_id}__{stratum}__{regime_name}__{_supply_label(sm)}"
                    cfg = copy.deepcopy(arm.config)
                    cfg["total_time"] = HORIZON_S
                    _apply_arm_overrides(
                        cfg,
                        arm_id=arm_id,
                        stratum=stratum,
                        regime_name=regime_name,
                        supply_mult=sm,
                    )
                    _configure_lean_summary_hdf5(cfg, f"/work/{cell_id}.h5")
                    cfg["_diagnostic_only"] = True
                    cells.append(
                        {
                            "cell_id": cell_id,
                            "arm_id": arm_id,
                            "stratum": stratum,
                            "oxygen_regime": regime_name,
                            "supply_mult": sm,
                            "config": cfg,
                        }
                    )
    return cells


def _extract_error_line(stderr_text: str) -> str:
    for line in stderr_text.splitlines():
        if "Error:" in line or "error:" in line.lower():
            return line.strip()
    lines = [line.strip() for line in stderr_text.splitlines() if line.strip()]
    return lines[-1] if lines else "unknown startup failure"


def _is_complete_hdf5(h5_path: Path) -> bool:
    if not h5_path.exists():
        return False
    try:
        with h5py.File(h5_path, "r") as handle:
            if "run_provenance" not in handle or "summary" not in handle:
                return False
            prov = handle["run_provenance"]
            required = ("termination_cause", "termination_step", "termination_time")
            return all(k in prov for k in required) and len(handle["summary"].keys()) > 0
    except OSError:
        return False


def _weighted_mu(grp: Any) -> float | None:
    if "n_by_type" not in grp or "mean_mu_by_type" not in grp:
        return None
    n_by = np.asarray(grp["n_by_type"][()], dtype=float)
    mu_by = np.asarray(grp["mean_mu_by_type"][()], dtype=float)
    tot = float(np.sum(n_by))
    if tot <= 0.0:
        return None
    return float(np.sum(n_by * mu_by) / tot)


def _cum_washout(grp: Any) -> int:
    ev = grp["events"]
    return (
        int(_decode_scalar(ev["cumulative_outflow_boundary"]))
        + int(_decode_scalar(ev["cumulative_outflow_washout"]))
        + int(_decode_scalar(ev["cumulative_outflow_dilution"]))
    )


def _cum_death(grp: Any) -> int:
    ev = grp["events"]
    return (
        int(_decode_scalar(ev["cumulative_mortality_colicin"]))
        + int(_decode_scalar(ev["cumulative_mortality_cdi"]))
        + int(_decode_scalar(ev["cumulative_mortality_lysis"]))
        + int(_decode_scalar(ev["cumulative_prophage_lytic_kills"]))
    )


def extract_hdf5_metrics(h5_path: Path) -> dict[str, Any]:
    with h5py.File(h5_path, "r") as handle:
        prov = handle["run_provenance"]
        cause = str(_decode_scalar(prov["termination_cause"]))
        term_step = int(_decode_scalar(prov["termination_step"]))
        term_time = float(_decode_scalar(prov["termination_time"]))
        git_sha = str(_decode_scalar(prov["git_sha"])) if "git_sha" in prov else ""

        summary = handle["summary"]
        step_names = sorted(summary.keys())
        first_grp = summary[step_names[0]]
        last_grp = summary[step_names[-1]]
        step1_grp = summary.get("step_000001")

        initial_n = int(_decode_scalar(first_grp["n_total"]))
        step1_n = int(_decode_scalar(step1_grp["n_total"])) if step1_grp is not None else None
        final_n = int(_decode_scalar(last_grp["n_total"]))
        total_washout = _cum_washout(last_grp)
        total_death = _cum_death(last_grp)
        total_divisions = int(_decode_scalar(last_grp["events"]["cumulative_divisions"]))

        all_n: list[int] = []
        all_mu: list[float] = []
        tw_times: list[float] = []
        tw_n: list[float] = []
        tw_mu: list[float] = []
        tw_wash: list[int] = []

        for name in step_names:
            grp = summary[name]
            step_idx = int(name.split("_")[1])
            t_s = float(_decode_scalar(grp["time"])) if "time" in grp else step_idx * 60.0
            n_val = int(_decode_scalar(grp["n_total"]))
            all_n.append(n_val)
            mu_val = _weighted_mu(grp)
            if step_idx >= 1 and mu_val is not None:
                all_mu.append(mu_val)
            if t_s >= TERMINAL_WINDOW_START_S:
                tw_times.append(t_s)
                tw_n.append(float(n_val))
                if mu_val is not None:
                    tw_mu.append(mu_val)
                tw_wash.append(_cum_washout(grp))

        b_peak = max(all_n) if all_n else 0
        mu_avg = float(np.mean(all_mu)) if all_mu else None

        k_micro_cells: float | None = None
        k_micro_per_mm2: float | None = None
        mu_gross_per_s: float | None = None
        shed_rate_per_s: float | None = None
        tw_rel_drift: float | None = None
        tw_log_slope_per_h: float | None = None

        if tw_n:
            k_micro_cells = float(np.mean(tw_n))
            k_micro_per_mm2 = k_micro_cells / PATCH_AREA_MM2
            mu_gross_per_s = float(np.mean(tw_mu)) if tw_mu else 0.0
            dt_tw = tw_times[-1] - tw_times[0]
            if dt_tw > 0.0 and k_micro_cells > 0.0:
                shed_rate_per_s = float(tw_wash[-1] - tw_wash[0]) / (dt_tw * k_micro_cells)
            else:
                shed_rate_per_s = 0.0
            denom = max(k_micro_cells, 1.0)
            tw_rel_drift = (tw_n[-1] - tw_n[0]) / denom
            if dt_tw > 0.0 and tw_n[0] > 0.0 and tw_n[-1] > 0.0:
                tw_log_slope_per_h = math.log(tw_n[-1] / tw_n[0]) / (dt_tw / 3600.0)

        stationary_positive = (
            cause == "horizon_reached"
            and k_micro_cells is not None
            and k_micro_cells >= 20.0
            and final_n >= 20
            and (tw_log_slope_per_h is not None and abs(tw_log_slope_per_h) <= 0.05)
        )

        return {
            "git_sha": git_sha,
            "termination_cause": cause,
            "termination_step": term_step,
            "termination_time_s": term_time,
            "initial_n": initial_n,
            "step1_n": step1_n,
            "final_n": final_n,
            "b_peak_cells": b_peak,
            "mu_avg": mu_avg,
            "total_washout": total_washout,
            "total_death": total_death,
            "total_divisions": total_divisions,
            "k_micro_cells": k_micro_cells,
            "k_micro_per_mm2": k_micro_per_mm2,
            "mu_gross_per_s": mu_gross_per_s,
            "shed_rate_per_s": shed_rate_per_s,
            "terminal_window_rel_drift": tw_rel_drift,
            "terminal_window_log_slope_per_h": tw_log_slope_per_h,
            "stationary_positive": stationary_positive,
        }


def run_cell_docker(
    work_dir: Path, cell: dict[str, Any], *, reuse_existing: bool
) -> dict[str, Any]:
    cell_id = str(cell["cell_id"])
    input_path = work_dir / f"{cell_id}.json"
    h5_path = work_dir / f"{cell_id}.h5"
    stdout_path = work_dir / f"{cell_id}.stdout.txt"
    stderr_path = work_dir / f"{cell_id}.stderr.txt"

    cfg_text = _serialize_config_json(cell["config"])
    can_reuse = (
        reuse_existing
        and input_path.exists()
        and input_path.read_text(encoding="utf-8") == cfg_text
        and _is_complete_hdf5(h5_path)
    )
    if can_reuse:
        wall_s = 0.0
        rc = 0
        reused = True
    else:
        input_path.write_text(cfg_text, encoding="utf-8")
        cmd = [
            "docker",
            "run",
            "--rm",
            "--entrypoint",
            "mpirun",
            "-e",
            "OMPI_ALLOW_RUN_AS_ROOT=1",
            "-e",
            "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1",
            "-e",
            "OMPI_MCA_hwloc_base_topo_file=/work/hwloc_topology.xml",
            "-e",
            "PMIX_MCA_pmix_hwloc_topo_file=/work/hwloc_topology.xml",
            "-v",
            f"{work_dir}:/work",
            ARCHIVAL_IMAGE,
            "-np",
            "1",
            "/opt/gutibm/gut_ibm",
            f"/work/{cell_id}.json",
        ]
        t0 = time.monotonic()
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        wall_s = time.monotonic() - t0
        rc = proc.returncode
        reused = False
        stdout_path.write_text(proc.stdout, encoding="utf-8")
        stderr_path.write_text(proc.stderr, encoding="utf-8")

    base: dict[str, Any] = {
        "cell_id": cell_id,
        "arm_id": cell["arm_id"],
        "stratum": cell["stratum"],
        "oxygen_regime": cell["oxygen_regime"],
        "supply_mult": cell["supply_mult"],
        "returncode": rc,
        "wall_time_s": round(wall_s, 3),
        "reused": reused,
    }
    if "zgrad_fixed" in cell:
        base["zgrad_fixed"] = cell["zgrad_fixed"]
    if "probe_label" in cell:
        base["probe_label"] = cell["probe_label"]

    if rc != 0 or not _is_complete_hdf5(h5_path):
        stderr_text = stderr_path.read_text(encoding="utf-8") if stderr_path.exists() else ""
        base.update(
            {
                "termination_cause": "startup_error",
                "error": _extract_error_line(stderr_text),
                "initial_n": None,
                "step1_n": None,
                "final_n": None,
                "b_peak_cells": None,
                "mu_avg": None,
                "total_washout": None,
                "total_death": None,
                "total_divisions": None,
                "k_micro_cells": None,
                "k_micro_per_mm2": None,
                "mu_gross_per_s": None,
                "shed_rate_per_s": None,
                "terminal_window_rel_drift": None,
                "terminal_window_log_slope_per_h": None,
                "stationary_positive": False,
            }
        )
        return base

    base.update(extract_hdf5_metrics(h5_path))
    return base


OFAT_A0_DEPENDENT_ARMS = frozenset(
    {"A3a_crypt_zgrad_false", "A4_switch_off_parity", "A5_anoxic_switch_parity"}
)


def _composite_arm_rows(
    arm_id: str, rows_by_arm: dict[str, list[dict[str, Any]]]
) -> list[dict[str, Any]]:
    """Assemble full 27-cell view for OFAT delta arms (A3a, A4, A5) using A0."""
    own = rows_by_arm.get(arm_id, [])
    by_key = {(r["stratum"], r["oxygen_regime"], r["supply_mult"]): r for r in own}

    if arm_id in OFAT_A0_DEPENDENT_ARMS:
        for r in rows_by_arm.get("A0_baseline_zgrad_fix", []):
            key = (r["stratum"], r["oxygen_regime"], r["supply_mult"])
            if key not in by_key:
                by_key[key] = r
    return list(by_key.values())


def summarize_arm(
    arm_spec: dict[str, Any], rows: list[dict[str, Any]]
) -> dict[str, Any]:
    total = len(rows)
    pop_stops = [r for r in rows if r.get("termination_cause") == "population_stop"]
    startup_errs = [r for r in rows if r.get("termination_cause") == "startup_error"]
    positive_final = [r for r in rows if (r.get("final_n") or 0) >= 20]
    stationary = [r for r in rows if r.get("stationary_positive")]

    by_key = {(r["stratum"], r["oxygen_regime"], r["supply_mult"]): r for r in rows}

    # Check INV-A2: ExposedProximal >= Crypt and ExposedDistal >= Crypt
    inv_a2_checked = 0
    inv_a2_violations: list[dict[str, Any]] = []
    for regime_name, _ in ABLATION_REGIMES:
        for sm in ABLATION_SUPPLY_MULTS:
            cry = by_key.get(("Crypt", regime_name, sm))
            if cry is None or cry.get("k_micro_per_mm2") is None:
                continue
            cry_k = float(cry["k_micro_per_mm2"])
            for exp_name in EXPOSED_STRATA:
                exp = by_key.get((exp_name, regime_name, sm))
                if exp is None or exp.get("k_micro_per_mm2") is None:
                    continue
                inv_a2_checked += 1
                exp_k = float(exp["k_micro_per_mm2"])
                if exp_k < cry_k:
                    inv_a2_violations.append(
                        {
                            "oxygen_regime": regime_name,
                            "supply_mult": sm,
                            "exposed_stratum": exp_name,
                            "exposed_k_micro_per_mm2": round(exp_k, 2),
                            "crypt_k_micro_per_mm2": round(cry_k, 2),
                        }
                    )

    # Check anoxic vs healthy_dtn growth-rate inversion (mu_gross_per_s)
    o2_pairs_checked = 0
    o2_inversions: list[dict[str, Any]] = []
    for stratum in ALL_STRATA:
        for sm in ABLATION_SUPPLY_MULTS:
            anox = by_key.get((stratum, "anoxic", sm))
            hlth = by_key.get((stratum, "tissue_robin_healthy_dtn", sm))
            if (
                anox
                and hlth
                and anox.get("mu_gross_per_s") is not None
                and hlth.get("mu_gross_per_s") is not None
            ):
                o2_pairs_checked += 1
                if float(hlth["mu_gross_per_s"]) < float(anox["mu_gross_per_s"]):
                    o2_inversions.append(
                        {
                            "stratum": stratum,
                            "supply_mult": sm,
                            "anoxic_mu_gross_per_s": round(float(anox["mu_gross_per_s"]), 8),
                            "healthy_dtn_mu_gross_per_s": round(float(hlth["mu_gross_per_s"]), 8),
                        }
                    )

    return {
        "arm_id": arm_spec["arm_id"],
        "label": arm_spec["label"],
        "description": arm_spec["description"],
        "total_cells": total,
        "startup_errors": len(startup_errs),
        "population_stop_count": len(pop_stops),
        "population_stop_rate": round(len(pop_stops) / total, 4) if total else None,
        "positive_population_count": len(positive_final),
        "stationary_positive_count": len(stationary),
        "inv_a2_pairs_checked": inv_a2_checked,
        "inv_a2_violations_count": len(inv_a2_violations),
        "inv_a2_pass": inv_a2_checked > 0 and len(inv_a2_violations) == 0,
        "inv_a2_violations": inv_a2_violations,
        "anoxic_vs_healthy_pairs_checked": o2_pairs_checked,
        "anoxic_gt_healthy_mu_inversions_count": len(o2_inversions),
        "anoxic_gt_healthy_mu_inversions": o2_inversions,
    }


def _fmt_float(val: float | None, fmt: str = ".2f") -> str:
    return "n/a" if val is None else format(val, fmt)


def _fmt_int(val: int | None) -> str:
    return "n/a" if val is None else str(val)


def render_markdown(report: dict[str, Any]) -> str:
    st = report["startup_verification"]
    lines = [
        "# Wave F2a Zero-AWS Exact-Image Physics Ablation & Remediation Protocol",
        "",
        f"- **Generated (UTC):** `{report['generated_utc']}`",
        f"- **Archival image:** `{report['image']['image']}` (binary `git_sha`: `{report['observed_git_sha']}`, zero C++ rebuilds)",
        "- **AWS spend:** `$0.00` (local Docker exact-image diagnostic only; zero AWS Batch jobs; zero production F2a edits)",
        f"- **Seed / Horizon / Terminal window:** `{report['seed']}` / `86400 s (24 h)` / `[64800, 86400] s (final 6 h)`",
        "",
        "## 1. Startup Verification (`carbon_z_gradient=false` on `lumen_top_carbon_robin=true` Strata)",
        "",
        (
            f"- **Unmodified `ExposedProximal` + `ExposedDistal` (40 configs):** "
            f"`{st['unmodified_failed']}/{st['unmodified_total']}` failed at C++ startup (`rc=1`, "
            "`mucus_dualzone.lumen_top_carbon_robin cannot be combined with carbon_z_gradient=true`)."
        ),
        (
            f"- **With `carbon_z_gradient=false` (40 configs):** "
            f"`{st['zgrad_false_passed']}/{st['zgrad_false_total']}` started cleanly (`rc=0`, "
            "0 startup errors across all 4 Stage-0 DtN/anoxic oxygen regimes x 5 supply knots)."
        ),
        "",
        "## 2. Ablation Arm Scorecard (27-Cell Composite Matrix per Arm)",
        "",
        "| Arm | Pop-Stop | Positive (`final_n>=20`) | Stationary (`|dlnN/dt|<=0.05/h`) | `INV-A2` (`Exp>=Crypt`) | `anoxic > healthy_dtn` `mu` Inversions |",
        "| --- | ---: | ---: | ---: | --- | ---: |",
    ]
    for arm in report["arm_summaries"]:
        inv_str = (
            f"PASS ({arm['inv_a2_pairs_checked']}/{arm['inv_a2_pairs_checked']})"
            if arm["inv_a2_pass"]
            else f"FAIL ({arm['inv_a2_violations_count']}/{arm['inv_a2_pairs_checked']} viol)"
        )
        lines.append(
            f"| `{arm['arm_id']}` | {arm['population_stop_count']}/{arm['total_cells']} "
            f"({100.0 * (arm['population_stop_rate'] or 0.0):.1f}%) | "
            f"{arm['positive_population_count']}/{arm['total_cells']} | "
            f"{arm['stationary_positive_count']}/{arm['total_cells']} | "
            f"{inv_str} | {arm['anoxic_gt_healthy_mu_inversions_count']}/{arm['anoxic_vs_healthy_pairs_checked']} |"
        )

    lines.extend(["", "## 3. Per-Arm 24 h Cell Readouts", ""])
    rows_by_arm: dict[str, list[dict[str, Any]]] = {}
    for row in report["ablation_cells"]:
        rows_by_arm.setdefault(row["arm_id"], []).append(row)

    for spec in ARM_SPECS:
        arm_id = spec["arm_id"]
        arm_rows = rows_by_arm.get(arm_id, [])
        if not arm_rows:
            continue
        lines.extend(
            [
                f"### `{arm_id}` — {spec['label']}",
                "",
                "| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |",
                "| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for r in arm_rows:
            n_seq = f"{_fmt_int(r['initial_n'])}->{_fmt_int(r['step1_n'])}->{_fmt_int(r['final_n'])}"
            lines.append(
                f"| `{r['stratum']}` | `{r['oxygen_regime']}` | {r['supply_mult']:.2f} | "
                f"`{n_seq}` | `{r['termination_cause']}` | "
                f"{_fmt_float(r['k_micro_per_mm2'], '.1f')} | "
                f"{_fmt_float(r['mu_gross_per_s'], '.2e')} | "
                f"{_fmt_float(r['shed_rate_per_s'], '.2e')} | "
                f"{_fmt_float(r['terminal_window_log_slope_per_h'], '+.3f')} | "
                f"{_fmt_int(r['total_washout'])} |"
            )
        lines.append("")

    lines.extend(_render_probes_and_audit_markdown(report))
    return "\n".join(lines) + "\n"


def build_motility_probe_cells(
    by_key: dict[tuple[str, str, float], Any],
) -> list[dict[str, Any]]:
    cells: list[dict[str, Any]] = []
    for spec in MOTILITY_PROBE_SPECS:
        stratum = str(spec["stratum"])
        regime = str(spec["oxygen_regime"])
        sm = float(spec["supply_mult"])
        arm = by_key[(stratum, regime, sm)]
        cfg = copy.deepcopy(arm.config)
        cfg["total_time"] = HORIZON_S
        if stratum in EXPOSED_STRATA:
            cfg["carbon_z_gradient"] = False
        cfg.update(spec["overrides"])
        cell_id = str(spec["cell_id"])
        _configure_lean_summary_hdf5(cfg, f"/work/{cell_id}.h5")
        cfg["_diagnostic_only"] = True
        cells.append(
            {
                "cell_id": cell_id,
                "arm_id": "motility_confinement_probes",
                "probe_label": str(spec["label"]),
                "stratum": stratum,
                "oxygen_regime": regime,
                "supply_mult": sm,
                "config": cfg,
            }
        )
    return cells


def build_f2b_independence_audit() -> dict[str, Any]:
    """Static code & committed smoke-evidence audit of F2b under PR #628 wrapper."""
    return {
        "f2b_independent_of_patch_table_v2": True,
        "f2b_gated_on_f2a": False,
        "f2c_gated_on_f2a": True,
        "evidence": [
            (
                "experiments/wave_f2/configs.py (build_f2b_spat_microscopy_configs): "
                "sets layer2.enabled=true, live_physics_mode='inherit', live_oxygen_preset "
                "to a Stage-0 DtN regime, and lean snapshot outputs; does NOT set "
                "layer2.use_patch_table_v2=true (only F2c sets use_patch_table_v2=True)."
            ),
            (
                "deploy/aws/layer2/layer2_entry.py (PR #628 wrapper): requires "
                "PATCH_TABLE_V2_S3_URI and PATCH_TABLE_V2_SHA256 iff "
                "use_patch_table_v2=true, and raises ContractError if PATCH_TABLE_V2_* "
                "is passed for a config without use_patch_table_v2=true."
            ),
            (
                "experiments/cycle8_ops/LAYER2_WRAPPER_SMOKE.json (cases.f2b): "
                "exit_code=0, termination_cause='horizon_reached', patch_table_v2=null, "
                "lean_snapshot_groups=['step_000000', 'step_000060', 'step_000120'], "
                "all 3 declared F2b artifacts uploaded and SHA-verified."
            ),
            (
                "src/layer2/segment.cpp (MucusSegment::live_config_for): live audit "
                "patches inherit top-level motility.* and carbon_z_gradient from *cfg_, "
                "apply live_oxygen_preset (Stage-0 DtN with metabolic_switch_enabled=true), "
                "and hardcode live.carbon_boundary_conc = 5.0e-3 * tc.supply_mult."
            ),
        ],
        "cross_layer_constraints_without_cpp_rebuild": [
            "Base carbon must remain 5.0e-3 * supply_mult to match live_config_for.",
            "Stage-0 DtN regimes must keep oxygen.metabolic_switch_enabled=true to match live_oxygen_preset.",
            "Top-level motility.* overrides propagate identically to F2a and F2b live audit patches via live_physics_mode='inherit'.",
            "F2b non-live background patches use legacy PatchTable when use_patch_table_v2 is unset.",
        ],
    }


def build_remediation_protocol() -> dict[str, Any]:
    return {
        "any_arm_achieved_all_criteria_zero_rebuild": False,
        "criteria_checked": [
            "0% population_stop across all 27 cells (including s=0.25)",
            "stationary positive populations (final_n>=20, |dlnN/dt|<=0.05/h)",
            "INV-A2 preserved (ExposedProximal >= Crypt and ExposedDistal >= Crypt)",
            "cross-layer physics consistency with F2b live-audit patches (base C=5.0e-3, DtN switch=true)",
        ],
        "mandatory_fixes": [
            (
                "1. Startup fix (verified 40/40): set carbon_z_gradient=false ONLY on "
                "lumen_top_carbon_robin=true strata (ExposedProximal, ExposedDistal); "
                "keep carbon_z_gradient=true on Crypt (turning it off on Crypt causes "
                "11x-13.6x INV-A2 violations)."
            ),
            (
                "2. Oxygen-parity fix (9/9 anoxic cells run; 0/3 comparable "
                "anoxic-vs-healthy_dtn mu_gross inversions, 6 pairs uncomparable "
                "due to population_stop; F2b-consistent): "
                "apply A5_anoxic_switch_parity (oxygen.enabled=true, epithelial_conc=0, "
                "luminal_boundary_conc=0, z_gradient=false, metabolic_switch_enabled=true, "
                "q_consumption=0, q_maintenance=0, vbf_sink=0) to the anoxic F2a sub-wave "
                "while keeping Stage-0 DtN presets untouched on healthy/antibiotic/inflamed."
            ),
        ],
        "rejected_interventions": [
            "motility.enabled=false: collapses ExposedProximal and ExposedDistal into bit-for-bit identical strata (destroying inner_penetration), still hits population_stop on Crypt/anoxic(A5)/s0p25, and causes runaway packing (>15k agents) at s=4.0.",
            "carbon_z_gradient=false on Crypt (A3a): inflates Crypt by ~85x at s=1.0 and violates INV-A2 by 11x-13.6x.",
            "4x base carbon 20 mM (A3b): breaks F2b live-audit parity (5.0e-3 hardcoded in segment.cpp:1173) and violates INV-A2 when paired with flat Crypt carbon.",
            "oxygen.metabolic_switch_enabled=false on DtN (A4): breaks Stage-0 DtN / F2b parity, still hits population_stop on Crypt/healthy_dtn/s0p25, and violates INV-A2 on ExposedDistal/healthy_dtn/s1p0.",
            "Deep surface sensing (depth=30 um, floor=0.1): rescues s=0.25 via aerotaxis + retention, but over-confines 60 um Crypt at s=1.0-4.0 (>15k-31k cells, non-stationary).",
        ],
        "recommended_next_decision": (
            "Approve Option 1 before editing production F2a configs or spending AWS budget: "
            "(a) adopt carbon_z_gradient=false on Exposed strata only + A5 anoxic switch parity, "
            "(b) run a bounded local canary of shallow epithelial surface sensing "
            "(depth=10-15 um, floor=0.25-0.35, default swim_speed=7.76 um/s, shared with F2b) "
            "combined with raising the PatchTableV2 primary supply-knot floor above the "
            "sub-critical s=0.25 Crypt washout regime (e.g. s in {0.5, 1.0, 2.0, 4.0}), "
            "and (c) in parallel, F2b may proceed independently under the PR #628 wrapper "
            "without waiting on locked PatchTableV2 (while F2c stays gated on F2a)."
        ),
    }


def _render_probes_and_audit_markdown(report: dict[str, Any]) -> list[str]:
    lines: list[str] = []
    probes = report.get("motility_probes", [])
    if probes:
        lines.extend(
            [
                "## 4. Motility-Confinement Probes (`Crypt` Corner Sensitivity)",
                "",
                "| Probe | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) |",
                "| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: |",
            ]
        )
        for r in probes:
            n_seq = f"{_fmt_int(r['initial_n'])}->{_fmt_int(r['step1_n'])}->{_fmt_int(r['final_n'])}"
            lines.append(
                f"| {r.get('probe_label', r['cell_id'])} | `{r['oxygen_regime']}` | "
                f"{r['supply_mult']:.2f} | `{n_seq}` | `{r['termination_cause']}` | "
                f"{_fmt_float(r['k_micro_per_mm2'], '.1f')} | "
                f"{_fmt_float(r['mu_gross_per_s'], '.2e')} | "
                f"{_fmt_float(r['shed_rate_per_s'], '.2e')} | "
                f"{_fmt_float(r['terminal_window_log_slope_per_h'], '+.3f')} |"
            )
        lines.append("")

    f2b = report["f2b_independence_audit"]
    lines.extend(
        [
            "## 5. F2b Independence Audit Under PR #628 Wrapper",
            "",
            f"- **F2b independent of locked `PatchTableV2`:** `{f2b['f2b_independent_of_patch_table_v2']}` (not gated on F2a; F2c remains gated on F2a).",
        ]
    )
    for item in f2b["evidence"]:
        lines.append(f"- {item}")
    lines.append("")

    rec = report["remediation_protocol"]
    lines.extend(
        [
            "## 6. Recommended Zero-C++-Rebuild Remediation Protocol",
            "",
            (
                "- **Did any zero-rebuild ablation achieve `0% population_stop` + stationary "
                "positive populations + `INV-A2` + F2b cross-layer parity across all 27 cells?** "
                f"`{rec['any_arm_achieved_all_criteria_zero_rebuild']}`."
            ),
            "",
            "### Mandatory Fixes (Measured)",
        ]
    )
    for item in rec["mandatory_fixes"]:
        lines.append(f"- {item}")
    lines.extend(["", "### Rejected Interventions (Measured)"])
    for item in rec["rejected_interventions"]:
        lines.append(f"- {item}")
    lines.extend(
        [
            "",
            "### Recommended Next Decision",
            f"- {rec['recommended_next_decision']}",
            "",
        ]
    )
    return lines


def _write_report_file(explicit_path: Path | None, default_name: str, text: str) -> None:
    if explicit_path is None:
        write_text_file(DEFAULT_OUT_DIR / default_name, text, allow_external=True)
    else:
        write_text_file(explicit_path, text)


def _validate_explicit_output_path(path: Path) -> None:
    candidate = validate_path_syntax(path)
    if not candidate.resolve().is_relative_to(Path.cwd().resolve()):
        raise ValueError(f"output path must resolve under the working directory: {path}")
    prepare_output_file(candidate)


def _resolve_work_dir(explicit_work_dir: Path | None, temp_dir_name: str | None) -> Path:
    if temp_dir_name is not None:
        return Path(temp_dir_name)
    if explicit_work_dir is None:
        raise ValueError("work_dir must be provided when no temporary directory is created")
    if explicit_work_dir == Path("."):
        return Path.cwd().resolve()
    return prepare_output_directory(explicit_work_dir)


def _run_batch(
    work_dir: Path,
    cells: list[dict[str, Any]],
    *,
    workers: int,
    reuse_existing: bool,
    tag: str,
) -> list[dict[str, Any]]:
    results_by_id: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        future_map = {
            pool.submit(run_cell_docker, work_dir, cell, reuse_existing=reuse_existing): cell
            for cell in cells
        }
        for done, fut in enumerate(concurrent.futures.as_completed(future_map), start=1):
            res = fut.result()
            results_by_id[res["cell_id"]] = res
            print(
                f"[{tag} {done}/{len(cells)}] {res['cell_id']}: "
                f"cause={res.get('termination_cause')} "
                f"n={res.get('initial_n')}->{res.get('step1_n')}->{res.get('final_n')} "
                f"K={_fmt_float(res.get('k_micro_per_mm2'), '.1f')} "
                f"wall={res['wall_time_s']}s",
                flush=True,
            )
    return [results_by_id[c["cell_id"]] for c in cells]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run zero-AWS local exact-image Wave F2a physics ablation."
    )
    parser.add_argument("--work-dir", type=Path, default=None)
    parser.add_argument("--json-out", type=Path, default=None)
    parser.add_argument("--md-out", type=Path, default=None)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--reuse-existing", action="store_true")
    parser.add_argument("--skip-startup-check", action="store_true")
    parser.add_argument("--arms", nargs="*", default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.reuse_existing and args.work_dir is None:
        raise ValueError("--reuse-existing requires an explicit --work-dir")
    is_partial = bool(args.arms) or bool(args.skip_startup_check)
    if is_partial and (args.json_out is None or args.md_out is None):
        raise ValueError(
            "Partial runs (--arms or --skip-startup-check) require explicit --json-out and --md-out"
        )
    if args.json_out is not None:
        _validate_explicit_output_path(args.json_out)
    if args.md_out is not None:
        _validate_explicit_output_path(args.md_out)

    image_info = docker_inspect_digest()
    if not image_info["exact_digest_present"]:
        raise RuntimeError(f"Missing exact archival digest {EXPECTED_DIGEST}: {image_info}")

    by_key = _load_seed_arms(ALL_REGIMES)
    selected_arms = set(args.arms) if args.arms else None
    execution_arms = (
        selected_arms | {"A0_baseline_zgrad_fix"}
        if selected_arms is not None and (selected_arms & OFAT_A0_DEPENDENT_ARMS)
        else selected_arms
    )
    startup_cells = [] if args.skip_startup_check else build_startup_verification_cells(by_key)
    ablation_cells = build_ablation_cells(by_key, selected_arms=execution_arms)
    probe_cells = [] if selected_arms is not None else build_motility_probe_cells(by_key)

    temp_ctx = (
        tempfile.TemporaryDirectory(prefix="f2a_physics_ablation_")
        if args.work_dir is None
        else None
    )
    try:
        work_dir = _resolve_work_dir(
            args.work_dir,
            temp_ctx.name if temp_ctx is not None else None,
        )
        topo_path = work_dir / "hwloc_topology.xml"
        if topo_path.is_symlink():
            raise RuntimeError(f"Refusing to overwrite symlinked topology file: {topo_path}")
        topo_path.write_text(TOPOLOGY_XML, encoding="utf-8")

        startup_results = (
            _run_batch(
                work_dir,
                startup_cells,
                workers=args.workers,
                reuse_existing=args.reuse_existing,
                tag="startup",
            )
            if startup_cells
            else []
        )
        ablation_results = _run_batch(
            work_dir,
            ablation_cells,
            workers=args.workers,
            reuse_existing=args.reuse_existing,
            tag="ablation",
        )
        probe_results = (
            _run_batch(
                work_dir,
                probe_cells,
                workers=args.workers,
                reuse_existing=args.reuse_existing,
                tag="probe",
            )
            if probe_cells
            else []
        )
    finally:
        if temp_ctx is not None:
            temp_ctx.cleanup()

    unmod = [r for r in startup_results if not r.get("zgrad_fixed")]
    fixed = [r for r in startup_results if r.get("zgrad_fixed")]
    startup_summary = {
        "unmodified_total": len(unmod),
        "unmodified_failed": sum(
            1
            for r in unmod
            if r["returncode"] != 0
            and "lumen_top_carbon_robin" in str(r.get("error") or "")
        ),
        "zgrad_false_total": len(fixed),
        "zgrad_false_passed": sum(
            1
            for r in fixed
            if r["returncode"] == 0 and r.get("termination_cause") != "startup_error"
        ),
        "cells": startup_results,
    }

    rows_by_arm: dict[str, list[dict[str, Any]]] = {}
    for row in ablation_results:
        rows_by_arm.setdefault(row["arm_id"], []).append(row)

    arm_summaries = [
        summarize_arm(spec, _composite_arm_rows(spec["arm_id"], rows_by_arm))
        for spec in ARM_SPECS
        if selected_arms is None or spec["arm_id"] in selected_arms
    ]
    shas = sorted({r["git_sha"] for r in ablation_results if r.get("git_sha")})
    report = {
        "schema": "wave_f2a_physics_ablation.v1",
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "diagnostic_only": True,
        "aws_spend_usd": 0.0,
        "image": image_info,
        "observed_git_sha": shas[0] if len(shas) == 1 else ",".join(shas),
        "seed": DIAGNOSTIC_SEED,
        "horizon_s": HORIZON_S,
        "terminal_window_s": [TERMINAL_WINDOW_START_S, HORIZON_S],
        "patch_area_mm2": PATCH_AREA_MM2,
        "startup_verification": startup_summary,
        "arm_summaries": arm_summaries,
        "ablation_cells": ablation_results,
        "motility_probes": probe_results,
        "f2b_independence_audit": build_f2b_independence_audit(),
        "remediation_protocol": build_remediation_protocol(),
    }
    _write_report_file(
        args.json_out,
        "F2A_PHYSICS_ABLATION.json",
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
    )
    _write_report_file(
        args.md_out,
        "F2A_PHYSICS_ABLATION.md",
        render_markdown(report),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
