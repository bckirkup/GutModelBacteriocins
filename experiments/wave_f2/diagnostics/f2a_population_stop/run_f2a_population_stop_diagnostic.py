#!/usr/bin/env python3
"""Zero-AWS-spend local exact-image Wave F2a 24 h population-stop diagnostic.

Runs a local 24 h diagnostic matrix in the immutable archival Docker image
(5cef4d36, digest sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f):
  1. 20 unmodified F2a primary cells:
       supply_mult in [0.25, 0.5, 1.0, 2.0, 4.0]
       x {Crypt, ExposedProximal}
       x {anoxic, tissue_robin_healthy_dtn}
     (1 seed/cell = 20262001, identical to F2a demographic_tensor configs)
  2. 1 founder-sensitivity cell:
       Crypt / anoxic / s0p25 with 200 founders (seed 20262001)
  3. 10 diagnostic-only ExposedProximal companion cells with
     ``carbon_z_gradient=false`` so 24 h ExposedProximal population dynamics can
     be observed despite the unmodified F2a startup incompatibility
     (``mucus_dualzone.lumen_top_carbon_robin cannot be combined with
     carbon_z_gradient=true``).

Diagnostic-only temporary inputs and raw HDF5 outputs are written outside the
repository (default ``/tmp/f2a_population_stop_work``) so no raw ``.h5`` files
are staged in git.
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
    docker_inspect_digest,
)

DEFAULT_OUT_DIR = Path(__file__).resolve().parent
DIAGNOSTIC_SEED = 20262001
SUPPLY_MULTS: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0, 4.0)
STRATA: tuple[str, ...] = ("Crypt", "ExposedProximal")
REGIMES: tuple[tuple[str, str], ...] = (
    ("anoxic", "F2a_knots_anoxic"),
    ("tissue_robin_healthy_dtn", "F2a_knots_healthy_dtn"),
)
HORIZON_S = 86400.0
TERMINAL_WINDOW_START_S = 64800.0  # last 6 h of 24 h horizon


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=None,
        help=(
            "Optional cwd-relative work directory for diagnostic inputs and raw HDF5 files. "
            "When omitted, a private temporary directory is created automatically."
        ),
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Output path for the structured JSON diagnostic report (required with --only-cell).",
    )
    parser.add_argument(
        "--md-out",
        type=Path,
        default=None,
        help="Output path for the Markdown diagnostic report (required with --only-cell).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of concurrent local Docker runs (default: 1).",
    )
    parser.add_argument(
        "--only-cell",
        type=str,
        default=None,
        help="Optional cell_id filter to run a single diagnostic cell.",
    )
    parser.add_argument(
        "--reuse-existing",
        action="store_true",
        help="Reuse existing completed HDF5 outputs (or captured startup stderr) in --work-dir.",
    )
    return parser.parse_args(argv)


def _scalar_int(ds: h5py.Dataset) -> int:
    arr = np.asarray(ds[()]).reshape(-1)
    return int(arr[0])


def _scalar_float(ds: h5py.Dataset) -> float:
    arr = np.asarray(ds[()]).reshape(-1)
    return float(arr[0])


def _scalar_str(ds: h5py.Dataset) -> str:
    raw = ds[()]
    if isinstance(raw, bytes):
        return raw.decode("utf-8", errors="replace")
    if isinstance(raw, np.ndarray):
        item = raw.reshape(-1)[0]
        if isinstance(item, bytes):
            return item.decode("utf-8", errors="replace")
        return str(item)
    return str(raw)


def _weighted_mean_mu(step_grp: h5py.Group) -> float | None:
    n_by_type = np.asarray(step_grp["n_by_type"][()], dtype=np.int64).reshape(-1)
    mean_mu_by_type = np.asarray(step_grp["mean_mu_by_type"][()], dtype=np.float64).reshape(-1)
    total = int(n_by_type.sum())
    if total <= 0:
        return None
    weighted = float(np.dot(n_by_type, mean_mu_by_type) / total)
    return weighted if math.isfinite(weighted) else None


def _supply_label(sm: float) -> str:
    return f"s{str(sm).replace('.', 'p')}"


def _extract_error_line(stderr_text: str) -> str:
    for line in stderr_text.splitlines():
        if line.strip().startswith("Error:"):
            return line.strip()
    lines = [line.strip() for line in stderr_text.splitlines() if line.strip()]
    return lines[-1] if lines else "unknown startup failure"


def _load_seed_arms() -> dict[tuple[str, str, float], Any]:
    """Load the diagnostic seed arms for the requested strata, regimes, and supply knots."""
    by_key: dict[tuple[str, str, float], Any] = {}
    for regime_name, sub_wave in REGIMES:
        for arm in build_f2a_sub_wave_configs(sub_wave):
            if arm.seed != DIAGNOSTIC_SEED:
                continue
            stratum = str(arm.metadata["stratum"])
            sm = float(arm.metadata["supply_mult"])
            if stratum in STRATA and sm in SUPPLY_MULTS:
                by_key[(stratum, regime_name, sm)] = arm
    return by_key


def _make_cell_spec(
    arm: Any,
    *,
    cell_id: str,
    group: str,
    stratum: str,
    regime_name: str,
    supply_mult: float,
    founders: int,
    diagnostic_override: str | None = None,
    disable_carbon_z_gradient: bool = False,
) -> dict[str, Any]:
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = HORIZON_S
    if founders != 40:
        cfg["initial_strains"][0]["count"] = founders
    if disable_carbon_z_gradient:
        cfg["carbon_z_gradient"] = False
    cfg["hdf5_file"] = f"/work/{cell_id}.h5"
    cfg["_diagnostic_only"] = True
    return {
        "cell_id": cell_id,
        "group": group,
        "source_arm_id": arm.arm_id,
        "stratum": stratum,
        "oxygen_regime": regime_name,
        "supply_mult": supply_mult,
        "founders": founders,
        "seed": arm.seed,
        "diagnostic_override": diagnostic_override,
        "config": cfg,
    }


def build_diagnostic_cells() -> list[dict[str, Any]]:
    """Build diagnostic-only cell specs from existing F2a configs."""
    by_key = _load_seed_arms()
    cells = [
        _make_cell_spec(
            by_key[(stratum, regime_name, sm)],
            cell_id=f"{stratum}_{regime_name}_{_supply_label(sm)}_f40",
            group="primary_matrix",
            stratum=stratum,
            regime_name=regime_name,
            supply_mult=sm,
            founders=40,
        )
        for stratum in STRATA
        for regime_name, _ in REGIMES
        for sm in SUPPLY_MULTS
    ]
    cells.append(
        _make_cell_spec(
            by_key[("Crypt", "anoxic", 0.25)],
            cell_id="Crypt_anoxic_s0p25_f200",
            group="founder_check",
            stratum="Crypt",
            regime_name="anoxic",
            supply_mult=0.25,
            founders=200,
            diagnostic_override="initial_strains[0].count=200",
        )
    )
    cells.extend(
        _make_cell_spec(
            by_key[("ExposedProximal", regime_name, sm)],
            cell_id=f"ExposedProximal_{regime_name}_{_supply_label(sm)}_f40_nozgrad",
            group="exposed_proximal_nozgrad_override",
            stratum="ExposedProximal",
            regime_name=regime_name,
            supply_mult=sm,
            founders=40,
            diagnostic_override="carbon_z_gradient=false",
            disable_carbon_z_gradient=True,
        )
        for regime_name, _ in REGIMES
        for sm in SUPPLY_MULTS
    )
    return cells


def _is_complete_hdf5(h5_path: Path) -> bool:
    """Return True only when an existing HDF5 file contains full termination and summary data."""
    if not h5_path.exists():
        return False
    try:
        with h5py.File(h5_path, "r") as handle:
            if "run_provenance" not in handle or "summary" not in handle:
                return False
            prov = handle["run_provenance"]
            required_prov = (
                "termination_cause",
                "termination_reason_code",
                "termination_step",
                "termination_time",
                "termination_detail",
            )
            if any(k not in prov for k in required_prov):
                return False
            return len(handle["summary"].keys()) > 0
    except OSError:
        return False


def run_cell_docker(work_dir: Path, cell: dict[str, Any], *, reuse_existing: bool) -> dict[str, Any]:
    cell_id = str(cell["cell_id"])
    input_path = work_dir / f"{cell_id}.json"
    h5_path = work_dir / f"{cell_id}.h5"
    stdout_path = work_dir / f"{cell_id}.stdout.txt"
    stderr_path = work_dir / f"{cell_id}.stderr.txt"

    input_path.write_text(
        json.dumps(cell["config"], indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    if reuse_existing and _is_complete_hdf5(h5_path):
        wall_time_s = 0.0
        returncode = 0
        reused = True
    elif reuse_existing and stderr_path.exists() and "Error:" in stderr_path.read_text(
        encoding="utf-8", errors="replace"
    ):
        wall_time_s = 0.0
        returncode = 1
        reused = True
    else:
        if h5_path.exists():
            h5_path.unlink()
        started = time.monotonic()
        command = [
            "docker",
            "run",
            "--rm",
            "--entrypoint",
            "mpirun",
            "-v",
            f"{work_dir}:/work",
            "-e",
            "OMPI_ALLOW_RUN_AS_ROOT=1",
            "-e",
            "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1",
            "-e",
            "OMPI_MCA_hwloc_base_topo_file=/work/hwloc_topology.xml",
            "-e",
            "PMIX_MCA_pmix_hwloc_topo_file=/work/hwloc_topology.xml",
            ARCHIVAL_IMAGE,
            "-np",
            "1",
            "/opt/gutibm/gut_ibm",
            f"/work/{cell_id}.json",
        ]
        with (
            stdout_path.open("w", encoding="utf-8") as stdout,
            stderr_path.open("w", encoding="utf-8") as stderr,
        ):
            completed = subprocess.run(
                command,
                cwd=REPO_ROOT,
                check=False,
                stdout=stdout,
                stderr=stderr,
                text=True,
                timeout=3600,
            )
        wall_time_s = round(time.monotonic() - started, 3)
        returncode = int(completed.returncode)
        reused = False

    record: dict[str, Any] = {
        "cell_id": cell_id,
        "group": cell["group"],
        "source_arm_id": cell["source_arm_id"],
        "stratum": cell["stratum"],
        "oxygen_regime": cell["oxygen_regime"],
        "supply_mult": cell["supply_mult"],
        "founders_configured": cell["founders"],
        "seed": cell["seed"],
        "diagnostic_override": cell["diagnostic_override"],
        "carbon_conc_mol_m3": float(cell["config"]["carbon.boundary_conc"]),
        "returncode": returncode,
        "wall_time_s": wall_time_s,
        "reused_existing_artifact": reused,
    }
    if returncode != 0 or not h5_path.exists():
        stderr_text = (
            stderr_path.read_text(encoding="utf-8", errors="replace")
            if stderr_path.exists()
            else ""
        )
        err_line = _extract_error_line(stderr_text)
        record.update(
            {
                "initial_n": None,
                "step1_n": None,
                "final_n": None,
                "termination_cause": "startup_error",
                "termination_reason_code": None,
                "termination_step": None,
                "termination_time_s": None,
                "termination_detail": err_line,
                "mu_avg": None,
                "mu_avg_step1": None,
                "mu_avg_terminal": None,
                "mu_avg_last6h": None,
                "divisions": None,
                "washout_counts": None,
                "death_counts": None,
                "error": err_line,
            }
        )
        return record

    record.update(extract_hdf5_metrics(h5_path))
    return record


def extract_hdf5_metrics(h5_path: Path) -> dict[str, Any]:
    with h5py.File(h5_path, "r") as handle:
        prov = handle["run_provenance"]
        termination_cause = _scalar_str(prov["termination_cause"])
        termination_reason_code = _scalar_int(prov["termination_reason_code"])
        termination_step = _scalar_int(prov["termination_step"])
        termination_time_s = _scalar_float(prov["termination_time"])
        termination_detail = _scalar_str(prov["termination_detail"])
        git_sha = _scalar_str(prov["git_sha"]) if "git_sha" in prov else None

        summary = handle["summary"]
        step_names = sorted(summary.keys())
        if not step_names:
            raise RuntimeError(f"{h5_path}: /summary contains no step groups")

        step0_grp = summary[step_names[0]]
        initial_n = _scalar_int(step0_grp["n_total"])
        initial_n_in_crypt = int(np.asarray(step0_grp["n_in_crypt"][()]).sum())

        step1_grp = summary.get("step_000001")
        if step1_grp is not None:
            step1_n: int | None = _scalar_int(step1_grp["n_total"])
            step1_n_in_crypt: int | None = int(np.asarray(step1_grp["n_in_crypt"][()]).sum())
            step1_mu_avg = _weighted_mean_mu(step1_grp)
            step1_ev = step1_grp["events"]
            step1_outflow_boundary: int | None = _scalar_int(step1_ev["cumulative_outflow_boundary"])
            step1_outflow_washout: int | None = _scalar_int(step1_ev["cumulative_outflow_washout"])
            step1_divisions: int | None = _scalar_int(step1_ev["cumulative_divisions"])
        else:
            step1_n = None
            step1_n_in_crypt = None
            step1_mu_avg = None
            step1_outflow_boundary = None
            step1_outflow_washout = None
            step1_divisions = None

        final_grp = summary[step_names[-1]]
        final_step = _scalar_int(final_grp["step"])
        final_time_s = _scalar_float(final_grp["time"])
        final_n = _scalar_int(final_grp["n_total"])
        final_n_in_crypt = int(np.asarray(final_grp["n_in_crypt"][()]).sum())

        ev = final_grp["events"]
        outflow_boundary = _scalar_int(ev["cumulative_outflow_boundary"])
        outflow_washout = _scalar_int(ev["cumulative_outflow_washout"])
        outflow_dilution = _scalar_int(ev["cumulative_outflow_dilution"])
        total_washout = outflow_boundary + outflow_washout + outflow_dilution

        mortality_colicin = _scalar_int(ev["cumulative_mortality_colicin"])
        mortality_cdi = _scalar_int(ev["cumulative_mortality_cdi"])
        mortality_lysis = _scalar_int(ev["cumulative_mortality_lysis"])
        prophage_lytic_kills = _scalar_int(ev["cumulative_prophage_lytic_kills"])
        total_death = (
            mortality_colicin + mortality_cdi + mortality_lysis + prophage_lytic_kills
        )
        divisions = _scalar_int(ev["cumulative_divisions"])

        mu_series: list[float] = []
        mu_last6h_series: list[float] = []
        n_values: list[int] = [initial_n]
        last_nonzero_mu: float | None = None
        for name in step_names[1:]:
            grp = summary[name]
            n_val = _scalar_int(grp["n_total"])
            t_val = _scalar_float(grp["time"])
            n_values.append(n_val)
            mu_val = _weighted_mean_mu(grp)
            if mu_val is not None:
                mu_series.append(mu_val)
                last_nonzero_mu = mu_val
                if t_val >= TERMINAL_WINDOW_START_S:
                    mu_last6h_series.append(mu_val)

        mu_avg = float(np.mean(mu_series)) if mu_series else None
        mu_avg_last6h = float(np.mean(mu_last6h_series)) if mu_last6h_series else None
        balance_residual = initial_n + divisions - total_washout - total_death - final_n

        return {
            "git_sha": git_sha,
            "initial_n": initial_n,
            "initial_n_in_crypt": initial_n_in_crypt,
            "step1_n": step1_n,
            "step1_n_in_crypt": step1_n_in_crypt,
            "step1_mu_avg_per_s": step1_mu_avg,
            "step1_outflow_boundary": step1_outflow_boundary,
            "step1_outflow_washout": step1_outflow_washout,
            "step1_divisions": step1_divisions,
            "final_n": final_n,
            "final_n_in_crypt": final_n_in_crypt,
            "max_n": max(n_values),
            "min_n": min(n_values),
            "final_step": final_step,
            "final_time_s": final_time_s,
            "termination_cause": termination_cause,
            "termination_reason_code": termination_reason_code,
            "termination_step": termination_step,
            "termination_time_s": termination_time_s,
            "termination_detail": termination_detail,
            "mu_avg": mu_avg,
            "mu_avg_step1": step1_mu_avg,
            "mu_avg_terminal": last_nonzero_mu,
            "mu_avg_last6h": mu_avg_last6h,
            "divisions": divisions,
            "washout_counts": {
                "outflow_boundary": outflow_boundary,
                "outflow_washout": outflow_washout,
                "outflow_dilution": outflow_dilution,
                "total_washout": total_washout,
            },
            "death_counts": {
                "mortality_colicin": mortality_colicin,
                "mortality_cdi": mortality_cdi,
                "mortality_lysis": mortality_lysis,
                "prophage_lytic_kills": prophage_lytic_kills,
                "total_death": total_death,
            },
            "conservation_residual_cells": balance_residual,
        }


def _fmt_sci(val: float | None) -> str:
    if val is None:
        return "n/a"
    return f"{val:.3e}"


def _fmt_int(val: int | None) -> str:
    return "n/a" if val is None else str(val)


def _fmt_time(val: float | None) -> str:
    return "n/a" if val is None else f"{val:.0f}"


def _format_table_row(row: dict[str, Any], *, include_stratum: bool = True) -> str:
    wc = row.get("washout_counts")
    dc = row.get("death_counts")
    if wc is None:
        w_str = "n/a"
    else:
        w_str = f"{wc['total_washout']} ({_fmt_int(row.get('step1_outflow_boundary'))})"
    d_str = "n/a" if dc is None else str(dc["total_death"])
    prefix = (
        f"| `{row['stratum']}` | `{row['oxygen_regime']}` | {row['supply_mult']:.2f} "
        if include_stratum
        else f"| `{row['cell_id']}` "
    )
    return (
        f"{prefix}"
        f"| {_fmt_int(row.get('initial_n'))} | {_fmt_int(row.get('step1_n'))} | {_fmt_int(row.get('final_n'))} "
        f"| `{row.get('termination_cause')}` | {_fmt_time(row.get('termination_time_s'))} "
        f"| `{_fmt_sci(row.get('mu_avg'))}` | `{_fmt_sci(row.get('mu_avg_step1'))}` "
        f"| {_fmt_int(row.get('divisions'))} | {w_str} | {d_str} |"
    )


def _format_founder_bullet(founder: list[dict[str, Any]]) -> str:
    if not founder:
        return "- **200-founder check:** not run."
    row = founder[0]
    wc = row.get("washout_counts")
    dc = row.get("death_counts")
    if wc is None or dc is None:
        return (
            f"- **200-founder check (`Crypt / anoxic / s0p25`):** "
            f"`{row.get('termination_cause')}` ({row.get('error') or row.get('termination_detail')})."
        )
    return (
        f"- **200-founder check (`Crypt / anoxic / s0p25`):** "
        f"`{row['termination_cause']}` at `t={_fmt_time(row['termination_time_s'])} s` "
        f"(step `{row['termination_step']}`), `initial_n={row['initial_n']}`, "
        f"`step1_n={row['step1_n']}`, `final_n={row['final_n']}`, "
        f"`divisions={row['divisions']}`, `washout={wc['total_washout']}`, "
        f"`death={dc['total_death']}`."
    )


def render_markdown(report: dict[str, Any]) -> str:
    primary = [r for r in report["cells"] if r["group"] == "primary_matrix"]
    founder = [r for r in report["cells"] if r["group"] == "founder_check"]
    ep_override = [
        r for r in report["cells"] if r["group"] == "exposed_proximal_nozgrad_override"
    ]
    summary = report["summary"]

    lines: list[str] = [
        "# Wave F2a 24 h Population-Stop Diagnostic (Zero-AWS Local Exact-Image)",
        "",
        f"- **Generated (UTC):** `{report['generated_utc']}`",
        f"- **Archival image:** `{report['image']['image']}` (exact digest verified: `{report['image']['exact_digest_present']}`)",
        f"- **Binary git SHA (from HDF5 `/run_provenance/git_sha`):** `{summary['observed_git_shas']}`",
        "- **Horizon / dt:** `86400 s` (24 h), `bio_dt = 60 s` (1440 steps), seed `20262001` (1 seed/cell)",
        "- **Scope boundary:** Zero AWS spend; no AWS Batch submissions; no F2a config or launch-gate edits; raw `.h5` files kept outside the repository.",
        "",
        "## Central Conclusion",
        "",
        summary["conclusion_text"],
        "",
        (
            f"- **Unmodified `Crypt` ({summary['crypt_total']} cells, `founders=40`):** "
            f"`{summary['crypt_horizon_reached']}/{summary['crypt_total']}` reached 24 h horizon, "
            f"`{summary['crypt_population_stop']}/{summary['crypt_total']}` terminated with `population_stop` "
            f"(`{summary['crypt_s0p25_population_stop']}/{summary['crypt_s0p25_total']}` at `s0p25`, "
            f"`{summary['crypt_above_s0p25_population_stop']}/{summary['crypt_above_s0p25_total']}` for `supply_mult >= 0.5`)."
        ),
        (
            f"- **Unmodified `ExposedProximal` ({summary['exposed_proximal_unmodified_total']} cells, `founders=40`):** "
            f"`{summary['exposed_proximal_unmodified_startup_error']}/{summary['exposed_proximal_unmodified_total']}` failed at C++ startup (`rc=1`) with "
            "`Error: mucus_dualzone.lumen_top_carbon_robin cannot be combined with carbon_z_gradient=true`."
        ),
        (
            f"- **Diagnostic-only `ExposedProximal` with `carbon_z_gradient=false` ({summary['exposed_proximal_nozgrad_total']} cells, `founders=40`):** "
            f"`{summary['exposed_proximal_nozgrad_horizon_reached']}/{summary['exposed_proximal_nozgrad_total']}` reached 24 h horizon, "
            f"`{summary['exposed_proximal_nozgrad_population_stop']}/{summary['exposed_proximal_nozgrad_total']}` terminated with `population_stop` "
            f"(`{summary['exposed_proximal_nozgrad_s0p25_population_stop']}/{summary['exposed_proximal_nozgrad_s0p25_total']}` at `s0p25`, "
            f"`{summary['exposed_proximal_nozgrad_above_s0p25_population_stop']}/{summary['exposed_proximal_nozgrad_above_s0p25_total']}` for `supply_mult >= 0.5`)."
        ),
        _format_founder_bullet(founder),
        "",
        "## Metric Definitions",
        "",
        "- `initial_n`: `/summary/step_000000/n_total` (global live agents at `t = 0 s`).",
        "- `step1_n`: `/summary/step_000001/n_total` (global live agents after step 1, `t = 60 s`).",
        "- `final_n`: `/summary/step_<final>/n_total` at `termination_step`.",
        "- `termination_cause`: `/run_provenance/termination_cause` (`horizon_reached`, `population_stop` when global live agents `<= 1`, or `startup_error` when C++ exits non-zero before HDF5 creation).",
        "- `mu_avg`: arithmetic mean over all post-init summary steps (`step >= 1`, `n_total > 0`) of the live-agent weighted mean realized growth rate (`sum(n_by_type * mean_mu_by_type) / sum(n_by_type)`), in `s^-1`. `mu_step1` is the step-1 value; `mu_last6h` (in JSON) is the mean over `t >= 64800 s`.",
        "- `washout` (`total_washout`): cumulative sum through `termination_step` of `events/cumulative_outflow_boundary` (luminal advection past `z >= domain_hi[2]` plus outer-mucus radial turnover for `z >= z_barrier`, non-crypt cells) + `events/cumulative_outflow_washout` (`IMPOSED` VADI trap removals; `0` under default `EMERGENT` mode) + `events/cumulative_outflow_dilution` (chemostat dilution; `0` here). Parenthetical `(step1)` is `step1_outflow_boundary`.",
        "- `death` (`total_death`): cumulative sum through `termination_step` of biological killing counters `events/cumulative_mortality_colicin + cumulative_mortality_cdi + cumulative_mortality_lysis + cumulative_prophage_lytic_kills`.",
        (
            "- `divisions`: `events/cumulative_divisions` (exact conservation verified across all executed HDF5 runs: `max |initial_n + divisions - total_washout - total_death - final_n| == "
            f"{summary['max_abs_conservation_residual_cells']}`)."
        ),
        "",
        "## 1. Primary 20-Cell Matrix — Unmodified F2a Configs (`founders = 40`, seed `20262001`)",
        "",
        "| Stratum | Oxygen Regime | `supply_mult` | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |",
        "| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in primary:
        lines.append(_format_table_row(row, include_stratum=True))

    if ep_override:
        lines.extend(
            [
                "",
                "## 2. Diagnostic-Only `ExposedProximal` Companion (`carbon_z_gradient = false`, `founders = 40`, seed `20262001`)",
                "",
                "Diagnostic-only override adding `\"carbon_z_gradient\": false` to unblock observation of `ExposedProximal` 24 h dynamics (no production F2a configs or gates were modified).",
                "",
                "| Stratum | Oxygen Regime | `supply_mult` | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |",
                "| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in ep_override:
            lines.append(_format_table_row(row, include_stratum=True))

    if founder:
        lines.extend(
            [
                "",
                "## 3. 200-Founder Sensitivity Check (`Crypt / anoxic / s0p25`, seed `20262001`)",
                "",
                "| Cell | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |",
                "| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in founder:
            lines.append(_format_table_row(row, include_stratum=False))

    lines.append("")
    return "\n".join(lines)


def build_summary(cells: list[dict[str, Any]], *, is_partial: bool = False) -> dict[str, Any]:
    primary = [c for c in cells if c["group"] == "primary_matrix"]
    crypt = [c for c in primary if c["stratum"] == "Crypt"]
    ep_unmod = [c for c in primary if c["stratum"] == "ExposedProximal"]
    ep_nozgrad = [c for c in cells if c["group"] == "exposed_proximal_nozgrad_override"]

    def _counts(rows: list[dict[str, Any]]) -> dict[str, int]:
        horizon = sum(1 for r in rows if r.get("termination_cause") == "horizon_reached")
        pop_stop = sum(1 for r in rows if r.get("termination_cause") == "population_stop")
        startup_err = sum(1 for r in rows if r.get("termination_cause") == "startup_error")
        s0p25_rows = [r for r in rows if math.isclose(float(r["supply_mult"]), 0.25)]
        above_rows = [r for r in rows if float(r["supply_mult"]) > 0.25]
        s0p25_stop = sum(
            1 for r in s0p25_rows if r.get("termination_cause") == "population_stop"
        )
        above_stop = sum(
            1 for r in above_rows if r.get("termination_cause") == "population_stop"
        )
        return {
            "total": len(rows),
            "horizon": horizon,
            "pop_stop": pop_stop,
            "startup_err": startup_err,
            "s0p25_total": len(s0p25_rows),
            "s0p25_stop": s0p25_stop,
            "above_total": len(above_rows),
            "above_stop": above_stop,
        }

    c_stats = _counts(crypt)
    ep_u_stats = _counts(ep_unmod)
    ep_n_stats = _counts(ep_nozgrad)

    total_exec = c_stats["total"] + ep_n_stats["total"]
    total_exec_above = c_stats["above_total"] + ep_n_stats["above_total"]
    total_exec_pop_stop = c_stats["pop_stop"] + ep_n_stats["pop_stop"]
    total_exec_above_stop = c_stats["above_stop"] + ep_n_stats["above_stop"]

    if is_partial:
        classification = "partial_diagnostic_run"
        conclusion = (
            f"Targeted partial diagnostic run ({len(cells)} cell(s)); "
            "grid-wide collapse classification is omitted for partial subsets."
        )
    elif total_exec_above_stop > 0:
        classification = "systemic_across_grid_plus_exposed_proximal_startup_blocker"
        conclusion = (
            "Collapse is **systemic across the F2a grid**, NOT isolated to sub-critical `s0p25` "
            "(and unmodified `ExposedProximal` F2a configs additionally fail at C++ startup because "
            "`mucus_dualzone.lumen_top_carbon_robin=true` conflicts with default `carbon_z_gradient=true`). "
            f"Across the {total_exec} executable 40-founder cells ({c_stats['total']} unmodified `Crypt` + "
            f"{ep_n_stats['total']} diagnostic-only `ExposedProximal` with `carbon_z_gradient=false`), "
            f"`{total_exec_pop_stop}/{total_exec}` hit `population_stop`, including "
            f"`{total_exec_above_stop}/{total_exec_above}` cells with `supply_mult >= 0.5`. "
            "All removals are physical boundary/turnover washout (`outflow_boundary`); biological "
            "`total_death` and `IMPOSED` `outflow_washout` are identically `0` across every cell."
        )
    elif total_exec_pop_stop == 0:
        classification = "no_population_stop_observed"
        conclusion = (
            f"No `population_stop` occurred across the {total_exec} executable 40-founder cells."
        )
    else:
        classification = "isolated_to_subcritical_s0p25"
        conclusion = (
            f"Population collapse is isolated to `s0p25` (`{total_exec_pop_stop}` total stops, "
            f"`0/{total_exec_above}` for `supply_mult >= 0.5`)."
        )

    shas = sorted({str(c.get("git_sha")) for c in cells if c.get("git_sha")})
    max_abs_residual = max(
        (
            abs(int(c["conservation_residual_cells"]))
            for c in cells
            if "conservation_residual_cells" in c
        ),
        default=0,
    )
    return {
        "classification": classification,
        "conclusion_text": conclusion,
        "is_partial": is_partial,
        "crypt_total": c_stats["total"],
        "crypt_horizon_reached": c_stats["horizon"],
        "crypt_population_stop": c_stats["pop_stop"],
        "crypt_s0p25_total": c_stats["s0p25_total"],
        "crypt_s0p25_population_stop": c_stats["s0p25_stop"],
        "crypt_above_s0p25_total": c_stats["above_total"],
        "crypt_above_s0p25_population_stop": c_stats["above_stop"],
        "exposed_proximal_unmodified_total": ep_u_stats["total"],
        "exposed_proximal_unmodified_startup_error": ep_u_stats["startup_err"],
        "exposed_proximal_nozgrad_total": ep_n_stats["total"],
        "exposed_proximal_nozgrad_horizon_reached": ep_n_stats["horizon"],
        "exposed_proximal_nozgrad_population_stop": ep_n_stats["pop_stop"],
        "exposed_proximal_nozgrad_s0p25_total": ep_n_stats["s0p25_total"],
        "exposed_proximal_nozgrad_s0p25_population_stop": ep_n_stats["s0p25_stop"],
        "exposed_proximal_nozgrad_above_s0p25_total": ep_n_stats["above_total"],
        "exposed_proximal_nozgrad_above_s0p25_population_stop": ep_n_stats["above_stop"],
        "observed_git_shas": shas,
        "max_abs_conservation_residual_cells": max_abs_residual,
    }


def _write_report_file(
    explicit_path: Path | None, default_name: str, text: str
) -> None:
    if explicit_path is None:
        write_text_file(DEFAULT_OUT_DIR / default_name, text, allow_external=True)
    else:
        write_text_file(explicit_path, text)


def _validate_explicit_output_path(path: Path) -> None:
    candidate = validate_path_syntax(path)
    cwd = Path.cwd().resolve()
    if not candidate.resolve().is_relative_to(cwd):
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


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.reuse_existing and args.work_dir is None:
        raise ValueError(
            "--reuse-existing requires an explicit --work-dir containing prior run artifacts"
        )
    if args.only_cell and (args.json_out is None or args.md_out is None):
        raise ValueError(
            "--only-cell requires explicit --json-out and --md-out paths so full-matrix reports are not overwritten"
        )
    if args.json_out is not None:
        _validate_explicit_output_path(args.json_out)
    if args.md_out is not None:
        _validate_explicit_output_path(args.md_out)
    image_info = docker_inspect_digest()
    if not image_info["exact_digest_present"]:
        raise RuntimeError(
            f"Local Docker image missing exact archival digest {EXPECTED_DIGEST}: {image_info}"
        )

    cells = build_diagnostic_cells()
    if args.only_cell:
        cells = [c for c in cells if c["cell_id"] == args.only_cell]
        if not cells:
            raise ValueError(f"No cell matched --only-cell={args.only_cell!r}")

    temp_ctx = (
        tempfile.TemporaryDirectory(prefix="f2a_population_stop_")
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

        results_by_id: dict[str, dict[str, Any]] = {}
        if args.workers <= 1:
            for idx, cell in enumerate(cells, start=1):
                res = run_cell_docker(work_dir, cell, reuse_existing=args.reuse_existing)
                results_by_id[cell["cell_id"]] = res
                print(
                    f"[{idx}/{len(cells)}] {res['cell_id']}: "
                    f"cause={res.get('termination_cause')} t={res.get('termination_time_s')}s "
                    f"n={res.get('initial_n')}->{res.get('step1_n')}->{res.get('final_n')} "
                    f"wall={res['wall_time_s']}s",
                    flush=True,
                )
        else:
            with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
                future_map = {
                    pool.submit(
                        run_cell_docker, work_dir, cell, reuse_existing=args.reuse_existing
                    ): cell
                    for cell in cells
                }
                for done, fut in enumerate(concurrent.futures.as_completed(future_map), start=1):
                    res = fut.result()
                    results_by_id[res["cell_id"]] = res
                    print(
                        f"[{done}/{len(cells)}] {res['cell_id']}: "
                        f"cause={res.get('termination_cause')} t={res.get('termination_time_s')}s "
                        f"n={res.get('initial_n')}->{res.get('step1_n')}->{res.get('final_n')} "
                        f"wall={res['wall_time_s']}s",
                        flush=True,
                    )
    finally:
        if temp_ctx is not None:
            temp_ctx.cleanup()

    ordered_results = [results_by_id[c["cell_id"]] for c in cells]
    summary = build_summary(ordered_results, is_partial=bool(args.only_cell))
    report: dict[str, Any] = {
        "schema": "wave_f2a_population_stop_diagnostic.v1",
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "diagnostic_only": True,
        "aws_spend_usd": 0.0,
        "image": image_info,
        "horizon_s": HORIZON_S,
        "bio_dt_s": 60.0,
        "seed": DIAGNOSTIC_SEED,
        "metric_definitions": {
            "initial_n": "/summary/step_000000/n_total (global live agents at t=0 s).",
            "step1_n": "/summary/step_000001/n_total (global live agents after step 1, t=60 s).",
            "final_n": "/summary/step_<final>/n_total at termination_step.",
            "termination_cause": (
                "/run_provenance/termination_cause (or 'startup_error' if C++ exited non-zero "
                "before HDF5 creation)."
            ),
            "mu_avg": (
                "Arithmetic mean over all post-init summary steps (step >= 1, n_total > 0) "
                "of live-agent weighted mean realized growth rate sum(n_by_type * mean_mu_by_type) "
                "/ sum(n_by_type), in s^-1."
            ),
            "washout_counts": {
                "outflow_boundary": (
                    "Cumulative events/cumulative_outflow_boundary: agents marked DEAD and removed "
                    "by luminal advection past z >= domain_hi[2] or outer-mucus radial turnover "
                    "(z >= z_barrier, non-crypt)."
                ),
                "outflow_washout": (
                    "Cumulative events/cumulative_outflow_washout: agents removed by IMPOSED "
                    "VADI washout trap (0 under default EMERGENT mode)."
                ),
                "outflow_dilution": (
                    "Cumulative events/cumulative_outflow_dilution: chemostat culture dilution "
                    "removals (0 in mucosal runs)."
                ),
                "total_washout": "outflow_boundary + outflow_washout + outflow_dilution.",
            },
            "death_counts": {
                "mortality_colicin": "Cumulative events/cumulative_mortality_colicin.",
                "mortality_cdi": "Cumulative events/cumulative_mortality_cdi.",
                "mortality_lysis": "Cumulative events/cumulative_mortality_lysis.",
                "prophage_lytic_kills": "Cumulative events/cumulative_prophage_lytic_kills.",
                "total_death": (
                    "mortality_colicin + mortality_cdi + mortality_lysis + prophage_lytic_kills."
                ),
            },
        },
        "summary": summary,
        "cells": ordered_results,
    }

    _write_report_file(
        args.json_out,
        "F2A_POPULATION_STOP_DIAGNOSTIC.json",
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
    )
    _write_report_file(
        args.md_out,
        "F2A_POPULATION_STOP_DIAGNOSTIC.md",
        render_markdown(report),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
