#!/usr/bin/env python3
"""Local CPU-only multiscale diagnostic probe pack.

This harness produces empirical engine-behavior diagnostics for multiscale
redesign.  It is not held-out scoring and it is not parameter retuning.

``--execute-all`` runs the three probe packs one serial local CPU job at a
time.  Raw HDF5 files are transient extraction inputs only: each is deleted
immediately after metrics are extracted, and no raw HDF5 file is a deliverable.
Without execution flags the script reduces cached per-run extraction records
into the committed CSV, JSON, and Markdown artifacts.  Reduction is fail-closed:
an incomplete or absent cache raises before touching the committed artifacts.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import subprocess
import sys
import time
from functools import lru_cache
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
if str(REPO / "python") not in sys.path:
    sys.path.insert(0, str(REPO / "python"))
SPEC14_SEC8 = REPO / "experiments" / "spec14_sec8"
if str(SPEC14_SEC8) not in sys.path:
    sys.path.insert(0, str(SPEC14_SEC8))

from campaign_numerics import pin_and_validate_campaign_numerics


def import_ws2a_v2_build_row():
    """Import the WS2A helper without inheriting a same-named prepare module.

    Several experiment harnesses use the bare module name ``prepare``.  pytest
    imports more than one of those harnesses in a single process, so the correct
    spec14_sec8 module is not necessarily the one already present in
    ``sys.modules``.  The temporary removal is scoped to this import only.
    """
    prior_path = list(sys.path)
    had_prepare = "prepare" in sys.modules
    prior_prepare = sys.modules.pop("prepare", None)
    sys.path.insert(0, str(SPEC14_SEC8))
    try:
        from prepare_workstream2a_v2 import build_row
    finally:
        sys.path[:] = prior_path
        sys.modules.pop("prepare", None)
        if had_prepare:
            sys.modules["prepare"] = prior_prepare
    return build_row


build_ws2a_v2_row = import_ws2a_v2_build_row()

from gut_ibm_tools.path_utils import write_json_file, write_text_file

DIAG_DIR = REPO / "experiments" / "multiscale_diagnostics"
WORK_DIR = DIAG_DIR / "probe_pack_work"
BINARY = REPO / "build-serial" / "gut_ibm"
BASE_L3_CFG = (
    REPO
    / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
)

PROBE1_CSV = DIAG_DIR / "probe1_carbon_ladder.csv"
PROBE2_CSV = DIAG_DIR / "probe2_chemostat_phase_map.csv"
PROBE3_CSV = DIAG_DIR / "probe3_layer3_sensitivity.csv"
SUMMARY_JSON = DIAG_DIR / "MULTISCALE_DIAGNOSTICS_SUMMARY.json"
READOUT_MD = DIAG_DIR / "MULTISCALE_DIAGNOSTICS_READOUT.md"

DIAGNOSTIC_LABEL = (
    "empirical engine-behavior diagnostics for multiscale redesign "
    "(NOT held-out scoring or parameter retuning)"
)
BASELINE_SHA = "ba69b1264ee8073ccda4edb6df81a0435a225ce6"
DT_S = 60.0
EXTRACTION_VERSION = 2
PRIMARY_SEED = 20261201
EXTRA_SEEDS = (20261202, 20261203)
LAYER3_SEEDS = tuple(range(20261201, 20261206))
REGION_ORDER = ("cecum", "transverse", "descending")

KEY_YIELD_CARBON = "metabolism.yield_carbon"
KEY_ACID_INHIBITION_ENABLED = "metabolism.acid_inhibition_enabled"
KEY_ACID_INHIBITION_KI = "metabolism.acid_inhibition_Ki"
LOCKED_PHYSICS_PINS: dict[str, Any] = {
    KEY_YIELD_CARBON: 3.18,
    KEY_ACID_INHIBITION_ENABLED: False,
    KEY_ACID_INHIBITION_KI: 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
    "layer2.live_physics_mode": "inherit",
    "layer2.live_oxygen_preset": "tissue_robin_healthy",
}

PATCH_TABLE_SUPPLY = (0.25, 0.5, 1.0, 2.0, 4.0)
PATCH_TABLE_PEAK = dict(zip(PATCH_TABLE_SUPPLY, (100, 100, 122, 1063, 9046)))
PATCH_TABLE_MU_FRAC = dict(
    zip(PATCH_TABLE_SUPPLY, (0.029, 0.083, 0.082, 0.197, 0.189))
)
PATCH_TABLE_PROVENANCE = {
    "source": "src/layer2/patch_table.h at ba69b12",
    "ladder_domain_um": [200.0, 200.0, 100.0],
    "ladder_volume_ml": 4.0e-6,
    "mu_max_per_s": 5.0e-4,
}

PROBE1_COLUMNS = [
    "ladder_arm",
    "domain_um",
    "supply_mult",
    "oxygen_mode",
    "seed",
    "termination_cause",
    "reached_time_h",
    "peak_agents",
    "final_agents",
    "measured_mu_frac",
    "compiled_patch_table_peak",
    "compiled_patch_table_mu_frac",
    "peak_ratio_new_vs_old",
    "oxygen_negative_excursion_events",
    "delivery_infeasible_lines",
    "wall_s",
]

PROBE2_CARBON_BOUNDARIES = (5.0e-4, 1.0e-3, 2.5e-3, 5.0e-3)
PROBE2_DILUTIONS_PER_H = (0.10, 0.25, 0.40, 0.60)
PROBE2_COLUMNS = [
    "carbon_boundary_conc_mol_m3",
    "dilution_per_h",
    "horizon_h",
    "stability_confirmation",
    "termination_cause",
    "reached_time_h",
    "final_agents",
    "min_agents",
    "max_agents",
    "final_mu_avg_per_s",
    "dilution_per_s",
    "mu_over_D",
    "dN_dt_last_6h",
    "wall_s",
]

PROBE3_COLUMNS = [
    "condition",
    "region",
    "occupancy_frac",
    "patch_cells",
    "pool_cells",
    "mean_cfu_ml",
    "log10_genome_equiv_per_g",
    "left_over_right_ratio",
    "stool_cfu_per_g",
    "host_scale_warning",
    "ledger_closed",
]

PROBE3_CONDITIONS: dict[str, dict[str, Any]] = {
    "baseline_locked": {
        "json_exposed": True,
        "overrides": {},
        "description": "human_mri preset accessibility cecum=0.90, transverse=0.70, descending=0.05",
    },
    "desc_access_0p30": {
        "json_exposed": False,
        "overrides": {},
        "description": "blocked: no JSON parser key can set descending mucus_accessibility=0.30",
    },
    "desc_access_0p70": {
        "json_exposed": False,
        "overrides": {},
        "description": "blocked: no JSON parser key can set descending mucus_accessibility=0.70",
    },
    "desc_access_0p90": {
        "json_exposed": False,
        "overrides": {},
        "description": "blocked: no JSON parser key can set uniform mucus_accessibility=0.90",
    },
    "area_scaled_pool_exit": {
        "json_exposed": True,
        "overrides": {"scale_pool_exit_by_area_fraction": True},
        "description": "baseline accessibility with scale_pool_exit_by_area_fraction=true",
    },
    "post_purge_baseline": {
        "json_exposed": True,
        "overrides": {"purge_at_s": 86400.0, "purge_fraction": 0.9},
        "description": "baseline accessibility with 90% purge at 24 h",
    },
}

LAYER3_EXPLICIT_ENGINE_DEFAULTS: dict[str, Any] = {
    "metabolism.acid_inhibition_max": 0.8,
    "metabolism.acetate_pKa": 4.76,
    "oxygen.anaerobic_mu_factor": 0.55,
    "oxygen.anaerobic_carbon_cost_factor": 4.1,
    "oxygen.ferm_acid_yield": 1.0,
}

LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS: dict[str, Any] = {
    "patch_lateral_m": 300.0e-6,
    "patch_depth_m": 150.0e-6,
    "mucus_thickness_m": 200.0e-6,
    "occupancy_min_agents": 1,
    "bloom_sustain_s": 3600.0,
    "spatial_packing_fraction": 0.6,
    "cell_radius_m": 0.5e-6,
}

PROGRESS_RE = re.compile(
    r"^Step\s+(?P<step>\d+)\s+"
    r"t=(?P<time>[0-9.eE+-]+)s\s+"
    r"dt=(?P<dt>[0-9.eE+-]+)s\s+"
    r"global_agents=(?P<agents>\d+)\s+"
    r"density_cells_per_mL=(?P<density>[0-9.eE+-]+)\s+"
    r"local_agents=(?P<local>\d+)\s+"
    r"mu_avg=(?P<mu>[0-9.eE+-]+)",
    re.MULTILINE,
)
EARLY_TERMINATION_RE = re.compile(
    r"Simulation ended early: cause=(?P<cause>\S+)\s+"
    r"reached_time=(?P<reached>[0-9.eE+-]+)s\s+"
    r"requested_time=(?P<requested>[0-9.eE+-]+)s"
)
COMPLETE_TERMINATION_RE = re.compile(
    r"Simulation complete: cause=(?P<cause>\S+)\s+"
    r"reached_time=(?P<reached>[0-9.eE+-]+)s\s+"
    r"requested_time=(?P<requested>[0-9.eE+-]+)s"
)
OXYGEN_NEGATIVE_RE = re.compile(
    r"delivery species oxygen had (?P<count>[0-9.eE+-]+) "
    r"negative-concentration excursion events"
)


def canonical_json(payload: Any) -> str:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)


def canonical_sha256(payload: Any) -> str:
    return hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def config_key_value(cfg: dict[str, Any], dotted_key: str) -> Any:
    if dotted_key in cfg:
        return cfg[dotted_key]
    current: Any = cfg
    for part in dotted_key.split("."):
        if not isinstance(current, dict) or part not in current:
            raise KeyError(f"missing config key: {dotted_key}")
        current = current[part]
    return current


def validate_locked_physics_explicit(cfg: dict[str, Any], label: str) -> None:
    for key, expected in LOCKED_PHYSICS_PINS.items():
        try:
            observed = config_key_value(cfg, key)
        except KeyError as exc:
            raise ValueError(f"{label}: missing locked physics pin {key}") from exc
        if type(observed) is not type(expected) or observed != expected:
            raise ValueError(
                f"{label}: locked physics pin {key} is {observed!r}, expected {expected!r}"
            )


def pin_config(cfg: dict[str, Any], label: str) -> dict[str, Any]:
    pinned = pin_and_validate_campaign_numerics(cfg, f"multiscale_diagnostics:{label}")
    validate_locked_physics_explicit(pinned, label)
    return pinned


def json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    lines: list[str] = []
    class ListWriter:
        def __init__(self) -> None:
            self.lines = lines

        def write(self, text: str) -> None:
            self.lines.append(text)

    writer = csv.DictWriter(ListWriter(), fieldnames=fieldnames, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, "".join(lines), allow_external=True)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def fmt_value(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.12g}"
    return value


def csv_ready(rows: list[dict[str, Any]], columns: list[str]) -> list[dict[str, Any]]:
    return [{key: fmt_value(row.get(key)) for key in columns} for row in rows]


def decode_h5_scalar(value: Any) -> Any:
    arr = np.asarray(value)
    if arr.size == 0:
        return ""
    item = arr.flat[0]
    if isinstance(item, bytes):
        return item.decode("utf-8", errors="replace")
    if arr.dtype.kind == "S":
        return np.asarray(item).tobytes().decode("utf-8", errors="replace").rstrip("\x00")
    if isinstance(item, (np.integer,)):
        return int(item)
    if isinstance(item, (np.floating,)):
        return float(item)
    return item


def read_h5_run_provenance(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    with h5py.File(path, "r") as handle:
        if "run_provenance" not in handle:
            return {}
        group = handle["run_provenance"]
        return {
            key: decode_h5_scalar(group[key][()])
            for key in group
            if isinstance(group[key], h5py.Dataset)
        }


def parse_termination_from_log(log_text: str, requested_time_s: float) -> dict[str, Any]:
    match = EARLY_TERMINATION_RE.search(log_text) or COMPLETE_TERMINATION_RE.search(log_text)
    if match:
        return {
            "termination_cause": match.group("cause"),
            "termination_time_s": float(match.group("reached")),
            "requested_time_s": float(match.group("requested")),
        }
    return {
        "termination_cause": "unparsed",
        "termination_time_s": None,
        "requested_time_s": requested_time_s,
    }


def parse_progress(log_text: str) -> list[dict[str, float | int]]:
    rows = []
    for match in PROGRESS_RE.finditer(log_text):
        step = int(match.group("step"))
        rows.append(
            {
                "step": step,
                # Console t= is rounded to three significant digits after the
                # first progress line; fixed-step runs use the integer step as
                # the exact time coordinate instead.
                "time_s": step * DT_S,
                "agents": int(match.group("agents")),
                "mu_per_s": float(match.group("mu")),
            }
        )
    return rows


def parse_wall_seconds(time_path: Path, fallback_s: float) -> float:
    if not time_path.is_file():
        return fallback_s
    match = re.search(r"wall=(?P<wall>[0-9.eE+-]+)", time_path.read_text(encoding="utf-8"))
    return float(match.group("wall")) if match else fallback_s


def count_delivery_infeasible_lines(log_text: str) -> int:
    return sum(1 for line in log_text.splitlines() if line.startswith("Delivery infeasible:"))


def oxygen_negative_events(log_text: str) -> int:
    events = [int(float(match.group("count"))) for match in OXYGEN_NEGATIVE_RE.finditer(log_text)]
    return max(events, default=0)


def hdf5_probe_schedule() -> dict[str, Any]:
    return {
        "enabled": True,
        "schedule": {
            "summary": 0,
            "agents": 0,
            "grid": 0,
            "lineage": 0,
            "genome": 0,
            "provenance": 999999,
        },
    }


def base_live_hdf5_config(h5_path: Path) -> dict[str, Any]:
    return {
        "hdf5_file": str(h5_path),
        "hdf5": hdf5_probe_schedule(),
    }


def ensure_execution_binary() -> None:
    if not BINARY.is_file():
        raise FileNotFoundError(f"missing local serial binary: {BINARY}")


def run_engine_config(cfg: dict[str, Any], config_path: Path, log_path: Path, time_path: Path) -> tuple[float, str]:
    ensure_execution_binary()
    config_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    time_path.parent.mkdir(parents=True, exist_ok=True)
    if cfg.get("hdf5_file"):
        Path(str(cfg["hdf5_file"])).parent.mkdir(parents=True, exist_ok=True)
    layer3_cfg = cfg.get("layer3")
    if isinstance(layer3_cfg, dict):
        for output_key in ("timeseries_file", "provenance_file"):
            if layer3_cfg.get(output_key):
                Path(str(layer3_cfg[output_key])).parent.mkdir(parents=True, exist_ok=True)
    write_json_file(config_path, cfg, indent=1, allow_external=True)
    command = [
        "/usr/bin/time",
        "-f",
        "wall=%e rss=%M",
        "-o",
        str(time_path),
        str(BINARY),
        str(config_path),
    ]
    start = time.monotonic()
    with log_path.open("w", encoding="utf-8") as log_handle:
        proc = subprocess.run(
            command,
            cwd=REPO,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=3 * 3600,
        )
    fallback_wall = time.monotonic() - start
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        tail = "\n".join(log_text.splitlines()[-30:])
        raise RuntimeError(f"{config_path.name} exited rc={proc.returncode}\n{tail}")
    return parse_wall_seconds(time_path, fallback_wall), log_text


@lru_cache(maxsize=1)
def binary_content_sha256() -> str:
    ensure_execution_binary()
    digest = hashlib.sha256()
    with BINARY.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cached_record(path: Path, config_sha: str, binary_sha: str) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    payload = json.loads(path.read_text(encoding="utf-8"))
    if (
        payload.get("config_sha256") == config_sha
        and payload.get("extraction_version") == EXTRACTION_VERSION
        and payload.get("binary_sha256") == binary_sha
    ):
        return payload
    return None


def write_record(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    write_json_file(path, json_safe(payload), indent=1, allow_external=True)


def execute_live_record(
    *,
    probe: str,
    run_id: str,
    cfg: dict[str, Any],
    initial_agents: int,
) -> dict[str, Any]:
    probe_dir = WORK_DIR / probe
    row_path = probe_dir / "records" / f"{run_id}.json"
    config_sha = canonical_sha256(cfg)
    binary_sha = binary_content_sha256()
    cached = cached_record(row_path, config_sha, binary_sha)
    if cached is not None:
        return cached

    config_path = probe_dir / "configs" / f"{run_id}.json"
    log_path = probe_dir / "logs" / f"{run_id}.log"
    time_path = probe_dir / "logs" / f"{run_id}.time"
    h5_path = Path(str(cfg.get("hdf5_file", probe_dir / "hdf5" / f"{run_id}.h5")))
    wall_s = 0.0
    log_text = ""
    try:
        wall_s, log_text = run_engine_config(cfg, config_path, log_path, time_path)
        provenance = read_h5_run_provenance(h5_path)
    finally:
        h5_path.unlink(missing_ok=True)

    requested = float(cfg["total_time"])
    termination = parse_termination_from_log(log_text, requested)
    if provenance.get("termination_cause"):
        termination["termination_cause"] = str(provenance["termination_cause"])
    if provenance.get("termination_time") is not None:
        termination["termination_time_s"] = float(provenance["termination_time"])

    progress = parse_progress(log_text)
    counts = [initial_agents] + [int(row["agents"]) for row in progress]
    weighted_numer = sum(int(row["agents"]) * float(row["mu_per_s"]) for row in progress)
    weighted_denom = sum(int(row["agents"]) for row in progress)
    mean_mu = weighted_numer / weighted_denom if weighted_denom > 0 else 0.0
    final_agents = int(progress[-1]["agents"]) if progress else 0
    final_mu = float(progress[-1]["mu_per_s"]) if progress else 0.0

    record = {
        "run_id": run_id,
        "probe": probe,
        "extraction_version": EXTRACTION_VERSION,
        "config_sha256": config_sha,
        "binary_sha256": binary_sha,
        "binary_git_sha": provenance.get("git_sha", "unavailable"),
        "termination_cause": termination["termination_cause"],
        "termination_time_s": termination["termination_time_s"],
        "requested_time_s": termination["requested_time_s"],
        "wall_s": wall_s,
        "progress_points": len(progress),
        "initial_agents": initial_agents,
        "peak_agents": max(counts),
        "min_agents": min(counts),
        "max_agents": max(counts),
        "final_agents": final_agents,
        "final_mu_avg_per_s": final_mu,
        "cell_time_mean_mu_per_s": mean_mu,
        "oxygen_negative_excursion_events": oxygen_negative_events(log_text),
        "delivery_infeasible_lines": count_delivery_infeasible_lines(log_text),
        "progress": progress,
    }
    write_record(row_path, record)
    return record


def locked_layer23_disabled() -> dict[str, Any]:
    return {
        "layer2": {
            "enabled": False,
            "bloom_factor": 100.0,
            "live_physics_mode": "inherit",
            "live_oxygen_preset": "tissue_robin_healthy",
        },
        "layer3": {"enabled": False, "reattach_p0": 5.0e-4},
    }


def probe1_config(
    *,
    supply_mult: float,
    oxygen_preset: str,
    oxygen_vbf_sink: float | None,
    seed: int,
    domain_um: tuple[float, float, float],
    founder_count: int,
    run_id: str,
    bonus_composition: bool,
) -> dict[str, Any]:
    x_um, y_um, z_um = domain_um
    h5_path = WORK_DIR / "probe1" / "hdf5" / f"{run_id}.h5"
    if bonus_composition:
        initial_strains = [
            {"type": 1, "name": "null_control", "count": founder_count // 2, "mu_max": 5.0e-4, "plasmids": []},
            {"type": 2, "name": "sensitive", "count": founder_count - founder_count // 2, "mu_max": 5.0e-4, "plasmids": []},
        ]
    else:
        initial_strains = [
            {"type": 1, "name": "neutral_probe", "count": founder_count, "mu_max": 5.0e-4, "plasmids": []}
        ]
    proxy_geometry = bonus_composition
    cfg: dict[str, Any] = {
        "_comment": [
            DIAGNOSTIC_LABEL,
            "Probe 1 carbon ladder / oxygen clipping diagnostic; local serial CPU only",
            f"run_id={run_id}; seed={seed}; supply_mult={supply_mult}",
        ],
        "seed": int(seed),
        "bio_dt": DT_S,
        "total_time": 43200.0,
        "output_interval": DT_S,
        "domain_x": x_um * 1.0e-6,
        "domain_y": y_um * 1.0e-6,
        "domain_z": z_um * 1.0e-6,
        "grid_dx": 2.0e-6 if proxy_geometry else 4.0e-6,
        "mucus_thickness": z_um * 1.0e-6,
        **({"distal_length": z_um * 1.0e-6} if proxy_geometry else {}),
        "peristaltic_enabled": False,
        "crypts_enabled": False,
        "carbon.boundary_conc": 5.0e-3 * supply_mult,
        "metabolism.uptake_limit": "delivery",
        KEY_YIELD_CARBON: 3.18,
        KEY_ACID_INHIBITION_ENABLED: False,
        KEY_ACID_INHIBITION_KI: 2.0,
        "metabolism.b12_growth_essential": False,
        "b12.initial_conc": 1.0e-9,
        "receptor.btub_competitor_conc": 1.0e-9,
        "oxygen.preset": oxygen_preset,
        "oxygen.k_ROS": 0.0,
        **({"oxygen.vbf_sink": oxygen_vbf_sink} if oxygen_vbf_sink is not None else {}),
        "dysbiosis_threshold": 1.0e10,
        "initial_population.placement": "legacy" if proxy_geometry else "z_slab",
        **(
            {}
            if proxy_geometry
            else {
                "initial_population.z_min": 0.0,
                "initial_population.z_max": min(20.0e-6, z_um * 1.0e-6),
            }
        ),
        "initial_strains": initial_strains,
        **locked_layer23_disabled(),
        **base_live_hdf5_config(h5_path),
    }
    return pin_config(cfg, f"probe1:{run_id}")


def supply_token(value: float) -> str:
    return f"{value:g}".replace(".", "p")


def probe1_ladder_jobs(seeds_by_supply: dict[float, list[int]]) -> list[dict[str, Any]]:
    jobs = []
    arms = (
        ("ladder_A", "oxygen_disabled", "o2_off", None),
        ("ladder_B", "tissue_robin_healthy", "tissue_robin_healthy", 0.1),
    )
    for arm, oxygen_mode, preset, sink in arms:
        for supply in PATCH_TABLE_SUPPLY:
            for seed in seeds_by_supply[supply]:
                run_id = f"p1_{arm}_s{supply_token(supply)}_seed{seed}"
                jobs.append(
                    {
                        "run_id": run_id,
                        "ladder_arm": arm,
                        "domain_um": "200x200x100",
                        "domain_tuple": (200.0, 200.0, 100.0),
                        "supply_mult": supply,
                        "oxygen_mode": oxygen_mode,
                        "oxygen_preset": preset,
                        "oxygen_vbf_sink": sink,
                        "seed": seed,
                        "founder_count": 100,
                        "bonus_composition": False,
                    }
                )
    return jobs


def probe1_bonus_jobs() -> list[dict[str, Any]]:
    jobs = []
    for supply in (1.0, 2.0):
        for sink in (0.1, 0.0):
            sink_token = "0p10" if sink > 0.0 else "0p00"
            arm = f"bonus60_sink{sink_token}"
            run_id = f"p1_{arm}_s{supply_token(supply)}_seed{PRIMARY_SEED}"
            jobs.append(
                {
                    "run_id": run_id,
                    "ladder_arm": arm,
                    "domain_um": "60x60x60",
                    "domain_tuple": (60.0, 60.0, 60.0),
                    "supply_mult": supply,
                    "oxygen_mode": (
                        "tissue_robin_healthy" if sink > 0.0 else "tissue_robin_healthy_vbf_sink0"
                    ),
                    "oxygen_preset": "tissue_robin_healthy",
                    "oxygen_vbf_sink": sink,
                    "seed": PRIMARY_SEED,
                    "founder_count": 20,
                    "bonus_composition": True,
                }
            )
    return jobs


def probe1_job_config(job: dict[str, Any]) -> dict[str, Any]:
    return probe1_config(
        supply_mult=float(job["supply_mult"]),
        oxygen_preset=str(job["oxygen_preset"]),
        oxygen_vbf_sink=job["oxygen_vbf_sink"],
        seed=int(job["seed"]),
        domain_um=tuple(job["domain_tuple"]),
        founder_count=int(job["founder_count"]),
        run_id=str(job["run_id"]),
        bonus_composition=bool(job["bonus_composition"]),
    )


def execute_probe1_job(job: dict[str, Any]) -> dict[str, Any]:
    cfg = probe1_job_config(job)
    record = execute_live_record(
        probe="probe1",
        run_id=str(job["run_id"]),
        cfg=cfg,
        initial_agents=int(job["founder_count"]),
    )
    supply = float(job["supply_mult"])
    compiled_peak = PATCH_TABLE_PEAK.get(supply) if job["domain_um"] == "200x200x100" else None
    compiled_mu = PATCH_TABLE_MU_FRAC.get(supply) if job["domain_um"] == "200x200x100" else None
    peak_ratio = (
        float(record["peak_agents"]) / float(compiled_peak)
        if compiled_peak not in (None, 0)
        else None
    )
    row = {
        "ladder_arm": job["ladder_arm"],
        "domain_um": job["domain_um"],
        "supply_mult": supply,
        "oxygen_mode": job["oxygen_mode"],
        "seed": int(job["seed"]),
        "termination_cause": record["termination_cause"],
        "reached_time_h": (record["termination_time_s"] or 0.0) / 3600.0,
        "peak_agents": record["peak_agents"],
        "final_agents": record["final_agents"],
        "measured_mu_frac": record["cell_time_mean_mu_per_s"] / 5.0e-4,
        "compiled_patch_table_peak": compiled_peak,
        "compiled_patch_table_mu_frac": compiled_mu,
        "peak_ratio_new_vs_old": peak_ratio,
        "oxygen_negative_excursion_events": int(record["oxygen_negative_excursion_events"]),
        "delivery_infeasible_lines": record["delivery_infeasible_lines"],
        "wall_s": record["wall_s"],
    }
    return {"csv_row": row, "record": record, "job": {k: v for k, v in job.items() if k != "domain_tuple"}}


def projected_probe1_replication_wall(rows: list[dict[str, Any]]) -> float:
    ladder_rows = [
        row
        for row in rows
        if str(row["job"]["ladder_arm"]).startswith("ladder_")
        and int(row["job"]["seed"]) == PRIMARY_SEED
    ]
    primary_wall = sum(float(row["csv_row"]["wall_s"]) for row in ladder_rows)
    replicate_basis = sum(
        float(row["csv_row"]["wall_s"])
        for row in ladder_rows
        if float(row["job"]["supply_mult"]) in (1.0, 2.0)
    )
    return primary_wall + 2.0 * replicate_basis


def execute_probe1(replication: str) -> dict[str, Any]:
    seeds_by_supply = {supply: [PRIMARY_SEED] for supply in PATCH_TABLE_SUPPLY}
    primary_jobs = probe1_ladder_jobs(seeds_by_supply)
    rows = [execute_probe1_job(job) for job in primary_jobs]
    projected_wall = projected_probe1_replication_wall(rows)
    replicate = replication == "3" or (replication == "auto" and projected_wall < 600.0)
    if replicate:
        replicated_seeds = {
            supply: [PRIMARY_SEED, *EXTRA_SEEDS] if supply in (1.0, 2.0) else [PRIMARY_SEED]
            for supply in PATCH_TABLE_SUPPLY
        }
        all_ladder_jobs = probe1_ladder_jobs(replicated_seeds)
        extra_jobs = [job for job in all_ladder_jobs if int(job["seed"]) != PRIMARY_SEED]
        rows.extend(execute_probe1_job(job) for job in extra_jobs)
    rows.extend(execute_probe1_job(job) for job in probe1_bonus_jobs())
    return {
        "rows": rows,
        "replication_mode": replication,
        "replicated_1x_2x": replicate,
        "projected_ladder_wall_s_with_replicates": projected_wall,
    }


def probe2_config(
    *,
    carbon_boundary: float,
    dilution_per_h: float,
    horizon_h: float,
    run_id: str,
) -> dict[str, Any]:
    _, cfg, _ = build_ws2a_v2_row(
        block="corrinoid_bridge_legacy",
        effective_label="shared_null",
        effective_b12=1.0e-9,
        treatment="null",
        seed=PRIMARY_SEED,
        sos_mode="legacy",
        iron_conc=None,
    )
    cfg["total_time"] = horizon_h * 3600.0
    cfg["carbon.boundary_conc"] = carbon_boundary
    cfg["culture.dilution_rate"] = dilution_per_h / 3600.0
    cfg["output_interval"] = DT_S
    cfg[KEY_YIELD_CARBON] = 3.18
    cfg[KEY_ACID_INHIBITION_ENABLED] = False
    cfg[KEY_ACID_INHIBITION_KI] = 2.0
    cfg.update(locked_layer23_disabled())
    cfg.update(base_live_hdf5_config(WORK_DIR / "probe2" / "hdf5" / f"{run_id}.h5"))
    cfg["_comment"] = [
        DIAGNOSTIC_LABEL,
        "Probe 2 locked WS2A v2 vitro_chemostat phase-map diagnostic; local serial CPU only",
        f"run_id={run_id}; carbon_boundary={carbon_boundary}; D={dilution_per_h} per h",
    ]
    return pin_config(cfg, f"probe2:{run_id}")


def scientific_token(value: float) -> str:
    return (
        f"{value:.12g}"
        .replace("e-", "em")
        .replace("e+", "ep")
        .replace(".", "p")
    )


def parse_scientific_token(token: str) -> float:
    return float(token.replace("em", "e-").replace("ep", "e+").replace("p", "."))


def probe2_run_id(carbon_boundary: float, dilution_per_h: float, horizon_h: float) -> str:
    return (
        f"p2_c{scientific_token(carbon_boundary)}_d{dilution_per_h:g}perh_"
        f"h{horizon_h:g}_seed{PRIMARY_SEED}"
    ).replace(".", "p")


def execute_probe2_cell(
    carbon_boundary: float,
    dilution_per_h: float,
    horizon_h: float,
    stability_confirmation: bool,
) -> dict[str, Any]:
    run_id = probe2_run_id(carbon_boundary, dilution_per_h, horizon_h)
    cfg = probe2_config(
        carbon_boundary=carbon_boundary,
        dilution_per_h=dilution_per_h,
        horizon_h=horizon_h,
        run_id=run_id,
    )
    record = execute_live_record(
        probe="probe2", run_id=run_id, cfg=cfg, initial_agents=120
    )
    progress = record["progress"]
    end_h = horizon_h
    start_h = max(0.0, horizon_h - 6.0)
    slope = log10_population_slope(progress, start_h, end_h)
    dilution_per_s = dilution_per_h / 3600.0
    final_mu = float(record["final_mu_avg_per_s"])
    row = {
        "carbon_boundary_conc_mol_m3": carbon_boundary,
        "dilution_per_h": dilution_per_h,
        "horizon_h": horizon_h,
        "stability_confirmation": int(stability_confirmation),
        "termination_cause": record["termination_cause"],
        "reached_time_h": (record["termination_time_s"] or 0.0) / 3600.0,
        "final_agents": record["final_agents"],
        "min_agents": record["min_agents"],
        "max_agents": record["max_agents"],
        "final_mu_avg_per_s": final_mu,
        "dilution_per_s": dilution_per_s,
        "mu_over_D": final_mu / dilution_per_s if dilution_per_s > 0.0 else None,
        "dN_dt_last_6h": slope,
        "wall_s": record["wall_s"],
    }
    return {
        "csv_row": row,
        "record": record,
        "cell": {
            "carbon_boundary_conc_mol_m3": carbon_boundary,
            "dilution_per_h": dilution_per_h,
        },
    }


def log10_population_window(
    progress: list[dict[str, float | int]], start_h: float, end_h: float
) -> list[tuple[float, float]]:
    return [
        (float(row["time_s"]) / 3600.0, math.log10(float(row["agents"])))
        for row in progress
        if float(row["agents"]) > 0.0
        and start_h - 1.0e-9 <= float(row["time_s"]) / 3600.0 <= end_h + 1.0e-9
    ]


def log10_population_slope(
    progress: list[dict[str, float | int]], start_h: float, end_h: float
) -> float | None:
    points = log10_population_window(progress, start_h, end_h)
    if len(points) < 2 or abs(points[-1][0] - end_h) > 2.0 / 60.0:
        return None
    times = np.asarray([point[0] for point in points], dtype=np.float64)
    values = np.asarray([point[1] for point in points], dtype=np.float64)
    return float(np.polyfit(times, values, 1)[0])


def terminal_oscillation_metrics(
    progress: list[dict[str, float | int]], start_h: float, end_h: float
) -> dict[str, float | None]:
    points = log10_population_window(progress, start_h, end_h)
    empty = {
        "final_6h_log10_range": None,
        "final_6h_detrended_log10_max_abs": None,
        "final_6h_detrended_log10_rms": None,
    }
    if len(points) < 3 or abs(points[-1][0] - end_h) > 2.0 / 60.0:
        return empty
    times = np.asarray([point[0] for point in points], dtype=np.float64)
    values = np.asarray([point[1] for point in points], dtype=np.float64)
    slope, intercept = np.polyfit(times, values, 1)
    residuals = values - (slope * times + intercept)
    return {
        "final_6h_log10_range": float(np.max(values) - np.min(values)),
        "final_6h_detrended_log10_max_abs": float(np.max(np.abs(residuals))),
        "final_6h_detrended_log10_rms": float(np.sqrt(np.mean(residuals * residuals))),
    }


def select_probe2_stability_cells(grid_rows: list[dict[str, Any]]) -> list[dict[str, float]]:
    candidates = []
    for item in grid_rows:
        row = item["csv_row"]
        if row["termination_cause"] != "horizon_reached":
            continue
        if not (200 <= int(row["final_agents"]) <= 5000):
            continue
        if row["dN_dt_last_6h"] is None:
            continue
        candidates.append((abs(float(row["dN_dt_last_6h"])), item["cell"]))
    candidates.sort(key=lambda pair: pair[0])
    return [cell for _, cell in candidates[:3]]


def execute_probe2() -> dict[str, Any]:
    grid_rows = []
    for carbon_boundary in PROBE2_CARBON_BOUNDARIES:
        for dilution in PROBE2_DILUTIONS_PER_H:
            grid_rows.append(
                execute_probe2_cell(carbon_boundary, dilution, 24.0, False)
            )
    stability_cells = select_probe2_stability_cells(grid_rows)
    stability_rows = [
        execute_probe2_cell(
            float(cell["carbon_boundary_conc_mol_m3"]),
            float(cell["dilution_per_h"]),
            72.0,
            True,
        )
        for cell in stability_cells
    ]
    return {
        "rows": grid_rows + stability_rows,
        "grid_row_count": len(grid_rows),
        "stability_cells": stability_cells,
        "stability_row_count": len(stability_rows),
    }


def layer3_base_config(seed: int, condition: str, run_id: str) -> dict[str, Any]:
    base = json.loads(BASE_L3_CFG.read_text(encoding="utf-8"))
    base["seed"] = int(seed)
    base["total_time"] = 259260.0
    base["bio_dt"] = DT_S
    base["hdf5"] = {"enabled": False}

    for key in [key for key in base if key.startswith("metabolism.")]:
        base.pop(key, None)
    base[KEY_YIELD_CARBON] = 3.18
    base[KEY_ACID_INHIBITION_ENABLED] = False
    base[KEY_ACID_INHIBITION_KI] = 2.0
    base.update(LAYER3_EXPLICIT_ENGINE_DEFAULTS)

    l2 = base["layer2"]
    l2["n_patches"] = 400
    l2.update(LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS)
    l2["bloom_factor"] = 100.0
    l2["live_physics_mode"] = "inherit"
    l2["live_oxygen_preset"] = "tissue_robin_healthy"

    l3 = base["layer3"]
    strip_suffixes = (
        "_transit_h",
        "_lumen_volume_l",
        "_mucosal_area_m2",
        "_scalar_mix_h",
    )
    for key in [
        key
        for key in l3
        if key.endswith(strip_suffixes)
        or key in ("reattach_p0", "stool_g_per_day", "purge_at_h", "purge_at_s")
    ]:
        l3.pop(key, None)
    l3["enabled"] = True
    l3["host_preset"] = "human_mri"
    l3["uniform_profile"] = False
    l3["n_patches_per_region"] = 400
    l3["purge_at_s"] = -1.0
    l3["f_edge"] = 0.2
    l3["reattach_p0"] = 5.0e-4
    l3["summary_interval_steps"] = 60
    l3.update(PROBE3_CONDITIONS[condition]["overrides"])

    run_dir = WORK_DIR / "probe3" / "timeseries"
    l3["timeseries_file"] = str(run_dir / f"{run_id}_timeseries.csv")
    l3["provenance_file"] = str(run_dir / f"{run_id}_prov.json")
    base["_comment"] = [
        DIAGNOSTIC_LABEL,
        "Probe 3 locked PR-552 human_mri Layer-3 sensitivity diagnostic; local serial CPU only",
        f"condition={condition}; seed={seed}; terminal window=66-72 h",
    ]
    return pin_config(base, f"probe3:{condition}:seed{seed}")


def execute_probe3_seed(condition: str, seed: int) -> dict[str, Any]:
    run_id = f"p3_{condition}_seed{seed}"
    row_path = WORK_DIR / "probe3" / "records" / f"{run_id}.json"
    cfg = layer3_base_config(seed, condition, run_id)
    config_sha = canonical_sha256(cfg)
    binary_sha = binary_content_sha256()
    cached = cached_record(row_path, config_sha, binary_sha)
    if cached is not None:
        return cached

    probe_dir = WORK_DIR / "probe3"
    config_path = probe_dir / "configs" / f"{run_id}.json"
    log_path = probe_dir / "logs" / f"{run_id}.log"
    time_path = probe_dir / "logs" / f"{run_id}.time"
    h5_path = probe_dir / "hdf5" / f"{run_id}.h5"
    try:
        wall_s, _ = run_engine_config(cfg, config_path, log_path, time_path)
        record = extract_probe3_record(cfg, seed, wall_s, config_sha)
    finally:
        h5_path.unlink(missing_ok=True)
    write_record(row_path, record)
    return record


def extract_probe3_record(
    cfg: dict[str, Any], seed: int, wall_s: float, config_sha: str
) -> dict[str, Any]:
    ts_path = Path(cfg["layer3"]["timeseries_file"])
    prov_path = Path(cfg["layer3"]["provenance_file"])
    rows = read_csv_rows(ts_path)
    if not rows:
        raise RuntimeError(f"empty Layer-3 timeseries for seed {seed}")
    window = [
        row
        for row in rows
        if 237600.0 - 1.0e-6 <= float(row["time_s"]) <= 259200.0 + 1.0e-6
    ]
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    regional_rows: dict[str, dict[str, Any]] = {}
    for region in REGION_ORDER:
        regional = [row for row in window if row["region"] == region]
        if len(regional) < 6:
            raise RuntimeError(f"seed {seed} region {region} has {len(regional)} terminal samples")
        regional_rows[region] = {
            "occupancy_frac": statistics.median(float(row["occ_frac"]) for row in regional),
            "patch_cells": statistics.median(float(row["patch_cells"]) for row in regional),
            "pool_cells": statistics.median(float(row["pool_cells"]) for row in regional),
            "mean_cfu_ml": statistics.median(float(row["mean_cfu_ml"]) for row in regional),
            "ledger_closed_terminal_window": all(int(row["ledger_ok"]) == 1 for row in regional),
        }
    return {
        "seed": seed,
        "extraction_version": EXTRACTION_VERSION,
        "config_sha256": config_sha,
        "binary_sha256": binary_content_sha256(),
        "wall_s": wall_s,
        "termination": prov.get("termination", {}),
        "host_scale_warning": bool(
            prov.get("layer3", {}).get("host_scale_consistency", {}).get("host_scale_warning", False)
        ),
        "host_scale_consistency": prov.get("layer3", {}).get("host_scale_consistency", {}),
        "ledger_closed_endpoint": bool(prov.get("ledger", {}).get("closed", False)),
        "stool_cfu_per_g": float(prov.get("observables", {}).get("stool_cfu_per_g", 0.0)),
        "regional_terminal_medians": regional_rows,
        "regions": prov.get("layer3", {}).get("regions", []),
    }


def lyra_log10_genome_equiv_per_g(mean_cfu_ml: float) -> float | None:
    if mean_cfu_ml <= 0.0:
        return None
    copies_per_mg = (mean_cfu_ml / (1000.0 * 1.0)) * 7.0
    copies_per_g = copies_per_mg * 1000.0
    genome_equivalents_per_g = copies_per_g / 7.0
    return math.log10(genome_equivalents_per_g)


def execute_probe3() -> dict[str, Any]:
    executable_conditions = [
        name for name, spec in PROBE3_CONDITIONS.items() if bool(spec["json_exposed"])
    ]
    seed_records: dict[str, list[dict[str, Any]]] = {}
    for condition in executable_conditions:
        seed_records[condition] = [
            execute_probe3_seed(condition, seed) for seed in LAYER3_SEEDS
        ]
    aggregate_rows = []
    for condition in executable_conditions:
        aggregate_rows.extend(aggregate_probe3_records(seed_records[condition], condition))
    return {
        "rows": aggregate_rows,
        "seed_records": seed_records,
        "executed_conditions": executable_conditions,
        "blocked_conditions": [
            name for name, spec in PROBE3_CONDITIONS.items() if not bool(spec["json_exposed"])
        ],
    }

def current_extraction_record(record: dict[str, Any]) -> bool:
    return (
        int(record.get("extraction_version", -1)) == EXTRACTION_VERSION
        and bool(record.get("binary_sha256"))
    )


def load_cached_probe1() -> dict[str, Any]:
    record_dir = WORK_DIR / "probe1" / "records"
    if not record_dir.is_dir():
        return {"rows": [], "replication_mode": "not_executed", "replicated_1x_2x": False}
    rows = []
    for path in sorted(record_dir.glob("p1_*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        if not current_extraction_record(record):
            continue
        job = parse_probe1_run_id(record["run_id"])
        supply = job["supply_mult"]
        compiled_peak = PATCH_TABLE_PEAK.get(supply) if job["domain_um"] == "200x200x100" else None
        compiled_mu = PATCH_TABLE_MU_FRAC.get(supply) if job["domain_um"] == "200x200x100" else None
        row = {
            "ladder_arm": job["ladder_arm"],
            "domain_um": job["domain_um"],
            "supply_mult": supply,
            "oxygen_mode": job["oxygen_mode"],
            "seed": job["seed"],
            "termination_cause": record["termination_cause"],
            "reached_time_h": (record["termination_time_s"] or 0.0) / 3600.0,
            "peak_agents": record["peak_agents"],
            "final_agents": record["final_agents"],
            "measured_mu_frac": record["cell_time_mean_mu_per_s"] / 5.0e-4,
            "compiled_patch_table_peak": compiled_peak,
            "compiled_patch_table_mu_frac": compiled_mu,
            "peak_ratio_new_vs_old": record["peak_agents"] / compiled_peak if compiled_peak else None,
            "oxygen_negative_excursion_events": int(record["oxygen_negative_excursion_events"]),
            "delivery_infeasible_lines": record["delivery_infeasible_lines"],
            "wall_s": record["wall_s"],
        }
        rows.append({"csv_row": row, "record": record, "job": job})
    replicate = any(row["job"]["seed"] != PRIMARY_SEED for row in rows)
    return {
        "rows": rows,
        "replication_mode": "cached",
        "replicated_1x_2x": replicate,
        "projected_ladder_wall_s_with_replicates": projected_probe1_replication_wall(rows),
    }


def parse_probe1_run_id(run_id: str) -> dict[str, Any]:
    match = re.match(
        r"p1_(?P<arm>.+)_s(?P<supply>[0-9p]+)_seed(?P<seed>\d+)$", run_id
    )
    if not match:
        raise ValueError(f"unparseable probe1 run_id: {run_id}")
    arm = match.group("arm")
    supply = float(match.group("supply").replace("p", "."))
    if arm == "ladder_A":
        oxygen_mode = "oxygen_disabled"
    elif arm.endswith("sink0p00"):
        oxygen_mode = "tissue_robin_healthy_vbf_sink0"
    else:
        oxygen_mode = "tissue_robin_healthy"
    return {
        "ladder_arm": arm,
        "domain_um": "200x200x100" if arm.startswith("ladder_") else "60x60x60",
        "supply_mult": supply,
        "oxygen_mode": oxygen_mode,
        "seed": int(match.group("seed")),
    }


def load_cached_probe2() -> dict[str, Any]:
    record_dir = WORK_DIR / "probe2" / "records"
    if not record_dir.is_dir():
        return {"rows": [], "grid_row_count": 0, "stability_cells": [], "stability_row_count": 0}
    rows = []
    for path in sorted(record_dir.glob("p2_*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        if not current_extraction_record(record):
            continue
        parsed = parse_probe2_run_id(record["run_id"])
        dilution_per_s = parsed["dilution_per_h"] / 3600.0
        slope = log10_population_slope(
            record["progress"],
            max(0.0, parsed["horizon_h"] - 6.0),
            parsed["horizon_h"],
        )
        row = {
            "carbon_boundary_conc_mol_m3": parsed["carbon_boundary"],
            "dilution_per_h": parsed["dilution_per_h"],
            "horizon_h": parsed["horizon_h"],
            "stability_confirmation": int(math.isclose(parsed["horizon_h"], 72.0, rel_tol=0.0, abs_tol=1.0e-12)),
            "termination_cause": record["termination_cause"],
            "reached_time_h": (record["termination_time_s"] or 0.0) / 3600.0,
            "final_agents": record["final_agents"],
            "min_agents": record["min_agents"],
            "max_agents": record["max_agents"],
            "final_mu_avg_per_s": record["final_mu_avg_per_s"],
            "dilution_per_s": dilution_per_s,
            "mu_over_D": record["final_mu_avg_per_s"] / dilution_per_s,
            "dN_dt_last_6h": slope,
            "wall_s": record["wall_s"],
        }
        rows.append({"csv_row": row, "record": record, "cell": parsed})
    grid_rows = [
        row
        for row in rows
        if math.isclose(float(row["csv_row"]["horizon_h"]), 24.0, rel_tol=0.0, abs_tol=1.0e-12)
    ]
    stability_rows = [
        row
        for row in rows
        if math.isclose(float(row["csv_row"]["horizon_h"]), 72.0, rel_tol=0.0, abs_tol=1.0e-12)
    ]
    return {
        "rows": grid_rows + stability_rows,
        "grid_row_count": len(grid_rows),
        "stability_cells": [row["cell"] for row in stability_rows],
        "stability_row_count": len(stability_rows),
    }


def parse_probe2_run_id(run_id: str) -> dict[str, Any]:
    match = re.match(
        r"p2_c(?P<carbon>[0-9p]+(?:e[mp][0-9]+)?)_d(?P<dilution>[0-9p]+)perh_"
        r"h(?P<horizon>[0-9p]+)_seed(?P<seed>\d+)$",
        run_id,
    )
    if not match:
        raise ValueError(f"unparseable probe2 run_id: {run_id}")
    return {
        "carbon_boundary": parse_scientific_token(match.group("carbon")),
        "dilution_per_h": float(match.group("dilution").replace("p", ".")),
        "horizon_h": float(match.group("horizon").replace("p", ".")),
        "seed": int(match.group("seed")),
    }


def load_cached_probe3() -> dict[str, Any]:
    record_dir = WORK_DIR / "probe3" / "records"
    if not record_dir.is_dir():
        return {"rows": [], "seed_records": {}, "executed_conditions": [], "blocked_conditions": []}
    seed_records: dict[str, list[dict[str, Any]]] = {}
    for path in sorted(record_dir.glob("p3_*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        if not current_extraction_record(record):
            continue
        condition = path.stem.removeprefix("p3_").rsplit("_seed", 1)[0]
        seed_records.setdefault(condition, []).append(record)
    executable = sorted(seed_records)
    aggregate_rows = []
    for condition in executable:
        rows = aggregate_probe3_records(seed_records[condition], condition)
        aggregate_rows.extend(rows)
    return {
        "rows": aggregate_rows,
        "seed_records": seed_records,
        "executed_conditions": executable,
        "blocked_conditions": [
            name for name, spec in PROBE3_CONDITIONS.items() if not bool(spec["json_exposed"])
        ],
    }


def aggregate_probe3_records(records: list[dict[str, Any]], condition: str) -> list[dict[str, Any]]:
    ratios = []
    for record in records:
        regional = record["regional_terminal_medians"]
        cecum = float(regional["cecum"]["mean_cfu_ml"])
        descending = float(regional["descending"]["mean_cfu_ml"])
        ratios.append(descending / cecum if cecum > 0.0 else None)
    finite_ratios = [value for value in ratios if value is not None]
    left_over_right = statistics.median(finite_ratios) if finite_ratios else None
    stool_median = statistics.median(float(record["stool_cfu_per_g"]) for record in records)
    host_warning = any(bool(record["host_scale_warning"]) for record in records)
    endpoint_ledger_closed = all(bool(record["ledger_closed_endpoint"]) for record in records)
    aggregate_rows = []
    for region in REGION_ORDER:
        metrics = {
            metric: [
                float(record["regional_terminal_medians"][region][metric]) for record in records
            ]
            for metric in ("occupancy_frac", "patch_cells", "pool_cells", "mean_cfu_ml")
        }
        median_mean_cfu = statistics.median(metrics["mean_cfu_ml"])
        window_ledgers = all(
            bool(record["regional_terminal_medians"][region]["ledger_closed_terminal_window"])
            for record in records
        )
        aggregate_rows.append(
            {
                "condition": condition,
                "region": region,
                "occupancy_frac": statistics.median(metrics["occupancy_frac"]),
                "patch_cells": statistics.median(metrics["patch_cells"]),
                "pool_cells": statistics.median(metrics["pool_cells"]),
                "mean_cfu_ml": median_mean_cfu,
                "log10_genome_equiv_per_g": lyra_log10_genome_equiv_per_g(median_mean_cfu),
                "left_over_right_ratio": left_over_right,
                "stool_cfu_per_g": stool_median,
                "host_scale_warning": int(host_warning),
                "ledger_closed": int(endpoint_ledger_closed and window_ledgers),
            }
        )
    return aggregate_rows


def markdown_table(rows: list[dict[str, Any]], columns: list[str], max_rows: int | None = None) -> str:
    display_rows = rows if max_rows is None else rows[:max_rows]
    header = "| " + " | ".join(columns) + " |"
    separator = "|" + "|".join("---" for _ in columns) + "|"
    lines = [header, separator]
    for row in display_rows:
        lines.append("| " + " | ".join(compact_number(row.get(column), 4) for column in columns) + " |")
    return "\n".join(lines)


def probe1_key_findings(rows: list[dict[str, Any]]) -> dict[str, Any]:
    ladder = [row for row in rows if str(row["ladder_arm"]).startswith("ladder_")]
    bonus = [row for row in rows if str(row["ladder_arm"]).startswith("bonus60")]
    by_arm_supply: dict[tuple[str, float], list[dict[str, Any]]] = {}
    for row in ladder:
        by_arm_supply.setdefault((str(row["ladder_arm"]), float(row["supply_mult"])), []).append(row)
    arm_summaries = {}
    for (arm, supply), group in sorted(by_arm_supply.items()):
        arm_summaries[f"{arm}:{supply:g}"] = {
            "n_seeds": len(group),
            "median_peak_agents": statistics.median(float(row["peak_agents"]) for row in group),
            "median_mu_frac": statistics.median(float(row["measured_mu_frac"]) for row in group),
            "termination_causes": sorted({str(row["termination_cause"]) for row in group}),
            "oxygen_negative_excursion_events": max(
                float(row["oxygen_negative_excursion_events"]) for row in group
            ),
        }
    return {
        "arm_summaries": arm_summaries,
        "bonus_rows": bonus,
        "total_wall_s": sum(float(row["wall_s"]) for row in rows),
        "max_oxygen_negative_excursion_events": max(
            (float(row["oxygen_negative_excursion_events"]) for row in rows), default=0.0
        ),
        "total_delivery_infeasible_lines": sum(int(row["delivery_infeasible_lines"]) for row in rows),
    }


def probe2_key_findings(items: list[dict[str, Any]]) -> dict[str, Any]:
    rows_with_oscillation = []
    for item in items:
        row = dict(item["csv_row"])
        horizon_h = float(row["horizon_h"])
        row.update(
            terminal_oscillation_metrics(
                item["record"]["progress"], max(0.0, horizon_h - 6.0), horizon_h
            )
        )
        rows_with_oscillation.append(row)
    rows = rows_with_oscillation
    grid = [row for row in rows if int(row["stability_confirmation"]) == 0]
    stability = [row for row in rows if int(row["stability_confirmation"]) == 1]
    stable_grid = [
        row
        for row in grid
        if row["termination_cause"] == "horizon_reached"
        and 200 <= int(row["final_agents"]) <= 5000
    ]
    stable_sorted = sorted(
        stable_grid,
        key=lambda row: abs(float(row["dN_dt_last_6h"]))
        if row["dN_dt_last_6h"] is not None
        else float("inf"),
    )
    return {
        "horizon_reached_count": sum(row["termination_cause"] == "horizon_reached" for row in grid),
        "subguard_200_5000_count": len(stable_grid),
        "total_wall_s": sum(float(row["wall_s"]) for row in rows),
        "best_grid_cells": stable_sorted[:3],
        "stability_rows": stability,
    }


def probe3_key_findings(
    rows: list[dict[str, Any]],
    blocked: list[str],
    seed_records: dict[str, list[dict[str, Any]]] | None = None,
) -> dict[str, Any]:
    by_condition: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        by_condition.setdefault(str(row["condition"]), []).append(row)
    baseline_ratio = None
    if "baseline_locked" in by_condition:
        baseline_ratio = by_condition["baseline_locked"][0]["left_over_right_ratio"]
    ratios = {
        condition: group[0]["left_over_right_ratio"] for condition, group in by_condition.items()
    }
    total_wall_s = sum(
        float(record["wall_s"])
        for records in (seed_records or {}).values()
        for record in records
    )
    return {
        "left_over_right_ratio_by_condition": ratios,
        "baseline_left_over_right_ratio": baseline_ratio,
        "host_scale_warning_any": any(int(row["host_scale_warning"]) for row in rows),
        "ledger_closed_all": all(int(row["ledger_closed"]) for row in rows),
        "blocked_conditions": blocked,
        "total_wall_s": total_wall_s,
    }


def compact_number(value: Any, digits: int = 3) -> str:
    if value is None:
        return "none"
    if isinstance(value, bool):
        return str(int(value))
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return "none"
        return f"{value:.{digits}g}"
    return str(value)


def median_or_none(values: list[float]) -> float | None:
    finite = [value for value in values if math.isfinite(value)]
    return statistics.median(finite) if finite else None


def probe1_group_summary(
    rows: list[dict[str, Any]], arm: str, supply: float
) -> dict[str, Any] | None:
    group = [
        row
        for row in rows
        if row["ladder_arm"] == arm and float(row["supply_mult"]) == supply
    ]
    if not group:
        return None
    return {
        "n": len(group),
        "peak": median_or_none([float(row["peak_agents"]) for row in group]),
        "final": median_or_none([float(row["final_agents"]) for row in group]),
        "mu_frac": median_or_none([float(row["measured_mu_frac"]) for row in group]),
        "peak_ratio": median_or_none(
            [
                float(row["peak_ratio_new_vs_old"])
                for row in group
                if row["peak_ratio_new_vs_old"] is not None
            ]
        ),
        "oxygen_events": max(float(row["oxygen_negative_excursion_events"]) for row in group),
        "causes": sorted({str(row["termination_cause"]) for row in group}),
    }


def probe1_ladder_group_cache(rows: list[dict[str, Any]]) -> dict[float, tuple[dict[str, Any] | None, dict[str, Any] | None]]:
    return {
        supply: (
            probe1_group_summary(rows, "ladder_A", supply),
            probe1_group_summary(rows, "ladder_B", supply),
        )
        for supply in PATCH_TABLE_SUPPLY
    }


def format_compiled_series(group_cache: dict[float, tuple[dict[str, Any] | None, dict[str, Any] | None]]) -> str:
    series_parts = []
    for supply, (arm_a, arm_b) in group_cache.items():
        if arm_a is None or arm_b is None:
            continue
        series_parts.append(
            f"{supply:g}x: A peak-ratio {compact_number(arm_a['peak_ratio'])} "
            f"(median peak {compact_number(arm_a['peak'])}, mu/mumax {compact_number(arm_a['mu_frac'])}), "
            f"B peak-ratio {compact_number(arm_b['peak_ratio'])} "
            f"(median peak {compact_number(arm_b['peak'])}, mu/mumax {compact_number(arm_b['mu_frac'])})"
        )
    return "; ".join(series_parts)


def inverse_ratio(value: Any) -> float | None:
    if value is None or math.isclose(float(value), 0.0, rel_tol=0.0, abs_tol=1.0e-300):
        return None
    return 1.0 / float(value)


def format_compiled_capacity_lines(
    group_cache: dict[float, tuple[dict[str, Any] | None, dict[str, Any] | None]]
) -> list[str]:
    x2_a, x2_b = group_cache.get(2.0, (None, None))
    x4_a, x4_b = group_cache.get(4.0, (None, None))
    groups = (x2_a, x2_b, x4_a, x4_b)
    if not all(group is not None for group in groups):
        return []
    x2_replicated = all(int(group["n"]) >= 3 for group in (x2_a, x2_b))
    x2_label = "replicated" if x2_replicated else "single-seed"
    x2_caveat = "" if x2_replicated else " That x2 result remains a hypothesis pending replication."
    return [
        (
            f"Measured answer at the {x2_label} x2 supply: the compiled capacity row is not accurate under locked Phase-3 physics. "
            f"Median new/old peak ratios are {compact_number(x2_a['peak_ratio'])} (A x2) and "
            f"{compact_number(x2_b['peak_ratio'])} (B x2); equivalently the compiled peak is "
            f"{compact_number(inverse_ratio(x2_a['peak_ratio']))}x and {compact_number(inverse_ratio(x2_b['peak_ratio']))}x "
            f"as high as the measured medians.{x2_caveat}"
        ),
        (
            "Single-seed x4 evidence points the same way but remains a hypothesis pending replication: "
            f"new/old peak ratios are {compact_number(x4_a['peak_ratio'])} (A x4) and {compact_number(x4_b['peak_ratio'])} (B x4), "
            f"so the compiled peaks are {compact_number(inverse_ratio(x4_a['peak_ratio']))}x and "
            f"{compact_number(inverse_ratio(x4_b['peak_ratio']))}x as high as those measured runs. "
            "The x0.25/x0.5 rows and the measured x1 peaks remain founder-floor-censored, so their ratios do not validate capacity."
        ),
    ]


def format_ladder_b_lines(rows: list[dict[str, Any]]) -> list[str]:
    ladder_b_rows = [row for row in rows if row["ladder_arm"] == "ladder_B"]
    if not ladder_b_rows:
        return []
    max_events = max(float(row["oxygen_negative_excursion_events"]) for row in ladder_b_rows)
    infeasible = sum(int(row["delivery_infeasible_lines"]) for row in ladder_b_rows)
    causes = sorted({str(row["termination_cause"]) for row in ladder_b_rows})
    return [
        (
            "At 200x200x100 um with tissue_robin_healthy, maximum oxygen negative-excursion count "
            f"was {compact_number(max_events)} across the ladder, with {infeasible} delivery-infeasible "
            f"lines and termination causes {causes}."
        )
    ]


def probe1_bonus_pair(rows: list[dict[str, Any]], supply: float) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    return (
        probe1_group_summary(rows, "bonus60_sink0p10", supply),
        probe1_group_summary(rows, "bonus60_sink0p00", supply),
    )


def bonus_pair_part(supply: float, sink10: dict[str, Any], sink00: dict[str, Any]) -> str:
    return (
        f"{supply:g}x: sink 0.10 -> {sink10['causes'][0]}, peak {compact_number(sink10['peak'])}, "
        f"final {compact_number(sink10['final'])}, O2 events {compact_number(sink10['oxygen_events'])}; "
        f"sink 0 -> {sink00['causes'][0]}, peak {compact_number(sink00['peak'])}, "
        f"final {compact_number(sink00['final'])}, O2 events {compact_number(sink00['oxygen_events'])}"
    )


def bonus_pair_finding(supply: float, sink10: dict[str, Any], sink00: dict[str, Any]) -> str | None:
    events10 = float(sink10["oxygen_events"])
    events00 = float(sink00["oxygen_events"])
    if events10 > 0.0 and events00 <= 0.0:
        return f"at {supply:g}x, setting vbf_sink to zero eliminated the measured negative-O2 excursions in this geometry"
    if events10 > 0.0 and events00 > 0.0:
        return (
            f"at {supply:g}x, negative-O2 excursions persisted without vbf_sink "
            f"(0.10: {compact_number(events10)}, 0: {compact_number(events00)}), so the sink is not the sole cause"
        )
    if events10 <= 0.0:
        return f"at {supply:g}x, neither sink arm produced negative-O2 excursions, so this cell does not reproduce the clipping phenotype"
    return None


def format_bonus_extinction_line(rows: list[dict[str, Any]]) -> list[str]:
    sink00_rows = [probe1_group_summary(rows, "bonus60_sink0p00", supply) for supply in (1.0, 2.0)]
    sink10_rows = [probe1_group_summary(rows, "bonus60_sink0p10", supply) for supply in (1.0, 2.0)]
    groups = sink00_rows + sink10_rows
    if not all(group is not None for group in groups):
        return []
    if not all(group["causes"] == ["population_stop"] for group in groups):
        return []
    return [
        "Measured bonus outcome: population_stop persisted in both sink settings at both supply levels. Thus vbf_sink=0.10 is required for the negative-O2 clipping phenotype in these matched rows but is not necessary for the 60 um extinction phenotype; doubling carbon did not rescue either sink arm in this single-seed check."
    ]


def format_bonus_supply_contrasts(rows: list[dict[str, Any]]) -> list[str]:
    lines = []
    for sink_arm, sink_label in (("bonus60_sink0p10", "0.10"), ("bonus60_sink0p00", "0")):
        one_x = probe1_group_summary(rows, sink_arm, 1.0)
        two_x = probe1_group_summary(rows, sink_arm, 2.0)
        if one_x is None or two_x is None:
            continue
        lines.append(
            f"At sink {sink_label}, doubling supply changed the 60 um peak from {compact_number(one_x['peak'])} to {compact_number(two_x['peak'])} and O2 events from {compact_number(one_x['oxygen_events'])} to {compact_number(two_x['oxygen_events'])}; this is the direct carbon-supply contrast."
        )
    return lines


def format_probe1_bonus_lines(rows: list[dict[str, Any]]) -> list[str]:
    bonus_parts = []
    pair_findings = []
    for supply in (1.0, 2.0):
        sink10, sink00 = probe1_bonus_pair(rows, supply)
        if sink10 is None or sink00 is None:
            continue
        bonus_parts.append(bonus_pair_part(supply, sink10, sink00))
        finding = bonus_pair_finding(supply, sink10, sink00)
        if finding is not None:
            pair_findings.append(finding)
    if not bonus_parts:
        return []
    lines = ["Matched 60 um sink pairs: " + "; ".join(bonus_parts) + "."]
    if pair_findings:
        lines.append("Measured oxygen-clipping contrast: " + "; ".join(pair_findings) + ".")
    lines.extend(format_bonus_extinction_line(rows))
    lines.extend(format_bonus_supply_contrasts(rows))
    lines.append(
        "Box height cannot be isolated cleanly from these rows alone: the 60 um cube and the 200x200x100 um ladder differ in footprint, grid, founder count/placement, and volume as well as height, so cross-box event-count differences are hypothesis-generating rather than a height-only measurement."
    )
    return lines


def format_probe1_answer(rows: list[dict[str, Any]]) -> list[str]:
    replicated = any(int(row["seed"]) != PRIMARY_SEED for row in rows)
    replication_note = (
        "n=3 seeds at 1x/2x and n=1 elsewhere"
        if replicated
        else "n=1 seed throughout; the projected replicated ladder wall time exceeded 10 min"
    )
    group_cache = probe1_ladder_group_cache(rows)
    lines = [
        "Question answered: are the compiled Layer-2 patch-table capacity/growth rows still accurate under locked Phase-3 physics, and where does oxygen clipping appear?",
        f"Replication: {replication_note}.",
    ]
    lines.extend(format_compiled_capacity_lines(group_cache))
    lines.append("Compiled-table comparison by supply: " + format_compiled_series(group_cache) + ".")
    lines.extend(format_ladder_b_lines(rows))
    lines.extend(format_probe1_bonus_lines(rows))
    lines.append(
        "Inference boundary: these are engine-behavior measurements at the listed seeds; small peak-ratio differences are not separated from seed noise unless the replicated rows support them."
    )
    return lines


def format_probe2_answer(findings: dict[str, Any]) -> list[str]:
    lines = [
        "Question answered: does the locked neutral Layer-1 chemostat contain a sub-guard resident equilibrium without C++ edits?"
    ]
    best = findings["best_grid_cells"]
    if best:
        best_text = "; ".join(
            f"C={compact_number(float(row['carbon_boundary_conc_mol_m3']))} mol/m^3, "
            f"D={compact_number(float(row['dilution_per_h']))}/h, N={row['final_agents']}, "
            f"terminal slope {compact_number(row['dN_dt_last_6h'])} log10/h, "
            f"detrended max oscillation {compact_number(row['final_6h_detrended_log10_max_abs'])} log10"
            for row in best
        )
        lines.append(f"Best 24 h candidates by absolute terminal slope: {best_text}.")
    else:
        lines.append("No 24 h cell satisfied the sub-guard 200 <= final N <= 5000 candidate window.")
    stability = findings["stability_rows"]
    if stability:
        persisted = [
            row
            for row in stability
            if row["termination_cause"] == "horizon_reached"
            and 200 <= int(row["final_agents"]) <= 5000
        ]
        confirm_text = "; ".join(
            f"C={compact_number(float(row['carbon_boundary_conc_mol_m3']))}, "
            f"D={compact_number(float(row['dilution_per_h']))}/h, N={row['final_agents']}, "
            f"slope {compact_number(row['dN_dt_last_6h'])}, "
            f"detrended max oscillation {compact_number(row['final_6h_detrended_log10_max_abs'])} log10"
            for row in stability
        )
        lines.append(
            f"72 h confirmation: {len(persisted)} of {len(stability)} selected cells remained in the sub-guard window ({confirm_text})."
        )
        if persisted:
            equilibrium_like = [
                row
                for row in persisted
                if row["dN_dt_last_6h"] is not None
                and abs(float(row["dN_dt_last_6h"])) <= 0.001
                and row["final_6h_detrended_log10_max_abs"] is not None
                and float(row["final_6h_detrended_log10_max_abs"]) <= 0.01
            ]
            max_abs_slope = max(abs(float(row["dN_dt_last_6h"])) for row in persisted)
            max_amplitude = max(
                float(row["final_6h_detrended_log10_max_abs"])
                for row in persisted
                if row["final_6h_detrended_log10_max_abs"] is not None
            )
            if equilibrium_like:
                oscillation_answer = (
                    f"{len(equilibrium_like)} persistent cell(s) also satisfy the explicit practical-equilibrium reporting band "
                    "(|terminal slope| <= 0.001 log10/h and detrended residual <= 0.01 log10), so those rows support a practical non-oscillatory resident equilibrium; they do not prove a mathematical fixed point."
                )
            else:
                oscillation_answer = (
                    f"However, no persistent cell satisfies the explicit practical-equilibrium reporting band: largest |terminal slope| is {compact_number(max_abs_slope)} log10/h "
                    f"and largest detrended residual is {compact_number(max_amplitude)} log10. The persistent state is therefore a slowly drifting and/or oscillatory bounded state, not a confirmed non-oscillatory equilibrium."
                )
            lines.append(
                "Measured answer: at least one selected cell retains a resident sub-guard population through 72 h. "
                + oscillation_answer
            )
        else:
            lines.append(
                "Measured answer: the selected 24 h candidates did not retain the required resident window through 72 h, so these data do not establish a durable equilibrium."
            )
    else:
        lines.append("Measured answer: no stability confirmation could be run because no 24 h cell met the selection rule.")
    lines.append(
        "Inference boundary: every Probe-2 cell is the requested single seed 20261201, so cell-to-cell sign/mechanism claims are measured for that seed but broader phase-map generality remains a hypothesis."
    )
    return lines


def format_probe3_ratio_effect_lines(ratios: dict[str, Any]) -> list[str]:
    baseline = ratios.get("baseline_locked")
    if baseline in (None, 0):
        return []
    effects = []
    for condition, value in ratios.items():
        if condition == "baseline_locked" or value is None:
            continue
        pct = 100.0 * (float(value) / float(baseline) - 1.0)
        effects.append(f"{condition} changes the ratio by {compact_number(pct)}% relative to baseline")
    if not effects:
        return []
    return ["Executable-lever contrast: " + "; ".join(effects) + "."]


def percent_change(new_value: float, baseline: float) -> float | None:
    if math.isclose(baseline, 0.0, rel_tol=0.0, abs_tol=1.0e-300):
        return None
    return 100.0 * (new_value / baseline - 1.0)


def format_probe3_mechanism_lines(rows: list[dict[str, Any]]) -> list[str]:
    regional_mean = {
        (str(row["condition"]), str(row["region"])): float(row["mean_cfu_ml"])
        for row in rows
    }
    baseline_cecum = regional_mean.get(("baseline_locked", "cecum"))
    baseline_descending = regional_mean.get(("baseline_locked", "descending"))
    if baseline_cecum is None or baseline_descending is None:
        return []
    mechanism_parts = []
    for condition in ("area_scaled_pool_exit", "post_purge_baseline"):
        cecum = regional_mean.get((condition, "cecum"))
        descending = regional_mean.get((condition, "descending"))
        if cecum is None or descending is None:
            continue
        cecum_pct = percent_change(cecum, baseline_cecum)
        descending_pct = percent_change(descending, baseline_descending)
        mechanism_parts.append(
            f"{condition}: cecum {compact_number(cecum_pct)}% and descending {compact_number(descending_pct)}% vs their baselines"
        )
    if not mechanism_parts:
        return []
    return [
        "Regional mean-CFU decomposition shows whether ratio movement is distal gain or proximal-denominator change: "
        + "; ".join(mechanism_parts)
        + "."
    ]


def format_probe3_answer(
    rows: list[dict[str, Any]], findings: dict[str, Any]
) -> list[str]:
    ratios = findings["left_over_right_ratio_by_condition"]
    lines = [
        "Question answered: which JSON-only Layer-3 regional redistribution levers are available under zero-C++ scope, and do area scaling or purge move the left/right balance?"
    ]
    ratio_text = "; ".join(
        f"{condition} {compact_number(value)}" for condition, value in ratios.items()
    )
    lines.append(f"Median within-seed descending/cecum terminal density ratios: {ratio_text}.")
    lines.extend(format_probe3_ratio_effect_lines(ratios))
    lines.extend(format_probe3_mechanism_lines(rows))
    blocked = findings["blocked_conditions"]
    if blocked:
        lines.append(
            "Verified parser constraint: " + ", ".join(blocked) + " cannot be executed as JSON-only conditions at this SHA because no input-parser branch writes regional mucus_accessibility. The accessibility sensitivity question is therefore unanswered, not zero."
        )
    lines.append(
        f"Host-scale warning present in executable evidence: {findings['host_scale_warning_any']}; all aggregate rows ledger-closed: {findings['ledger_closed_all']}."
    )
    return lines


def project_columns(rows: list[dict[str, Any]], columns: list[str]) -> list[dict[str, Any]]:
    return [{column: row.get(column) for column in columns} for row in rows]


def format_binary_git_provenance(binary_git_shas: list[str]) -> str:
    if not binary_git_shas:
        return "unavailable"
    return ", ".join(f"`{sha}`" for sha in binary_git_shas)


def build_readout(
    probe1_rows: list[dict[str, Any]],
    probe2_rows: list[dict[str, Any]],
    probe3_rows: list[dict[str, Any]],
    findings: dict[str, Any],
    binary_git_shas: list[str],
) -> str:
    probe1_answer = format_probe1_answer(probe1_rows)
    probe2_answer = format_probe2_answer(findings["probe2"])
    probe3_answer = format_probe3_answer(probe3_rows, findings["probe3"])

    def bullet_lines(lines: list[str]) -> list[str]:
        return [f"- {line}" for line in lines]

    lines = [
        "# Multiscale diagnostics readout",
        "",
        f"**Evidence class:** {DIAGNOSTIC_LABEL}.",
        "",
        f"Measured locally on the serial CPU binary with git provenance {format_binary_git_provenance(binary_git_shas)} against branch baseline `{BASELINE_SHA}`; interpretations below are labeled inferred where they go beyond direct rows. Seeds are embedded in the CSVs. No AWS Batch jobs were submitted; GPU use was 0.0 GPU-h and cloud spend was 0.00 USD.",
        "",
        f"Serial one-job-at-a-time wall time: Probe 1 {compact_number(findings['probe1']['total_wall_s'], 4)} s, Probe 2 {compact_number(findings['probe2']['total_wall_s'], 4)} s, Probe 3 executable subset {compact_number(findings['probe3']['total_wall_s'], 4)} s.",
        "",
        "## Direct diagnostic answers",
        "",
        "### Track A / Probe 1: carbon ladder and oxygen clipping",
        "",
        *bullet_lines(probe1_answer),
        "",
        "### Track B / Probe 2: chemostat phase map",
        "",
        *bullet_lines(probe2_answer),
        "",
        "### Track D / Probe 3: Layer-3 sensitivity",
        "",
        *bullet_lines(probe3_answer),
        "",
        "## Probe 1 ladder rows",
        "",
        markdown_table(
            project_columns(
                [row for row in probe1_rows if str(row["ladder_arm"]).startswith("ladder_")],
                [
                    "ladder_arm",
                    "supply_mult",
                    "seed",
                    "termination_cause",
                    "peak_agents",
                    "final_agents",
                    "measured_mu_frac",
                    "peak_ratio_new_vs_old",
                    "oxygen_negative_excursion_events",
                ],
            ),
            [
                "ladder_arm",
                "supply_mult",
                "seed",
                "termination_cause",
                "peak_agents",
                "final_agents",
                "measured_mu_frac",
                "peak_ratio_new_vs_old",
                "oxygen_negative_excursion_events",
            ],
        ),
        "",
        "## Probe 1 60 um sink-isolation rows",
        "",
        markdown_table(
            project_columns(
                [row for row in probe1_rows if str(row["ladder_arm"]).startswith("bonus60")],
                [
                    "supply_mult",
                    "oxygen_mode",
                    "termination_cause",
                    "reached_time_h",
                    "peak_agents",
                    "final_agents",
                    "measured_mu_frac",
                    "oxygen_negative_excursion_events",
                    "wall_s",
                ],
            ),
            [
                "supply_mult",
                "oxygen_mode",
                "termination_cause",
                "reached_time_h",
                "peak_agents",
                "final_agents",
                "measured_mu_frac",
                "oxygen_negative_excursion_events",
                "wall_s",
            ],
        ),
        "",
        "## Probe 2 rows",
        "",
        markdown_table(
            project_columns(
                probe2_rows,
                [
                    "carbon_boundary_conc_mol_m3",
                    "dilution_per_h",
                    "horizon_h",
                    "stability_confirmation",
                    "termination_cause",
                    "final_agents",
                    "min_agents",
                    "max_agents",
                    "mu_over_D",
                    "dN_dt_last_6h",
                    "wall_s",
                ],
            ),
            [
                "carbon_boundary_conc_mol_m3",
                "dilution_per_h",
                "horizon_h",
                "stability_confirmation",
                "termination_cause",
                "final_agents",
                "min_agents",
                "max_agents",
                "mu_over_D",
                "dN_dt_last_6h",
                "wall_s",
            ],
        ),
        "",
        "## Probe 3 rows",
        "",
        markdown_table(probe3_rows, PROBE3_COLUMNS),
        "",
        "## Measurement definitions",
        "",
        "- Probe 1 `measured_mu_frac` is the cell-time-weighted mean of per-minute console `mu_avg`, divided by `5e-4 /s`; the founder count at t=0 is included in `peak_agents` but not in the mu average. Console mu values carry the engine's three-significant-digit progress precision.",
        "- Probe 2 `dN_dt_last_6h` is a least-squares slope of `log10(N)` over the final 6 h of that row's horizon, using per-minute console rows with N > 0. Times use the exact fixed step index because rounded console time strings lose precision after the first progress line. The oscillation diagnostics reported in the direct answer are the maximum absolute and RMS residuals around that fitted line. The practical-equilibrium reporting band is |slope| <= 0.001 log10/h (about 1.4% net change over 6 h) plus detrended max residual <= 0.01 log10 (about +/-2.3% in N); these are explicit readout criteria, not engine parameters.",
        "- Probe 3 regional values are medians across five seeds of each seed's median over hourly terminal samples from 66 through 72 h. Following the exact PR-552 driver, the engine `total_time` is 259260 s (72 h plus one 60 s step), while the terminal extraction window ends at 259200 s exactly.",
        "- `log10_genome_equiv_per_g` applies the PR-552 Lyra forward chain explicitly to the five-seed median `mean_cfu_ml`: cells/mL to CFU/mg at mucus density 1.0 g/mL, seven 16S operons per genome, mg-to-g scaling, then division by seven operons per genome. At density 1.0 the constants cancel numerically, but the full chain is retained for provenance. Transforming the median density keeps zero-density seeds inside the median instead of dropping them because log10(0) is undefined.",
        "- `left_over_right_ratio` is the median across seeds of descending/cecum terminal median `mean_cfu_ml` within each seed.",
        "- Probe 3 aggregation rows are condition-level medians across the five seeds, not independent seed rows; per-seed extraction records remain in the transient work tree during execution but are not the committed deliverable.",
        "",
        "## Scope and reproducibility boundary",
        "",
        "All generated live-engine JSONs passed `pin_and_validate_campaign_numerics` and explicit locked-physics pin validation. Non-live Layer-3 JSONs omit QSSA keys because the campaign numerics validator rejects them there. Transient HDF5 files were deleted immediately after extraction and are not committed.",
        "",
        "The Probe-1 bonus is implemented as the minimal matched 2x2 factorial (two supply levels times two sink settings) because a two-run version cannot isolate supply from sink; this is a design correction to the internally inconsistent prompt text, not an additional physics arm. Its 60 um geometry follows the PR-552 spatial proxy grid, legacy founder placement, and distal length, while retaining the requested 12 h horizon and using per-minute console extraction.",
        "",
        "The three non-baseline accessibility perturbations are reported as parser-blocked under the zero-C++ guardrail. No inert JSON keys were written and no accessibility sensitivity is inferred from the baseline preset. Consequently only 15 of the requested 30 Probe-3 seed runs are executable as honest JSON-only conditions; doubling the measured executable-subset wall time implies the full six-condition set cannot meet the prompt's sub-minute CPU bound on this VM even if the parser surface existed.",
    ]
    return "\n".join(lines) + "\n"

def write_deliverables(
    probe1: dict[str, Any], probe2: dict[str, Any], probe3: dict[str, Any]
) -> dict[str, Any]:
    probe1_rows = [item["csv_row"] for item in probe1["rows"]]
    probe2_rows = [item["csv_row"] for item in probe2["rows"]]
    probe3_rows = probe3["rows"]
    probe1_rows.sort(
        key=lambda row: (
            0 if str(row["ladder_arm"]).startswith("ladder_") else 1,
            str(row["ladder_arm"]),
            float(row["supply_mult"]),
            int(row["seed"]),
        )
    )
    probe2_rows.sort(
        key=lambda row: (
            int(row["stability_confirmation"]),
            float(row["carbon_boundary_conc_mol_m3"]),
            float(row["dilution_per_h"]),
        )
    )
    condition_order = {name: index for index, name in enumerate(PROBE3_CONDITIONS)}
    region_order = {name: index for index, name in enumerate(REGION_ORDER)}
    probe3_rows.sort(
        key=lambda row: (
            condition_order.get(str(row["condition"]), 999),
            region_order.get(str(row["region"]), 999),
        )
    )
    write_csv(PROBE1_CSV, csv_ready(probe1_rows, PROBE1_COLUMNS), PROBE1_COLUMNS)
    write_csv(PROBE2_CSV, csv_ready(probe2_rows, PROBE2_COLUMNS), PROBE2_COLUMNS)
    write_csv(PROBE3_CSV, csv_ready(probe3_rows, PROBE3_COLUMNS), PROBE3_COLUMNS)

    findings = {
        "probe1": probe1_key_findings(probe1_rows),
        "probe2": probe2_key_findings(probe2["rows"]),
        "probe3": probe3_key_findings(
            probe3_rows, probe3["blocked_conditions"], probe3.get("seed_records")
        ),
    }
    binary_shas = observed_live_binary_git_shas(probe1, probe2)
    summary = json_safe(
        {
            "schema_version": "multiscale_diagnostics_v1",
            "diagnostic_label": DIAGNOSTIC_LABEL,
            "baseline_sha": BASELINE_SHA,
            "execution": {
                "policy": "local_serial_cpu_one_job_at_a_time",
                "binary": "build-serial/gut_ibm",
                "binary_git_shas_observed": binary_shas,
                "aws_batch_submissions": 0,
                "gpu_hours": 0.0,
                "cloud_spend_usd": 0.0,
            },
            "locked_physics_pins": LOCKED_PHYSICS_PINS,
            "probe1": {
                "csv": PROBE1_CSV.name,
                "rows": probe1_rows,
                "replication_mode": probe1.get("replication_mode"),
                "replicated_1x_2x": probe1.get("replicated_1x_2x"),
                "projected_ladder_wall_s_with_replicates": probe1.get(
                    "projected_ladder_wall_s_with_replicates"
                ),
                "compiled_patch_table": PATCH_TABLE_PROVENANCE,
                "findings": findings["probe1"],
            },
            "probe2": {
                "csv": PROBE2_CSV.name,
                "rows": probe2_rows,
                "grid_row_count": probe2.get("grid_row_count"),
                "stability_row_count": probe2.get("stability_row_count"),
                "stability_cells": probe2.get("stability_cells"),
                "findings": findings["probe2"],
            },
            "probe3": {
                "csv": PROBE3_CSV.name,
                "rows": probe3_rows,
                "executed_conditions": probe3.get("executed_conditions"),
                "blocked_conditions": probe3.get("blocked_conditions"),
                "condition_definitions": PROBE3_CONDITIONS,
                "seeds": list(LAYER3_SEEDS),
                "findings": findings["probe3"],
            },
        }
    )
    write_json_file(SUMMARY_JSON, summary, indent=1, allow_external=True)
    readout = build_readout(probe1_rows, probe2_rows, probe3_rows, findings, binary_shas)
    write_text_file(READOUT_MD, readout, allow_external=True)
    return summary


def reduce_cached() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    return load_cached_probe1(), load_cached_probe2(), load_cached_probe3()


def live_evidence_records(
    probe1: dict[str, Any], probe2: dict[str, Any]
) -> list[dict[str, Any]]:
    return [
        item.get("record", {})
        for probe in (probe1, probe2)
        for item in probe.get("rows", [])
    ]


def observed_live_binary_git_shas(
    probe1: dict[str, Any], probe2: dict[str, Any]
) -> list[str]:
    return sorted(
        {
            str(item["record"].get("binary_git_sha", "unavailable"))
            for item in probe1["rows"] + probe2["rows"]
        }
    )


def binary_git_sha_value(record: dict[str, Any]) -> str:
    value = str(record.get("binary_git_sha") or "")
    if value in {"unavailable", "unknown-git-unavailable"}:
        return ""
    return value


def live_binary_provenance_errors(live_records: list[dict[str, Any]]) -> list[str]:
    if not live_records:
        return []
    sha_values = [binary_git_sha_value(record) for record in live_records]
    git_shas = {value for value in sha_values if value}
    missing_count = sum(1 for value in sha_values if not value)
    errors = []
    if missing_count:
        errors.append(f"{missing_count} live evidence records lack binary git provenance")
    if len(git_shas) != 1:
        errors.append(f"live evidence records have {len(git_shas)} distinct binary git SHAs")
    return errors


def layer3_evidence_records(probe3: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        record
        for records in probe3.get("seed_records", {}).values()
        for record in records
    ]


def evidence_binary_consistency_errors(
    probe1: dict[str, Any], probe2: dict[str, Any], probe3: dict[str, Any]
) -> list[str]:
    live_records = live_evidence_records(probe1, probe2)
    layer3_records = layer3_evidence_records(probe3)
    all_records = live_records + layer3_records
    evidence_seen = bool(
        all_records or (probe3.get("rows") and not probe3.get("seed_records"))
    )
    if not evidence_seen:
        return []

    fingerprints = {
        str(record["binary_sha256"]) for record in all_records if record.get("binary_sha256")
    }
    errors = []
    if len(fingerprints) != 1:
        errors.append(
            f"evidence records have {len(fingerprints)} distinct binary fingerprints"
        )
    errors.extend(live_binary_provenance_errors(live_records))
    return errors


def evidence_completeness_errors(
    probe1: dict[str, Any], probe2: dict[str, Any], probe3: dict[str, Any]
) -> list[str]:
    errors = []
    probe1_csv_rows = [item.get("csv_row", {}) for item in probe1.get("rows", [])]
    ladder_count = sum(
        str(row.get("ladder_arm", "")).startswith("ladder_") for row in probe1_csv_rows
    )
    bonus_count = sum(
        str(row.get("ladder_arm", "")).startswith("bonus60") for row in probe1_csv_rows
    )
    if ladder_count not in (10, 18) or bonus_count != 4:
        errors.append(
            f"probe1 has {ladder_count} ladder rows and {bonus_count} bonus rows"
        )

    probe2_items = probe2.get("rows", [])
    probe2_csv_rows = [item.get("csv_row", {}) for item in probe2_items]
    grid_items = [
        item for item in probe2_items if int(item.get("csv_row", {}).get("stability_confirmation", -1)) == 0
    ]
    grid_count = len(grid_items)
    if grid_count != 16:
        errors.append(f"probe2 has {grid_count} 24 h grid rows")
    else:
        expected_stability_count = len(select_probe2_stability_cells(grid_items))
        stability_count = sum(
            int(row.get("stability_confirmation", -1)) == 1 for row in probe2_csv_rows
        )
        if stability_count != expected_stability_count:
            errors.append(
                f"probe2 has {stability_count} 72 h rows for {expected_stability_count} selected cells"
            )

    executed_conditions = probe3.get("executed_conditions", [])
    expected_probe3_rows = 3 * len(executed_conditions)
    if expected_probe3_rows == 0 or len(probe3.get("rows", [])) != expected_probe3_rows:
        errors.append(
            f"probe3 has {len(probe3.get('rows', []))} aggregate rows for "
            f"{len(executed_conditions)} executed conditions"
        )
    seed_records = probe3.get("seed_records", {})
    expected_seeds = list(LAYER3_SEEDS)
    for condition in executed_conditions:
        seeds = sorted(int(record.get("seed", -1)) for record in seed_records.get(condition, []))
        if seeds != expected_seeds:
            errors.append(
                f"probe3 condition {condition} has seeds {seeds}, expected {expected_seeds}"
            )
    errors.extend(evidence_binary_consistency_errors(probe1, probe2, probe3))
    return errors


def require_complete_evidence(
    probe1: dict[str, Any], probe2: dict[str, Any], probe3: dict[str, Any]
) -> None:
    errors = evidence_completeness_errors(probe1, probe2, probe3)
    if errors:
        raise RuntimeError(
            "refusing to overwrite committed diagnostic artifacts with incomplete evidence: "
            + "; ".join(errors)
            + ". Run with --execute-all or restore the complete transient extraction cache."
        )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute-probe1", action="store_true")
    parser.add_argument("--execute-probe2", action="store_true")
    parser.add_argument("--execute-probe3", action="store_true")
    parser.add_argument("--execute-all", action="store_true")
    parser.add_argument(
        "--probe1-replication",
        choices=("auto", "1", "3"),
        default="auto",
        help="auto adds two extra seeds at 1x/2x only when projected ladder wall time stays under 10 min",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    execute_all = args.execute_all
    if execute_all or args.execute_probe1:
        probe1 = execute_probe1(args.probe1_replication)
    else:
        probe1 = load_cached_probe1()
    if execute_all or args.execute_probe2:
        probe2 = execute_probe2()
    else:
        probe2 = load_cached_probe2()
    if execute_all or args.execute_probe3:
        probe3 = execute_probe3()
    else:
        probe3 = load_cached_probe3()
    require_complete_evidence(probe1, probe2, probe3)
    summary = write_deliverables(probe1, probe2, probe3)
    print(
        "multiscale diagnostics complete: "
        f"probe1_rows={len(summary['probe1']['rows'])} "
        f"probe2_rows={len(summary['probe2']['rows'])} "
        f"probe3_rows={len(summary['probe3']['rows'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
