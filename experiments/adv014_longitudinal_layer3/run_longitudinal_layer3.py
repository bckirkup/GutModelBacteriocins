#!/usr/bin/env python3
"""Run locked-physics Layer-3 longitudinal multi-genotype ensembles on CPU.

The production path uses exact Layer-3 checkpoint restarts at daily boundaries.
Each daily checkpoint is immediately reduced through the shipped
``export_layer3_luminal_lineages`` forward operator plus a read-only exemplar
genotype decoder, then the raw HDF5 checkpoint is replaced by the next daily
state.  Raw HDF5 files are transient local state and are never committed.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import struct
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

from campaign_numerics import pin_and_validate_campaign_numerics
from gut_ibm_tools.forward_ops.hierarchy import (
    HierarchySpec,
    export_layer3_luminal_lineages,
)
from gut_ibm_tools.forward_ops.units import (
    AssayUnit,
    SampleMatrix,
    TargetScope,
)
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

CAMPAIGN = "adv014_longitudinal_layer3"
EXPECTED_CLEAN_BASE_SHA = "6e070bdcbab312be8aba1cbcc6db18002f8c0964"
DEFAULT_BINARY = REPO / "build-serial" / "gut_ibm"
DEFAULT_OUT = ROOT / "out"
DAY_S = 86400.0
STEPS_PER_DAY = 1440
DEFAULT_SEEDS = [20261221 + 101 * i for i in range(20)]
GENOTYPES = (1, 2, 3, 4)
REGION_NAMES = ("cecum", "transverse", "descending")

# Numerical-resolution choices are explicit rather than hidden in engine
# defaults.  They are not physics locks: twenty 60 um patches per region are
# the CPU-feasible regional biopsy panel used by this measurement.
N_PATCHES_PER_REGION = 20
PATCH_LATERAL_M = 60.0e-6
PATCH_DEPTH_M = 60.0e-6
INITIAL_PATCH_FRACTION = 0.2
INITIAL_FOUNDER_CELLS = len(GENOTYPES)
INITIAL_POOL_CELLS = len(GENOTYPES)
LUMEN_SEED_CELLS = 0.0

# User-mandated locked physics.  QSSA keys are intentionally absent because
# pin_and_validate_campaign_numerics correctly rejects them for a non-live
# Layer-3 chain; no live patch executes QSSA in this measurement.
LOCKED_PHYSICS_KEYS: dict[str, Any] = {
    "layer3.host_preset": "human_mri",
    "metabolism.yield_carbon": 3.18,
    "metabolism.acid_inhibition_enabled": False,
    "metabolism.acid_inhibition_Ki": 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
    "layer2.live_physics_mode": "inherit",
    "layer2.live_oxygen_preset": "tissue_robin_healthy",
    "layer2.agent_loss_fraction": 0.2,
    "layer2.invalid_patch_fraction_stop": 1.0,
    "closure.enforce_reaction_clip": True,
}

_AGENT_TRANSFER_MAGIC = -2
_AGENT_TRANSFER_TYPE_OFFSET = 16
_AGENT_TRANSFER_MIN_BYTES = 696


def config_key_value(cfg: dict[str, Any], key: str) -> Any:
    if key in cfg:
        return cfg[key]
    current: Any = cfg
    for part in key.split("."):
        if not isinstance(current, dict) or part not in current:
            raise KeyError(key)
        current = current[part]
    return current


def values_match(actual: Any, expected: Any) -> bool:
    if isinstance(expected, (int, float)) and not isinstance(expected, bool):
        if not isinstance(actual, (int, float)) or isinstance(actual, bool):
            return False
        return math.isfinite(float(actual)) and math.isclose(
            float(actual), float(expected), rel_tol=1.0e-12, abs_tol=0.0
        )
    return type(actual) is type(expected) and actual == expected


def validate_locked_physics_explicit(cfg: dict[str, Any], tag: str) -> None:
    failures = []
    for key, expected in LOCKED_PHYSICS_KEYS.items():
        try:
            actual = config_key_value(cfg, key)
        except KeyError:
            failures.append(f"{key}:missing")
            continue
        if not values_match(actual, expected):
            failures.append(f"{key}:{actual!r}!={expected!r}")
    if failures:
        raise ValueError(f"{tag} lacks explicit locked physics pins: {failures}")


def initial_strains() -> list[dict[str, Any]]:
    # Neutral multi-genotype inoculum: types are strain labels, not fitness
    # treatments.  No plasmids or mechanism knobs are introduced.
    return [
        {
            "type": genotype,
            "count": 1,
            "mu_max": 5.0e-4,
            "plasmids": [],
        }
        for genotype in GENOTYPES
    ]


def build_layer3_config(
    *,
    seed: int,
    total_time_s: float,
    timeseries_file: Path,
    provenance_file: Path,
    checkpoint_out: Path,
    checkpoint_in: Path | None = None,
    checkpoint_interval_steps: int = 0,
) -> dict[str, Any]:
    cfg: dict[str, Any] = {
        "_comment": [
            "ADV-014 locked-physics non-live Layer-3 longitudinal measurement.",
            (
                "acid_inhibition_enabled is pinned false as mandated, but shipped Layer-3 "
                "lumen.cpp applies acid inhibition unconditionally; the readout records "
                "that scope limitation explicitly."
            ),
        ],
        "seed": int(seed),
        "total_time": float(total_time_s),
        "bio_dt": 60.0,
        "gpu_enabled": False,
        "initial_strains": initial_strains(),
        "metabolism": {
            "yield_carbon": 3.18,
            "acid_inhibition_enabled": False,
            "acid_inhibition_Ki": 2.0,
        },
        "layer2": {
            "enabled": False,
            "patch_lateral_m": PATCH_LATERAL_M,
            "patch_depth_m": PATCH_DEPTH_M,
            "initial_patch_fraction": INITIAL_PATCH_FRACTION,
            "initial_founder_cells": INITIAL_FOUNDER_CELLS,
            "initial_pool_cells": INITIAL_POOL_CELLS,
            "contraction_rate_per_min": 0.5,
            "agent_loss_fraction": 0.2,
            "transit_half_life_s": 7200.0,
            "reattach_prob_per_transit": 0.5,
            "establish_prob_single": 0.05,
            "crypt_fraction": 0.30,
            "crypt_disruption_prob": 0.07,
            "crypt_single_cell_loss_per_h": 0.02,
            "crypt_supply_mult": 2.0,
            "proximal_fraction": 0.35,
            "proximal_disruption_prob": 0.50,
            "proximal_single_cell_loss_per_h": 0.10,
            "proximal_supply_mult": 1.0,
            "distal_fraction": 0.35,
            "distal_disruption_prob": 0.50,
            "distal_single_cell_loss_per_h": 0.20,
            "distal_supply_mult": 0.5,
            "establish_ratio": 10.0,
            "occupancy_min_agents": 1,
            "bloom_factor": 100.0,
            "bloom_sustain_s": 3600.0,
            "invalid_patch_fraction_stop": 1.0,
            "live_physics_mode": "inherit",
            "live_oxygen_preset": "tissue_robin_healthy",
        },
        "layer3": {
            "enabled": True,
            "host_preset": "human_mri",
            "n_patches_per_region": N_PATCHES_PER_REGION,
            "f_edge": 0.2,
            "reattach_p0": 5.0e-4,
            "lumen_seed_cells": LUMEN_SEED_CELLS,
            "purge_at_s": -1.0,
            "summary_interval_steps": STEPS_PER_DAY,
            "timeseries_file": str(timeseries_file),
            "provenance_file": str(provenance_file),
            "checkpoint_file": str(checkpoint_out),
            "checkpoint_interval_steps": int(checkpoint_interval_steps),
            "checkpoint_final": True,
        },
    }
    if checkpoint_in is not None:
        cfg["checkpoint_file"] = str(checkpoint_in)
    pin_and_validate_campaign_numerics(cfg, CAMPAIGN)
    validate_locked_physics_explicit(cfg, f"seed{seed}")
    return cfg


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, json.dumps(payload, indent=1, sort_keys=True) + "\n", allow_external=True)


def decode_exemplar_type(blob: bytes) -> int:
    """Decode strain type from one v2 agent-transfer exemplar blob.

    The layout is the stable checkpoint transport record used by
    ``agent_transfer_serialize``: int32 magic, int32 count, then the packed
    transfer struct.  Only the public genotype label ``identity.type`` is read;
    no engine state is modified or reinterpreted as a new lineage.
    """
    if len(blob) < _AGENT_TRANSFER_MIN_BYTES:
        raise ValueError(f"agent exemplar blob too short: {len(blob)}")
    magic, count = struct.unpack_from("<ii", blob, 0)
    if magic != _AGENT_TRANSFER_MAGIC or count != 1:
        raise ValueError(f"unsupported Layer-3 exemplar transfer header magic={magic} count={count}")
    return int(struct.unpack_from("<i", blob, _AGENT_TRANSFER_TYPE_OFFSET)[0])


def checkpoint_exemplar_types(checkpoint_path: Path, region: int) -> dict[int, int]:
    import h5py

    path = validate_input_path(checkpoint_path)
    out: dict[int, int] = {}
    with h5py.File(path, "r") as checkpoint:
        lumen = checkpoint[f"regions/{region}/lumen"]
        ids = lumen["lineage_ids"][...]
        offsets = lumen["exemplar_offsets"][...]
        blobs = lumen["exemplars"][...].tobytes()
    for i, lineage_id in enumerate(map(int, ids)):
        start = int(offsets[i])
        end = int(offsets[i + 1]) if i + 1 < len(offsets) else len(blobs)
        out[lineage_id] = decode_exemplar_type(blobs[start:end])
    return out


def layer3_lineage_spec() -> HierarchySpec:
    return HierarchySpec(
        n_cages=1,
        mice_per_cage=1,
        replicates_per_mouse=1,
        matrix=SampleMatrix.LUMEN,
        sample_kind="layer3_regional_lumen",
        unit=AssayUnit.LINEAGE_FRACTION,
        target_scope=TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE,
    )


def export_one_checkpoint_region(checkpoint_path: Path, region: int) -> dict[int, float]:
    paths = np.asarray([[[str(checkpoint_path)]]], dtype=object)
    try:
        lineage_ids, samples = export_layer3_luminal_lineages(
            paths,
            layer3_lineage_spec(),
            region=region,
        )
    except ValueError as exc:
        if "no lineages" in str(exc):
            return {}
        raise
    if len(samples) != 1:
        raise AssertionError("single-checkpoint export must produce one sample")
    return {
        int(lineage_id): float(count)
        for lineage_id, count in zip(lineage_ids, samples[0].true_counts, strict=True)
        if float(count) > 0.0
    }


def extract_checkpoint_lineages(checkpoint_path: Path, *, seed: int, day: int) -> dict[str, Any]:
    import h5py

    path = validate_input_path(checkpoint_path)
    regions: dict[str, Any] = {}
    with h5py.File(path, "r") as checkpoint:
        time_s = float(checkpoint["time"][()])
        step_count = int(checkpoint["step_count"][()])
        ledger = {
            key: float(checkpoint[f"ledger/{key}"][()])
            for key in (
                "initial_cells",
                "mucosal_births",
                "mucosal_deaths",
                "luminal_births",
                "mucosal_exit_upscale",
                "stool_exports",
                "luminal_deaths",
                "purged",
            )
        }
    expected_day_time = day * DAY_S
    if not math.isclose(time_s, expected_day_time, rel_tol=0.0, abs_tol=1.0e-6):
        raise RuntimeError(f"checkpoint day {day} has time_s={time_s}, expected {expected_day_time}")
    if step_count != day * STEPS_PER_DAY:
        raise RuntimeError(f"checkpoint day {day} has step_count={step_count}")

    for region, name in enumerate(REGION_NAMES):
        exported_counts = export_one_checkpoint_region(path, region)
        types = checkpoint_exemplar_types(path, region)
        entries = []
        for lineage_id, count in sorted(exported_counts.items()):
            entries.append(
                {
                    "lineage_id": int(lineage_id),
                    "count": count,
                    "genotype": int(types[lineage_id]),
                }
            )
        regions[name] = {
            "lineages": entries,
            "n_lineages": len(entries),
            "total_cells": float(sum(item["count"] for item in entries)),
            "export_operator": "gut_ibm_tools.forward_ops.hierarchy.export_layer3_luminal_lineages",
        }
    return {
        "seed": int(seed),
        "day": int(day),
        "time_s": time_s,
        "step_count": step_count,
        "regions": regions,
        "checkpoint_ledger": ledger,
    }


def parse_time_metrics(path: Path) -> dict[str, float]:
    metrics: dict[str, float] = {}
    if not path.is_file():
        return metrics
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "Maximum resident set size" in line:
            metrics["max_rss_kib"] = float(line.rsplit(" ", 1)[-1])
        elif "User time" in line:
            metrics["user_time_s"] = float(line.rsplit(" ", 1)[-1])
        elif "System time" in line:
            metrics["system_time_s"] = float(line.rsplit(" ", 1)[-1])
    return metrics


def execute_binary(binary: Path, config_path: Path, log_path: Path, metrics_path: Path) -> dict[str, Any]:
    start = time.monotonic()
    with log_path.open("ab") as log:
        completed = subprocess.run(
            ["/usr/bin/time", "-v", "-o", str(metrics_path), str(binary), str(config_path)],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    wall_s = time.monotonic() - start
    metrics = parse_time_metrics(metrics_path)
    return {
        "returncode": int(completed.returncode),
        "wall_s": wall_s,
        **metrics,
    }


def read_provenance(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def checkpoint_exact_closure(checkpoint_path: Path) -> dict[str, float]:
    """Compute the Layer-3 population ledger from exact checkpoint state."""
    import h5py

    path = validate_input_path(checkpoint_path)
    with h5py.File(path, "r") as checkpoint:
        ledger = {
            key: float(checkpoint[f"ledger/{key}"][()])
            for key in (
                "initial_cells",
                "mucosal_births",
                "mucosal_deaths",
                "luminal_births",
                "mucosal_exit_upscale",
                "stool_exports",
                "luminal_deaths",
                "purged",
            )
        }
        stocks = 0.0
        for region in range(len(REGION_NAMES)):
            base = f"regions/{region}"
            for dataset in (
                f"{base}/segment/patches/colonist_counts",
                f"{base}/segment/pool/cell_counts",
                f"{base}/lumen/counts",
            ):
                for value in checkpoint[dataset][...]:
                    stocks += float(value)
    expected = (
        ledger["initial_cells"]
        + ledger["mucosal_births"]
        + ledger["luminal_births"]
        + ledger["mucosal_exit_upscale"]
        - ledger["stool_exports"]
        - ledger["luminal_deaths"]
        - ledger["mucosal_deaths"]
        - ledger["purged"]
    )
    return {
        "stocks": stocks,
        "expected_stocks": expected,
        "closure_error": abs(stocks - expected) / max(abs(expected), 1.0),
    }


def validate_chunk_success(
    provenance: dict[str, Any],
    *,
    day: int,
    execution: dict[str, Any],
    exact_closure: dict[str, float] | None = None,
) -> dict[str, Any]:
    termination = provenance.get("termination", {})
    ledger = provenance.get("ledger", {})
    if execution["returncode"] != 0:
        raise RuntimeError(f"day {day} exited rc={execution['returncode']}")
    if int(termination.get("cause", -1)) != 0:
        raise RuntimeError(f"day {day} did not reach HorizonReached: {termination}")
    steps_completed = int(provenance.get("steps_completed", -1))
    if steps_completed != day * STEPS_PER_DAY:
        raise RuntimeError(
            f"day {day} completed {steps_completed} steps, expected {day * STEPS_PER_DAY}"
        )
    simulated_time_s = float(provenance.get("wall_time_s", math.nan))
    if not math.isclose(simulated_time_s, day * DAY_S, rel_tol=0.0, abs_tol=1.0e-6):
        raise RuntimeError(
            f"day {day} ended at simulated time {simulated_time_s}, expected {day * DAY_S}"
        )
    if ledger.get("closed") is not True:
        raise RuntimeError(f"day {day} ledger did not close")
    if exact_closure is None:
        stocks = float(ledger.get("stocks", math.nan))
        expected = float(ledger.get("expected_stocks", math.nan))
        closure_error = abs(stocks - expected) / max(abs(expected), 1.0)
        closure_basis = "rounded_provenance_fallback"
    else:
        stocks = float(exact_closure["stocks"])
        expected = float(exact_closure["expected_stocks"])
        closure_error = float(exact_closure["closure_error"])
        closure_basis = "exact_checkpoint_state"
    if not math.isfinite(closure_error) or closure_error > 1.0e-10:
        raise RuntimeError(f"day {day} closure error {closure_error:g}")
    return {
        "termination_cause": int(termination["cause"]),
        "termination_detail": str(termination.get("detail", "")),
        "steps_completed": int(provenance.get("steps_completed", -1)),
        "ledger_closed": True,
        "closure_error": closure_error,
        "stocks": stocks,
        "expected_stocks": expected,
        "closure_basis": closure_basis,
    }


def run_seed_daily_restarts(
    *,
    seed: int,
    horizon_days: int,
    out_dir: Path,
    binary: Path,
) -> dict[str, Any]:
    run_dir = out_dir / f"seed{seed}"
    run_dir.mkdir(parents=True, exist_ok=True)
    state_path = run_dir / "state.h5"
    next_path = run_dir / "state_next.h5"
    for stale in (state_path, next_path):
        if stale.exists():
            stale.unlink()
    jsonl_path = run_dir / "daily_lineages.jsonl"
    jsonl_path.write_text("", encoding="utf-8")
    log_path = run_dir / "gut_ibm.log"
    log_path.write_text("", encoding="utf-8")

    wall_start = time.monotonic()
    max_closure_error = 0.0
    max_rss_kib = 0.0
    chunk_wall_s: list[float] = []
    for day in range(1, horizon_days + 1):
        config_path = run_dir / f"day{day:03d}.json"
        provenance_path = run_dir / f"day{day:03d}_prov.json"
        timeseries_path = run_dir / f"day{day:03d}_ts.csv"
        metrics_path = run_dir / f"day{day:03d}_time.txt"
        cfg = build_layer3_config(
            seed=seed,
            total_time_s=day * DAY_S,
            timeseries_file=timeseries_path,
            provenance_file=provenance_path,
            checkpoint_out=next_path,
            checkpoint_in=state_path if state_path.exists() else None,
        )
        write_json(config_path, cfg)
        execution = execute_binary(binary, config_path, log_path, metrics_path)
        provenance = read_provenance(provenance_path)
        exact_closure = checkpoint_exact_closure(next_path)
        status = validate_chunk_success(provenance, day=day, execution=execution, exact_closure=exact_closure)
        row = extract_checkpoint_lineages(next_path, seed=seed, day=day)
        row["execution"] = {
            "wall_s": execution["wall_s"],
            "max_rss_kib": execution.get("max_rss_kib"),
            "steps_completed": status["steps_completed"],
            "ledger_closed": status["ledger_closed"],
            "closure_error": status["closure_error"],
            "stocks": status["stocks"],
            "expected_stocks": status["expected_stocks"],
            "closure_basis": status["closure_basis"],
        }
        with jsonl_path.open("a", encoding="utf-8") as out:
            out.write(json.dumps(row, sort_keys=True) + "\n")
        os.replace(next_path, state_path)
        max_closure_error = max(max_closure_error, status["closure_error"])
        max_rss_kib = max(max_rss_kib, float(execution.get("max_rss_kib", 0.0)))
        chunk_wall_s.append(float(execution["wall_s"]))

    if state_path.exists():
        state_path.unlink()
    wall_s = time.monotonic() - wall_start
    summary = {
        "seed": int(seed),
        "horizon_days": int(horizon_days),
        "daily_jsonl": str(jsonl_path),
        "wall_s": wall_s,
        "mean_chunk_wall_s": float(np.mean(chunk_wall_s)),
        "max_chunk_wall_s": float(np.max(chunk_wall_s)),
        "max_rss_kib": max_rss_kib,
        "max_closure_error": max_closure_error,
        "n_daily_rows": horizon_days,
        "restart_method": "exact_layer3_checkpoint_restart_daily",
    }
    write_json(run_dir / "seed_summary.json", summary)
    return summary


def run_continuous_benchmark(
    *,
    seed: int,
    horizon_days: int,
    out_dir: Path,
    binary: Path,
) -> dict[str, Any]:
    run_dir = out_dir / f"benchmark_{horizon_days}d"
    run_dir.mkdir(parents=True, exist_ok=True)
    checkpoint = run_dir / "checkpoint.h5"
    if checkpoint.exists():
        checkpoint.unlink()
    config_path = run_dir / "config.json"
    provenance_path = run_dir / "provenance.json"
    timeseries_path = run_dir / "timeseries.csv"
    metrics_path = run_dir / "time.txt"
    log_path = run_dir / "gut_ibm.log"
    cfg = build_layer3_config(
        seed=seed,
        total_time_s=horizon_days * DAY_S,
        timeseries_file=timeseries_path,
        provenance_file=provenance_path,
        checkpoint_out=checkpoint,
    )
    write_json(config_path, cfg)
    execution = execute_binary(binary, config_path, log_path, metrics_path)
    provenance = read_provenance(provenance_path)
    exact_closure = checkpoint_exact_closure(checkpoint)
    status = validate_chunk_success(provenance, day=horizon_days, execution=execution, exact_closure=exact_closure)
    result = {
        "seed": int(seed),
        "horizon_days": int(horizon_days),
        "wall_s": execution["wall_s"],
        "max_rss_kib": execution.get("max_rss_kib"),
        "user_time_s": execution.get("user_time_s"),
        "system_time_s": execution.get("system_time_s"),
        "steps_completed": status["steps_completed"],
        "ledger_closed": status["ledger_closed"],
        "closure_error": status["closure_error"],
        "stocks": status["stocks"],
        "expected_stocks": status["expected_stocks"],
        "closure_basis": status["closure_basis"],
        "checkpoint_bytes": checkpoint.stat().st_size if checkpoint.exists() else 0,
    }
    write_json(run_dir / "benchmark_result.json", result)
    if checkpoint.exists():
        checkpoint.unlink()
    return result


def binary_manifest(binary: Path) -> dict[str, Any]:
    resolved = validate_input_path(binary)
    blob = resolved.read_bytes()
    return {
        "binary": str(resolved),
        "sha256": hashlib.sha256(blob).hexdigest(),
        "bytes": resolved.stat().st_size,
        "expected_source_sha": EXPECTED_CLEAN_BASE_SHA,
        "expected_source_sha_embedded": EXPECTED_CLEAN_BASE_SHA.encode("ascii") in blob,
    }


def write_ensemble_manifest(
    out_dir: Path,
    binary: Path,
    seeds: list[int],
    horizon_days: int,
    summaries: list[dict[str, Any]],
    *,
    run_complete: bool,
) -> None:
    write_json(
        out_dir / "ensemble_manifest.json",
        {
            "campaign": CAMPAIGN,
            "binary": binary_manifest(binary),
            "seeds": seeds,
            "horizon_days": horizon_days,
            "n_patches_per_region": N_PATCHES_PER_REGION,
            "patch_lateral_m": PATCH_LATERAL_M,
            "patch_depth_m": PATCH_DEPTH_M,
            "initial_patch_fraction": INITIAL_PATCH_FRACTION,
            "initial_founder_cells": INITIAL_FOUNDER_CELLS,
            "initial_pool_cells": INITIAL_POOL_CELLS,
            "lumen_seed_cells": LUMEN_SEED_CELLS,
            "genotypes": list(GENOTYPES),
            "regions": list(REGION_NAMES),
            "locked_physics_keys": LOCKED_PHYSICS_KEYS,
            "seed_summaries": summaries,
            "run_complete": run_complete,
        },
    )


def command_benchmark(args: argparse.Namespace) -> dict[str, Any]:
    out_dir = args.out_dir / "benchmark"
    out_dir.mkdir(parents=True, exist_ok=True)
    results = []
    for horizon in (30, 180, 365):
        results.append(
            run_continuous_benchmark(
                seed=args.seed,
                horizon_days=horizon,
                out_dir=out_dir,
                binary=args.binary,
            )
        )
    payload = {
        "campaign": CAMPAIGN,
        "binary": binary_manifest(args.binary),
        "seed": args.seed,
        "results": results,
    }
    write_json(out_dir / "benchmark_summary.json", payload)
    return payload


def command_ensemble(args: argparse.Namespace) -> dict[str, Any]:
    out_dir = args.out_dir / "ensemble"
    out_dir.mkdir(parents=True, exist_ok=True)
    seeds = list(args.seeds)
    if len(seeds) != len(set(seeds)):
        raise ValueError("ensemble seeds must be unique")
    workers = int(args.workers)
    if workers < 1:
        raise ValueError("workers must be >= 1")
    write_ensemble_manifest(out_dir, args.binary, seeds, args.horizon_days, [], run_complete=False)
    started = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(
                run_seed_daily_restarts,
                seed=seed,
                horizon_days=args.horizon_days,
                out_dir=out_dir,
                binary=args.binary,
            )
            for seed in seeds
        ]
        summaries = [future.result() for future in futures]
    wall_s = time.monotonic() - started
    write_ensemble_manifest(out_dir, args.binary, seeds, args.horizon_days, summaries, run_complete=True)
    payload = {
        "campaign": CAMPAIGN,
        "wall_s": wall_s,
        "workers": workers,
        "seeds": seeds,
        "horizon_days": args.horizon_days,
        "summaries": summaries,
    }
    write_json(out_dir / "ensemble_run_summary.json", payload)
    return payload


def seed_list_arg(text: str) -> list[int]:
    if text == "default20":
        return list(DEFAULT_SEEDS)
    values = [int(part) for part in text.split(",") if part]
    if not values:
        raise argparse.ArgumentTypeError("seed list must be non-empty")
    return values


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=DEFAULT_BINARY)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    sub = parser.add_subparsers(dest="command", required=True)

    bench = sub.add_parser("benchmark", help="continuous 30/180/365-day single-seed benchmark")
    bench.add_argument("--seed", type=int, default=DEFAULT_SEEDS[0])

    ensemble = sub.add_parser("ensemble", help="daily-restart longitudinal ensemble")
    ensemble.add_argument("--seeds", type=seed_list_arg, default=list(DEFAULT_SEEDS))
    ensemble.add_argument("--horizon-days", type=int, default=365)
    ensemble.add_argument("--workers", type=int, default=max(1, min(2, os.cpu_count() or 1)))
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    binary = validate_input_path(args.binary)
    args.binary = binary
    args.out_dir = prepare_output_directory(args.out_dir)
    if args.command == "benchmark":
        payload = command_benchmark(args)
    else:
        payload = command_ensemble(args)
    print(json.dumps(payload, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
