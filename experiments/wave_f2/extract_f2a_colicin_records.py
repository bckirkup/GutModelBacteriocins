#!/usr/bin/env python3
"""Extract production Wave F2a colicin-kernel per-seed reducer records.

Bridges the batch_ops collection layout and the Wave F2 production manifests
into the per-seed JSON contract consumed by the Schema v2 lock reducer for the
90 colicin-kernel arms (3 strata x 3 supply knots x 10 seeds).  Each record
carries:

  - the same fail-closed execution-provenance and closure keys the demographic
    extraction emits (SPD010 motility pins, oxygen/clip/termination evidence,
    amended 96 h horizon, [86, 92] h gate window), so the reducer can apply one
    uniform closure gate across every block, and
  - the kernel observables the reduced Layer-2 colicin kernel is parameterized
    and validated against: cumulative ColE2 kills and cumulative producer SOS
    inductions (both windowed deltas and full-run totals), the windowed kill
    rate per sensitive cell, the producer fraction, and the implied effective
    t_unit obtained by inverting the verified BtuB receptor-competition kill
    model (the same biophysical constants the post-Wave-F1 t_unit calibration
    used, data/patch_table_v2_schema_v2.json).

The per-arm implied t_unit inversion solves

    kill_rate_per_h = 3600 * k_kill_max * theta
    theta = t_ratio / (1 + t_ratio + b12_ratio)
    t_ratio = (f_prod * t_unit) / kd_cole2
    b12_ratio = b12 / kd_b12

for t_unit given the measured windowed kill rate, mean producer fraction and
the arm's fixed b12 concentration (1.0e-9 mol/m3, RECEPTOR_BTUB_COMPETITOR_KEY).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
LOCAL_VERIF_DIR = EXPERIMENTS_DIR / "wave_f2" / "local_verification"
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import crypt_motility_diagnostic as cryptdiag
import h5py
import numpy as np
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from wave_f1.t_unit_patch_refit import _read_scalar, _sorted_step_names

from wave_f2.extract_f2a_seed_records import (
    EVALUATION_HORIZON_H,
    GATE_WINDOW_H,
    METRIC_PASSTHROUGH_KEYS,
    SIMULATION_HORIZON_H,
    TERMINAL_WINDOW_H,
    build_extraction_parser,
    finalize_extraction,
    iter_validated_collection_arms,
    load_arm_config_verified,
    load_manifest_arms,
)

EXTRACTION_SCHEMA = "wave_f2a_colicin_record_extraction_v1"

# Colicin-kernel measurement window [h].  Unlike the demographic saturation
# statistics — which must be measured at quasi-steady state in the terminal
# [86, 92] h gate window — the kill kernel is a cumulative event process whose
# parameters (kills per burst, effective exposure) are time-invariant
# structural properties.  Basal SOS inductions are rare (~13 expected per arm
# over 96 h at the shipped rates), so scoring in the narrow terminal window
# would leave most seeds with zero events; the post-colonization window
# [24, 92] h yields ~9-10 expected inductions per arm (P(zero) ~ 1e-4) while
# excluding the initial colonization transient.  The uniform closure contract
# keys (gate_window_h, horizon) are unaffected — they gate execution
# provenance, not the kernel measurement.
KERNEL_MEASUREMENT_WINDOW_H = (24.0, 92.0)

# Verified BtuB / ColE2 biophysical constants (data/patch_table_v2_schema_v2.json),
# identical to experiments/wave_f1/t_unit_patch_refit.py.
K_KILL_MAX_PER_S = 1.0e-3
KD_COLE2_BTUB_MOL_M3 = 5.0e-7
KD_B12_BTUB_MOL_M3 = 1.0e-6
COLICIN_ARM_B12_MOL_M3 = 1.0e-9
PRODUCER_TYPE_ID = 1
SENSITIVE_TYPE_ID = 2

# Closure/provenance keys copied through from the generic extraction metrics,
# excluding the crypt-fit demographic statistics that do not apply to the
# single-patch producer/sensitive probes.
COLICIN_PASSTHROUGH_KEYS: tuple[str, ...] = tuple(
    k
    for k in METRIC_PASSTHROUGH_KEYS
    if k
    not in {
        "k_micro_per_mm2",
        "k_micro_cells",
        "mu_gross_per_s",
        "shed_rate_per_s",
        "b_peak_cells",
    }
)


def invert_implied_t_unit(
    kill_rate_per_h: float,
    producer_fraction: float,
    b12_conc_mol_m3: float = COLICIN_ARM_B12_MOL_M3,
) -> float:
    """Invert the verified receptor-competition kill model for implied t_unit.

    Returns NaN when the measurement cannot determine t_unit (non-positive or
    saturating kill rate, degenerate producer fraction).
    """
    if (
        not math.isfinite(kill_rate_per_h)
        or kill_rate_per_h <= 0.0
        or not math.isfinite(producer_fraction)
        or producer_fraction <= 0.0
    ):
        return math.nan
    k_max_per_h = 3600.0 * K_KILL_MAX_PER_S
    if kill_rate_per_h >= k_max_per_h:
        return math.nan
    theta = kill_rate_per_h / k_max_per_h
    b12_ratio = b12_conc_mol_m3 / KD_B12_BTUB_MOL_M3
    denom = 1.0 - theta
    if denom <= 0.0:
        return math.nan
    t_ratio = theta * (1.0 + b12_ratio) / denom
    return t_ratio * KD_COLE2_BTUB_MOL_M3 / producer_fraction


def _read_event_step_rows(handle: h5py.File) -> list[dict[str, Any]]:
    """Read per-step time/type-count/cumulative-event rows from /summary."""
    if "summary" not in handle:
        raise ValueError("missing /summary group")
    summary = handle["summary"]
    rows: list[dict[str, Any]] = []
    for name in _sorted_step_names(summary):
        grp = summary[name]
        events = grp.get("events")
        rows.append(
            {
                "time_s": _read_scalar(grp, "time"),
                "n_by_type": [int(x) for x in grp["n_by_type"][()]]
                if "n_by_type" in grp
                else [],
                "cum_kills": _read_scalar(events, "cumulative_mortality_colicin", 0.0)
                if events is not None
                else 0.0,
                "cum_sos": _read_scalar(events, "cumulative_sos_inductions", 0.0)
                if events is not None
                else 0.0,
            }
        )
    return rows


def extract_colicin_window_observables(
    h5_path: Path,
    *,
    window_start_h: float,
    window_end_h: float,
) -> dict[str, Any]:
    """Read windowed and cumulative kill/SOS observables from one arm output.h5."""
    with h5py.File(h5_path, "r") as handle:
        rows = _read_event_step_rows(handle)
    if len(rows) < 2:
        raise ValueError("fewer than 2 summary steps in output.h5")
    rows.sort(key=lambda r: r["time_s"])

    start_s = window_start_h * 3600.0
    end_s = window_end_h * 3600.0
    window = [r for r in rows if start_s <= r["time_s"] <= end_s]
    if len(window) < 2:
        raise ValueError(
            f"fewer than 2 summary points in gate window [{window_start_h}, {window_end_h}] h"
        )

    def _type_count(row: dict[str, Any], type_id: int) -> float:
        values = row["n_by_type"]
        return float(values[type_id]) if len(values) > type_id else 0.0

    prod_counts = [_type_count(r, PRODUCER_TYPE_ID) for r in window]
    sens_counts = [_type_count(r, SENSITIVE_TYPE_ID) for r in window]
    mean_prod = float(np.mean(prod_counts))
    mean_sens = float(np.mean(sens_counts))
    total = mean_prod + mean_sens
    producer_fraction = mean_prod / total if total > 0.0 else math.nan

    dt_h = (window[-1]["time_s"] - window[0]["time_s"]) / 3600.0
    delta_kills = window[-1]["cum_kills"] - window[0]["cum_kills"]
    delta_sos = window[-1]["cum_sos"] - window[0]["cum_sos"]
    kill_rate_per_h = (
        delta_kills / (dt_h * mean_sens) if dt_h > 0.0 and mean_sens > 0.0 else math.nan
    )
    kills_per_sos = delta_kills / delta_sos if delta_sos > 0.0 else math.nan
    implied_t_unit = invert_implied_t_unit(kill_rate_per_h, producer_fraction)

    full_dt_h = (rows[-1]["time_s"] - rows[0]["time_s"]) / 3600.0
    full_delta_kills = rows[-1]["cum_kills"] - rows[0]["cum_kills"]
    full_delta_sos = rows[-1]["cum_sos"] - rows[0]["cum_sos"]

    return {
        "window_delta_colicin_kills": float(delta_kills),
        "window_delta_sos_inductions": float(delta_sos),
        "window_mean_producer_cells": mean_prod,
        "window_mean_sensitive_cells": mean_sens,
        "producer_fraction": float(producer_fraction),
        "kill_rate_per_sensitive_per_h": float(kill_rate_per_h),
        "kills_per_sos": float(kills_per_sos),
        "implied_t_unit_mol_m3": float(implied_t_unit),
        "run_total_colicin_kills": float(full_delta_kills),
        "run_total_sos_inductions": float(full_delta_sos),
        "run_horizon_h": float(full_dt_h),
    }


def extract_colicin_record(
    *,
    h5_path: Path,
    arm: dict[str, Any],
    cfg: dict[str, Any],
) -> dict[str, Any]:
    metrics = cryptdiag.extract_hdf5_metrics_with_crypt(
        h5_path,
        evaluation_horizon_h=EVALUATION_HORIZON_H,
        simulation_horizon_h=SIMULATION_HORIZON_H,
        terminal_window_h=TERMINAL_WINDOW_H,
    )
    observables = extract_colicin_window_observables(
        h5_path,
        window_start_h=KERNEL_MEASUREMENT_WINDOW_H[0],
        window_end_h=KERNEL_MEASUREMENT_WINDOW_H[1],
    )
    record: dict[str, Any] = {
        "seed": int(arm["seed"]),
        "block": str(arm["block"]),
        "stratum": str(arm["stratum"]),
        "oxygen_regime": str(arm["oxygen_regime"]),
        "supply_mult": float(arm["supply_mult"]),
        "arm_id": str(arm.get("arm_id") or ""),
        "motility_swim_speed_m_per_s": float(cfg["motility.swim_speed"]),
        "motility_surface_sensing_enabled": bool(cfg["motility.surface_sensing_enabled"]),
        "bio_dt_s": float(cfg["bio_dt"]),
        "gate_window_h": list(GATE_WINDOW_H),
        "extraction_schema": EXTRACTION_SCHEMA,
        "kernel_measurement_window_h": list(KERNEL_MEASUREMENT_WINDOW_H),
    }
    for key in COLICIN_PASSTHROUGH_KEYS:
        if key in metrics:
            record[key] = metrics[key]
    record.update(observables)
    return record


def _extract_one_row(
    *,
    arm_id: str,
    arm: dict[str, Any],
    h5_path: Path,
    config_root: Path,
    out_dir: Path,
) -> dict[str, Any]:
    """Extract and write one colicin-arm reducer record; raises on failure."""
    cfg = load_arm_config_verified(config_root, arm)
    record = extract_colicin_record(h5_path=h5_path, arm=arm, cfg=cfg)
    write_text_file(
        out_dir / f"{arm_id}.json",
        json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    return {"arm_id": arm_id, "seed": record["seed"], "block": record["block"]}


SUPPORTED_COLICIN_BLOCKS: frozenset[str] = frozenset(
    {
        "colicin_kernel",
        "colicin_kernel_robustness",
    }
)


def cmd_extract(args: argparse.Namespace) -> int:
    collection = json.loads(validate_input_path(Path(args.collection)).read_text(encoding="utf-8"))
    arms = load_manifest_arms(list(args.manifest))
    config_root = Path(args.config_root)
    out_dir = Path(args.output_dir)

    rows: list[dict[str, Any]] = []
    # Pre-filter the collection to supported colicin blocks: in a mixed collection
    # (e.g. the full F2a campaign), failed validation/demographic arms must not
    # fail colicin extraction — they are scored by their own extractors, while
    # colicin_kernel and colicin_kernel_robustness retain their distinct block tags.
    colicin_ids = {
        aid for aid, a in arms.items() if str(a.get("block")) in SUPPORTED_COLICIN_BLOCKS
    }
    filtered = dict(collection)
    if collection.get("records"):
        filtered["records"] = [
            row for row in collection["records"] if str(row.get("arm_id") or "") in colicin_ids
        ]
    elif collection.get("sub_waves"):
        filtered["sub_waves"] = {
            sub_name: {
                **sub_payload,
                "rows": [
                    row
                    for row in (sub_payload.get("rows") or [])
                    if str(row.get("arm_id") or "") in colicin_ids
                ],
            }
            for sub_name, sub_payload in collection["sub_waves"].items()
        }
    valid_rows, failures = iter_validated_collection_arms(filtered, arms)
    has_input_rows = bool(collection.get("records")) or any(
        bool(sub.get("rows")) for sub in (collection.get("sub_waves") or {}).values()
    )
    has_filtered_rows = bool(filtered.get("records")) or any(
        bool(sub.get("rows")) for sub in (filtered.get("sub_waves") or {}).values()
    )
    if not has_filtered_rows and has_input_rows:
        blocks_label = ", ".join(sorted(SUPPORTED_COLICIN_BLOCKS))
        failures.append(
            f"no rows in colicin block(s) ({blocks_label}) in the collection matched the "
            "supplied manifests — the manifests likely omit the colicin launch"
        )
    for arm_id, arm, h5_path in valid_rows:
        if str(arm.get("block")) not in SUPPORTED_COLICIN_BLOCKS:
            continue
        try:
            rows.append(
                _extract_one_row(
                    arm_id=arm_id,
                    arm=arm,
                    h5_path=h5_path,
                    config_root=config_root,
                    out_dir=out_dir,
                )
            )
        except Exception as exc:  # noqa: BLE001 - extraction must report every arm
            failures.append(f"{arm_id}: extraction failed: {exc}")
            continue

    return finalize_extraction(
        schema=EXTRACTION_SCHEMA,
        rows=rows,
        failures=failures,
        ledger_path=Path(args.ledger),
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    return build_extraction_parser(
        __doc__,
        "Extract colicin-kernel per-seed reducer records (kill/SOS observables + implied t_unit)",
        cmd_extract,
    ).parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
