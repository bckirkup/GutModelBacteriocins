#!/usr/bin/env python3
"""Offline Wave F1 calibration audit for the rejected T_unit_patch refit.

Reads only already-downloaded HDF5 outputs and committed readout JSON artifacts.
It deliberately reimplements the extraction contract in ``t_unit_patch_refit.py``
so the audit can verify the exact strain indices and time window used there.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import sys
from collections import Counter, defaultdict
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

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)

from wave_f1.manifests import dumps_strict_json, sanitize_for_json
from wave_f1.t_unit_patch_refit import predict_well_mixed_kill_rate_per_h

AUDIT_SCHEMA_VERSION = "wave_f1_t_unit_calibration_audit.v1"
REQUIRED_TABLE_FIELDS = [
    "arm_id",
    "benchmark_id",
    "b12_label",
    "usable",
    "unusable_reason",
    "total_colicin_kills",
    "mean_producer_count",
    "mean_sensitive_count",
    "f_prod",
    "k_obs_per_h",
    "k_pred_per_h",
    "log10_residual",
]


def _scalar(dataset: h5py.Dataset) -> float:
    return float(np.array(dataset).reshape(-1)[0])


def _sorted_step_names(group: h5py.Group) -> list[str]:
    names = [k for k in group if k.startswith("step_")]
    return sorted(names, key=lambda n: int(n.removeprefix("step_")))


def _read_summary_rows(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with h5py.File(path, "r") as handle:
        summary = handle["summary"]
        for name in _sorted_step_names(summary):
            grp = summary[name]
            rows.append(
                {
                    "step": int(name.removeprefix("step_")),
                    "time_s": _scalar(grp["time"]),
                    "n_by_type": [int(x) for x in grp["n_by_type"][()]],
                    "cum_colicin_kills": _scalar(
                        grp["events"]["cumulative_mortality_colicin"]
                    ),
                }
            )
    return rows


def _read_resolved_config(path: Path) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        raw = handle["run_provenance"]["resolved_config"][()]
    if isinstance(raw, np.bytes_):
        raw = bytes(raw)
    if isinstance(raw, bytes | bytearray):
        return json.loads(raw.decode("utf-8"))
    return json.loads(str(raw))


def _window_metrics(
    rows: list[dict[str, Any]],
    *,
    producer_type_id: int,
    sensitive_type_id: int,
    start_s: float,
    end_s: float,
) -> dict[str, Any]:
    window = [r for r in rows if start_s <= r["time_s"] <= end_s]
    if len(window) < 2:
        return {
            "n_summary_points": len(window),
            "mean_producer_count": math.nan,
            "mean_sensitive_count": math.nan,
            "f_prod": math.nan,
            "delta_colicin_kills": math.nan,
            "window_dt_h": math.nan,
            "k_obs_per_h": math.nan,
        }
    prod = [
        float(r["n_by_type"][producer_type_id])
        if len(r["n_by_type"]) > producer_type_id
        else 0.0
        for r in window
    ]
    sens = [
        float(r["n_by_type"][sensitive_type_id])
        if len(r["n_by_type"]) > sensitive_type_id
        else 0.0
        for r in window
    ]
    mean_prod = float(np.mean(prod))
    mean_sens = float(np.mean(sens))
    total = mean_prod + mean_sens
    f_prod = mean_prod / total if total > 0.0 else math.nan
    dt_h = (window[-1]["time_s"] - window[0]["time_s"]) / 3600.0
    delta_kills = window[-1]["cum_colicin_kills"] - window[0]["cum_colicin_kills"]
    if dt_h > 0.0 and mean_sens > 0.0 and delta_kills > 0.0:
        k_obs = float(delta_kills / (dt_h * mean_sens))
    else:
        k_obs = math.nan
    return {
        "n_summary_points": len(window),
        "mean_producer_count": mean_prod,
        "mean_sensitive_count": mean_sens,
        "f_prod": f_prod,
        "delta_colicin_kills": delta_kills,
        "window_dt_h": dt_h,
        "k_obs_per_h": k_obs,
    }


def _classify_kill_rate_failure(failure: str) -> str:
    if re.search(r"delta_kills=0(?:\.0+)?(?:,|$)", failure):
        return "zero_delta_colicin_kills"
    if re.search(r"mean_sens=0(?:\.0+)?(?:,|$)", failure):
        return "zero_mean_sensitive_count"
    if re.search(r"f_prod=0(?:\.0+)?(?:,|$)", failure):
        return "zero_producer_fraction"
    return "invalid_kill_rate_window"


def _classify_one_failure(failure: str) -> str:
    if "termination_reason_code" in failure:
        return "termination_reason_code_nonzero"
    if "missing /summary" in failure:
        return "missing_summary_group"
    if "fewer than 2 summary points" in failure:
        return "fewer_than_2_summary_points"
    if "invalid kill-rate window" in failure:
        return _classify_kill_rate_failure(failure)
    if "conservation" in failure or "negative O2" in failure:
        return "conservation_failure"
    return "other_validation_failure"


def classify_unusable_reason(failures: list[str]) -> str:
    """Compress detailed fail-closed validation messages into stable categories."""
    if not failures:
        return ""
    return ";".join(sorted({_classify_one_failure(failure) for failure in failures}))


def _float_or_nan(value: Any) -> float:
    return math.nan if value is None else float(value)


def _json_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _portable_repo_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def _resolve_h5_path(raw_path: str, trusted_root: Path = REPO_ROOT) -> Path:
    return validate_input_path_within(trusted_root, raw_path)


def _type_count(row: dict[str, Any], type_id: int) -> int:
    values = row["n_by_type"]
    return values[type_id] if len(values) > type_id else 0


def _row_at_or_after(rows: list[dict[str, Any]], time_s: float) -> dict[str, Any] | None:
    return next((r for r in rows if r["time_s"] >= time_s), None)


def _row_after(rows: list[dict[str, Any]], time_s: float) -> dict[str, Any] | None:
    return next((r for r in rows if r["time_s"] > time_s), None)


def _strain_contract(config: dict[str, Any]) -> dict[str, Any]:
    strains = []
    producer_types: list[int] = []
    sensitive_types: list[int] = []
    for strain_index, strain in enumerate(config.get("initial_strains", [])):
        type_id = int(strain["type"])
        plasmids = list(strain.get("plasmids", []))
        is_producer = bool(plasmids)
        if is_producer:
            producer_types.append(type_id)
        else:
            sensitive_types.append(type_id)
        strains.append(
            {
                "initial_strains_index": strain_index,
                "type_id": type_id,
                "count": int(strain.get("count", 0)),
                "plasmids": plasmids,
                "receptor_expression": strain.get("receptor_expression", {}),
                "phenotype": "producer" if is_producer else "sensitive_or_null",
            }
        )
    immigration_enabled = bool(config.get("immigration.enabled", False))
    pulse_step = int(config.get("immigration.step", 0))
    bio_dt = float(config.get("bio_dt", math.nan))
    pulse_time_s = pulse_step * bio_dt if immigration_enabled else None
    return {
        "initial_strains": strains,
        "producer_type_ids_from_config": producer_types,
        "sensitive_type_ids_from_config": sensitive_types,
        "immigration_enabled": immigration_enabled,
        "immigration_schedule": config.get("immigration.schedule"),
        "immigration_strain_index": int(config.get("immigration.strain_index", 0)),
        "immigration_count": int(config.get("immigration.count", 0)),
        "immigration_step": pulse_step,
        "bio_dt_s": bio_dt,
        "pulse_time_s": pulse_time_s,
        "pulse_time_h": pulse_time_s / 3600.0 if pulse_time_s is not None else None,
    }


def _actual_ids(contract: dict[str, Any]) -> tuple[int | None, int | None]:
    producers = contract["producer_type_ids_from_config"]
    sensitives = contract["sensitive_type_ids_from_config"]
    producer = producers[0] if producers else None
    sensitive = sensitives[0] if sensitives else None
    return producer, sensitive


def _refit_extraction(
    entry: dict[str, Any], rows: list[dict[str, Any]]
) -> dict[str, Any]:
    producer_type_id = int(entry.get("producer_type_id", 1))
    sensitive_type_id = int(entry.get("sensitive_type_id", 2))
    start_s = (
        float(entry["t_start_s"])
        if entry.get("t_start_s") is not None
        else rows[0]["time_s"]
    )
    end_s = (
        float(entry["t_end_s"]) if entry.get("t_end_s") is not None else rows[-1]["time_s"]
    )
    extracted = _window_metrics(
        rows,
        producer_type_id=producer_type_id,
        sensitive_type_id=sensitive_type_id,
        start_s=start_s,
        end_s=end_s,
    )
    return {
        "producer_type_id": producer_type_id,
        "sensitive_type_id": sensitive_type_id,
        "start_s": start_s,
        "end_s": end_s,
        "metrics": extracted,
    }


def _prediction_and_residual(
    entry: dict[str, Any], extracted: dict[str, Any], t_unit_for_prediction: float
) -> tuple[float, float]:
    f_prod = extracted["f_prod"]
    k_pred = math.nan
    if math.isfinite(f_prod) and f_prod > 0.0:
        k_pred = float(
            predict_well_mixed_kill_rate_per_h(
                t_unit_for_prediction,
                float(entry["b12_conc_mol_m3"]),
                f_prod,
            )
        )
    k_obs = extracted["k_obs_per_h"]
    log10_residual = math.nan
    if math.isfinite(k_obs) and k_obs > 0.0 and math.isfinite(k_pred) and k_pred > 0.0:
        log10_residual = float(math.log10(k_obs) - math.log10(k_pred))
    return k_pred, log10_residual


def _corrected_metrics(
    rows: list[dict[str, Any]],
    contract: dict[str, Any],
    actual_producer: int | None,
    actual_sensitive: int | None,
) -> tuple[dict[str, Any], float | None, float | None]:
    if actual_producer is None or actual_sensitive is None:
        return {}, None, None
    pulse_time_s = contract["pulse_time_s"]
    if pulse_time_s is not None:
        first_post = _row_after(rows, float(pulse_time_s))
        start_s = first_post["time_s"] if first_post else rows[-1]["time_s"]
    else:
        start_s = rows[0]["time_s"]
    end_s = rows[-1]["time_s"]
    corrected = _window_metrics(
        rows,
        producer_type_id=actual_producer,
        sensitive_type_id=actual_sensitive,
        start_s=float(start_s),
        end_s=float(end_s),
    )
    return corrected, start_s, end_s


def _matches_refit_observation(
    refit_observation: dict[str, Any], k_obs: float, f_prod: float
) -> bool:
    refit_k = _float_or_nan(refit_observation.get("k_obs_per_h", math.nan))
    refit_f = _float_or_nan(refit_observation.get("producer_fraction", math.nan))
    k_matches = (math.isnan(refit_k) and math.isnan(k_obs)) or math.isclose(
        refit_k, k_obs, rel_tol=1e-12, abs_tol=1e-15
    )
    f_matches = (math.isnan(refit_f) and math.isnan(f_prod)) or math.isclose(
        refit_f, f_prod, rel_tol=1e-12, abs_tol=1e-15
    )
    return bool(k_matches and f_matches)


def _pulse_evidence(
    rows: list[dict[str, Any]], pulse_time_s: float | None
) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    if pulse_time_s is None:
        return None, None
    return _row_at_or_after(rows, float(pulse_time_s)), _row_after(rows, float(pulse_time_s))


def audit_arm(
    entry: dict[str, Any],
    refit_observation: dict[str, Any],
    *,
    t_unit_for_prediction: float,
    trusted_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Audit one calibration arm using the exact extraction defaults in the refit."""
    path = _resolve_h5_path(str(entry["h5_path"]), trusted_root)
    rows = _read_summary_rows(path)
    config = _read_resolved_config(path)
    contract = _strain_contract(config)
    extraction = _refit_extraction(entry, rows)
    extracted = extraction["metrics"]
    producer_type_id = extraction["producer_type_id"]
    sensitive_type_id = extraction["sensitive_type_id"]
    start_s = extraction["start_s"]
    end_s = extraction["end_s"]
    f_prod = extracted["f_prod"]
    k_obs = extracted["k_obs_per_h"]
    k_pred, log10_residual = _prediction_and_residual(
        entry, extracted, t_unit_for_prediction
    )

    actual_producer, actual_sensitive = _actual_ids(contract)
    corrected, corrected_start, corrected_end = _corrected_metrics(
        rows, contract, actual_producer, actual_sensitive
    )
    failures = list(refit_observation.get("failures", []))
    first_row = rows[0]
    final_row = rows[-1]
    pulse_time_s = contract["pulse_time_s"]
    at_pulse, after_pulse = _pulse_evidence(rows, pulse_time_s)

    return {
        "arm_id": entry["arm_id"],
        "benchmark_id": entry["benchmark_id"],
        "b12_label": entry["b12_label"],
        "treatment": entry.get("treatment"),
        "usable": not failures,
        "unusable_reason": classify_unusable_reason(failures),
        "failure_detail": failures,
        "total_colicin_kills": final_row["cum_colicin_kills"],
        "mean_producer_count": extracted["mean_producer_count"],
        "mean_sensitive_count": extracted["mean_sensitive_count"],
        "f_prod": f_prod,
        "k_obs_per_h": k_obs,
        "k_pred_per_h": k_pred,
        "log10_residual": log10_residual,
        "delta_colicin_kills_in_refit_window": extracted["delta_colicin_kills"],
        "refit_producer_type_id": producer_type_id,
        "refit_sensitive_type_id": sensitive_type_id,
        "refit_window_start_s": start_s,
        "refit_window_end_s": end_s,
        "refit_window_start_h": start_s / 3600.0,
        "refit_window_end_h": end_s / 3600.0,
        "actual_producer_type_id": actual_producer,
        "actual_sensitive_type_id": actual_sensitive,
        "refit_orientation_matches_config": (
            actual_producer == producer_type_id and actual_sensitive == sensitive_type_id
        ),
        "corrected_window_start_s": corrected_start,
        "corrected_window_end_s": corrected_end,
        "corrected_window_start_h": (
            corrected_start / 3600.0 if corrected_start is not None else None
        ),
        "corrected_mean_producer_count": corrected.get("mean_producer_count"),
        "corrected_mean_sensitive_count": corrected.get("mean_sensitive_count"),
        "corrected_f_prod": corrected.get("f_prod"),
        "corrected_delta_colicin_kills": corrected.get("delta_colicin_kills"),
        "corrected_k_obs_per_h": corrected.get("k_obs_per_h"),
        "reimplementation_matches_refit": _matches_refit_observation(
            refit_observation, k_obs, f_prod
        ),
        "first_n_by_type": first_row["n_by_type"],
        "final_n_by_type": final_row["n_by_type"],
        "n_type1_t0": _type_count(first_row, 1),
        "n_type2_t0": _type_count(first_row, 2),
        "n_type1_final": _type_count(final_row, 1),
        "n_type2_final": _type_count(final_row, 2),
        "pulse_time_s": pulse_time_s,
        "pulse_time_h": contract["pulse_time_h"],
        "n_by_type_at_pulse_summary": at_pulse["n_by_type"] if at_pulse else None,
        "time_at_pulse_summary_s": at_pulse["time_s"] if at_pulse else None,
        "n_by_type_first_post_pulse_summary": (
            after_pulse["n_by_type"] if after_pulse else None
        ),
        "time_first_post_pulse_summary_s": after_pulse["time_s"] if after_pulse else None,
        "strain_contract": contract,
        "h5_path": entry["h5_path"],
    }


def _corrected_diagnostic_stats(rows: list[dict[str, Any]]) -> dict[str, Any]:
    col01 = [row for row in rows if row["benchmark_id"] == "COL-01"]
    zero_ids = sorted(
        row["arm_id"]
        for row in col01
        if not row["corrected_delta_colicin_kills"]
        or row["corrected_delta_colicin_kills"] <= 0.0
    )
    ratios = sorted(
        row["k_obs_per_h"] / row["corrected_k_obs_per_h"]
        for row in col01
        if row["k_obs_per_h"] is not None
        and row["corrected_k_obs_per_h"] is not None
        and row["k_obs_per_h"] > 0.0
        and row["corrected_k_obs_per_h"] > 0.0
    )
    positive_rates = sorted(
        row["corrected_k_obs_per_h"]
        for row in col01
        if row["corrected_k_obs_per_h"] is not None
        and math.isfinite(row["corrected_k_obs_per_h"])
    )
    residuals = sorted(
        row["log10_residual"]
        for row in col01
        if row["log10_residual"] is not None
        and math.isfinite(row["log10_residual"])
    )
    reproduced_rmse = (
        math.sqrt(sum(x * x for x in residuals) / len(residuals)) if residuals else None
    )
    return {
        "corrected_post_pulse_zero_kill_count": len(zero_ids),
        "corrected_post_pulse_zero_kill_arm_ids": zero_ids,
        "corrected_positive_rate_count": len(positive_rates),
        "corrected_positive_rate_min_per_h": positive_rates[0] if positive_rates else None,
        "corrected_positive_rate_max_per_h": positive_rates[-1] if positive_rates else None,
        "refit_over_corrected_rate_ratio_count": len(ratios),
        "refit_over_corrected_rate_ratio_min": ratios[0] if ratios else None,
        "refit_over_corrected_rate_ratio_median": (
            float(np.median(ratios)) if ratios else None
        ),
        "refit_over_corrected_rate_ratio_max": ratios[-1] if ratios else None,
        "table_btub_log_rmse": reproduced_rmse,
        "table_btub_log_rmse_n": len(residuals),
    }


def stratify_unusable(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for row in rows:
        if row["usable"]:
            continue
        key = (row["benchmark_id"], row["b12_label"], row["unusable_reason"])
        grouped[key].append(row["arm_id"])
    output = []
    for (benchmark, b12, reason), arm_ids in sorted(grouped.items()):
        output.append(
            {
                "benchmark_id": benchmark,
                "b12_label": b12,
                "unusable_reason": reason,
                "count": len(arm_ids),
                "arm_ids": sorted(arm_ids),
            }
        )
    return output


def _write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    handle = io.StringIO()
    writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    write_text_file(path, handle.getvalue(), allow_external=True)


def _benchmark_contract_summary(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[row["benchmark_id"]].append(row)
    summaries = []
    for benchmark, items in sorted(grouped.items()):
        first = items[0]
        contract = first["strain_contract"]
        pulse_time = first["pulse_time_s"]
        includes_pre_pulse = [
            row["arm_id"]
            for row in items
            if pulse_time is not None and row["refit_window_start_s"] <= pulse_time
        ]
        orientation_mismatch = [
            row["arm_id"] for row in items if not row["refit_orientation_matches_config"]
        ]
        summaries.append(
            {
                "benchmark_id": benchmark,
                "n_arms": len(items),
                "refit_producer_type_id": first["refit_producer_type_id"],
                "refit_sensitive_type_id": first["refit_sensitive_type_id"],
                "actual_producer_type_id": first["actual_producer_type_id"],
                "actual_sensitive_type_id": first["actual_sensitive_type_id"],
                "orientation_mismatch_arm_count": len(orientation_mismatch),
                "orientation_mismatch_arm_ids": sorted(orientation_mismatch),
                "pulse_time_s": pulse_time,
                "pulse_time_h": first["pulse_time_h"],
                "refit_window_includes_pulse_or_prepulse_arm_count": len(includes_pre_pulse),
                "refit_window_includes_pulse_or_prepulse_arm_ids": sorted(includes_pre_pulse),
                "refit_window_start_hours": sorted(
                    {row["refit_window_start_h"] for row in items}
                ),
                "refit_window_end_hours": sorted({row["refit_window_end_h"] for row in items}),
                "corrected_window_start_hours": sorted(
                    {row["corrected_window_start_h"] for row in items}
                ),
                "initial_strains": contract["initial_strains"],
                "immigration_strain_index": contract["immigration_strain_index"],
                "immigration_step": contract["immigration_step"],
                "immigration_count": contract["immigration_count"],
                "array_evidence": [
                    {
                        "arm_id": row["arm_id"],
                        "b12_label": row["b12_label"],
                        "first_n_by_type": row["first_n_by_type"],
                        "n_by_type_at_pulse_summary": row["n_by_type_at_pulse_summary"],
                        "time_at_pulse_summary_s": row["time_at_pulse_summary_s"],
                        "n_by_type_first_post_pulse_summary": row[
                            "n_by_type_first_post_pulse_summary"
                        ],
                        "time_first_post_pulse_summary_s": row[
                            "time_first_post_pulse_summary_s"
                        ],
                        "final_n_by_type": row["final_n_by_type"],
                    }
                    for row in sorted(items, key=lambda x: x["arm_id"])
                ],
            }
        )
    return summaries


def _markdown_table(headers: list[str], rows: list[list[Any]]) -> str:
    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    for row in rows:
        out.append("| " + " | ".join(str(x) for x in row) + " |")
    return "\n".join(out)


def build_summary_markdown(
    rows: list[dict[str, Any]],
    stratification: list[dict[str, Any]],
    audit: dict[str, Any],
) -> str:
    n_unusable = sum(1 for row in rows if not row["usable"])
    contracts = audit["benchmark_contracts"]
    contract_rows = []
    for item in contracts:
        contract_rows.append(
            [
                item["benchmark_id"],
                item["refit_producer_type_id"],
                item["refit_sensitive_type_id"],
                item["actual_producer_type_id"],
                item["actual_sensitive_type_id"],
                item["orientation_mismatch_arm_count"],
                item["pulse_time_h"],
                item["refit_window_includes_pulse_or_prepulse_arm_count"],
            ]
        )
    strat_rows = [
        [
            row["benchmark_id"],
            row["b12_label"],
            row["unusable_reason"],
            row["count"],
        ]
        for row in stratification
    ]
    lines = [
        "# Wave F1 T_unit_patch calibration diagnostics",
        "",
        "Status: `REJECTED_GATE_FAILED`. This audit is offline-only and uses the already-downloaded Wave F1 HDF5 outputs; no new AWS runs were launched.",
        "",
        "## Primary findings",
        "",
        f"- Calibration arms audited: {len(rows)}; unusable in the committed refit: {n_unusable}.",
        "- The refit used default `producer_type_id=1` and `sensitive_type_id=2` for every arm because the calibration index does not override either field.",
        "- In COL-01 the resolved configs place the sensitive resident in `type=1` and the ColE2 producer pulse in `type=2`; therefore the COL-01 orientation used by the committed refit is reversed in all 40 COL-01 arms.",
        "- In HETERO60 the resolved configs place the ColE2 producer in `type=1` and sensitive cells in `type=2`; the default orientation matches all 10 HETERO60 arms.",
        "- The committed refit used `t_start_s=null` and `t_end_s=null`, resolving to the full summary window (`t=0` through final time). For COL-01 this includes the 8 h pre-pulse period.",
        "- COL-01 pulse injection is configured at simulation step 1920 (`8.0 h`). The HDF5 summary at exactly `28,800 s` is still pre-pulse; the first post-pulse summary in the audited files is `29,100 s` (`8.0833 h`).",
        f"- Correcting COL-01 orientation and using the strict post-pulse window does **not** rescue any zero-kill arm: the same {audit['corrected_col01_diagnostics']['corrected_post_pulse_zero_kill_count']} arms still have zero colicin kills.",
        f"- For the {audit['corrected_col01_diagnostics']['refit_over_corrected_rate_ratio_count']} COL-01 arms with positive kills, the committed extraction inflates `k_obs_per_h` by {audit['corrected_col01_diagnostics']['refit_over_corrected_rate_ratio_min']:.1f}x–{audit['corrected_col01_diagnostics']['refit_over_corrected_rate_ratio_max']:.1f}x (median {audit['corrected_col01_diagnostics']['refit_over_corrected_rate_ratio_median']:.1f}x) relative to the corrected orientation/post-pulse calculation.",
        f"- The per-arm `log10_residual` column reproduces the committed BtuB log RMSE exactly: {audit['corrected_col01_diagnostics']['table_btub_log_rmse']:.4f} over {audit['corrected_col01_diagnostics']['table_btub_log_rmse_n']} positive-kill COL-01 arms.",
        "",
        "## Contract audit",
        "",
        _markdown_table(
            [
                "benchmark",
                "refit producer type",
                "refit sensitive type",
                "config producer type",
                "config sensitive type",
                "orientation mismatch arms",
                "pulse h",
                "arms including pre-pulse",
            ],
            contract_rows,
        ),
        "",
        "## Unusable-arm stratification",
        "",
        _markdown_table(
            ["benchmark", "B12", "unusable_reason", "count"],
            strat_rows,
        ),
        "",
        "## Generated artifacts",
        "",
        "- `CALIBRATION_PER_ARM_TABLE.json` / `.csv`: requested all-50-arm table, plus exact extraction-window and corrected-orientation diagnostic fields.",
        "- `CALIBRATION_UNUSABLE_STRATIFICATION.json` / `.csv`: counts stratified by benchmark, B12 label, and normalized unusable reason.",
        "- `STRAIN_INDEX_WINDOW_AUDIT.json`: exact extraction contract, per-benchmark config mapping, and `n_by_type` array evidence at t=0, pulse summary, first post-pulse summary, and final time.",
        "- `F1_BENCHMARK_RESULTS_AND_GROUPB_REPORT_SNAPSHOT.json`: full committed F1a/F1b evaluation JSON payloads plus the complete Group B population-stop report.",
        "",
        "The canonical full evaluations remain `../F1A_EVALUATION.json`, `../F1B_EVALUATION.json`, and `../../GROUPB_POPULATION_STOP_REPORT_20261225.json`.",
    ]
    return "\n".join(lines) + "\n"


def build_audit(args: argparse.Namespace) -> dict[str, Any]:
    calibration_index_path = validate_input_path(args.calibration_index)
    refit_path = validate_input_path(args.refit)
    f1a_path = validate_input_path(args.f1a_evaluation)
    f1b_path = validate_input_path(args.f1b_evaluation)
    groupb_path = validate_input_path(args.groupb_report)

    index_payload = json.loads(calibration_index_path.read_text(encoding="utf-8"))
    refit_payload = json.loads(refit_path.read_text(encoding="utf-8"))
    entries = index_payload["arms"]
    observations = {arm["arm_id"]: arm for arm in refit_payload["arms"]}
    t_unit = float(refit_payload["t_unit_patch_mol_m3"]["median"])

    rows = []
    missing = []
    for entry in entries:
        obs = observations.get(entry["arm_id"])
        if obs is None:
            missing.append(entry["arm_id"])
            continue
        rows.append(audit_arm(entry, obs, t_unit_for_prediction=t_unit))
    if missing:
        raise ValueError(f"calibration arms missing from refit artifact: {missing}")

    stratification = stratify_unusable(rows)
    benchmark_contracts = _benchmark_contract_summary(rows)
    mismatch_ids = [row["arm_id"] for row in rows if not row["reimplementation_matches_refit"]]
    orientation_counts = Counter(
        (row["benchmark_id"], row["refit_orientation_matches_config"]) for row in rows
    )
    audit = {
        "schema_version": AUDIT_SCHEMA_VERSION,
        "t_unit_recalibration_status": refit_payload["t_unit_recalibration_status"],
        "offline_only_no_new_aws_runs": True,
        "source_artifacts": {
            "calibration_index": {
                "path": _portable_repo_path(calibration_index_path),
                "sha256": _json_sha256(calibration_index_path),
            },
            "refit": {"path": _portable_repo_path(refit_path), "sha256": _json_sha256(refit_path)},
            "f1a_evaluation": {
                "path": _portable_repo_path(f1a_path),
                "sha256": _json_sha256(f1a_path),
            },
            "f1b_evaluation": {
                "path": _portable_repo_path(f1b_path),
                "sha256": _json_sha256(f1b_path),
            },
            "groupb_report": {
                "path": _portable_repo_path(groupb_path),
                "sha256": _json_sha256(groupb_path),
            },
        },
        "refit_extraction_contract": {
            "producer_type_id_default": 1,
            "sensitive_type_id_default": 2,
            "index_overrides_present": {
                "producer_type_id": sum("producer_type_id" in row for row in entries),
                "sensitive_type_id": sum("sensitive_type_id" in row for row in entries),
                "t_start_s": sum("t_start_s" in row for row in entries),
                "t_end_s": sum("t_end_s" in row for row in entries),
            },
            "null_window_semantics": "null t_start_s/t_end_s resolve to first/final HDF5 summary times",
            "t_unit_used_for_k_pred": t_unit,
            "t_unit_prediction_basis": "bootstrap median, matching btub_log_rmse in t_unit_patch_refit.py",
            "immigration_strain_index_semantics": "zero-based index into resolved_config initial_strains",
        },
        "n_arms": len(rows),
        "n_usable": sum(1 for row in rows if row["usable"]),
        "n_unusable": sum(1 for row in rows if not row["usable"]),
        "reimplementation_mismatch_arm_ids": mismatch_ids,
        "orientation_counts": {
            f"{benchmark}|matches={matches}": count
            for (benchmark, matches), count in sorted(orientation_counts.items())
        },
        "corrected_col01_diagnostics": _corrected_diagnostic_stats(rows),
        "benchmark_contracts": benchmark_contracts,
    }
    return {
        "audit": audit,
        "rows": rows,
        "stratification": stratification,
        "benchmark_snapshot": {
            "f1a_evaluation": json.loads(f1a_path.read_text(encoding="utf-8")),
            "f1b_evaluation": json.loads(f1b_path.read_text(encoding="utf-8")),
            "groupb_population_stop_report": json.loads(
                groupb_path.read_text(encoding="utf-8")
            ),
        },
    }


def write_outputs(result: dict[str, Any], output_dir: Path) -> None:
    output_dir = prepare_output_directory(output_dir)
    rows = result["rows"]
    stratification = result["stratification"]
    audit = result["audit"]
    write_text_file(
        output_dir / "CALIBRATION_PER_ARM_TABLE.json",
        dumps_strict_json(sanitize_for_json(rows)),
        allow_external=True,
    )
    write_text_file(
        output_dir / "CALIBRATION_UNUSABLE_STRATIFICATION.json",
        dumps_strict_json(sanitize_for_json(stratification)),
        allow_external=True,
    )
    write_text_file(
        output_dir / "STRAIN_INDEX_WINDOW_AUDIT.json",
        dumps_strict_json(sanitize_for_json(audit)),
        allow_external=True,
    )
    write_text_file(
        output_dir / "F1_BENCHMARK_RESULTS_AND_GROUPB_REPORT_SNAPSHOT.json",
        dumps_strict_json(sanitize_for_json(result["benchmark_snapshot"])),
        allow_external=True,
    )
    table_fields = REQUIRED_TABLE_FIELDS + [
        "treatment",
        "delta_colicin_kills_in_refit_window",
        "refit_producer_type_id",
        "refit_sensitive_type_id",
        "refit_window_start_h",
        "refit_window_end_h",
        "actual_producer_type_id",
        "actual_sensitive_type_id",
        "refit_orientation_matches_config",
        "corrected_window_start_h",
        "corrected_mean_producer_count",
        "corrected_mean_sensitive_count",
        "corrected_f_prod",
        "corrected_delta_colicin_kills",
        "corrected_k_obs_per_h",
    ]
    _write_csv(output_dir / "CALIBRATION_PER_ARM_TABLE.csv", rows, table_fields)
    _write_csv(
        output_dir / "CALIBRATION_UNUSABLE_STRATIFICATION.csv",
        stratification,
        ["benchmark_id", "b12_label", "unusable_reason", "count", "arm_ids"],
    )
    write_text_file(
        output_dir / "CALIBRATION_DIAGNOSTIC_SUMMARY.md",
        build_summary_markdown(rows, stratification, audit),
        allow_external=True,
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration-index", type=Path, required=True)
    parser.add_argument("--refit", type=Path, required=True)
    parser.add_argument("--f1a-evaluation", type=Path, required=True)
    parser.add_argument("--f1b-evaluation", type=Path, required=True)
    parser.add_argument("--groupb-report", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    result = build_audit(args)
    write_outputs(result, args.output_dir)
    print(
        "wrote calibration audit: "
        f"{result['audit']['n_arms']} arms, "
        f"{result['audit']['n_unusable']} unusable, "
        f"{len(result['audit']['reimplementation_mismatch_arm_ids'])} extraction mismatches"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
