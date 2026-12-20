#!/usr/bin/env python3
"""Build the interrupted Prophage Core v2 partial 188-arm readout.

The readout is intentionally partial: it analyzes only the 188 vivo_core HDF5
outputs that completed before the campaign was cancelled.  It never uses the
incomplete arms as zeroes or negatives.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parent
if str(ROOT.parent) not in sys.path:
    sys.path.insert(0, str(ROOT.parent))
from campaign_numerics import validate_hdf5_species_conservation

DEFAULT_PACKAGE = ROOT / "core_factorial_v2_package"
DEFAULT_RECORD = ROOT / "PROPHAGE_CORE_V2_AWS_RECORD.json"
DEFAULT_CACHE = Path("/home/ubuntu/tmp/core_v2_partial188_cache")
SUMMARY_JSON = ROOT / "PROPHAGE_CORE_V2_PARTIAL_188_SUMMARY.json"
PER_ARM_CSV = ROOT / "PROPHAGE_CORE_V2_PARTIAL_188_PER_ARM.csv"
READOUT_MD = ROOT / "PROPHAGE_CORE_V2_PARTIAL_188_READOUT.md"
EXTRACTION_VERSION = 10
SEED_BASE = 20261211
EXPECTED_BUCKET_OWNER = "994254241749"
MAX_BATCH_ARRAY_SIZE = 10_000


def confined_user_path(path: Path, label: str) -> Path:
    """Resolve CLI paths inside the experiment tree or the user's tmp tree."""
    resolved = Path(os.path.realpath(os.path.expanduser(str(path))))
    allowed_roots = [
        Path(os.path.realpath(ROOT)),
        Path(os.path.realpath(Path.home() / "tmp")),
    ]
    if any(resolved == root or root in resolved.parents for root in allowed_roots):
        return resolved
    raise ValueError(f"{label} must resolve under {ROOT} or {Path.home() / 'tmp'}: {path}")


CORE_METRICS = [
    "prophage_inductions",
    "virions_released",
    "virion_standing_final_count_equiv",
    "producer_final_count",
    "target_final_count",
    "commensal_final_count",
    "commensal_inducible_lysogen_final_count",
    "final_log10_producer_target_ratio_pc0p5",
    "final_log10_commensal_target_ratio_pc0p5",
    "tail24h_median_log10_producer_target_ratio_pc0p5",
    "tail24h_median_log10_commensal_target_ratio_pc0p5",
]
POWER_METRICS = [
    "prophage_inductions",
    "virions_released",
    "virion_standing_final_count_equiv",
    "target_final_count",
    "prophage_hazard_inducible_per_day",
    "sos_realized_hazard_per_day",
]


def utc_now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, bytes):
        return value.decode(errors="replace")
    return value


def write_json(path: Path, data: dict[str, Any]) -> None:
    path.write_text(json.dumps(json_safe(data), indent=1, sort_keys=True) + "\n")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_s3_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://"):
        raise ValueError(f"not an S3 URI: {uri}")
    rest = uri[5:]
    bucket, _, key = rest.partition("/")
    return bucket, key


def scalar(group: h5py.Group, key: str, default: Any = None) -> Any:
    if key not in group:
        return default
    value = group[key][()]
    if isinstance(value, np.ndarray):
        if value.size != 1:
            return value
        value = value.reshape(-1)[0]
    if isinstance(value, bytes):
        return value.decode(errors="replace")
    if hasattr(value, "item"):
        return value.item()
    return value


def decode_species_names(raw: Any) -> list[str]:
    names = []
    for item in raw:
        if isinstance(item, bytes):
            names.append(item.decode(errors="replace").rstrip("\x00"))
            continue
        arr = np.asarray(item).astype(np.uint8).ravel()
        names.append(bytes(int(x) for x in arr if int(x) != 0).decode(errors="replace"))
    return names


def summary_sort_key(name: str) -> int:
    return int(name.rsplit("_", 1)[1])


def finite(values: list[Any]) -> list[float]:
    out = []
    for value in values:
        try:
            number = float(value)
        except (TypeError, ValueError):
            continue
        if math.isfinite(number):
            out.append(number)
    return out


def distribution(values: list[Any]) -> dict[str, Any]:
    vals = finite(values)
    if not vals:
        return {"n": 0}
    arr = np.asarray(vals, dtype=float)
    q1, med, q3 = np.percentile(arr, [25.0, 50.0, 75.0])
    return {
        "n": len(vals),
        "min": float(np.min(arr)),
        "q1": float(q1),
        "median": float(med),
        "q3": float(q3),
        "iqr": float(q3 - q1),
        "max": float(np.max(arr)),
        "mean": float(np.mean(arr)),
        "sd": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
    }


def safe_log10_ratio(numerator: float, denominator: float, minimum: float = 20.0) -> float | None:
    if numerator >= minimum and denominator >= minimum and numerator > 0 and denominator > 0:
        return math.log10(numerator / denominator)
    return None


def tail_median_log_ratio(series: list[dict[str, Any]], numerator_key: str, denominator_key: str, tail: int = 24) -> float | None:
    points = [
        safe_log10_ratio(float(row.get(numerator_key, 0.0)), float(row.get(denominator_key, 0.0)))
        for row in series[-tail:]
    ]
    vals = [x for x in points if x is not None]
    if not vals:
        return None
    return float(np.median(vals))


def tail_median_log_ratio_pc(series: list[dict[str, Any]], numerator_key: str, denominator_key: str, tail: int = 24, pseudocount: float = 0.5) -> float | None:
    points = [
        math.log10((float(row.get(numerator_key, 0.0)) + pseudocount) / (float(row.get(denominator_key, 0.0)) + pseudocount))
        for row in series[-tail:]
    ]
    vals = [x for x in points if math.isfinite(x)]
    if not vals:
        return None
    return float(np.median(vals))


def prophage_agent_counts(group: Any) -> dict[str, Any]:
    labels = {1: "producer", 2: "target", 3: "commensal"}
    out: dict[str, Any] = {}
    if not all(key in group for key in ["type", "has_prophage_immunity", "has_inducible_prophage", "prophage_induced"]):
        return out
    types = np.asarray(group["type"][()], dtype=int)
    immunity = np.asarray(group["has_prophage_immunity"][()], dtype=int)
    inducible = np.asarray(group["has_inducible_prophage"][()], dtype=int)
    induced = np.asarray(group["prophage_induced"][()], dtype=int)
    for type_index, label in labels.items():
        mask = types == type_index
        out[f"{label}_prophage_carrier_count"] = int(np.sum(immunity[mask] != 0))
        out[f"{label}_inducible_lysogen_count"] = int(np.sum(inducible[mask] != 0))
        out[f"{label}_prophage_induced_count"] = int(np.sum(induced[mask] != 0))
    return out


def extract_hdf5(path: Path) -> dict[str, Any]:
    try:
        validate_hdf5_species_conservation(path)
        conservation_passed = True
        conservation_error = None
    except ValueError as exc:
        conservation_passed = False
        conservation_error = str(exc)
    series: list[dict[str, Any]] = []
    with h5py.File(path, "r") as handle:
        summary_names = sorted(handle["summary"].keys(), key=summary_sort_key)
        species_names: list[str] = []
        for name in summary_names:
            group = handle["summary"][name]
            events = group["events"]
            flux = group["nutrient_flux"]
            if not species_names and "species_names" in flux:
                species_names = decode_species_names(flux["species_names"][()])
            reaction_interval = np.asarray(flux["reaction_clip_interval"][()], dtype=float)
            reaction_cumulative = np.asarray(flux["reaction_clip_cumulative"][()], dtype=float)
            n_by_type = np.asarray(group["n_by_type"][()], dtype=float)
            row = {
                "step": float(scalar(group, "step", math.nan)),
                "time_s": float(scalar(group, "time", math.nan)),
                "n_total": float(scalar(group, "n_total", math.nan)),
                "n_type1": float(n_by_type[1]) if len(n_by_type) > 1 else math.nan,
                "n_type2": float(n_by_type[2]) if len(n_by_type) > 2 else math.nan,
                "n_type3": float(n_by_type[3]) if len(n_by_type) > 3 else math.nan,
                "mean_oxygen": float(scalar(group["chem"], "mean_oxygen", math.nan)),
                "reaction_clip_interval": reaction_interval.tolist(),
                "reaction_clip_cumulative": reaction_cumulative.tolist(),
            }
            for key in [
                "cumulative_prophage_inductions",
                "cumulative_prophage_lytic_kills",
                "cumulative_prophage_lysogen_conversions",
                "cumulative_prophage_bacterium_seconds",
                "cumulative_prophage_inducible_bacterium_seconds",
                "cumulative_prophage_induction_rate_per_bacterium_day",
                "cumulative_prophage_induction_rate_per_inducible_bacterium_day",
                "cumulative_virions_released",
                "cumulative_virions_adsorbed",
                "cumulative_virions_decayed",
                "cumulative_sos_inductions",
                "cumulative_sos_basal_rate",
                "cumulative_sos_post_division_rate",
                "cumulative_sos_nuclease_cross_induction_rate",
                "cumulative_sos_ros_rate",
                "cumulative_sos_rate_total",
                "cumulative_sos_eligible_bacterium_seconds",
                "cumulative_sos_basal_expected_events",
                "cumulative_sos_post_division_expected_events",
                "cumulative_sos_nuclease_cross_expected_events",
                "cumulative_sos_ros_expected_events",
                "cumulative_sos_expected_events_total",
                "cumulative_prophage_spontaneous_expected_events",
                "cumulative_prophage_nuclease_expected_events",
                "cumulative_prophage_ros_expected_events",
                "cumulative_prophage_exogenous_expected_events",
                "cumulative_prophage_expected_events_total",
                "cumulative_mortality_colicin",
                "cumulative_mortality_lysis",
                "cumulative_mortality_cdi",
                "cumulative_divisions",
                "cumulative_immigrations",
                "cumulative_outflow_boundary",
                "cumulative_outflow_dilution",
                "cumulative_outflow_washout",
            ]:
                row[key] = scalar(events, key, 0.0)
            series.append(row)

        if not series:
            raise ValueError(f"no summary rows in {path}")
        species_index = {name: i for i, name in enumerate(species_names)}
        carbon_i = species_index.get("carbon", 0)
        oxygen_i = species_index.get("oxygen", 11)
        virion_i = species_index.get("virion", 12)
        first = series[0]
        final = series[-1]
        provenance = handle["run_provenance"]
        prov = {
            key: scalar(provenance, key)
            for key in [
                "git_sha",
                "job_id",
                "termination_cause",
                "termination_detail",
                "termination_step",
                "termination_time",
                "termination_wall_seconds",
                "halt_density_cells_per_mL",
                "halt_reason_code",
                "completed_total_time",
            ]
        }
        resolved_config = json.loads(str(scalar(provenance, "resolved_config", "{}")))
        agent_group_names = sorted(handle["agents"].keys(), key=summary_sort_key) if "agents" in handle else []
        agent_initial = prophage_agent_counts(handle["agents"][agent_group_names[0]]) if agent_group_names else {}
        agent_final = prophage_agent_counts(handle["agents"][agent_group_names[-1]]) if agent_group_names else {}
        agent_initial_step = float(summary_sort_key(agent_group_names[0])) if agent_group_names else math.nan
        agent_final_step = float(summary_sort_key(agent_group_names[-1])) if agent_group_names else math.nan
        final_flux = handle["summary"][summary_names[-1]]["nutrient_flux"]
        flux_channel_keys = [
            "agent_uptake_cumulative",
            "boundary_cumulative",
            "gradient_source_cumulative",
            "vbf_source_cumulative",
            "vbf_sink_cumulative",
            "maintenance_cumulative",
        ]
        species_flux_cumulative_final = {}
        for i, species in enumerate(species_names):
            species_flux_cumulative_final[species] = {}
            for key in flux_channel_keys:
                if key not in final_flux:
                    continue
                values = np.asarray(final_flux[key][()], dtype=float).ravel()
                if len(values) > i:
                    species_flux_cumulative_final[species][key] = float(values[i])

    def clip_values(key: str, species_i: int) -> list[float]:
        return [float(row[key][species_i]) for row in series if len(row[key]) > species_i]

    def clip_metrics(species_i: int) -> dict[str, Any]:
        interval = clip_values("reaction_clip_interval", species_i)
        cumulative = clip_values("reaction_clip_cumulative", species_i)
        positive = [(row["time_s"], value) for row, value in zip(series, interval, strict=True) if value > 0.0]
        return {
            "interval_positive_count": len(positive),
            "max_interval_amount": max(interval, default=0.0),
            "cumulative_final_amount": cumulative[-1] if cumulative else 0.0,
            "first_positive_time_s": positive[0][0] if positive else None,
            "last_positive_time_s": positive[-1][0] if positive else None,
        }

    carbon_clip = clip_metrics(carbon_i)
    oxygen_clip = clip_metrics(oxygen_i)
    virion_clip = clip_metrics(virion_i)
    final_cumulative = {key: float(final.get(key, 0.0) or 0.0) for key in final if key.startswith("cumulative_")}
    bacterium_seconds = float(final.get("cumulative_prophage_bacterium_seconds", 0.0) or 0.0)
    inducible_seconds = float(final.get("cumulative_prophage_inducible_bacterium_seconds", 0.0) or 0.0)
    inductions = float(final.get("cumulative_prophage_inductions", 0.0) or 0.0)
    sos_inductions = float(final.get("cumulative_sos_inductions", 0.0) or 0.0)
    divisions = float(final.get("cumulative_divisions", 0.0) or 0.0)
    removals = sum(float(final.get(key, 0.0) or 0.0) for key in [
        "cumulative_mortality_colicin",
        "cumulative_mortality_lysis",
        "cumulative_mortality_cdi",
        "cumulative_prophage_lytic_kills",
        "cumulative_outflow_boundary",
        "cumulative_outflow_dilution",
        "cumulative_outflow_washout",
    ])
    initial_count = 180.0
    ledger_expected = initial_count + divisions + float(final.get("cumulative_immigrations", 0.0) or 0.0) - removals
    ledger_residual = ledger_expected - float(final.get("n_total", math.nan))
    final_log_pt = safe_log10_ratio(float(final["n_type1"]), float(final["n_type2"]))
    final_log_ct = safe_log10_ratio(float(final["n_type3"]), float(final["n_type2"]))
    exposure_denominator = max(bacterium_seconds, 1e-300)
    inducible_denominator = max(inducible_seconds, 1e-300)
    bio_dt = float(resolved_config.get("bio_dt", 60.0) or 60.0)
    configured_sos_basal_rate = float(resolved_config.get("sos_basal_rate", 1.0e-6) or 0.0)
    cumulative_sos_basal_rate = float(final.get("cumulative_sos_basal_rate", 0.0) or 0.0)
    explicit_sos_exposure = float(final.get("cumulative_sos_eligible_bacterium_seconds", 0.0) or 0.0)
    has_expected_event_telemetry = explicit_sos_exposure > 0.0
    if has_expected_event_telemetry:
        sos_exposure_seconds = explicit_sos_exposure
        sos_basal_expected = float(final.get("cumulative_sos_basal_expected_events", 0.0) or 0.0)
        sos_post_div_expected = float(final.get("cumulative_sos_post_division_expected_events", 0.0) or 0.0)
        sos_nuclease_expected = float(final.get("cumulative_sos_nuclease_cross_expected_events", 0.0) or 0.0)
        sos_ros_expected = float(final.get("cumulative_sos_ros_expected_events", 0.0) or 0.0)
    else:
        sos_exposure_seconds = (
            cumulative_sos_basal_rate * bio_dt / configured_sos_basal_rate
            if configured_sos_basal_rate > 0.0 else 0.0
        )
        sos_basal_expected = cumulative_sos_basal_rate * bio_dt
        sos_post_div_expected = float(final.get("cumulative_sos_post_division_rate", 0.0) or 0.0) * bio_dt
        sos_nuclease_expected = float(final.get("cumulative_sos_nuclease_cross_induction_rate", 0.0) or 0.0) * bio_dt
        sos_ros_expected = float(final.get("cumulative_sos_ros_rate", 0.0) or 0.0) * bio_dt
    sos_exposure_denominator = max(sos_exposure_seconds, 1e-300)
    has_prophage_expected_telemetry = any(
        final.get(key) is not None
        for key in (
            "cumulative_prophage_spontaneous_expected_events",
            "cumulative_prophage_nuclease_expected_events",
            "cumulative_prophage_ros_expected_events",
            "cumulative_prophage_exogenous_expected_events",
        )
    )
    prophage_spont_expected = float(final.get("cumulative_prophage_spontaneous_expected_events", 0.0) or 0.0)
    prophage_nuc_expected = float(final.get("cumulative_prophage_nuclease_expected_events", 0.0) or 0.0)
    prophage_ros_expected = float(final.get("cumulative_prophage_ros_expected_events", 0.0) or 0.0)
    prophage_exo_expected = float(final.get("cumulative_prophage_exogenous_expected_events", 0.0) or 0.0)
    if has_prophage_expected_telemetry:
        prophage_total_expected = (
            prophage_spont_expected + prophage_nuc_expected
            + prophage_ros_expected + prophage_exo_expected
        )
        prophage_spont_mean_hazard = prophage_spont_expected / inducible_denominator if inducible_seconds > 0.0 else 0.0
        prophage_nuc_mean_hazard = prophage_nuc_expected / inducible_denominator if inducible_seconds > 0.0 else 0.0
        prophage_ros_mean_hazard = prophage_ros_expected / inducible_denominator if inducible_seconds > 0.0 else 0.0
        prophage_exo_mean_hazard = prophage_exo_expected / inducible_denominator if inducible_seconds > 0.0 else 0.0
        prophage_total_mean_hazard = prophage_total_expected / inducible_denominator if inducible_seconds > 0.0 else 0.0
    else:
        prophage_spont_mean_hazard = None
        prophage_nuc_mean_hazard = None
        prophage_ros_mean_hazard = None
        prophage_exo_mean_hazard = None
        prophage_total_mean_hazard = None
    row = {
        "summary_row_count": len(series),
        "first_summary_step": first["step"],
        "final_summary_step": final["step"],
        "final_summary_time_s": final["time_s"],
        "truncated_restart_output": not math.isclose(first["step"], 0.0, rel_tol=0.0, abs_tol=1e-9),
        "resolved_config_seed": resolved_config.get("seed"),
        "resolved_config_total_time": resolved_config.get("total_time"),
        "resolved_config_bio_dt": resolved_config.get("bio_dt"),
        "oxygen_epithelial_boundary": resolved_config.get("oxygen.epithelial_boundary"),
        "oxygen_epithelial_conc": resolved_config.get("oxygen.epithelial_conc"),
        "oxygen_epithelial_transfer_coeff": resolved_config.get("oxygen.epithelial_transfer_coeff"),
        **{f"provenance_{k}": v for k, v in prov.items()},
        **final_cumulative,
        "prophage_inductions": inductions,
        "prophage_lytic_kills": float(final.get("cumulative_prophage_lytic_kills", 0.0) or 0.0),
        "prophage_lysogen_conversions": float(final.get("cumulative_prophage_lysogen_conversions", 0.0) or 0.0),
        "virions_released": float(final.get("cumulative_virions_released", 0.0) or 0.0),
        "virions_adsorbed": float(final.get("cumulative_virions_adsorbed", 0.0) or 0.0),
        "virions_decayed": float(final.get("cumulative_virions_decayed", 0.0) or 0.0),
        "virion_standing_before_clip_count_equiv": float(final.get("cumulative_virions_released", 0.0) or 0.0)
            - float(final.get("cumulative_virions_adsorbed", 0.0) or 0.0)
            - float(final.get("cumulative_virions_decayed", 0.0) or 0.0),
        "virion_standing_final_count_equiv": float(final.get("cumulative_virions_released", 0.0) or 0.0)
            + virion_clip["cumulative_final_amount"]
            - float(final.get("cumulative_virions_adsorbed", 0.0) or 0.0)
            - float(final.get("cumulative_virions_decayed", 0.0) or 0.0),
        "sos_inductions": sos_inductions,
        "mortality_colicin": float(final.get("cumulative_mortality_colicin", 0.0) or 0.0),
        "mortality_lysis": float(final.get("cumulative_mortality_lysis", 0.0) or 0.0),
        "divisions": divisions,
        "producer_final_count": float(final["n_type1"]),
        "target_final_count": float(final["n_type2"]),
        "commensal_final_count": float(final["n_type3"]),
        "n_total_final": float(final["n_total"]),
        "producer_final_fraction_of_initial": float(final["n_type1"]) / 60.0,
        "target_final_fraction_of_initial": float(final["n_type2"]) / 60.0,
        "commensal_final_fraction_of_initial": float(final["n_type3"]) / 60.0,
        "agents_initial_step": agent_initial_step,
        "agents_final_step": agent_final_step,
        **{f"initial_{key}": value for key, value in agent_initial.items()},
        **{f"final_{key}": value for key, value in agent_final.items()},
        "commensal_inducible_lysogen_final_count": float(agent_final.get("commensal_inducible_lysogen_count", 0.0)),
        "commensal_inducible_lysogen_final_fraction_of_initial": (
            float(agent_final.get("commensal_inducible_lysogen_count", 0.0)) / float(agent_initial["commensal_inducible_lysogen_count"])
            if int(agent_initial.get("commensal_inducible_lysogen_count", 0)) > 0 else None
        ),
        "producer_inducible_lysogen_final_count": float(agent_final.get("producer_inducible_lysogen_count", 0.0)),
        "producer_inducible_lysogen_final_fraction_of_initial": (
            float(agent_final.get("producer_inducible_lysogen_count", 0.0)) / float(agent_initial["producer_inducible_lysogen_count"])
            if int(agent_initial.get("producer_inducible_lysogen_count", 0)) > 0 else None
        ),
        "final_log10_producer_target_ratio": final_log_pt,
        "final_log10_commensal_target_ratio": final_log_ct,
        "final_log10_producer_target_ratio_pc0p5": math.log10((float(final["n_type1"]) + 0.5) / (float(final["n_type2"]) + 0.5)),
        "final_log10_commensal_target_ratio_pc0p5": math.log10((float(final["n_type3"]) + 0.5) / (float(final["n_type2"]) + 0.5)),
        "tail24h_median_log10_producer_target_ratio": tail_median_log_ratio(series, "n_type1", "n_type2"),
        "tail24h_median_log10_commensal_target_ratio": tail_median_log_ratio(series, "n_type3", "n_type2"),
        "tail24h_median_log10_producer_target_ratio_pc0p5": tail_median_log_ratio_pc(series, "n_type1", "n_type2"),
        "tail24h_median_log10_commensal_target_ratio_pc0p5": tail_median_log_ratio_pc(series, "n_type3", "n_type2"),
        "oxygen_species_index": oxygen_i,
        "carbon_species_index": carbon_i,
        "virion_species_index": virion_i,
        "mean_oxygen_min": min(float(row["mean_oxygen"]) for row in series),
        "mean_oxygen_min_after_start": min(float(row["mean_oxygen"]) for row in series if float(row["time_s"]) > 0.0),
        "mean_oxygen_max": max(float(row["mean_oxygen"]) for row in series),
        "mean_oxygen_final": float(final["mean_oxygen"]),
        "carbon_clip_interval_positive_count": carbon_clip["interval_positive_count"],
        "carbon_clip_max_interval_mol": carbon_clip["max_interval_amount"],
        "carbon_clip_cumulative_final_mol": carbon_clip["cumulative_final_amount"],
        "oxygen_clip_interval_positive_count": oxygen_clip["interval_positive_count"],
        "oxygen_clip_max_interval_mol": oxygen_clip["max_interval_amount"],
        "oxygen_clip_cumulative_final_mol": oxygen_clip["cumulative_final_amount"],
        "oxygen_clip_first_positive_time_s": oxygen_clip["first_positive_time_s"],
        "oxygen_clip_last_positive_time_s": oxygen_clip["last_positive_time_s"],
        "species_conservation_passed": conservation_passed,
        "species_conservation_error": conservation_error,
        "species_flux_cumulative_final_amounts": species_flux_cumulative_final,
        "species_clip_cumulative_final_amounts": {
            species_names[i]: float(final["reaction_clip_cumulative"][i])
            for i in range(min(len(species_names), len(final["reaction_clip_cumulative"])))
        },
        "species_clip_max_interval_amounts": {
            species_names[i]: max(
                (float(row["reaction_clip_interval"][i]) for row in series if len(row["reaction_clip_interval"]) > i),
                default=0.0,
            )
            for i in range(len(species_names))
        },
        "virion_clip_interval_positive_count": virion_clip["interval_positive_count"],
        "virion_clip_max_interval_count_equiv": virion_clip["max_interval_amount"],
        "virion_clip_cumulative_final_count_equiv": virion_clip["cumulative_final_amount"],
        "population_ledger_residual_count": ledger_residual,
        "population_ledger_unaccounted_losses_count": max(0.0, ledger_residual),
        "population_ledger_unaccounted_gains_count": max(0.0, -ledger_residual),
        "prophage_exposure_bacterium_seconds": bacterium_seconds,
        "prophage_inducible_exposure_bacterium_seconds": inducible_seconds,
        "prophage_hazard_community_per_s": inductions / exposure_denominator,
        "prophage_hazard_community_per_day": inductions / exposure_denominator * 86400.0,
        "prophage_hazard_inducible_per_s": inductions / inducible_denominator,
        "prophage_hazard_inducible_per_day": inductions / inducible_denominator * 86400.0,
        "prophage_spontaneous_mean_hazard_per_s": prophage_spont_mean_hazard,
        "prophage_nuclease_mean_hazard_per_s": prophage_nuc_mean_hazard,
        "prophage_ros_mean_hazard_per_s": prophage_ros_mean_hazard,
        "prophage_exogenous_mean_hazard_per_s": prophage_exo_mean_hazard,
        "prophage_total_mean_hazard_per_s": prophage_total_mean_hazard,
        "sos_eligible_exposure_bacterium_seconds": sos_exposure_seconds,
        "sos_realized_hazard_per_s": sos_inductions / sos_exposure_denominator if sos_exposure_seconds > 0.0 else 0.0,
        "sos_realized_hazard_per_day": sos_inductions / sos_exposure_denominator * 86400.0 if sos_exposure_seconds > 0.0 else 0.0,
        "sos_basal_mean_hazard_per_s": sos_basal_expected / sos_exposure_denominator if sos_exposure_seconds > 0.0 else 0.0,
        "sos_post_division_mean_hazard_per_s": sos_post_div_expected / sos_exposure_denominator if sos_exposure_seconds > 0.0 else 0.0,
        "sos_nuclease_cross_mean_hazard_per_s": sos_nuclease_expected / sos_exposure_denominator if sos_exposure_seconds > 0.0 else 0.0,
        "sos_ros_mean_hazard_per_s": sos_ros_expected / sos_exposure_denominator if sos_exposure_seconds > 0.0 else 0.0,
        "series": series,
    }
    row["sos_total_mean_hazard_per_s"] = sum(float(row[key]) for key in [
        "sos_basal_mean_hazard_per_s",
        "sos_post_division_mean_hazard_per_s",
        "sos_nuclease_cross_mean_hazard_per_s",
        "sos_ros_mean_hazard_per_s",
    ])
    row["sos_total_mean_hazard_per_day"] = row["sos_total_mean_hazard_per_s"] * 86400.0
    return row


def validated_array_size(array_size: int) -> int:
    try:
        size = int(array_size)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"invalid Batch array size {array_size!r}") from exc
    bounded_size = min(MAX_BATCH_ARRAY_SIZE, max(0, size))
    if bounded_size != size:
        raise ValueError(f"Batch array size {array_size!r} outside 0..{MAX_BATCH_ARRAY_SIZE}")
    return size


def batch_runtime_rows(
    session: Any,
    array_job_id: str,
    array_size: int,
    cache_path: Path,
    refresh: bool,
    offline: bool = False,
) -> list[dict[str, Any]]:
    if cache_path.exists() and not refresh:
        return json.loads(cache_path.read_text())["rows"]
    if offline:
        raise ValueError(f"--skip-aws requires existing runtime cache {cache_path}")
    batch = session.client("batch")
    rows = []
    validated_size = validated_array_size(array_size)
    for start in range(0, validated_size, 100):
        ids = [f"{array_job_id}:{i}" for i in range(start, min(start + 100, validated_size))]
        response = batch.describe_jobs(jobs=ids)
        for job in response["jobs"]:
            runtime_ms = 0.0
            for attempt in job.get("attempts", []):
                started = attempt.get("startedAt")
                stopped = attempt.get("stoppedAt") or job.get("stoppedAt")
                if started and stopped and stopped >= started:
                    runtime_ms += float(stopped - started)
            created = job.get("createdAt") or 0
            first_started_values = [a.get("startedAt") for a in job.get("attempts", []) if a.get("startedAt")]
            first_started = min(first_started_values) if first_started_values else job.get("startedAt") or 0
            rows.append({
                "array_index": int(str(job["jobName"]).rsplit(":", 1)[-1]) if ":" in str(job.get("jobName", "")) else int(job.get("arrayProperties", {}).get("index", -1)),
                "batch_job_id": job.get("jobId"),
                "batch_status": job.get("status"),
                "batch_status_reason": job.get("statusReason", ""),
                "batch_attempt_count": len(job.get("attempts", [])),
                "gpu_wall_clock_s": runtime_ms / 1000.0,
                "gpu_wall_clock_hours": runtime_ms / 3_600_000.0,
                "queue_latency_s": max(0.0, (first_started - created) / 1000.0) if created and first_started else None,
            })
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps({"fetched_at": utc_now(), "rows": rows}, indent=1) + "\n")
    return rows


def inventory_outputs(session: Any, output_prefix: str, expected_bucket_owner: str) -> dict[int, dict[str, Any]]:
    bucket, prefix = parse_s3_uri(output_prefix)
    s3 = session.client("s3")
    paginator = s3.get_paginator("list_objects_v2")
    objects: dict[int, dict[str, Any]] = {}
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix.rstrip("/") + "/", ExpectedBucketOwner=expected_bucket_owner):
        for obj in page.get("Contents", []):
            parts = obj["Key"].split("/")
            if len(parts) < 3 or parts[-1] != "output.h5.gz":
                continue
            try:
                index = int(parts[-2])
            except ValueError:
                continue
            objects[index] = {
                "array_index": index,
                "s3_uri": f"s3://{bucket}/{obj['Key']}",
                "bucket": bucket,
                "key": obj["Key"],
                "bytes": int(obj.get("Size") or 0),
                "etag": str(obj.get("ETag") or "").strip('"'),
                "last_modified": obj.get("LastModified").isoformat() if obj.get("LastModified") else None,
                "expected_bucket_owner": expected_bucket_owner,
            }
    return objects


def download_and_extract_one(args: tuple[dict[str, Any], Path, Any, bool]) -> dict[str, Any]:
    obj, cache_dir, session_kwargs, refresh = args
    import boto3

    index = int(obj["array_index"])
    gz_path = cache_dir / "outputs" / str(index) / "output.h5.gz"
    extracted_path = cache_dir / "extracted" / f"{index}.json"
    gz_path.parent.mkdir(parents=True, exist_ok=True)
    extracted_path.parent.mkdir(parents=True, exist_ok=True)
    if not gz_path.exists() or refresh:
        session = boto3.Session(**session_kwargs)
        session.client("s3").download_file(
            obj["bucket"], obj["key"], str(gz_path),
            ExtraArgs={"ExpectedBucketOwner": obj["expected_bucket_owner"]},
        )
    compressed_sha256 = sha256_file(gz_path)
    if extracted_path.exists() and not refresh:
        cached = json.loads(extracted_path.read_text())
        if cached.get("extraction_version") == EXTRACTION_VERSION and cached.get("output_gz_sha256") == compressed_sha256:
            return cached
    with tempfile.NamedTemporaryFile(prefix=f"corev2-{index}-", suffix=".h5", delete=False) as uncompressed:
        uncompressed_path = Path(uncompressed.name)
    try:
        with gzip.open(gz_path, "rb") as source, uncompressed_path.open("wb") as target:
            shutil.copyfileobj(source, target, length=1024 * 1024)
        extracted = extract_hdf5(uncompressed_path)
    finally:
        uncompressed_path.unlink(missing_ok=True)
    extracted.update({
        "extraction_version": EXTRACTION_VERSION,
        "array_index": index,
        "output_s3_uri": obj["s3_uri"],
        "output_gz_bytes": obj["bytes"],
        "output_gz_sha256": compressed_sha256,
        "output_s3_etag": obj.get("etag"),
        "output_s3_last_modified": obj.get("last_modified"),
    })
    extracted_path.write_text(json.dumps(json_safe(extracted), indent=1) + "\n")
    return extracted


def flatten_row(row: dict[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in row.items() if key != "series"}


def median_iqr_text(values: list[float]) -> str:
    vals = finite(values)
    if not vals:
        return "NA"
    q1, med, q3 = np.percentile(vals, [25, 50, 75])
    return f"{med:.4g} [{q1:.4g}, {q3:.4g}]"


def paired_test(rows: list[dict[str, Any]], scope: dict[str, str], left: str, right: str, metric: str) -> dict[str, Any]:
    selected = [
        row for row in rows
        if all(row.get(key) == value for key, value in scope.items())
        and row.get("toxin_arm") in {left, right}
    ]
    by_key = {(row["toxin_arm"], int(row["seed"])): row for row in selected}
    seeds = sorted({seed for toxin, seed in by_key if toxin == left} & {seed for toxin, seed in by_key if toxin == right})
    pairs = []
    for seed in seeds:
        lv = by_key[(left, seed)].get(metric)
        rv = by_key[(right, seed)].get(metric)
        try:
            lf = float(lv)
            rf = float(rv)
        except (TypeError, ValueError):
            continue
        if math.isfinite(lf) and math.isfinite(rf):
            pairs.append({"seed": seed, "left": lf, "right": rf, "delta": lf - rf})
    diffs = [p["delta"] for p in pairs]
    nonzero = [x for x in diffs if x]
    pvalue = None
    try:
        if len(nonzero) >= 1:
            pvalue = float(wilcoxon(diffs, zero_method="wilcox", alternative="two-sided").pvalue)
    except ValueError:
        pvalue = None
    return {
        "metric": metric,
        "left_arm": left,
        "right_arm": right,
        "scope": scope,
        "n_pairs": len(pairs),
        "paired_seeds": [p["seed"] for p in pairs],
        "left_median_iqr": distribution([p["left"] for p in pairs]),
        "right_median_iqr": distribution([p["right"] for p in pairs]),
        "delta_left_minus_right": distribution(diffs),
        "nonzero_deltas": len(nonzero),
        "wilcoxon_signed_rank_p": pvalue,
        "median_delta": float(np.median(diffs)) if diffs else None,
    }


def interaction_test(rows: list[dict[str, Any]], metric: str) -> dict[str, Any]:
    base_scope = {"community_context": "human_commensal", "b12_label": "1pM"}
    selected = [
        row for row in rows
        if all(row.get(key) == value for key, value in base_scope.items())
        and row.get("producer_state") in {"susceptible", "inducible_lysogen"}
        and row.get("toxin_arm") in {"cole2", "cole2_kill_null"}
    ]
    by_key = {(row["producer_state"], row["toxin_arm"], int(row["seed"])): row for row in selected}
    seeds = sorted({int(row["seed"]) for row in selected})
    pairs = []
    for seed in seeds:
        try:
            active_s = float(by_key[("susceptible", "cole2", seed)][metric])
            null_s = float(by_key[("susceptible", "cole2_kill_null", seed)][metric])
            active_i = float(by_key[("inducible_lysogen", "cole2", seed)][metric])
            null_i = float(by_key[("inducible_lysogen", "cole2_kill_null", seed)][metric])
        except (KeyError, TypeError, ValueError):
            continue
        if all(math.isfinite(x) for x in [active_s, null_s, active_i, null_i]):
            pairs.append({
                "seed": seed,
                "susceptible_cole2_minus_kill_null": active_s - null_s,
                "inducible_cole2_minus_kill_null": active_i - null_i,
                "interaction_delta": (active_i - null_i) - (active_s - null_s),
            })
    diffs = [p["interaction_delta"] for p in pairs]
    pvalue = None
    try:
        if any(diffs):
            pvalue = float(wilcoxon(diffs, zero_method="wilcox", alternative="two-sided").pvalue)
    except ValueError:
        pass
    return {
        "metric": metric,
        "definition": "(inducible:cole2-cole2_kill_null) - (susceptible:cole2-cole2_kill_null), same seed",
        "n_quads": len(pairs),
        "susceptible_toxin_effect": distribution([p["susceptible_cole2_minus_kill_null"] for p in pairs]),
        "inducible_toxin_effect": distribution([p["inducible_cole2_minus_kill_null"] for p in pairs]),
        "interaction_delta": distribution(diffs),
        "wilcoxon_signed_rank_p": pvalue,
    }


def subsample_diagnostic(rows: list[dict[str, Any]], scope: dict[str, str], left: str, right: str, metric: str, draws: int = 200) -> dict[str, Any]:
    full = paired_test(rows, scope, left, right, metric)
    seed_pairs = set(full["paired_seeds"])
    if len(seed_pairs) < 10:
        return {"n10_draws": 0, "reason": "fewer than 10 complete pairs"}
    selected = [
        row for row in rows
        if all(row.get(key) == value for key, value in scope.items())
        and row.get("toxin_arm") in {left, right}
    ]
    by_key = {(row["toxin_arm"], int(row["seed"])): row for row in selected}
    delta_by_seed = {}
    for seed in seed_pairs:
        try:
            delta = float(by_key[(left, seed)][metric]) - float(by_key[(right, seed)][metric])
        except (KeyError, TypeError, ValueError):
            continue
        if math.isfinite(delta):
            delta_by_seed[seed] = delta
    seed_material = hashlib.sha256(f"{sorted(scope.items())}|{left}|{right}|{metric}".encode()).hexdigest()
    rng = random.Random(20261219 + int(seed_material[:8], 16))
    seeds = sorted(delta_by_seed)
    significant = 0
    sign_concordant = 0
    pvalues = []
    full_sign = math.copysign(1.0, full["median_delta"]) if full.get("median_delta") else 0.0
    for _ in range(draws):
        subset = rng.sample(seeds, 10)
        diffs = [delta_by_seed[seed] for seed in subset]
        try:
            p = float(wilcoxon(diffs, zero_method="wilcox", alternative="two-sided").pvalue)
        except ValueError:
            continue
        if math.isfinite(p):
            pvalues.append(p)
            if p < 0.05:
                significant += 1
            med = float(np.median(diffs))
            if full_sign and math.copysign(1.0, med) == full_sign:
                sign_concordant += 1
    return {
        "n10_draws": len(pvalues),
        "fraction_p_lt_0p05": significant / len(pvalues) if pvalues else None,
        "fraction_sign_concordant": sign_concordant / len(pvalues) if pvalues else None,
        "median_p": float(np.median(pvalues)) if pvalues else None,
    }


def fmt(value: Any, digits: int = 4) -> str:
    if value is None:
        return "NA"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(number):
        return "NA"
    if number == 0:
        return "0"
    if abs(number) < 1e-3 or abs(number) >= 1e5:
        return f"{number:.{digits - 1}e}"
    return f"{number:.{digits}g}"


def dist_text(dist: dict[str, Any]) -> str:
    if not dist or not dist.get("n"):
        return "NA"
    return f"{fmt(dist['median'])} [{fmt(dist['q1'])}, {fmt(dist['q3'])}]"


def build_coverage(manifest_arms: list[dict[str, Any]], completed_indices: set[int]) -> list[dict[str, Any]]:
    cells: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for arm in manifest_arms:
        key = (arm["community_context"], arm["b12_label"], arm["producer_state"], arm["toxin_arm"])
        arm = dict(arm)
        arm["seed_index"] = int(arm["seed"]) - SEED_BASE
        cells[key].append(arm)
    rows = []
    for key in sorted(cells):
        arms = sorted(cells[key], key=lambda x: x["array_index"])
        completed = [arm for arm in arms if arm["array_index"] in completed_indices]
        missing = [arm for arm in arms if arm["array_index"] not in completed_indices]
        rows.append({
            "community_context": key[0],
            "b12_label": key[1],
            "producer_state": key[2],
            "toxin_arm": key[3],
            "base_array_index": min(arm["array_index"] for arm in arms),
            "expected_seed_count": len(arms),
            "completed_seed_count": len(completed),
            "missing_seed_count": len(missing),
            "completed_seed_indexes": [arm["seed_index"] for arm in completed],
            "missing_seed_indexes": [arm["seed_index"] for arm in missing],
            "completed_seeds": [arm["seed"] for arm in completed],
            "missing_seeds": [arm["seed"] for arm in missing],
            "completed_array_indices": [arm["array_index"] for arm in completed],
            "missing_array_indices": [arm["array_index"] for arm in missing],
        })
    return rows


def collapse_ranges(values: list[int]) -> str:
    if not values:
        return "none"
    values = sorted(values)
    ranges = []
    start = prev = values[0]
    for value in values[1:]:
        if value == prev + 1:
            prev = value
            continue
        ranges.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = value
    ranges.append(str(start) if start == prev else f"{start}-{prev}")
    return ",".join(ranges)


def render_readout(summary: dict[str, Any]) -> str:
    def within_result(label: str, metric: str) -> dict[str, Any]:
        return next(
            result for result in summary["biological_contrasts"]["within_state_toxin_contrasts"]
            if result["label"] == label and result["metric"] == metric
        )

    def cross_result(label: str, metric: str) -> dict[str, Any]:
        return next(
            result for result in summary["biological_contrasts"]["cross_state_direct"]
            if result["label"] == label and result["metric"] == metric
        )

    sc1_target = within_result("susceptible: cole1 vs cole1_kill_null", "target_final_count")
    sc1_lysogen = within_result("susceptible: cole1 vs cole1_kill_null", "commensal_inducible_lysogen_final_count")
    ic1_target = within_result("inducible_lysogen: cole1 vs null", "target_final_count")
    ic1_lysogen = within_result("inducible_lysogen: cole1 vs null", "commensal_inducible_lysogen_final_count")
    sc2_target = within_result("susceptible: cole2 vs cole2_kill_null", "target_final_count")
    ic2_target = within_result("inducible_lysogen: cole2 vs cole2_kill_null", "target_final_count")
    sc2_ind = within_result("susceptible: cole2 vs cole2_kill_null", "prophage_inductions")
    ic2_ind = within_result("inducible_lysogen: cole2 vs cole2_kill_null", "prophage_inductions")
    c2_cross_release = cross_result("cole2: inducible_lysogen vs susceptible", "virions_released")
    c2_cross_burden = cross_result("cole2: inducible_lysogen vs susceptible", "virion_standing_final_count_equiv")
    lines = [
        "# Prophage Core v2 partial readout — 188 completed vivo_core arms",
        "",
        "**Status: partial interruption readout, not a completed-campaign result.** ",
        "This report uses exactly the 188 `vivo_core` outputs that completed at execution SHA `90175f35d88b1d6f98ffbaa6ac47c2804273cab6` before the campaign was cancelled. The other 4,012 campaign arms are absent, not treated as zero or failed biology.",
        "",
        "## Provenance and scope",
        "",
        f"- Run ID: `{summary['run_id']}`; shard: `vivo_core`; image digest: `{summary['image_digest']}`.",
        f"- Output root: `{summary['output_root']}`.",
        f"- Completed outputs analyzed: {summary['output_inventory']['completed_output_count']} / 1,200 vivo_core arms; all {summary['output_inventory']['completed_output_count']} HDF5 provenance git SHAs match the execution SHA: {summary['integrity_runtime']['provenance_git_sha_match_count']} / {summary['output_inventory']['completed_output_count']}; resolved-config seeds match manifest seeds: {summary['integrity_runtime']['resolved_config_seed_match_count']} / {summary['output_inventory']['completed_output_count']}.",
        "- Units: times in seconds unless stated; hazards are reported per bacterium-second and per bacterium-day; chemical reaction clips are mol added by the positivity clamp, while virion-field clips/burdens are count-equivalents rather than chemical mol.",
        "",
        "## Headline measured contrasts",
        "",
        f"- Active ColE1 is the dominant completed-cell phenotype. In susceptible human 1 pM, cole1 vs cole1_kill_null target counts are {dist_text(sc1_target['left_median_iqr'])} vs {dist_text(sc1_target['right_median_iqr'])} cells (paired Δ {dist_text(sc1_target['delta_left_minus_right'])}, p={fmt(sc1_target['wilcoxon_signed_rank_p'])}), and commensal active-lysogen counts are {dist_text(sc1_lysogen['left_median_iqr'])} vs {dist_text(sc1_lysogen['right_median_iqr'])}. In the 12-pair inducible_lysogen cole1-vs-null subset, target counts are {dist_text(ic1_target['left_median_iqr'])} vs {dist_text(ic1_target['right_median_iqr'])} and commensal active-lysogen counts {dist_text(ic1_lysogen['left_median_iqr'])} vs {dist_text(ic1_lysogen['right_median_iqr'])}. The inducible cole1_kill_null control has zero completed seeds, so that inducible cole1-vs-null comparison is not carriage-matched.",
        f"- Active ColE2 has a narrower but reproducible killing effect: target-count Δ vs kill-null is {dist_text(sc2_target['delta_left_minus_right'])} cells in susceptible arms (p={fmt(sc2_target['wilcoxon_signed_rank_p'])}) and {dist_text(ic2_target['delta_left_minus_right'])} in inducible_lysogen arms (p={fmt(ic2_target['wilcoxon_signed_rank_p'])}). The corresponding prophage-induction-event increments are small and not significant in this partial set: Δ {dist_text(sc2_ind['delta_left_minus_right'])} events (p={fmt(sc2_ind['wilcoxon_signed_rank_p'])}) and Δ {dist_text(ic2_ind['delta_left_minus_right'])} events (p={fmt(ic2_ind['wilcoxon_signed_rank_p'])}).",
        f"- Under active ColE2, inducible_lysogen arms have lower cumulative virion release than susceptible arms (paired Δ {dist_text(c2_cross_release['delta_left_minus_right'])}, p={fmt(c2_cross_release['wilcoxon_signed_rank_p'])}), but the final standing virion-burden difference is not significant (paired Δ {dist_text(c2_cross_burden['delta_left_minus_right'])}, p={fmt(c2_cross_burden['wilcoxon_signed_rank_p'])}).",
        "",
        "## (a) Exact cell coverage",
        "",
        f"There are {summary['cell_coverage_totals']['cells_total']} vivo_core factor cells. {summary['cell_coverage_totals']['cells_complete_20_of_20']} are complete at 20/20 seeds, {summary['cell_coverage_totals']['cells_partial']} are partially covered, and {summary['cell_coverage_totals']['cells_empty']} have no completed output. The 20/20 cells are exactly the human_commensal 1 pM susceptible null/cole2/cole2_kill_null/cole1/cole1_kill_null cells and the inducible_lysogen null/cole2/cole2_kill_null cells. Human 1 pM inducible_lysogen cole1 has 12/20 seeds; all other cells are sparse or empty.",
        "",
        "`seed index` is seed − 20261211. Because seeds are packed consecutively inside each cell, array index = base array index + seed index.",
        "",
        "| community | B12 | producer state | toxin | base index | completed/20 | completed seed indices | missing seed indices | completed array indices | missing array indices |",
        "|---|---|---|---:|---:|---:|---|---|---|---|",
    ]
    for row in summary["cell_coverage"]:
        lines.append(
            f"| {row['community_context']} | {row['b12_label']} | {row['producer_state']} | {row['toxin_arm']} | {row['base_array_index']} | {row['completed_seed_count']}/20 | {collapse_ranges(row['completed_seed_indexes'])} | {collapse_ranges(row['missing_seed_indexes'])} | {collapse_ranges(row['completed_array_indices'])} | {collapse_ranges(row['missing_array_indices'])} |"
        )
    ir = summary["integrity_runtime"]
    rt = ir["runtime_hours_completed_outputs"]
    positive_species_clips = []
    for species, audit in sorted(ir["species_reaction_clip_audit"].items()):
        if audit["positive_arm_count"]:
            boundary_ratio = audit.get("clip_over_abs_boundary_flux", {}).get("median")
            ratio_text = f", median clip-to-abs-boundary-flux ratio {fmt(boundary_ratio)}" if boundary_ratio is not None else ""
            unit = "count-equivalent" if species == "virion" else "mol"
            positive_species_clips.append(
                f"{species}: {audit['positive_arm_count']}/188, max cumulative {fmt(audit['cumulative_final_max'])} {unit}{ratio_text}"
            )
    positive_species_clip_text = "; ".join(positive_species_clips) if positive_species_clips else "none"
    lines += [
        "",
        "## (b) Integrity and runtime audit",
        "",
        "| check | result |",
        "|---|---|",
        f"| PR #531 restart-truncation outputs (first summary step nonzero) | {ir['truncated_restart_output_count']} / 188 |",
        f"| Batch-retried completed outputs | {ir['batch_retried_completed_count']} / 188 |",
        f"| Termination causes inside the 188 HDF5s | {json.dumps(ir['termination_cause_counts'], sort_keys=True)} |",
        f"| Final vivo_core Batch child statuses | {json.dumps(ir['runtime_rows_all_vivo_core_status_counts'], sort_keys=True)}; non-SUCCEEDED statuses reflect cancellation/image loss and are not biological failure evidence |",
        f"| Carbon reaction-clipping closure | {ir['carbon_clip_positive_arm_count']} arms with any cumulative carbon clip; max cumulative {fmt(ir['carbon_clip_cumulative_final_mol_max'])} mol |",
        f"| Virion reaction-clipping closure | {ir['virion_clip_positive_arm_count']} arms with any cumulative virion-field clip; max cumulative {fmt(ir['virion_clip_cumulative_final_max'])} count-equivalent, max relative to released virions {fmt(ir['virion_clip_relative_to_released_max'])} |",
        f"| Positive reaction-clipped species across the full nutrient ledger | {positive_species_clip_text} |",
        f"| Population event-ledger residual | median {fmt(ir['population_ledger_residual_count']['median'])} cells, IQR [{fmt(ir['population_ledger_residual_count']['q1'])}, {fmt(ir['population_ledger_residual_count']['q3'])}], max absolute {fmt(ir['population_ledger_abs_residual_max'])}; positive means losses/removals missing from the available event counters after including prophage lytic kills |",
        f"| Runtime per completed arm, summed Batch container-attempt wall clock (queue latency excluded) | median {fmt(rt['median'])} h, IQR [{fmt(rt['q1'])}, {fmt(rt['q3'])}] h, min {fmt(rt['min'])} h, max {fmt(rt['max'])} h |",
        f"| GPU-h in 188 completed outputs | {fmt(ir['gpu_hours_completed_outputs'])} |",
        f"| GPU-h in all vivo_core Batch attempts, including terminated partial starts | {fmt(ir['gpu_hours_all_vivo_batch_attempts'])} |",
        f"| GPU-h in all four campaign shards' Batch attempts | {fmt(ir['gpu_hours_all_campaign_batch_attempts'])} (non-vivo_core contribution {fmt(ir['gpu_hours_all_campaign_batch_attempts'] - ir['gpu_hours_all_vivo_batch_attempts'])}) |",
        "",
        "The carbon reaction-clip gate is carbon-specific and strict (`closure.reaction_clip_tolerance_fraction=0`). HDF5 does not retain per-step grid content, so chemical molar residuals cannot be independently reconstructed; the auditable closure evidence is the species clip ledgers, termination cause, and population event ledger. `virion_standing_final_count_equiv` is not a direct grid measurement: it is reconstructed from the Spec-14 virion event ledger as cumulative released + cumulative positive clip − cumulative adsorbed − cumulative decayed/washed-out, assuming zero initial free virions. Population-ledger residuals are computed as initial + divisions + immigrations − recorded mortality/prophage-lytic-kill/outflow − final count. Species clip/flux ratios use the cumulative boundary, gradient, VBF, uptake, and maintenance ledgers only as scale references; they are not full mass residuals because initial/final grid content is unavailable, and they are not meaningful for virions because virion release/removal is event-ledgered outside those nutrient channels. Siderophore secretion/chelation is likewise not itemized as a production/conversion channel in `nutrient_flux`, so the positive siderophore clip is exactly measured but its full biological mass-throughput denominator is not observable in these files.",
        "",
        "## (c) Oxygen-clipping audit at pre-PR-A1 `90175f35`",
        "",
    ]
    o2 = summary["oxygen_clipping"]
    lines += [
        f"All outputs use `oxygen.epithelial_boundary` values {o2['epithelial_boundary_values']} with epithelial concentrations {o2['epithelial_conc_values']} mol/m^3 and transfer coefficients {o2['epithelial_transfer_coeff_values']} m/s, consistent with the tissue Robin operating point. No field named `negative_o2_excursions` and no direct spatial minimum-O2 field is present in these HDF5 files; grid output was disabled. The direct clipping observable is the oxygen component of `nutrient_flux/reaction_clip_*` (species index {o2['oxygen_species_index']}), with `chem/mean_oxygen` available only as a domain mean.",
        "",
        "| oxygen clipping measure | result |",
        "|---|---|",
        f"| arms with any positive oxygen reaction clip | {o2['arms_with_positive_oxygen_clip']} / 188 |",
        f"| oxygen cumulative clip, all arms | median {fmt(o2['oxygen_clip_cumulative_final_mol']['median'])} mol, IQR [{fmt(o2['oxygen_clip_cumulative_final_mol']['q1'])}, {fmt(o2['oxygen_clip_cumulative_final_mol']['q3'])}], max {fmt(o2['oxygen_clip_cumulative_final_mol']['max'])} mol |",
        f"| oxygen maximum interval clip, all arms | median {fmt(o2['oxygen_clip_max_interval_mol']['median'])} mol, max {fmt(o2['oxygen_clip_max_interval_mol']['max'])} mol |",
        f"| positive interval rows per arm | median {fmt(o2['oxygen_clip_interval_positive_count']['median'])}, max {fmt(o2['oxygen_clip_interval_positive_count']['max'])} |",
        f"| minimum post-start domain-mean oxygen across arms | {fmt(o2['mean_oxygen_min_after_start_across_arms'])} mol/m^3 (t=0 initial condition excluded) |",
        "",
        (
            "**Measured answer:** `tissue_robin_healthy` did clip oxygen in at least a subset of vivo_core arms at `90175f35`, because positive oxygen reaction-clip mass is directly recorded. This measurement does not show where or how negative the unclamped field became; it bounds the event to positivity-clipped oxygen mass, not a spatial minimum."
            if o2["arms_with_positive_oxygen_clip"] else
            "**Measured answer:** no positive oxygen reaction-clip mass is recorded in any of the 188 completed vivo_core outputs at `90175f35`. Thus these files provide no evidence that `tissue_robin_healthy` clipped oxygen in the completed subset. Because spatial grid output is disabled, this is a ledger-based negative result; it does not reconstruct pre-clamp spatial minima or prove that every voxel remained nonnegative before clipping."
        ),
        "",
        "## (d) Paired biological contrasts",
        "",
        "Paired seeds are exact same-seed comparisons within `human_commensal`, 1 pM. Δ is left − right. Median [IQR] is shown for each arm and for the paired Δ. Wilcoxon p values are unadjusted and exploratory because coverage is incomplete by design of the interruption. Type 1 is the focal producer, type 2 the sensitive target reference, and type 3 the commensal background strain. `commensal_inducible_lysogen_final_count` is an exact live-agent census of type-3 cells with `has_inducible_prophage` at the final agent dump; it is more specific than the total type-3 population because only a stochastic subset of founders are active lysogens. In inducible_lysogen arms the type-1 producer is itself lysogenic/inducible. Final counts divided by the 60 founders are population-persistence ratios, not individual-cell survival probabilities. Ratio metrics suffixed `_pc0p5` use a 0.5-cell pseudocount, `log10((numerator+0.5)/(denominator+0.5))`, solely so complete extinction/extirpation remains finite and visible; strict unpseudocounted ratios remain in the per-arm table when both populations are at least 20.",
        "",
        "| contrast | metric | n pairs | left median [IQR] | right median [IQR] | paired Δ median [IQR] | Wilcoxon p |",
        "|---|---|---:|---|---|---|---|",
    ]
    for result in summary["biological_contrasts"]["within_state_toxin_contrasts"]:
        if result["metric"] not in CORE_METRICS:
            continue
        lines.append(
            f"| {result['label']} | {result['metric']} | {result['n_pairs']} | {dist_text(result['left_median_iqr'])} | {dist_text(result['right_median_iqr'])} | {dist_text(result['delta_left_minus_right'])} | {fmt(result['wilcoxon_signed_rank_p'])} |"
        )
    lines += [
        "",
        "### Cross-state comparison and interaction",
        "",
        "Direct rows compare inducible_lysogen − susceptible within the same toxin. The interaction row is `(inducible cole2−kill_null effect) − (susceptible cole2−kill_null effect)` for the same seed.",
        "",
        "| analysis | metric | n | effect median [IQR] | Wilcoxon p |",
        "|---|---|---:|---|---|",
    ]
    for result in summary["biological_contrasts"]["cross_state_direct"]:
        if result["metric"] not in CORE_METRICS:
            continue
        lines.append(
            f"| {result['label']} | {result['metric']} | {result['n_pairs']} | {dist_text(result['delta_left_minus_right'])} | {fmt(result['wilcoxon_signed_rank_p'])} |"
        )
    for result in summary["biological_contrasts"]["cross_state_interaction"]:
        if result["metric"] not in CORE_METRICS:
            continue
        lines.append(
            f"| interaction | {result['metric']} | {result['n_quads']} | {dist_text(result['interaction_delta'])} | {fmt(result['wilcoxon_signed_rank_p'])} |"
        )
    lines += [
        "",
        "## (e) Hazard rates, seed variability, and n=10 vs n=20 diagnostics",
        "",
    ]
    hz = summary["hazards_power"]
    lines += [
        "These are arm-level campaign-average effective hazards: events divided by the corresponding integrated exposure over the whole 10-day realization, not instantaneous or time-varying hazards. They are stratified by cell because null, DNase-active, kill-null, and extinction arms have different exposures and mechanisms.",
        "",
        "| producer state | toxin | n arms | prophage events median [IQR] | prophage hazard per inducible exposure | SOS events median [IQR] | SOS hazard per eligible producer exposure |",
        "|---|---|---:|---:|---|---:|---|",
    ]
    for row in hz["by_cell"]:
        ph_s = row["prophage_hazard_inducible_per_s"]
        ph_d = row["prophage_hazard_inducible_per_day"]
        sos_s = row["sos_realized_hazard_per_s"]
        sos_d = row["sos_realized_hazard_per_day"]
        lines.append(
            f"| {row['producer_state']} | {row['toxin_arm']} | {row['n_arms']} | {dist_text(row['prophage_inductions'])} | "
            f"{fmt(ph_s['median'])} /s; {fmt(ph_d['median'])} /day [{fmt(ph_d['q1'])}, {fmt(ph_d['q3'])}] | "
            f"{dist_text(row['sos_inductions'])} | {fmt(sos_s['median'])} /s; {fmt(sos_d['median'])} /day [{fmt(sos_d['q1'])}, {fmt(sos_d['q3'])}] |"
        )
    lines += [
        "",
        "SOS component hazards are mean nominal hazards reconstructed as cumulative rate sum × bio_dt / SOS-eligible-producer-bacterium-seconds because the HDF5 cumulative SOS rate channels are per-step sums of instantaneous per-agent rates, not pre-integrated hazards. Null plasmid arms have zero SOS-eligible exposure and therefore zero/undefined SOS hazard rather than a measured biological rate.",
        "",
        "### Within-cell seed-to-seed variability",
        "",
        "| cell | metric | n seeds | mean | median [IQR] | CV |",
        "|---|---|---:|---:|---|---:|",
    ]
    for row in summary["hazards_power"]["within_cell_seed_variability"]:
        if row["metric"] not in POWER_METRICS:
            continue
        lines.append(
            f"| {row['cell_label']} | {row['metric']} | {row['n']} | {fmt(row['mean'])} | {fmt(row['median'])} [{fmt(row['q1'])}, {fmt(row['q3'])}] | {fmt(row['cv'])} |"
        )
    stability_rows = summary["hazards_power"]["n10_subsample_stability"]
    complete_stability = [row for row in stability_rows if row.get("n20_pairs") == 20 and row.get("n10_fraction_p_lt_0p05") is not None]
    highly_stable = [
        row for row in complete_stability
        if (row.get("n10_fraction_p_lt_0p05") or 0.0) >= 0.8 and (row.get("n10_fraction_sign_concordant") or 0.0) >= 0.95
    ]
    lines += [
        "",
        "### Deterministic n=10 subsample stability",
        "",
        "This is a sensitivity diagnostic, not prospective power: 200 deterministic random 10-seed subsets of every contrast with at least 10 complete pairs. High stability for large measured effects does not prove adequacy for smaller future effects.",
        "",
        f"Measured summary: {len(highly_stable)} / {len(complete_stability)} complete 20-pair contrast-metric diagnostics were highly stable at n=10 (at least 80% of subsets p<0.05 and at least 95% sign-concordant). This supports n=10 for effects of the magnitudes observed here; it does not justify n=10 for smaller or absent effects.",
        "",
        "| contrast | metric | n20 median Δ | n20 p | fraction of n10 subsets p<0.05 | sign-concordant fraction |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for row in stability_rows:
        lines.append(
            f"| {row['label']} | {row['metric']} | {fmt(row['n20_median_delta'])} | {fmt(row['n20_p'])} | {fmt(row['n10_fraction_p_lt_0p05'])} | {fmt(row['n10_fraction_sign_concordant'])} |"
        )
    lines += [
        "",
        "## Interpretation boundaries",
        "",
        "- Coverage is highly nonrandom because array indices are factor-ordered; the complete human 1 pM blocks are useful for paired mechanistic contrasts, but the 188-arm set is not a representative sample of the full 1,200-arm vivo campaign.",
        "- `virions_released` is cumulative production. `virion_standing_final_count_equiv` is a ledger reconstruction of final free virion burden, not a direct spatial-grid measurement; tiny positive virion positivity clips are included in that reconstruction; `virions_decayed` is the model's combined first-order inactivation plus advective-washout clearance ledger.",
        "- Wilcoxon tests are exact paired-seed tests but unadjusted across many metrics/contrasts; use them as sizing and prioritization evidence rather than confirmatory inference.",
        "- No conclusion is drawn from absent arms. Resubmission/redesign decisions should use these partial measurements together with the ECR/image-retention recovery plan, not as evidence that the missing cells would behave identically.",
        "",
    ]
    return "\n".join(lines)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    preferred = [
        "array_index", "arm", "seed", "seed_index", "community_context", "b12_label", "producer_state", "toxin_arm",
        "output_s3_uri", "output_gz_bytes", "output_gz_sha256", "batch_status", "batch_attempt_count", "gpu_wall_clock_hours",
        "truncated_restart_output", "provenance_termination_cause", "provenance_termination_wall_seconds",
        "prophage_inductions", "virions_released", "virion_standing_final_count_equiv", "virion_standing_before_clip_count_equiv", "sos_inductions",
        "mortality_colicin", "mortality_lysis", "producer_final_count", "target_final_count", "commensal_final_count",
        "producer_inducible_lysogen_final_count", "commensal_inducible_lysogen_final_count",
        "final_log10_producer_target_ratio_pc0p5", "final_log10_commensal_target_ratio_pc0p5",
        "final_log10_producer_target_ratio", "final_log10_commensal_target_ratio",
        "tail24h_median_log10_producer_target_ratio_pc0p5", "tail24h_median_log10_commensal_target_ratio_pc0p5",
        "tail24h_median_log10_producer_target_ratio", "tail24h_median_log10_commensal_target_ratio",
        "oxygen_clip_cumulative_final_mol", "oxygen_clip_max_interval_mol", "oxygen_clip_interval_positive_count",
        "carbon_clip_cumulative_final_mol", "population_ledger_residual_count",
        "prophage_hazard_community_per_day", "prophage_hazard_inducible_per_day", "sos_realized_hazard_per_day",
    ]
    keys = []
    for key in preferred:
        if any(key in row for row in rows):
            keys.append(key)
    for row in rows:
        for key in sorted(row):
            if key not in keys and key != "series":
                keys.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value) if isinstance(value, (list, dict)) else value for key, value in row.items() if key != "series"})


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=DEFAULT_PACKAGE)
    parser.add_argument("--aws-record", type=Path, default=DEFAULT_RECORD)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--aws-profile", default=None)
    parser.add_argument("--expected-bucket-owner", default=EXPECTED_BUCKET_OWNER)
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--skip-aws", action="store_true", help="use existing extraction/runtime caches only")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    package_dir = confined_user_path(args.package_dir, "--package-dir")
    aws_record = confined_user_path(args.aws_record, "--aws-record")
    cache_dir = confined_user_path(args.cache_dir, "--cache-dir")
    manifest = json.loads((package_dir / "manifest.json").read_text())
    record = json.loads(aws_record.read_text())
    vivo_manifest = manifest["shards"]["vivo_core"]["arms"]
    vivo_record = record["shards"]["vivo_core"]
    expected_indices = {int(arm["array_index"]) for arm in vivo_manifest}

    session = None
    session_kwargs = {"region_name": "us-east-1"}
    if args.aws_profile:
        session_kwargs["profile_name"] = args.aws_profile

    extracted: list[dict[str, Any]] = []
    if args.skip_aws:
        if args.refresh:
            raise ValueError("--refresh requires AWS access and cannot be combined with --skip-aws")
        extraction_dir = cache_dir / "extracted"
        for cache_file in sorted(extraction_dir.glob("*.json")):
            try:
                cache_index = int(cache_file.stem)
            except ValueError:
                continue
            cached = json.loads(cache_file.read_text())
            if cached.get("extraction_version") != EXTRACTION_VERSION:
                raise ValueError(f"stale extraction cache {cache_file}")
            if int(cached.get("array_index", -1)) != cache_index:
                raise ValueError(f"extraction cache index mismatch in {cache_file}")
            expected_uri = f"{vivo_record['output_s3_prefix'].rstrip('/')}/{cache_index}/output.h5.gz"
            if cached.get("output_s3_uri") != expected_uri:
                raise ValueError(f"extraction cache output URI mismatch in {cache_file}")
            extracted.append(cached)
    else:
        import boto3

        session = boto3.Session(**session_kwargs)
        objects = inventory_outputs(session, vivo_record["output_s3_prefix"], args.expected_bucket_owner)
        completed_from_s3 = set(objects)
        if not completed_from_s3.issubset(expected_indices):
            raise ValueError("S3 output indices outside vivo_core manifest")
        if len(completed_from_s3) != 188:
            raise ValueError(f"expected the measured partial inventory of 188 outputs, found {len(completed_from_s3)}")
        cache_dir.mkdir(parents=True, exist_ok=True)
        extraction_inputs = [
            (objects[index], cache_dir, session_kwargs, args.refresh)
            for index in sorted(completed_from_s3)
        ]
        with ProcessPoolExecutor(max_workers=8) as pool:
            futures = [pool.submit(download_and_extract_one, item) for item in extraction_inputs]
            for future in as_completed(futures):
                extracted.append(future.result())

    extracted.sort(key=lambda row: int(row["array_index"]))
    completed_indices = {int(row["array_index"]) for row in extracted}
    if len(completed_indices) != len(extracted):
        raise ValueError("duplicate extraction-cache array indices")
    if not completed_indices.issubset(expected_indices):
        raise ValueError("extraction output indices outside vivo_core manifest")
    if len(completed_indices) != 188:
        raise ValueError(f"expected the measured partial inventory of 188 outputs, found {len(completed_indices)}")

    runtime_cache = cache_dir / "batch_runtime_vivo_core.json"
    runtimes = batch_runtime_rows(session, vivo_record["array_job_id"], int(vivo_record["array_size"]), runtime_cache, args.refresh, offline=args.skip_aws)
    shard_runtime_audit = {}
    for shard_name, shard_record in record["shards"].items():
        shard_cache = cache_dir / f"batch_runtime_{shard_name}.json"
        shard_rows = runtimes if shard_name == "vivo_core" else batch_runtime_rows(
            session, shard_record["array_job_id"], int(shard_record["array_size"]), shard_cache, args.refresh, offline=args.skip_aws,
        )
        shard_runtime_audit[shard_name] = {
            "gpu_hours_all_batch_attempts": float(sum(float(row.get("gpu_wall_clock_hours") or 0.0) for row in shard_rows)),
            "status_counts": dict(sorted(Counter(str(row.get("batch_status") or "missing") for row in shard_rows).items())),
            "attempted_child_count": sum(1 for row in shard_rows if int(row.get("batch_attempt_count") or 0) > 0),
        }
    runtime_by_index = {int(row["array_index"]): row for row in runtimes if int(row.get("array_index", -1)) >= 0}
    manifest_by_index = {int(arm["array_index"]): arm for arm in vivo_manifest}
    rows = []
    for extracted_row in extracted:
        index = int(extracted_row["array_index"])
        meta = dict(manifest_by_index[index])
        flat = flatten_row(extracted_row)
        flat.update(meta)
        flat["seed_index"] = int(meta["seed"]) - SEED_BASE
        runtime = runtime_by_index.get(index, {})
        for key in ["batch_job_id", "batch_status", "batch_status_reason", "batch_attempt_count", "gpu_wall_clock_s", "gpu_wall_clock_hours", "queue_latency_s"]:
            flat[key] = runtime.get(key)
        rows.append(flat)

    coverage = build_coverage(vivo_manifest, completed_indices)
    term_counts = Counter(str(row.get("provenance_termination_cause") or "missing") for row in rows)
    runtime_completed = [float(row["gpu_wall_clock_hours"]) for row in rows if row.get("gpu_wall_clock_hours") is not None]
    all_gpu_hours = sum(float(row.get("gpu_wall_clock_hours") or 0.0) for row in runtimes)
    carbon_positive = [row for row in rows if float(row.get("carbon_clip_cumulative_final_mol") or 0.0) > 0.0]
    oxygen_positive = [row for row in rows if float(row.get("oxygen_clip_cumulative_final_mol") or 0.0) > 0.0]
    virion_positive = [row for row in rows if float(row.get("virion_clip_cumulative_final_count_equiv") or 0.0) > 0.0]
    species_names = sorted({name for row in rows for name in (row.get("species_clip_cumulative_final_amounts") or {})})
    species_clip_audit = {}
    for species in species_names:
        cumulative_values = [float((row.get("species_clip_cumulative_final_amounts") or {}).get(species, 0.0) or 0.0) for row in rows]
        interval_values = [float((row.get("species_clip_max_interval_amounts") or {}).get(species, 0.0) or 0.0) for row in rows]
        positive_rows = [row for row, value in zip(rows, cumulative_values, strict=True) if value > 0.0]
        flux_rows = [(row.get("species_flux_cumulative_final_amounts") or {}).get(species, {}) for row in rows]
        gross_flux_values = [sum(abs(float(value or 0.0)) for value in fluxes.values()) for fluxes in flux_rows]
        abs_boundary_values = [abs(float(fluxes.get("boundary_cumulative", 0.0) or 0.0)) for fluxes in flux_rows]
        gross_ratios = [
            clip / gross for clip, gross in zip(cumulative_values, gross_flux_values, strict=True)
            if gross > 0.0
        ]
        boundary_ratios = [
            clip / boundary for clip, boundary in zip(cumulative_values, abs_boundary_values, strict=True)
            if boundary > 0.0
        ]
        species_clip_audit[species] = {
            "positive_arm_count": len(positive_rows),
            "positive_array_indices": sorted(int(row["array_index"]) for row in positive_rows),
            "cumulative_final_max": max(cumulative_values, default=0.0),
            "max_interval_max": max(interval_values, default=0.0),
            "gross_selected_cumulative_flux_max": max(gross_flux_values, default=0.0),
            "clip_over_gross_selected_flux": distribution(gross_ratios),
            "clip_over_abs_boundary_flux": distribution(boundary_ratios),
        }
    population_residuals = finite([row.get("population_ledger_residual_count") for row in rows])

    complete_human_scope = {"community_context": "human_commensal", "b12_label": "1pM"}
    contrast_specs = []
    for state, pairs in {
        "susceptible": [
            ("cole2", "cole2_kill_null"),
            ("cole2", "null"),
            ("cole1", "cole1_kill_null"),
            ("cole2", "cole1"),
        ],
        "inducible_lysogen": [
            ("cole2", "cole2_kill_null"),
            ("cole2", "null"),
            ("cole1", "null"),
            ("cole1", "cole1_kill_null"),
            ("cole1_kill_null", "null"),
        ],
    }.items():
        for left, right in pairs:
            contrast_specs.append({
                "label": f"{state}: {left} vs {right}",
                "scope": {**complete_human_scope, "producer_state": state},
                "left": left,
                "right": right,
            })
    within_results = []
    for spec in contrast_specs:
        for metric in CORE_METRICS:
            result = paired_test(rows, spec["scope"], spec["left"], spec["right"], metric)
            result["label"] = spec["label"]
            result["contrast_id"] = f"{spec['scope']['producer_state']}__{spec['left']}__vs__{spec['right']}"
            within_results.append(result)

    cross_direct = []
    for toxin in ["cole2", "cole2_kill_null"]:
        for metric in CORE_METRICS:
            metric_rows = []
            for row in rows:
                copied = dict(row)
                if copied.get("producer_state") in {"susceptible", "inducible_lysogen"}:
                    copied["state_as_toxin_key"] = copied["producer_state"]
                metric_rows.append(copied)
            selected = [
                row for row in metric_rows
                if row.get("community_context") == "human_commensal"
                and row.get("b12_label") == "1pM"
                and row.get("toxin_arm") == toxin
                and row.get("producer_state") in {"inducible_lysogen", "susceptible"}
            ]
            by_key = {(row["producer_state"], int(row["seed"])): row for row in selected}
            seeds = sorted({seed for state, seed in by_key if state == "inducible_lysogen"} & {seed for state, seed in by_key if state == "susceptible"})
            pairs = []
            for seed in seeds:
                try:
                    left_value = float(by_key[("inducible_lysogen", seed)][metric])
                    right_value = float(by_key[("susceptible", seed)][metric])
                except (KeyError, TypeError, ValueError):
                    continue
                if math.isfinite(left_value) and math.isfinite(right_value):
                    pairs.append({"seed": seed, "left": left_value, "right": right_value, "delta": left_value - right_value})
            diffs = [p["delta"] for p in pairs]
            pvalue = None
            try:
                if any(diffs):
                    pvalue = float(wilcoxon(diffs, zero_method="wilcox", alternative="two-sided").pvalue)
            except ValueError:
                pass
            cross_direct.append({
                "label": f"{toxin}: inducible_lysogen vs susceptible",
                "metric": metric,
                "n_pairs": len(pairs),
                "paired_seeds": [p["seed"] for p in pairs],
                "left_median_iqr": distribution([p["left"] for p in pairs]),
                "right_median_iqr": distribution([p["right"] for p in pairs]),
                "delta_left_minus_right": distribution(diffs),
                "wilcoxon_signed_rank_p": pvalue,
            })
    interactions = [interaction_test(rows, metric) for metric in CORE_METRICS]

    human_complete_rows = [
        row for row in rows
        if row.get("community_context") == "human_commensal" and row.get("b12_label") == "1pM"
    ]
    hazards_power = {
        "prophage_hazard_community_per_s": distribution([row.get("prophage_hazard_community_per_s") for row in human_complete_rows]),
        "prophage_hazard_community_per_day": distribution([row.get("prophage_hazard_community_per_day") for row in human_complete_rows]),
        "prophage_hazard_inducible_per_s": distribution([row.get("prophage_hazard_inducible_per_s") for row in human_complete_rows]),
        "prophage_hazard_inducible_per_day": distribution([row.get("prophage_hazard_inducible_per_day") for row in human_complete_rows]),
        "sos_realized_hazard_per_s": distribution([row.get("sos_realized_hazard_per_s") for row in human_complete_rows]),
        "sos_realized_hazard_per_day": distribution([row.get("sos_realized_hazard_per_day") for row in human_complete_rows]),
        "sos_basal_mean_hazard_per_s": distribution([row.get("sos_basal_mean_hazard_per_s") for row in human_complete_rows]),
        "sos_nuclease_cross_mean_hazard_per_s": distribution([row.get("sos_nuclease_cross_mean_hazard_per_s") for row in human_complete_rows]),
    }

    variability = []
    cell_groups: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        key = (row["community_context"], row["b12_label"], row["producer_state"], row["toxin_arm"])
        cell_groups[key].append(row)
    for key, group in sorted(cell_groups.items()):
        if len(group) < 2:
            continue
        label = f"{key[0]} {key[1]} {key[2]} {key[3]}"
        for metric in POWER_METRICS:
            dist = distribution([row.get(metric) for row in group])
            if not dist.get("n"):
                continue
            mean = float(dist.get("mean") or 0.0)
            variability.append({
                "cell_label": label,
                "community_context": key[0],
                "b12_label": key[1],
                "producer_state": key[2],
                "toxin_arm": key[3],
                "metric": metric,
                **dist,
                "cv": float(dist.get("sd", 0.0) / abs(mean)) if mean else None,
            })
    hazard_by_cell = []
    for key, group in sorted(cell_groups.items()):
        if key[0] != "human_commensal" or key[1] != "1pM":
            continue
        hazard_by_cell.append({
            "cell_label": f"{key[0]} {key[1]} {key[2]} {key[3]}",
            "community_context": key[0],
            "b12_label": key[1],
            "producer_state": key[2],
            "toxin_arm": key[3],
            "n_arms": len(group),
            "prophage_inductions": distribution([row.get("prophage_inductions") for row in group]),
            "prophage_hazard_community_per_s": distribution([row.get("prophage_hazard_community_per_s") for row in group]),
            "prophage_hazard_community_per_day": distribution([row.get("prophage_hazard_community_per_day") for row in group]),
            "prophage_hazard_inducible_per_s": distribution([row.get("prophage_hazard_inducible_per_s") for row in group]),
            "prophage_hazard_inducible_per_day": distribution([row.get("prophage_hazard_inducible_per_day") for row in group]),
            "prophage_inducible_exposure_bacterium_seconds": distribution([row.get("prophage_inducible_exposure_bacterium_seconds") for row in group]),
            "sos_inductions": distribution([row.get("sos_inductions") for row in group]),
            "sos_realized_hazard_per_s": distribution([row.get("sos_realized_hazard_per_s") for row in group]),
            "sos_realized_hazard_per_day": distribution([row.get("sos_realized_hazard_per_day") for row in group]),
            "sos_total_mean_hazard_per_s": distribution([row.get("sos_total_mean_hazard_per_s") for row in group]),
            "sos_total_mean_hazard_per_day": distribution([row.get("sos_total_mean_hazard_per_day") for row in group]),
            "sos_eligible_exposure_bacterium_seconds": distribution([row.get("sos_eligible_exposure_bacterium_seconds") for row in group]),
        })
    hazards_power["by_cell"] = hazard_by_cell
    hazards_power["within_cell_seed_variability"] = variability

    stability = []
    for spec in contrast_specs:
        for metric in ["prophage_inductions", "virions_released", "target_final_count"]:
            full = paired_test(rows, spec["scope"], spec["left"], spec["right"], metric)
            sub = subsample_diagnostic(rows, spec["scope"], spec["left"], spec["right"], metric)
            stability.append({
                "label": spec["label"],
                "metric": metric,
                "n20_pairs": full["n_pairs"],
                "n20_median_delta": full.get("median_delta"),
                "n20_p": full.get("wilcoxon_signed_rank_p"),
                "n10_fraction_p_lt_0p05": sub.get("fraction_p_lt_0p05"),
                "n10_fraction_sign_concordant": sub.get("fraction_sign_concordant"),
                "n10_median_p": sub.get("median_p"),
            })
    hazards_power["n10_subsample_stability"] = stability

    output_inventory_rows = []
    for index in sorted(completed_indices):
        row = next(row for row in rows if int(row["array_index"]) == index)
        output_inventory_rows.append({
            "array_index": index,
            "s3_uri": row["output_s3_uri"],
            "bytes": row["output_gz_bytes"],
            "sha256": row["output_gz_sha256"],
        })

    summary = {
        "artifact": "PROPHAGE_CORE_V2_PARTIAL_188_SUMMARY",
        "generated_at": utc_now(),
        "partial_readout": True,
        "analysis_script": "experiments/prophage_biocontainment/analyze_core_v2_partial188.py",
        "execution_source_sha": record["execution_source_sha"],
        "run_id": record["run_id"],
        "image_digest": record["image"].split("@", 1)[-1],
        "output_root": vivo_record["output_s3_prefix"],
        "output_inventory": {
            "completed_output_count": len(rows),
            "vivo_core_expected_count": len(vivo_manifest),
            "missing_output_count_in_vivo_core": len(vivo_manifest) - len(rows),
            "outputs": output_inventory_rows,
        },
        "cell_coverage": coverage,
        "cell_coverage_totals": {
            "cells_total": len(coverage),
            "cells_complete_20_of_20": sum(1 for row in coverage if row["completed_seed_count"] == 20),
            "cells_partial": sum(1 for row in coverage if 0 < row["completed_seed_count"] < 20),
            "cells_empty": sum(1 for row in coverage if row["completed_seed_count"] == 0),
        },
        "integrity_runtime": {
            "truncated_restart_output_count": sum(1 for row in rows if row.get("truncated_restart_output")),
            "batch_retried_completed_count": sum(1 for row in rows if int(row.get("batch_attempt_count") or 0) > 1),
            "termination_cause_counts": dict(sorted(term_counts.items())),
            "provenance_git_sha_match_count": sum(1 for row in rows if row.get("provenance_git_sha") == record["execution_source_sha"]),
            "resolved_config_seed_match_count": sum(1 for row in rows if int(row.get("resolved_config_seed") or -1) == int(row.get("seed") or -2)),
            "runtime_hours_completed_outputs": distribution(runtime_completed),
            "gpu_hours_completed_outputs": float(sum(runtime_completed)),
            "gpu_hours_all_vivo_batch_attempts": float(all_gpu_hours),
            "gpu_hours_all_campaign_batch_attempts": float(sum(shard["gpu_hours_all_batch_attempts"] for shard in shard_runtime_audit.values())),
            "shard_runtime_audit": shard_runtime_audit,
            "runtime_rows_all_vivo_core_status_counts": dict(sorted(Counter(str(row.get("batch_status") or "missing") for row in runtimes).items())),
            "carbon_clip_positive_arm_count": len(carbon_positive),
            "carbon_clip_cumulative_final_mol_max": max(finite([row.get("carbon_clip_cumulative_final_mol") for row in rows]), default=0.0),
            "virion_clip_positive_arm_count": len(virion_positive),
            "virion_clip_cumulative_final_max": max(finite([row.get("virion_clip_cumulative_final_count_equiv") for row in rows]), default=0.0),
            "virion_clip_relative_to_released_max": max((
                float(row.get("virion_clip_cumulative_final_count_equiv") or 0.0) / max(float(row.get("virions_released") or 0.0), 1e-300)
                for row in rows
            ), default=0.0),
            "virion_clip_positive_array_indices": sorted(int(row["array_index"]) for row in virion_positive),
            "species_reaction_clip_audit": species_clip_audit,
            "population_ledger_residual_count": distribution(population_residuals),
            "population_ledger_abs_residual_max": max((abs(x) for x in population_residuals), default=0.0),
        },
        "oxygen_clipping": {
            "oxygen_species_index": sorted({int(row.get("oxygen_species_index", -1)) for row in rows}),
            "direct_negative_o2_excursions_field_present": False,
            "direct_spatial_min_o2_field_present": False,
            "measurement_basis": "oxygen component of nutrient_flux/reaction_clip_interval and reaction_clip_cumulative; chem/mean_oxygen is only a domain mean",
            "epithelial_boundary_values": sorted({str(row.get("oxygen_epithelial_boundary")) for row in rows}),
            "epithelial_conc_values": sorted({float(row.get("oxygen_epithelial_conc") or math.nan) for row in rows}),
            "epithelial_transfer_coeff_values": sorted({float(row.get("oxygen_epithelial_transfer_coeff") or math.nan) for row in rows}),
            "arms_with_positive_oxygen_clip": len(oxygen_positive),
            "oxygen_clip_cumulative_final_mol": distribution([row.get("oxygen_clip_cumulative_final_mol") for row in rows]),
            "oxygen_clip_max_interval_mol": distribution([row.get("oxygen_clip_max_interval_mol") for row in rows]),
            "oxygen_clip_interval_positive_count": distribution([row.get("oxygen_clip_interval_positive_count") for row in rows]),
            "mean_oxygen_min_across_arms": min(finite([row.get("mean_oxygen_min") for row in rows]), default=None),
            "mean_oxygen_min_after_start_across_arms": min(finite([row.get("mean_oxygen_min_after_start") for row in rows]), default=None),
            "positive_clip_array_indices": sorted(int(row["array_index"]) for row in oxygen_positive),
        },
        "biological_contrasts": {
            "within_state_toxin_contrasts": within_results,
            "cross_state_direct": cross_direct,
            "cross_state_interaction": interactions,
        },
        "hazards_power": hazards_power,
        "limitations": [
            "Interrupted nonrandom subset; only vivo_core outputs are analyzed.",
            "Spatial oxygen and virion fields are unavailable because grid output was disabled.",
            "Population ledger residual uses available aggregate counters and may omit unrecorded removal classes.",
            "Siderophore production/chelation is not itemized in nutrient_flux, so siderophore clip significance cannot be fully mass-closed from HDF5 alone.",
            "Wilcoxon p values are exploratory and unadjusted.",
        ],
    }

    write_csv(PER_ARM_CSV, rows)
    write_json(SUMMARY_JSON, summary)
    READOUT_MD.write_text(render_readout(summary))
    print(json.dumps({
        "rows": len(rows),
        "summary_json": str(SUMMARY_JSON),
        "per_arm_csv": str(PER_ARM_CSV),
        "readout_md": str(READOUT_MD),
        "gpu_hours_completed_outputs": summary["integrity_runtime"]["gpu_hours_completed_outputs"],
        "oxygen_positive_arms": len(oxygen_positive),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
