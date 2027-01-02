"""Fail-closed operational readout for the v2.2.0 F3a LONG-01 canary.

This is not a benchmark evaluation. It validates that the 20-arm canary is the
intended PR-674/Branch-C execution before the 588-arm package may be considered:
strict collection parity, independent inputs/jobs/seeds, exact release provenance,
PatchTableV2-coupled ecology wiring, and basic Layer-3 numerical/ledger invariants.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import validate_input_path, write_text_file


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"

EXPECTED_IMAGE_DIGEST = (
    "sha256:f2f43cf547f724aab2558fcf3723876fa20693fc6eb4bd8b028b354806d964b7"
)
EXPECTED_BINARY_SHA256 = "56a424289cfaaecb9292c2100151f1a5d40d842ddfa11d8c0c6c2f104e05c0e8"
EXPECTED_EXECUTION_SHA = "fceb08b1b818569da6914d32d70d4367e1845837"
EXPECTED_BASE_IMAGE = "gutibm-candidate-successor:fceb08b1"
EXPECTED_TABLE_SHA256 = "efc610cfe61a3a3e7cfc778c67b29eb2c091d7ea8a276eec34cc0cf38902386d"
EXPECTED_TABLE_URI = (
    "s3://gutibm-inputs-994254241749/release-v2.2.0-fceb08b1/patch_table_v2_locked.json"
)
EXPECTED_REGIONS = {"cecum", "transverse", "descending"}
EXPECTED_TOTAL_TIME_S = 15_552_000.0
EXPECTED_BIO_DT_S = 60.0
EXPECTED_STEPS = int(EXPECTED_TOTAL_TIME_S / EXPECTED_BIO_DT_S)
SUMMARY_INTERVAL_STEPS = 60
PATCH_TABLE_VERSION = "patch_table_v2_coupled_ecology_v2"

TIMESERIES_COLUMNS = [
    "step",
    "time_s",
    "region",
    "occ_frac",
    "patch_cells",
    "pool_cells",
    "births_cum",
    "washout_cum",
    "contraction_cum",
    "edge_cum",
    "reseeds_cum",
    "distal_cum",
    "external_cum",
    "mean_cfu_ml",
    "lumen_cells",
    "lumen_lineages",
    "lumen_mu_per_s",
    "lumen_carbon_mol_m3",
    "lumen_acetate_mol_m3",
    "stool_cum",
    "deaths_cum",
    "purged_cum",
    "stocks",
    "expected",
    "ledger_ok",
    "hapc",
    "mucosa_c_cells",
    "mucosa_s_cells",
    "mucosa_r_cells",
    "lumen_c_cells",
    "lumen_s_cells",
    "lumen_r_cells",
    "stool_window_c_cells",
    "stool_window_s_cells",
    "stool_window_r_cells",
    "toxin_kill_deaths_cum",
    "sos_lysis_deaths_cum",
    "prophage_lytic_deaths_cum",
    "mucosa_inner_cells",
    "mucosa_outer_cells",
    "local_occ_density_per_mm2",
    "effective_exit_scale",
]
NUMERIC_COLUMNS = [c for c in TIMESERIES_COLUMNS if c != "region"]
NONNEGATIVE_COLUMNS = [c for c in NUMERIC_COLUMNS if c != "lumen_mu_per_s"]


def load_json(path: Path) -> Any:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def artifact(record: dict[str, Any], config_key: str) -> dict[str, Any] | None:
    rows = record.get("layer2_artifacts") or []
    matches = [row for row in rows if row.get("config_key") == config_key]
    return matches[0] if matches else None


def require_file(path: str | None) -> Path | None:
    if not path:
        return None
    p = Path(path)
    return p if p.is_file() else None


def as_float(row: dict[str, str], key: str) -> float:
    return float(row[key])


def summarize_series(values: list[float]) -> dict[str, float | None]:
    if not values:
        return {"min": None, "median": None, "mean": None, "max": None}
    return {
        "min": min(values),
        "median": statistics.median(values),
        "mean": statistics.fmean(values),
        "max": max(values),
    }


def validate_timeseries(path: Path) -> tuple[dict[str, Any], list[str]]:
    failures: list[str] = []
    metrics: dict[str, Any] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames != TIMESERIES_COLUMNS:
            failures.append("timeseries header does not match the expected 42-column Layer-3 contract")
            if reader.fieldnames:
                missing = [c for c in TIMESERIES_COLUMNS if c not in reader.fieldnames]
                extra = [c for c in reader.fieldnames if c not in TIMESERIES_COLUMNS]
                failures.append(f"header missing={missing} extra={extra}")
            return metrics, failures
        rows = list(reader)

    expected_rows = (EXPECTED_STEPS // SUMMARY_INTERVAL_STEPS) * len(EXPECTED_REGIONS)
    metrics["row_count"] = len(rows)
    if len(rows) != expected_rows:
        failures.append(f"timeseries row_count={len(rows)} != expected {expected_rows}")
    if not rows:
        failures.append("timeseries is empty")
        return metrics, failures

    by_step: dict[int, list[dict[str, str]]] = defaultdict(list)
    bad_numeric = 0
    negative_numeric = 0
    ledger_bad = 0
    occupancy_bad = 0
    exit_scale_bad = 0
    max_abs_ledger_error = 0.0
    max_rel_ledger_error = 0.0
    for row in rows:
        try:
            step = int(row["step"])
            by_step[step].append(row)
        except (KeyError, TypeError, ValueError):
            failures.append("timeseries contains a non-integer step")
            return metrics, failures
        for col in NUMERIC_COLUMNS:
            try:
                value = float(row[col])
            except (KeyError, TypeError, ValueError):
                bad_numeric += 1
                continue
            if not math.isfinite(value):
                bad_numeric += 1
            elif col in NONNEGATIVE_COLUMNS and value < 0.0:
                negative_numeric += 1
        try:
            if int(float(row["ledger_ok"])) != 1:
                ledger_bad += 1
            stocks = as_float(row, "stocks")
            expected = as_float(row, "expected")
            err = abs(stocks - expected)
            max_abs_ledger_error = max(max_abs_ledger_error, err)
            max_rel_ledger_error = max(max_rel_ledger_error, err / max(1.0, abs(expected)))
            occ = as_float(row, "occ_frac")
            if not 0.0 <= occ <= 1.0:
                occupancy_bad += 1
            if as_float(row, "effective_exit_scale") <= 0.0:
                exit_scale_bad += 1
        except (KeyError, TypeError, ValueError):
            bad_numeric += 1

    if bad_numeric:
        failures.append(f"timeseries has {bad_numeric} non-finite/non-numeric values")
    if negative_numeric:
        failures.append(f"timeseries has {negative_numeric} negative values in nonnegative columns")
    if ledger_bad:
        failures.append(f"timeseries has {ledger_bad} rows with ledger_ok != 1")
    if occupancy_bad:
        failures.append(f"timeseries has {occupancy_bad} rows outside occupancy [0,1]")
    if exit_scale_bad:
        failures.append(f"timeseries has {exit_scale_bad} rows with nonpositive effective_exit_scale")

    steps = sorted(by_step)
    expected_sample_steps = list(range(SUMMARY_INTERVAL_STEPS, EXPECTED_STEPS + 1, SUMMARY_INTERVAL_STEPS))
    if steps != expected_sample_steps:
        failures.append(
            "timeseries step grid mismatch: "
            f"first={steps[:3]} last={steps[-3:] if steps else []} count={len(steps)}"
        )
    malformed_steps = [
        step
        for step, group in by_step.items()
        if len(group) != len(EXPECTED_REGIONS) or {r.get("region") for r in group} != EXPECTED_REGIONS
    ]
    if malformed_steps:
        failures.append(f"{len(malformed_steps)} sampled steps lack exactly the three expected regions")

    final_rows = by_step.get(max(steps), []) if steps else []
    final_step = max(steps) if steps else None
    final_time = max((as_float(r, "time_s") for r in final_rows), default=math.nan)
    if final_step != EXPECTED_STEPS:
        failures.append(f"timeseries final_step={final_step} != {EXPECTED_STEPS}")
    if not math.isclose(final_time, EXPECTED_TOTAL_TIME_S, rel_tol=0.0, abs_tol=1.0e-6):
        failures.append(f"timeseries final_time={final_time} != {EXPECTED_TOTAL_TIME_S}")

    terminal = {
        "step": final_step,
        "time_s": final_time,
        "total_mucosa_cells": sum(as_float(r, "patch_cells") for r in final_rows),
        "inner_mucosa_cells": sum(as_float(r, "mucosa_inner_cells") for r in final_rows),
        "outer_mucosa_cells": sum(as_float(r, "mucosa_outer_cells") for r in final_rows),
        "lumen_cells": sum(as_float(r, "lumen_cells") for r in final_rows),
        "mucosa_c_cells": sum(as_float(r, "mucosa_c_cells") for r in final_rows),
        "mucosa_s_cells": sum(as_float(r, "mucosa_s_cells") for r in final_rows),
        "mucosa_r_cells": sum(as_float(r, "mucosa_r_cells") for r in final_rows),
        "stool_cum": max((as_float(r, "stool_cum") for r in final_rows), default=0.0),
        "mean_occupancy_frac": statistics.fmean(as_float(r, "occ_frac") for r in final_rows) if final_rows else None,
        "regions": {
            r["region"]: {
                "patch_cells": as_float(r, "patch_cells"),
                "inner_cells": as_float(r, "mucosa_inner_cells"),
                "outer_cells": as_float(r, "mucosa_outer_cells"),
                "lumen_cells": as_float(r, "lumen_cells"),
                "occ_frac": as_float(r, "occ_frac"),
                "mean_cfu_ml": as_float(r, "mean_cfu_ml"),
                "local_occ_density_per_mm2": as_float(r, "local_occ_density_per_mm2"),
                "effective_exit_scale": as_float(r, "effective_exit_scale"),
            }
            for r in final_rows
        },
    }
    metrics.update(
        {
            "terminal": terminal,
            "max_abs_ledger_error": max_abs_ledger_error,
            "max_rel_ledger_error": max_rel_ledger_error,
            "min_ledger_ok": 0 if ledger_bad else 1,
        }
    )
    if final_rows and terminal["total_mucosa_cells"] <= 0.0 and terminal["lumen_cells"] <= 0.0:
        failures.append("terminal mucosal and luminal populations are both zero")
    return metrics, failures


def validate_provenance(path: Path, expected_seed: int) -> tuple[dict[str, Any], list[str]]:
    failures: list[str] = []
    try:
        payload = load_json(path)
    except (OSError, json.JSONDecodeError) as exc:
        return {}, [f"provenance parse failed: {exc}"]
    layer3 = payload.get("layer3") if isinstance(payload, dict) else None
    if not isinstance(layer3, dict):
        return {}, ["provenance missing object layer3"]

    expected_values: dict[str, Any] = {
        "enabled": True,
        "host_preset": "human_mri_v2",
        "interfaces_v2_mode": True,
        "ecology_v2_enabled": True,
        "use_patch_table_v2": True,
        "n_patches_per_region": 400,
        "lumen_seed_cells": 100000000.0,
        "patch_table_v2_stratum_supply_mode": "layer2_stratum_defaults",
        "patch_table_v2_mc_replicate_seed": 0,
        "patch_table_v2_t_unit_scale": 1.0,
    }
    for key, want in expected_values.items():
        if layer3.get(key) != want:
            failures.append(f"provenance layer3.{key}={layer3.get(key)!r} != {want!r}")
    if payload.get("seed") != expected_seed:
        failures.append(f"provenance seed={payload.get('seed')!r} != {expected_seed}")
    if payload.get("dt_s") != EXPECTED_BIO_DT_S:
        failures.append(f"provenance dt_s={payload.get('dt_s')!r} != {EXPECTED_BIO_DT_S}")
    if payload.get("steps_completed") != EXPECTED_STEPS:
        failures.append(f"provenance steps_completed={payload.get('steps_completed')!r} != {EXPECTED_STEPS}")
    ledger = payload.get("ledger") or {}
    if ledger.get("closed") is not True:
        failures.append("provenance final ledger is not closed")

    if layer3.get("patch_table_version") != PATCH_TABLE_VERSION:
        failures.append(
            f"provenance patch_table_version={layer3.get('patch_table_version')!r} != {PATCH_TABLE_VERSION!r}"
        )
    pt = layer3.get("patch_table_v2_provenance")
    if not isinstance(pt, dict):
        failures.append("provenance missing structured patch_table_v2_provenance")
        pt = {}
    pt_expected: dict[str, Any] = {
        "patch_table_version": PATCH_TABLE_VERSION,
        "schema_version": "2.0.0",
        "format_version": 4,
        "contract_id": "INTERFACES_V2",
        "stratum_supply_mode": "layer2_stratum_defaults",
        "t_unit_source": "measured_knot_monotone_clamped",
        "t_unit_scale": 1.0,
        "mc_replicate_seed": 0,
    }
    for key, want in pt_expected.items():
        if pt.get(key) != want:
            failures.append(f"patch_table_v2_provenance.{key}={pt.get(key)!r} != {want!r}")
    weights = pt.get("stratum_weights")
    if not (
        isinstance(weights, list)
        and len(weights) == 3
        and all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0.0 for x in weights)
        and sum(float(x) for x in weights) > 0.0
    ):
        failures.append(f"invalid patch-table stratum_weights={weights!r}")

    regions = layer3.get("regions")
    region_metrics: dict[str, Any] = {}
    if not isinstance(regions, list) or len(regions) != 3:
        failures.append("provenance regions is not a three-region list")
    else:
        for region in regions:
            if isinstance(region, dict) and region.get("name") in EXPECTED_REGIONS:
                region_metrics[str(region["name"])] = {
                    "exit_scale": region.get("exit_scale"),
                    "n_active_patches": region.get("n_active_patches"),
                    "f_ecoli": region.get("f_ecoli"),
                    "patch_supply_scale": region.get("patch_supply_scale"),
                }
    host_scale = layer3.get("host_scale_consistency") or {}
    observables = payload.get("observables") or {}
    metrics = {
        "patch_table_version": layer3.get("patch_table_version"),
        "t_unit_source": pt.get("t_unit_source"),
        "stratum_weights": weights,
        "regions": region_metrics,
        "host_scale_warning": host_scale.get("host_scale_warning"),
        "hydraulic_to_stool_ratio": host_scale.get("hydraulic_to_stool_ratio"),
        "final_stool_cfu_per_g": observables.get("stool_cfu_per_g"),
        "final_whole_mucosa_cfu_ml": observables.get("whole_mucosa_cfu_ml"),
        "ledger_closed": ledger.get("closed"),
    }
    return metrics, failures


def validate_effective_input(path: Path, arm_id: str, seed: int) -> list[str]:
    failures: list[str] = []
    try:
        payload = load_json(path)
    except (OSError, json.JSONDecodeError) as exc:
        return [f"effective input parse failed: {exc}"]
    if payload.get("_arm_id") != arm_id:
        failures.append(f"effective input _arm_id={payload.get('_arm_id')!r} != {arm_id!r}")
    if payload.get("seed") != seed:
        failures.append(f"effective input seed={payload.get('seed')!r} != {seed}")
    layer3 = payload.get("layer3") or {}
    for key, want in {
        "enabled": True,
        "host_preset": "human_mri_v2",
        "interfaces_v2_mode": True,
        "ecology_v2_enabled": True,
        "use_patch_table_v2": True,
        "n_patches_per_region": 400,
        "lumen_seed_cells": 100000000.0,
    }.items():
        if layer3.get(key) != want:
            failures.append(f"effective input layer3.{key}={layer3.get(key)!r} != {want!r}")
    return failures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--collection", required=True, type=Path)
    parser.add_argument("--launch-record", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--report-json", required=True, type=Path)
    parser.add_argument("--report-md", required=True, type=Path)
    args = parser.parse_args(argv)

    collection = load_json(args.collection)
    launch = load_json(args.launch_record)
    manifest = load_json(args.manifest)
    failures: list[str] = []
    checks: dict[str, bool] = {}

    sub_waves = launch.get("sub_waves") or []
    if len(sub_waves) != 1:
        failures.append(f"launch record sub_wave count={len(sub_waves)} != 1")
        sub_record = {}
    else:
        sub_record = sub_waves[0]

    expected_arm_ids = list(sub_record.get("arm_ids") or [])
    expected_seeds = {int(k): int(v) for k, v in (sub_record.get("arm_seeds") or {}).items()}
    records = collection.get("records") or []
    by_index = {int(r.get("index", -1)): r for r in records if isinstance(r, dict)}

    checks["collection_complete"] = collection.get("complete") is True
    checks["collection_verified_complete"] = collection.get("verified_complete") is True
    checks["collection_failure_count_zero"] = int(collection.get("failure_count", -1)) == 0
    checks["collection_readout_valid_20"] = int(collection.get("readout_valid_arm_count", -1)) == 20
    checks["collection_recovery_candidates_zero"] = int(collection.get("recovery_candidate_count", -1)) == 0
    checks["collection_record_count_20"] = len(records) == 20
    validate_input_path(args.manifest)
    manifest_sha256 = hashlib.sha256(strict_json(manifest).encode("utf-8")).hexdigest()
    checks["launch_manifest_sha256_bound"] = str(sub_record.get("manifest_sha256")) == manifest_sha256
    checks["launch_manifest_arm_census_bound"] = sorted(a.get("arm_id") for a in manifest.get("arms", [])) == sorted(expected_arm_ids)
    checks["execution_sha_bound"] = str(launch.get("execution_sha")) == EXPECTED_EXECUTION_SHA
    checks["image_digest_bound"] = str(launch.get("ecr_image", "")).endswith("@" + EXPECTED_IMAGE_DIGEST)
    checks["job_definition_timeout_21600"] = int(
        ((launch.get("job_definition_validation") or {}).get("effective_timeout_seconds")) or -1
    ) == 21600
    checks["queue_cpu_spot"] = str(sub_record.get("job_queue")) == "gutibm-cpu-spot"
    checks["array_size_20"] = int(sub_record.get("array_size", -1)) == 20

    arm_rows: list[dict[str, Any]] = []
    all_input_hashes: list[str] = []
    all_job_ids: list[str] = []
    all_ts_hashes: list[str] = []
    all_prov_hashes: list[str] = []
    all_manifest_hashes: list[str] = []
    terminal_mucosa: list[float] = []
    terminal_lumen: list[float] = []
    terminal_inner: list[float] = []
    stool_exports: list[float] = []
    wall_times: list[float] = []
    host_scale_warning_count = 0

    for index in range(20):
        arm_id = expected_arm_ids[index] if index < len(expected_arm_ids) else f"<missing:{index}>"
        seed = expected_seeds.get(index)
        record = by_index.get(index)
        if record is None:
            failures.append(f"{arm_id}: collection record missing")
            continue
        arm_failures: list[str] = []
        if record.get("arm_id") != arm_id:
            arm_failures.append(f"record arm_id={record.get('arm_id')!r} != {arm_id!r}")
        if record.get("batch_status") != "SUCCEEDED":
            arm_failures.append(f"batch_status={record.get('batch_status')!r}")
        if record.get("completion_receipt_valid") is not True:
            arm_failures.append("completion receipt invalid")
        if record.get("needs_recovery") is not False:
            arm_failures.append("record marked needs_recovery")
        if record.get("layer2_provenance_failures"):
            arm_failures.extend(str(x) for x in record["layer2_provenance_failures"])

        metadata = record.get("execution_metadata") or {}
        metadata_expected: dict[str, Any] = {
            "binary_sha256": EXPECTED_BINARY_SHA256,
            "execution_sha": EXPECTED_EXECUTION_SHA,
            "image_digest": EXPECTED_IMAGE_DIGEST,
            "base_image": EXPECTED_BASE_IMAGE,
            "exit_code": 0,
            "gpu_enabled": False,
            "backend": "host",
            "job_definition": "gutibm-release-cpu-fceb08b1:1",
            "hardware_queue": "gutibm-cpu-spot",
        }
        for key, want in metadata_expected.items():
            if metadata.get(key) != want:
                arm_failures.append(f"execution metadata {key}={metadata.get(key)!r} != {want!r}")
        patch = metadata.get("patch_table_v2") or {}
        if patch.get("sha256") != EXPECTED_TABLE_SHA256:
            arm_failures.append("execution PatchTableV2 sha mismatch")
        if patch.get("source_uri") != EXPECTED_TABLE_URI:
            arm_failures.append("execution PatchTableV2 source URI mismatch")
        if patch.get("selftest_table") is not False:
            arm_failures.append("execution PatchTableV2 selftest flag is not false")

        receipt = record.get("completion_receipt") or {}
        if receipt.get("schema") != "gutibm_completion_receipt.v1":
            arm_failures.append("completion receipt schema mismatch")
        if receipt.get("arm_id") != arm_id:
            arm_failures.append("completion receipt arm mismatch")
        if receipt.get("seed") != seed:
            arm_failures.append("completion receipt seed mismatch")
        if receipt.get("termination_reason_code") != 0:
            arm_failures.append(f"receipt termination_reason_code={receipt.get('termination_reason_code')!r}")
        if receipt.get("expected_steps") != EXPECTED_STEPS or receipt.get("final_step") != EXPECTED_STEPS:
            arm_failures.append(
                f"receipt steps final/expected={receipt.get('final_step')!r}/{receipt.get('expected_steps')!r}"
            )
        if receipt.get("total_time_s") != EXPECTED_TOTAL_TIME_S or receipt.get("bio_dt_s") != EXPECTED_BIO_DT_S:
            arm_failures.append("receipt horizon/bio_dt mismatch")

        input_hash = str(metadata.get("input_sha256") or "")
        if input_hash:
            all_input_hashes.append(input_hash)
        if str(metadata.get("batch_job_id") or record.get("batch_job_id")):
            all_job_ids.append(str(metadata.get("batch_job_id") or record.get("batch_job_id")))
        if record.get("layer2_manifest_sha256"):
            all_manifest_hashes.append(str(record["layer2_manifest_sha256"]))
        wall = metadata.get("wall_elapsed_s")
        if isinstance(wall, (int, float)):
            wall_times.append(float(wall))

        ts_row = artifact(record, "layer3.timeseries_file")
        prov_row = artifact(record, "layer3.provenance_file")
        strain_row = artifact(record, "layer3.strain_timeseries_file")
        ckpt_row = artifact(record, "layer3.checkpoint_file")
        input_row = next((r for r in record.get("layer2_artifacts", []) if r.get("name") == "input.effective.json"), None)
        for label, row in (
            ("timeseries", ts_row),
            ("provenance", prov_row),
            ("strain_timeseries", strain_row),
            ("checkpoint", ckpt_row),
            ("effective_input", input_row),
        ):
            if row is None:
                arm_failures.append(f"missing collected {label} artifact")
            elif not (row.get("present") and row.get("uploaded") and row.get("sha256") and int(row.get("size_bytes") or 0) > 0):
                arm_failures.append(f"collected {label} artifact incomplete")

        ts_metrics: dict[str, Any] = {}
        prov_metrics: dict[str, Any] = {}
        ts_path = require_file((ts_row or {}).get("local_path"))
        prov_path = require_file((prov_row or {}).get("local_path"))
        input_path = require_file((input_row or {}).get("local_path"))
        if ts_path is None:
            arm_failures.append("timeseries local artifact unavailable")
        else:
            ts_metrics, ts_failures = validate_timeseries(ts_path)
            arm_failures.extend(ts_failures)
        if prov_path is None:
            arm_failures.append("provenance local artifact unavailable")
        else:
            prov_metrics, prov_failures = validate_provenance(prov_path, int(seed))
            arm_failures.extend(prov_failures)
        if input_path is None:
            arm_failures.append("effective input local artifact unavailable")
        else:
            arm_failures.extend(validate_effective_input(input_path, arm_id, int(seed)))

        if ts_row and ts_row.get("sha256"):
            all_ts_hashes.append(str(ts_row["sha256"]))
        if prov_row and prov_row.get("sha256"):
            all_prov_hashes.append(str(prov_row["sha256"]))
        terminal = ts_metrics.get("terminal") or {}
        if terminal:
            terminal_mucosa.append(float(terminal.get("total_mucosa_cells") or 0.0))
            terminal_lumen.append(float(terminal.get("lumen_cells") or 0.0))
            terminal_inner.append(float(terminal.get("inner_mucosa_cells") or 0.0))
            stool_exports.append(float(terminal.get("stool_cum") or 0.0))
        if prov_metrics.get("host_scale_warning") is True:
            host_scale_warning_count += 1

        arm_rows.append(
            {
                "index": index,
                "arm_id": arm_id,
                "seed": seed,
                "batch_job_id": record.get("batch_job_id"),
                "wall_elapsed_s": wall,
                "hard_failures": arm_failures,
                "timeseries": ts_metrics,
                "provenance": prov_metrics,
                "artifact_sha256": {
                    "timeseries": (ts_row or {}).get("sha256"),
                    "provenance": (prov_row or {}).get("sha256"),
                    "final_manifest": record.get("layer2_manifest_sha256"),
                },
            }
        )
        for item in arm_failures:
            failures.append(f"{arm_id}: {item}")

    checks["distinct_arm_ids"] = len(set(expected_arm_ids)) == 20 == len(expected_arm_ids)
    checks["distinct_batch_job_ids"] = len(set(all_job_ids)) == 20 == len(all_job_ids)
    checks["distinct_input_hashes"] = len(set(all_input_hashes)) == 20 == len(all_input_hashes)
    checks["distinct_timeseries_hashes"] = len(set(all_ts_hashes)) == 20 == len(all_ts_hashes)
    checks["distinct_provenance_hashes"] = len(set(all_prov_hashes)) == 20 == len(all_prov_hashes)
    checks["distinct_final_manifest_hashes"] = len(set(all_manifest_hashes)) == 20 == len(all_manifest_hashes)
    checks["seed_census_exact"] = [expected_seeds.get(i) for i in range(20)] == list(range(830100, 830120))
    checks["no_host_scale_warning"] = host_scale_warning_count == 0

    hard_check_failures = sorted(name for name, passed in checks.items() if not passed)
    passed = not failures and not hard_check_failures

    telemetry = {
        "terminal_total_mucosa_cells": summarize_series(terminal_mucosa),
        "terminal_inner_mucosa_cells": summarize_series(terminal_inner),
        "terminal_lumen_cells": summarize_series(terminal_lumen),
        "terminal_stool_exports_cells": summarize_series(stool_exports),
        "wall_elapsed_s": summarize_series(wall_times),
        "host_scale_warning_count": host_scale_warning_count,
        "unique_terminal_total_mucosa_count": len(set(terminal_mucosa)),
    }
    report = {
        "schema": "release_v220_f3a_long01_canary_readout.v1",
        "passed": passed,
        "failure_count": len(failures) + len(hard_check_failures),
        "checks": checks,
        "check_failures": hard_check_failures,
        "failures": failures,
        "constants": {
            "expected_execution_sha": EXPECTED_EXECUTION_SHA,
            "expected_image_digest": EXPECTED_IMAGE_DIGEST,
            "expected_binary_sha256": EXPECTED_BINARY_SHA256,
            "expected_base_image": EXPECTED_BASE_IMAGE,
            "expected_patch_table_sha256": EXPECTED_TABLE_SHA256,
            "expected_steps": EXPECTED_STEPS,
            "expected_total_time_s": EXPECTED_TOTAL_TIME_S,
        },
        "telemetry": telemetry,
        "arms": arm_rows,
    }
    write_text_file(args.report_json, json.dumps(report, indent=2, sort_keys=True) + "\n")

    lines = [
        "# v2.2.0 F3a LONG-01 canary readout",
        "",
        f"Result: **{'PASS' if passed else 'FAIL'}**",
        "",
        (
            f"Strict collection checks: {sum(bool(x) for x in checks.values())}/{len(checks)} passed; "
            f"arm-level failure entries: {len(failures)}."
        ),
        "",
        "## Aggregate telemetry",
        "",
        "| metric | min | median | mean | max |",
        "|---|---:|---:|---:|---:|",
    ]
    for key, label in (
        ("terminal_total_mucosa_cells", "terminal total mucosa cells"),
        ("terminal_inner_mucosa_cells", "terminal inner mucosa cells"),
        ("terminal_lumen_cells", "terminal lumen cells"),
        ("terminal_stool_exports_cells", "terminal stool exports cells"),
        ("wall_elapsed_s", "wall elapsed s"),
    ):
        s = telemetry[key]
        lines.append(f"| {label} | {s['min']:.6g} | {s['median']:.6g} | {s['mean']:.6g} | {s['max']:.6g} |")
    lines.extend(
        [
            "",
            (
                f"Host-scale warnings: {host_scale_warning_count}/20. "
                f"Unique terminal total-mucosa values: {telemetry['unique_terminal_total_mucosa_count']}/20."
            ),
            "",
            "## Per-arm terminal telemetry",
            "",
            "| index | arm | seed | mucosa cells | lumen cells | stool exports | max rel ledger err | failures |",
            "|---:|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for row in arm_rows:
        terminal = (row.get("timeseries") or {}).get("terminal") or {}
        lines.append(
            "| {index} | `{arm}` | {seed} | {muc:.6g} | {lum:.6g} | {stool:.6g} | {led:.3g} | {nf} |".format(
                index=row["index"],
                arm=row["arm_id"],
                seed=row["seed"],
                muc=float(terminal.get("total_mucosa_cells") or 0.0),
                lum=float(terminal.get("lumen_cells") or 0.0),
                stool=float(terminal.get("stool_cum") or 0.0),
                led=float((row.get("timeseries") or {}).get("max_rel_ledger_error") or 0.0),
                nf=len(row.get("hard_failures") or []),
            )
        )
    if failures or hard_check_failures:
        lines.extend(["", "## Hard failures", ""])
        for item in hard_check_failures:
            lines.append(f"- check `{item}` failed")
        for item in failures[:200]:
            lines.append(f"- {item}")
        if len(failures) > 200:
            lines.append(f"- ... {len(failures) - 200} additional failures omitted; see JSON")
    write_text_file(args.report_md, "\n".join(lines) + "\n")

    print(json.dumps({"passed": passed, "failure_count": report["failure_count"], "report_json": str(args.report_json)}, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
