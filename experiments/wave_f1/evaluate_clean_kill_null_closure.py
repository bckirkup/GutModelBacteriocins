#!/usr/bin/env python3
"""Pair F1c clean kill-null outputs against original producer outputs.

The analysis is fail-closed for pairing and execution validity, but it does not
hide a failed biological contract: clean-null kill-rate, BtuB preservation, and
zero-kill evidence are reported per pair and aggregated into an operational
contract verdict.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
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
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)

from wave_f1.evaluators import bootstrap_ci, wilson_ci
from wave_f1.manifests import dumps_strict_json

EXPECTED_METHOD = "kill_rate_colicin_zero_btub_expression_preserved"
F1C_CLEAN_SUB_WAVE = "F1c_clean_kill_null"
TARGET_TYPE_BY_BENCHMARK = {"COL-01": 2, "COL-04": 1}
GROUP_FIELD_BY_BENCHMARK = {"COL-01": "b12_label", "COL-04": "founder_label"}
ZERO_TOL = 1.0e-12
TIME_TOL_S = 1.0e-6


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--f1c-collection", required=True, help="Collected F1c wave_f1_collection.json")
    parser.add_argument("--source-collection", required=True, help="Original Wave F1 wave_f1_collection.json")
    parser.add_argument("--config-root", required=True, help="Committed generated F1c config root")
    parser.add_argument("--output", required=True, help="Output strict JSON artifact")
    parser.add_argument("--input-root", default=str(REPO_ROOT), help="Trusted root for HDF5 paths recorded in collections")
    parser.add_argument("--expected-pairs", type=int, default=100)
    parser.add_argument("--n-bootstrap", type=int, default=2000)
    parser.add_argument("--bootstrap-seed", type=int, default=20271225)
    return parser.parse_args(argv)


def load_collection_rows(path: str | Path) -> list[dict[str, Any]]:
    validated = validate_input_path(path)
    payload = json.loads(validated.read_text(encoding="utf-8"))
    rows = payload.get("arms")
    if not isinstance(rows, list):
        raise TypeError(f"{validated}: collection has no arms list")
    return [dict(row) for row in rows]


def scalar_value(group: h5py.Group, key: str) -> float:
    if key not in group:
        raise ValueError(f"missing summary scalar {key}")
    value = np.asarray(group[key][()])
    if value.size != 1:
        raise ValueError(f"summary scalar {key} has shape {value.shape}")
    return float(value.reshape(-1)[0])


def int_scalar_value(group: h5py.Group, key: str) -> int:
    return round(scalar_value(group, key))


def step_name_map(summary: h5py.Group) -> dict[int, str]:
    return {
        int(name.removeprefix("step_")): name
        for name in summary
        if name.startswith("step_") and name.removeprefix("step_").isdigit()
    }


def read_summary_row(group: h5py.Group) -> dict[str, Any]:
    events = group.get("events")
    if events is None:
        raise ValueError("summary row missing events group")
    row = {
        "step": int_scalar_value(group, "step") if "step" in group else None,
        "time_s": scalar_value(group, "time"),
        "n_by_type": [int(x) for x in group["n_by_type"][()]],
        "mean_receptor_expr": [float(x) for x in group["mean_receptor_expr"][()]] if "mean_receptor_expr" in group else [],
        "cumulative_mortality_colicin": scalar_value(events, "cumulative_mortality_colicin"),
        "cumulative_sos_inductions": scalar_value(events, "cumulative_sos_inductions") if "cumulative_sos_inductions" in events else 0.0,
    }
    if row["step"] is None:
        raise ValueError("summary row missing step")
    return row


def decode_resolved_config(handle: h5py.File) -> dict[str, Any]:
    dataset = handle.get("run_provenance/resolved_config")
    if dataset is None:
        raise ValueError("missing run_provenance/resolved_config")
    raw = dataset[()]
    if isinstance(raw, bytes):
        text = raw.decode("utf-8")
    elif isinstance(raw, np.bytes_):
        text = bytes(raw).decode("utf-8")
    else:
        text = str(raw)
    parsed = json.loads(text)
    if not isinstance(parsed, dict):
        raise TypeError("resolved_config is not a JSON object")
    return parsed


def read_pair_summaries(producer_path: Path, null_path: Path) -> dict[str, Any]:
    with h5py.File(producer_path, "r") as producer, h5py.File(null_path, "r") as null:
        producer_steps = step_name_map(producer["summary"])
        null_steps = step_name_map(null["summary"])
        shared_steps = sorted(set(producer_steps) & set(null_steps))
        if not shared_steps:
            raise ValueError("producer and clean-null summaries share no exact step index")
        common_step = max(shared_steps)
        producer_common = read_summary_row(producer["summary"][producer_steps[common_step]])
        null_common = read_summary_row(null["summary"][null_steps[common_step]])
        if not math.isclose(producer_common["time_s"], null_common["time_s"], rel_tol=0.0, abs_tol=TIME_TOL_S):
            raise ValueError(
                f"common step {common_step} time mismatch: "
                f"{producer_common['time_s']} vs {null_common['time_s']}"
            )
        producer_final_step = max(producer_steps)
        null_final_step = max(null_steps)
        return {
            "common_step": common_step,
            "common_time_s": producer_common["time_s"],
            "producer_first": read_summary_row(producer["summary"][producer_steps[min(producer_steps)]]),
            "null_first": read_summary_row(null["summary"][null_steps[min(null_steps)]]),
            "producer_common": producer_common,
            "null_common": null_common,
            "producer_final_step": producer_final_step,
            "null_final_step": null_final_step,
            "producer_final": read_summary_row(producer["summary"][producer_steps[producer_final_step]]),
            "null_final": read_summary_row(null["summary"][null_steps[null_final_step]]),
            "null_resolved_config": decode_resolved_config(null),
        }


def h5_path_from_row(row: dict[str, Any], input_root: Path) -> Path:
    value = row.get("h5_path")
    if not value:
        raise ValueError(f"{row.get('arm_id')}: collection row has no h5_path")
    return validate_input_path_within(input_root, str(value))


def generated_clean_config(config_root: Path, arm_id: str) -> dict[str, Any]:
    path = validate_input_path_within(config_root, Path("f1c_clean_kill_null") / f"{arm_id}.json")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise TypeError(f"{path}: config is not an object")
    return payload


def near_zero(value: float) -> bool:
    return math.isclose(float(value), 0.0, rel_tol=0.0, abs_tol=ZERO_TOL)


def near_one(value: float) -> bool:
    return math.isclose(float(value), 1.0, rel_tol=0.0, abs_tol=ZERO_TOL)


def config_contract(config: dict[str, Any], resolved: dict[str, Any]) -> dict[str, Any]:
    config_kill_rate = float(config.get("kill_rate_colicin", math.nan))
    resolved_kill_rate = float(resolved.get("kill_rate_colicin", math.nan))
    btub_values = [
        float(strain.get("receptor_expression", {}).get("BtuB", math.nan))
        for strain in config.get("initial_strains", [])
    ]
    return {
        "config_kill_rate_colicin": config_kill_rate,
        "resolved_kill_rate_colicin": resolved_kill_rate,
        "config_kill_rate_zero": near_zero(config_kill_rate),
        "resolved_kill_rate_zero": near_zero(resolved_kill_rate),
        "initial_strain_btub_values": btub_values,
        "btub_expression_preserved": bool(btub_values) and all(near_one(value) for value in btub_values),
    }


def validate_pair_metadata(clean_row: dict[str, Any], source_row: dict[str, Any]) -> None:
    arm_id = str(clean_row.get("arm_id"))
    benchmark = str(clean_row.get("benchmark_id"))
    if benchmark not in TARGET_TYPE_BY_BENCHMARK:
        raise ValueError(f"{arm_id}: unsupported benchmark {benchmark!r}")
    if clean_row.get("treatment") != "kill_null":
        raise ValueError(f"{arm_id}: treatment is not kill_null")
    if clean_row.get("clean_kill_null_method") != EXPECTED_METHOD:
        raise ValueError(f"{arm_id}: unexpected clean_kill_null_method")
    if source_row.get("treatment") != "cole2_producer":
        raise ValueError(f"{arm_id}: paired source treatment is not cole2_producer")
    if source_row.get("benchmark_id") != benchmark:
        raise ValueError(f"{arm_id}: paired source benchmark mismatch")
    if int(source_row.get("seed", -1)) != int(clean_row.get("seed", -2)):
        raise ValueError(f"{arm_id}: paired source seed mismatch")
    for label, row in (("clean", clean_row), ("producer", source_row)):
        if row.get("batch_status") != "SUCCEEDED":
            raise ValueError(f"{arm_id}: {label} batch status is {row.get('batch_status')!r}")
        if int(row.get("termination_reason_code", -1)) != 0:
            raise ValueError(f"{arm_id}: {label} termination_reason_code={row.get('termination_reason_code')}")
        if row.get("conservation_ok") is not True:
            raise ValueError(f"{arm_id}: {label} conservation check is not true")


def count_by_type(row: dict[str, Any], type_id: int) -> float:
    values = row.get("n_by_type", [])
    return float(values[type_id]) if len(values) > type_id else 0.0


def evaluate_pair(
    clean_row: dict[str, Any],
    source_row: dict[str, Any],
    *,
    input_root: Path,
    config_root: Path,
) -> dict[str, Any]:
    validate_pair_metadata(clean_row, source_row)
    arm_id = str(clean_row["arm_id"])
    benchmark = str(clean_row["benchmark_id"])
    target_type = TARGET_TYPE_BY_BENCHMARK[benchmark]
    clean_h5 = h5_path_from_row(clean_row, input_root)
    source_h5 = h5_path_from_row(source_row, input_root)
    config = generated_clean_config(config_root, arm_id)
    summaries = read_pair_summaries(source_h5, clean_h5)
    contract = config_contract(config, summaries["null_resolved_config"])

    producer_count = count_by_type(summaries["producer_common"], target_type)
    null_count = count_by_type(summaries["null_common"], target_type)
    producer_scored = max(1.0, producer_count)
    null_scored = max(1.0, null_count)
    delta = math.log10(producer_scored / null_scored)
    null_final_kills = float(summaries["null_final"]["cumulative_mortality_colicin"])
    producer_final_kills = float(summaries["producer_final"]["cumulative_mortality_colicin"])
    null_zero_kills = near_zero(null_final_kills)
    contract_passed = (
        null_zero_kills
        and contract["config_kill_rate_zero"]
        and contract["resolved_kill_rate_zero"]
        and contract["btub_expression_preserved"]
    )
    return {
        "arm_id": arm_id,
        "paired_cole2_producer_arm_id": str(source_row["arm_id"]),
        "benchmark_id": benchmark,
        "seed": int(clean_row["seed"]),
        "group_label": str(clean_row.get(GROUP_FIELD_BY_BENCHMARK[benchmark], "unknown")),
        "target_type_id": target_type,
        "common_step": int(summaries["common_step"]),
        "common_time_s": float(summaries["common_time_s"]),
        "producer_final_step": int(summaries["producer_final_step"]),
        "clean_null_final_step": int(summaries["null_final_step"]),
        "producer_target_count_common": producer_count,
        "clean_null_target_count_common": null_count,
        "producer_scored_count": producer_scored,
        "clean_null_scored_count": null_scored,
        "producer_minus_clean_null_log10_decades": delta,
        "producer_final_colicin_kills": producer_final_kills,
        "clean_null_final_colicin_kills": null_final_kills,
        "clean_null_zero_kills": null_zero_kills,
        "producer_final_sos_inductions": float(summaries["producer_final"]["cumulative_sos_inductions"]),
        "clean_null_final_sos_inductions": float(summaries["null_final"]["cumulative_sos_inductions"]),
        **contract,
        "clean_null_contract_passed": contract_passed,
    }


def summarize_group(rows: list[dict[str, Any]], *, n_bootstrap: int, bootstrap_seed: int) -> dict[str, Any]:
    deltas = [float(row["producer_minus_clean_null_log10_decades"]) for row in rows]
    arr = np.asarray(deltas, dtype=np.float64)
    return {
        "n_pairs": len(rows),
        "median_log10_decades": float(np.median(arr)),
        "mean_log10_decades": float(np.mean(arr)),
        "min_log10_decades": float(np.min(arr)),
        "max_log10_decades": float(np.max(arr)),
        "bootstrap_log10_ci95": bootstrap_ci(arr, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed),
        "positive_advantage_wilson_ci95": wilson_ci(int(np.sum(arr > 0.0)), len(rows)),
        "producer_total_colicin_kills": float(sum(row["producer_final_colicin_kills"] for row in rows)),
        "clean_null_total_colicin_kills": float(sum(row["clean_null_final_colicin_kills"] for row in rows)),
        "pairs_with_producer_kills": sum(1 for row in rows if not near_zero(row["producer_final_colicin_kills"])),
        "all_clean_null_zero_kills": all(bool(row["clean_null_zero_kills"]) for row in rows),
    }


def summarize_pairs(
    pairs: list[dict[str, Any]],
    *,
    n_bootstrap: int,
    bootstrap_seed: int,
) -> dict[str, Any]:
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in pairs:
        grouped.setdefault((str(row["benchmark_id"]), str(row["group_label"])), []).append(row)
    return {
        f"{benchmark}:{label}": summarize_group(rows, n_bootstrap=n_bootstrap, bootstrap_seed=bootstrap_seed)
        for (benchmark, label), rows in sorted(grouped.items())
    }


def evaluate_clean_kill_null_closure(
    *,
    f1c_collection: str | Path,
    source_collection: str | Path,
    config_root: str | Path,
    input_root: str | Path,
    expected_pairs: int = 100,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20271225,
) -> dict[str, Any]:
    f1c_rows = load_collection_rows(f1c_collection)
    source_rows = load_collection_rows(source_collection)
    clean_rows = [
        row
        for row in f1c_rows
        if row.get("sub_wave") == F1C_CLEAN_SUB_WAVE and row.get("clean_kill_null_method") == EXPECTED_METHOD
    ]
    source_by_id = {str(row.get("arm_id")): row for row in source_rows}
    pairs: list[dict[str, Any]] = []
    missing_pair_ids: list[str] = []
    for clean_row in clean_rows:
        paired_id = str(clean_row.get("paired_cole2_producer_arm_id", ""))
        source_row = source_by_id.get(paired_id)
        if source_row is None:
            missing_pair_ids.append(paired_id or str(clean_row.get("arm_id")))
            continue
        pairs.append(
            evaluate_pair(
                clean_row,
                source_row,
                input_root=Path(input_root),
                config_root=Path(config_root),
            )
        )

    contract = {
        "expected_pair_count": int(expected_pairs),
        "observed_clean_null_rows": len(clean_rows),
        "evaluated_pair_count": len(pairs),
        "missing_pair_ids": missing_pair_ids,
        "pairing_complete": len(clean_rows) == expected_pairs and len(pairs) == expected_pairs and not missing_pair_ids,
        "all_clean_null_zero_kills": all(bool(row["clean_null_zero_kills"]) for row in pairs) and len(pairs) == expected_pairs,
        "all_config_kill_rates_zero": all(bool(row["config_kill_rate_zero"]) for row in pairs) and len(pairs) == expected_pairs,
        "all_resolved_kill_rates_zero": all(bool(row["resolved_kill_rate_zero"]) for row in pairs) and len(pairs) == expected_pairs,
        "all_btub_expression_preserved": all(bool(row["btub_expression_preserved"]) for row in pairs) and len(pairs) == expected_pairs,
    }
    contract["clean_null_contract_passed"] = all(
        bool(contract[key])
        for key in (
            "pairing_complete",
            "all_clean_null_zero_kills",
            "all_config_kill_rates_zero",
            "all_resolved_kill_rates_zero",
            "all_btub_expression_preserved",
        )
    )
    return {
        "schema": "wave_f1c_clean_kill_null_closure.v1",
        "comparison": "same-seed original cole2_producer versus F1c clean kill_null at exact shared final common summary step",
        "scoring": "max(1, target_type_count) pseudocount, matching the Wave F1 COL-01/COL-04 evaluator convention",
        "target_type_by_benchmark": TARGET_TYPE_BY_BENCHMARK,
        "contract": contract,
        "operational_passed": bool(contract["clean_null_contract_passed"]),
        "grouped_results": summarize_pairs(pairs, n_bootstrap=n_bootstrap, bootstrap_seed=bootstrap_seed),
        "pairs": pairs,
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    payload = evaluate_clean_kill_null_closure(
        f1c_collection=args.f1c_collection,
        source_collection=args.source_collection,
        config_root=args.config_root,
        input_root=args.input_root,
        expected_pairs=args.expected_pairs,
        n_bootstrap=args.n_bootstrap,
        bootstrap_seed=args.bootstrap_seed,
    )
    write_text_file(args.output, dumps_strict_json(payload), allow_external=True)
    print(
        json.dumps(
            {
                "operational_passed": payload["operational_passed"],
                "evaluated_pair_count": payload["contract"]["evaluated_pair_count"],
                "group_count": len(payload["grouped_results"]),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0 if payload["operational_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
