#!/usr/bin/env python3
"""Generate the investigator-authorized prioritized 20-seed core package.

The package is deliberately narrower than the full 288-cell x 20-seed
factorial: all vitro core cells, acute-SOS probes, the reduced vivo core, and
the targeted sublethal-DNase vivo probe.  It is experiment tooling only and
changes no shipped C++ defaults.
"""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path
from typing import Any

from design import (
    DEFAULT_FACTORIAL_TOXIN_ARMS,
    STRESS_BOUNDS,
    build_factorial_config,
    build_stress_probe_config,
)
from gut_ibm_tools.path_utils import prepare_output_directory
from prepare import INPUT_JSON, OUTPUT_H5, render_json, write_rendered_json

ROOT = Path(__file__).resolve().parent
DEFAULT_SEEDS = list(range(20261211, 20261231))
ARM_METADATA_JSON = "arm_metadata.json"
AWS_REGION = "us-east-1"
PACKAGE = "spec14_prophage_biocontainment_prioritized_core_20seed"
VITRO_PRODUCER_STATES = ["susceptible", "inducible_lysogen", "cryptic_only", "phage_immune_control"]
VIVO_PRODUCER_STATES = ["susceptible", "inducible_lysogen", "phage_immune_control"]
VIVO_TOXIN_ARMS = ["null", "cole2", "cole2_kill_null", "cole1", "cole1_kill_null"]
COMMUNITIES = ["human_commensal", "murine_monoxenic"]
B12_LABELS = ["1pM", "1uM"]
STRESS_PROBES = list(STRESS_BOUNDS)
SHARD_ORDER = ["vivo_core", "vivo_targeted_sublethal", "vitro_core", "acute_sos_probes"]
EXPECTED_SHARD_SIZES = {
    "vitro_core": 2880,
    "acute_sos_probes": 80,
    "vivo_core": 1200,
    "vivo_targeted_sublethal": 40,
}


def git_head() -> str:
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT.parents[1], text=True,
    ).strip()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "core_factorial_package")
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    parser.add_argument("--omit-targeted-sublethal", action="store_true")
    return parser.parse_args(argv)


def validate_seeds(seeds: list[int]) -> None:
    if len(seeds) != 20:
        raise ValueError(f"prioritized core requires exactly 20 paired seeds, got {len(seeds)}")
    if len(set(seeds)) != len(seeds):
        raise ValueError("paired seeds must be unique")


def arm_name(meta: dict[str, Any], seed: int) -> str:
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{seed}"
    )


def factorial_rows(
    *,
    community: str,
    physical_regime: str,
    b12_label: str,
    producer_state: str,
    toxin_arm: str,
    seeds: list[int],
) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    rows = []
    for seed in seeds:
        cfg, meta = build_factorial_config(
            community=community,
            physical_regime=physical_regime,
            b12_label=b12_label,
            producer_state=producer_state,
            toxin_arm=toxin_arm,
            seed=seed,
            local_diagnostic=False,
            operating_point_version="v2_locked",
        )
        rows.append((arm_name(meta, seed), cfg, meta))
    return rows


def vitro_core_plan(seeds: list[int]) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    planned = []
    for community in COMMUNITIES:
        for b12_label in B12_LABELS:
            for producer_state in VITRO_PRODUCER_STATES:
                for toxin_arm in DEFAULT_FACTORIAL_TOXIN_ARMS:
                    planned.extend(factorial_rows(
                        community=community,
                        physical_regime="vitro",
                        b12_label=b12_label,
                        producer_state=producer_state,
                        toxin_arm=toxin_arm,
                        seeds=seeds,
                    ))
    return planned


def vivo_core_plan(seeds: list[int]) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    planned = []
    for community in COMMUNITIES:
        for b12_label in B12_LABELS:
            for producer_state in VIVO_PRODUCER_STATES:
                for toxin_arm in VIVO_TOXIN_ARMS:
                    planned.extend(factorial_rows(
                        community=community,
                        physical_regime="vivo",
                        b12_label=b12_label,
                        producer_state=producer_state,
                        toxin_arm=toxin_arm,
                        seeds=seeds,
                    ))
    return planned


def targeted_sublethal_plan(seeds: list[int]) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    planned = []
    for community in COMMUNITIES:
        planned.extend(factorial_rows(
            community=community,
            physical_regime="vivo",
            b12_label="1pM",
            producer_state="inducible_lysogen",
            toxin_arm="cole2_sublethal_dnase",
            seeds=seeds,
        ))
    return planned


def stress_probe_plan(seeds: list[int]) -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    planned = []
    for stress_name in STRESS_PROBES:
        for seed in seeds:
            cfg, meta = build_stress_probe_config(stress_name=stress_name, seed=seed)
            planned.append((f"stress_{stress_name}_s{seed}", cfg, meta))
    return planned


def write_shard(
    root: Path,
    shard_name: str,
    planned: list[tuple[str, dict[str, Any], dict[str, Any]]],
) -> dict[str, Any]:
    jobs = prepare_output_directory(root / shard_name / "jobs")
    rows = []
    for index, (name, cfg, meta) in enumerate(planned):
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = OUTPUT_H5
        write_rendered_json(job_dir / INPUT_JSON, render_json(cfg))
        write_rendered_json(job_dir / ARM_METADATA_JSON, render_json(meta))
        rows.append({
            "array_index": index,
            "arm": name,
            "seed": int(cfg["seed"]),
            "kind": "stress_probe" if shard_name == "acute_sos_probes" else "factorial",
            "shard": shard_name,
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    return {
        "name": shard_name,
        "array_size": len(rows),
        "arms": rows,
    }


def planned_shards(args: argparse.Namespace) -> dict[str, list[tuple[str, dict[str, Any], dict[str, Any]]]]:
    shards = {
        "vitro_core": vitro_core_plan(args.seeds),
        "acute_sos_probes": stress_probe_plan(args.seeds),
        "vivo_core": vivo_core_plan(args.seeds),
        "vivo_targeted_sublethal": [] if args.omit_targeted_sublethal else targeted_sublethal_plan(args.seeds),
    }
    for name, expected in EXPECTED_SHARD_SIZES.items():
        if name == "vivo_targeted_sublethal" and args.omit_targeted_sublethal:
            continue
        if len(shards[name]) != expected:
            raise AssertionError(f"{name} planned {len(shards[name])} arms, expected {expected}")
    return shards


def validate_no_scope_drift(shards: dict[str, dict[str, Any]]) -> None:
    for shard in shards.values():
        for arm in shard["arms"]:
            if arm.get("prophage_scope_conjugation") != 0:
                raise ValueError(f"{arm['arm']} lost prophage_scope_conjugation=0")
            if arm.get("prophage_scope_transduction") != "unmodeled":
                raise ValueError(f"{arm['arm']} lost prophage_scope_transduction=unmodeled")
            if shard["name"] == "vitro_core" and arm["toxin_arm"] == "cole2_sublethal_dnase":
                raise ValueError("optional sublethal probe leaked into vitro core")
            if shard["name"] == "vivo_core" and (
                arm["producer_state"] == "cryptic_only" or arm["toxin_arm"] not in VIVO_TOXIN_ARMS
            ):
                raise ValueError(f"unauthorized vivo core arm: {arm['arm']}")
            if shard["name"] == "vivo_targeted_sublethal" and not (
                arm["toxin_arm"] == "cole2_sublethal_dnase"
                and arm["b12_label"] == "1pM"
                and arm["producer_state"] == "inducible_lysogen"
            ):
                raise ValueError(f"targeted vivo probe scope drift: {arm['arm']}")


def write_package(args: argparse.Namespace) -> dict[str, Any]:
    validate_seeds(args.seeds)
    out = prepare_output_directory(args.output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty core package directory: {out}")
    plans = planned_shards(args)
    shards = {
        name: write_shard(out, name, plans[name])
        for name in SHARD_ORDER
        if plans[name]
    }
    validate_no_scope_drift(shards)
    total = sum(shard["array_size"] for shard in shards.values())
    manifest = {
        "package": PACKAGE,
        "execution_source_sha": git_head(),
        "aws_region": AWS_REGION,
        "authorization": "investigator_authorized_prioritized_20_seed_core_not_full_288x20",
        "full_288x20_factorial_authorized": False,
        "optional_targeted_vivo_probe_included": not args.omit_targeted_sublethal,
        "shipped_cpp_defaults_changed": False,
        "paired_seed_count": len(args.seeds),
        "array_size": total,
        "shard_order": list(shards),
        "authorized_scope": {
            "vitro_core": {
                "communities": COMMUNITIES,
                "b12_levels": B12_LABELS,
                "producer_states": VITRO_PRODUCER_STATES,
                "toxin_arms": list(DEFAULT_FACTORIAL_TOXIN_ARMS),
                "arm_count": EXPECTED_SHARD_SIZES["vitro_core"],
            },
            "acute_sos_probes": {
                "stress_probes": STRESS_PROBES,
                "arm_count": EXPECTED_SHARD_SIZES["acute_sos_probes"],
            },
            "vivo_core": {
                "communities": COMMUNITIES,
                "b12_levels": B12_LABELS,
                "producer_states": VIVO_PRODUCER_STATES,
                "omitted_redundant_producer_state": "cryptic_only",
                "toxin_arms": VIVO_TOXIN_ARMS,
                "arm_count": EXPECTED_SHARD_SIZES["vivo_core"],
            },
            "vivo_targeted_sublethal": {
                "toxin_arm": "cole2_sublethal_dnase",
                "communities": COMMUNITIES,
                "b12_levels": ["1pM"],
                "producer_states": ["inducible_lysogen"],
                "arm_count": 0 if args.omit_targeted_sublethal else EXPECTED_SHARD_SIZES["vivo_targeted_sublethal"],
            },
        },
        "checkpoint_policy": {
            "restart_interval_steps": 60,
            "checkpoint_interval_seconds": 300,
            "checkpoint_archive_interval_steps": 1440,
            "checkpoint_retain_newest_k": 2,
        },
        "shards": shards,
    }
    write_rendered_json(out / "manifest.json", render_json(manifest))
    return manifest


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args)
    sizes = {name: shard["array_size"] for name, shard in manifest["shards"].items()}
    print(f"wrote prioritized core package: array_size={manifest['array_size']} shards={sizes}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
