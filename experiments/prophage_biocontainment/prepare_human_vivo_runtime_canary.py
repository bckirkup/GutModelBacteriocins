#!/usr/bin/env python3
"""Generate the bounded 12-arm human-vivo locked-physics runtime canary.

The canary measures human_commensal/vivo_core GPU runtime on the Core v2
re-anchored operating point before any larger core submission.  It is not the
4,200-arm prioritized core and carries no authorization for that campaign.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))

from adv023_physics_canary.physics_pins import missing_or_mismatched_pins
from design import B12_LEVELS, VIVO_REANCHORED_OPERATING_POINT, build_factorial_config
from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file
from prepare import INPUT_JSON, OUTPUT_H5, render_json, write_rendered_json

PACKAGE = "spec14_prophage_biocontainment_human_vivo_runtime_canary"
COMPACT_MANIFEST = "HUMAN_VIVO_RUNTIME_CANARY_MANIFEST.json"
ARM_METADATA_JSON = "arm_metadata.json"
AWS_REGION = "us-east-1"
SEEDS = [20261211, 20261212]
B12_LABELS = ["1pM", "1uM"]
TOXIN_ARMS = ["null", "cole2", "cole1"]
COMMUNITY = "human_commensal"
PHYSICAL_REGIME = "vivo"
PRODUCER_STATE = "inducible_lysogen"
EXPECTED_ARRAY_SIZE = 12


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "human_vivo_runtime_canary_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    return parser.parse_args(argv)


def arm_name(meta: dict[str, Any], seed: int) -> str:
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{seed}"
    )


def planned_rows() -> list[tuple[str, dict[str, Any], dict[str, Any]]]:
    rows = []
    for b12_label in B12_LABELS:
        for toxin_arm in TOXIN_ARMS:
            for seed in SEEDS:
                cfg, meta = build_factorial_config(
                    community=COMMUNITY,
                    physical_regime=PHYSICAL_REGIME,
                    b12_label=b12_label,
                    producer_state=PRODUCER_STATE,
                    toxin_arm=toxin_arm,
                    seed=seed,
                    local_diagnostic=False,
                    operating_point_version="v2_locked",
                )
                rows.append((arm_name(meta, seed), cfg, meta))
    if len(rows) != EXPECTED_ARRAY_SIZE:
        raise AssertionError(f"human-vivo runtime canary planned {len(rows)} arms, expected {EXPECTED_ARRAY_SIZE}")
    return rows


def close(actual: Any, expected: float) -> bool:
    return isinstance(actual, (int, float)) and math.isclose(float(actual), expected, rel_tol=0.0, abs_tol=1e-15)


def validate_input(cfg: dict[str, Any], meta: dict[str, Any], name: str) -> None:
    problems = missing_or_mismatched_pins(cfg, physical_regime="vivo")
    if problems:
        raise ValueError(f"{name}: locked physics pins drifted: {problems}")
    expected_transfer = VIVO_REANCHORED_OPERATING_POINT["epithelial_transfer_coeff_m_per_s"]
    if not close(cfg.get("carbon.epithelial_transfer_coeff"), expected_transfer):
        raise ValueError(f"{name}: vivo carbon transfer coefficient drifted")
    if meta.get("operating_point_version") != "v2_locked":
        raise ValueError(f"{name}: operating point version drifted")
    if meta.get("community_context") != COMMUNITY or meta.get("physical_regime") != PHYSICAL_REGIME:
        raise ValueError(f"{name}: community/regime drifted")
    if meta.get("producer_state") != PRODUCER_STATE:
        raise ValueError(f"{name}: producer state drifted")
    if cfg.get("prophage", {}).get("enabled") is not True:
        raise ValueError(f"{name}: explicit FixProphage config missing")


def write_package(output_dir: Path, compact_path: Path) -> dict[str, Any]:
    out = prepare_output_directory(output_dir)
    if any(out.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty human-vivo runtime canary directory: {out}")
    jobs = prepare_output_directory(out / "jobs")
    rows = []
    for index, (name, cfg, meta) in enumerate(planned_rows()):
        validate_input(cfg, meta, name)
        job_dir = prepare_output_directory(jobs / str(index))
        cfg["hdf5_file"] = OUTPUT_H5
        write_rendered_json(job_dir / INPUT_JSON, render_json(cfg))
        write_rendered_json(job_dir / ARM_METADATA_JSON, render_json(meta))
        rows.append({
            "array_index": index,
            "arm": name,
            "seed": int(cfg["seed"]),
            "kind": "factorial",
            "input_sha256": hashlib.sha256((job_dir / INPUT_JSON).read_bytes()).hexdigest(),
            **meta,
        })
    digest = hashlib.sha256()
    for row in rows:
        digest.update(f"{row['array_index']}:{row['input_sha256']}\n".encode())
    manifest = {
        "package": PACKAGE,
        "execution_source_sha": git_head(),
        "aws_region": AWS_REGION,
        "array_size": len(rows),
        "paired_seed_count": len(SEEDS),
        "seeds": SEEDS,
        "community_context": COMMUNITY,
        "physical_regime": PHYSICAL_REGIME,
        "producer_state": PRODUCER_STATE,
        "b12_levels": B12_LABELS,
        "b12_effective_free_mol_m3": {label: B12_LEVELS[label] for label in B12_LABELS},
        "toxin_arms": TOXIN_ARMS,
        "operating_point_version": "v2_locked",
        "carbon_epithelial_transfer_coeff_m_per_s": VIVO_REANCHORED_OPERATING_POINT["epithelial_transfer_coeff_m_per_s"],
        "authorization": "authorized_bounded_12_arm_human_vivo_runtime_canary_only",
        "full_factorial_authorized": False,
        "full_288x20_factorial_authorized": False,
        "full_4200_arm_prioritized_core_authorized": False,
        "stop_after_canary": True,
        "purpose": "measure locked-physics human-vivo GPU-hours per arm before any larger core launch",
        "input_inventory_sha256": digest.hexdigest(),
        "arms": rows,
    }
    write_rendered_json(out / "manifest.json", render_json(manifest))
    manifest_hash = hashlib.sha256((out / "manifest.json").read_bytes()).hexdigest()
    compact = {key: value for key, value in manifest.items() if key != "arms"}
    compact.update({
        "compact_manifest": True,
        "full_manifest_sha256": manifest_hash,
        "raw_hdf5_committed": False,
        "full_package_path_is_regenerable": "human_vivo_runtime_canary_package/ (ignored; regenerate deterministically at execution_source_sha)",
    })
    write_text_file(compact_path, json.dumps(compact, indent=1, sort_keys=True) + "\n", allow_external=True)
    return manifest


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = write_package(args.output_dir, args.compact_manifest)
    print(json.dumps({
        "package": manifest["package"],
        "array_size": manifest["array_size"],
        "input_inventory_sha256": manifest["input_inventory_sha256"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
