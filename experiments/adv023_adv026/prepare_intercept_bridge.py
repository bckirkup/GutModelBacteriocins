#!/usr/bin/env python3
"""Generate the bounded ADV-023 cross-physics bridge packages.

The generated inputs intentionally leave `metabolism.yield_carbon` absent.  The
locked image resolves PR #529's shipped default while the archived pre-#529
readouts resolve the legacy default; pinning the key would destroy the bridge.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "spec14_sec8"))
import prepare as sec8_prepare
import prepare_workstream2 as ws2_prepare

sys.path.insert(0, str(REPO / "experiments" / "prophage_biocontainment"))
from design import build_factorial_config
from gut_ibm_tools.path_utils import prepare_output_directory

WS2A_PACKAGE = "adv023_workstream2a_locked_cpu_bridge"
PROPHAGE_PACKAGE = "adv023_prophage_locked_gpu_bridge"
BRIDGE_SEEDS_10 = list(range(20261211, 20261221))
BRIDGE_SEEDS_5 = list(range(20261211, 20261216))
INHERITED_PHYSICS_KEYS = (
    "metabolism.yield_carbon",
    "yield_carbon",
    "metabolism.acid_inhibition_Ki",
    "acid_inhibition_Ki",
    "layer3.reattach_p0",
    "reattach_p0",
    "layer2.bloom_factor",
    "bloom_factor",
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, default=ROOT / "generated")
    return parser.parse_args(argv)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")


def validate_inherited_physics(cfg: dict[str, Any]) -> None:
    present = [key for key in INHERITED_PHYSICS_KEYS if key in cfg]
    if present:
        raise ValueError(f"bridge input pins inherited physics keys: {present}")


def emit_job(jobs_root: Path, index: int, cfg: dict[str, Any], metadata: dict[str, Any]) -> dict[str, Any]:
    validate_inherited_physics(cfg)
    job_dir = prepare_output_directory(jobs_root / str(index))
    cfg = dict(cfg)
    cfg["hdf5_file"] = str(job_dir / "output.h5")
    input_path = job_dir / "input.json"
    write_json(input_path, cfg)
    row = {
        "array_index": index,
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        **metadata,
    }
    write_json(job_dir / "arm_metadata.json", row)
    return row


def finish_package(package_dir: Path, package: str, rows: list[dict[str, Any]], extra: dict[str, Any]) -> None:
    manifest = {
        "package": package,
        "array_size": len(rows),
        "arms": rows,
        "physics_key_policy": "inherited_not_pinned",
        **extra,
    }
    write_json(package_dir / "manifest.json", manifest)
    print(json.dumps({"package": package, "array_size": len(rows), "path": str(package_dir)}, sort_keys=True))


def ws2a_rows() -> list[tuple[dict[str, Any], dict[str, Any]]]:
    rows: list[tuple[dict[str, Any], dict[str, Any]]] = []

    def add(cell: str, effective_b12: float, sos_mode: str, treatment: str, seed: int) -> None:
        corrinoid_total = ws2_prepare.FECAL_CORRINOID_TOTAL
        free_fraction = 0.1
        analog_ratio = corrinoid_total * free_fraction / effective_b12
        cfg = sec8_prepare.build_arm_config(
            "vitro_chemostat",
            treatment,
            seed,
            b12_growth_essential=False,
            b12_free_fraction=free_fraction,
            corrinoid_analog_kd_ratio=analog_ratio,
            plasmid_cost_per_locus=0.003,
            sos_mode=sos_mode,
        )
        cfg["b12.initial_conc"] = corrinoid_total
        cfg["carbon.boundary_conc"] = 5.0e-3
        cfg["total_time"] = 86400.0
        metadata = {
            "arm": f"ws2a_locked_{cell}_{treatment}_s{seed}",
            "cell": cell,
            "treatment": treatment,
            "seed": seed,
            "assay": "vitro_chemostat",
            "sos_mode": sos_mode,
            "effective_b12_mol_m3": effective_b12,
            "corrinoid_analog_kd_ratio": analog_ratio,
            "physics_arm": "locked_pr529_6808235",
            "comparison_baseline": "pr530_13041bba_legacy_physics",
            "matched_baseline_total_time_s": 86400.0,
        }
        cfg["_workstream2"] = dict(metadata)
        rows.append((cfg, metadata))

    for seed in BRIDGE_SEEDS_10:
        for treatment in ("producer", "kill_null", "null"):
            add("eff1pM", 1.0e-9, "legacy", treatment, seed)
        for treatment in ("producer", "kill_null"):
            add("eff3nM", 3.0e-6, "legacy", treatment, seed)
            add("eff44p3nM", 44.3e-6, "legacy", treatment, seed)
            add("eff1pM_nutrient_hetero60", 1.0e-9, "nutrient_hetero60", treatment, seed)
    return rows


def prophage_rows() -> list[tuple[dict[str, Any], dict[str, Any]]]:
    rows: list[tuple[dict[str, Any], dict[str, Any]]] = []

    def add(physical_regime: str, toxin_arm: str, seed: int) -> None:
        cfg, meta = build_factorial_config(
            community="murine_monoxenic",
            physical_regime=physical_regime,
            b12_label="1pM",
            producer_state="inducible_lysogen",
            toxin_arm=toxin_arm,
            seed=seed,
            local_diagnostic=False,
        )
        metadata = {
            **meta,
            "arm": f"prophage_locked_{physical_regime}_{toxin_arm}_s{seed}",
            "physics_arm": "locked_pr529_6808235",
            "comparison_baseline": "archived_pre_pr529_paired_snapshots",
        }
        rows.append((cfg, metadata))

    for seed in BRIDGE_SEEDS_10:
        for toxin_arm in ("null", "cole2", "cole2_kill_null"):
            add("vitro", toxin_arm, seed)
    for seed in BRIDGE_SEEDS_5:
        for toxin_arm in ("null", "cole2", "cole2_kill_null"):
            add("vivo", toxin_arm, seed)
    return rows


def write_package(output_root: Path, dirname: str, package: str, planned: list[tuple[dict[str, Any], dict[str, Any]]], extra: dict[str, Any]) -> None:
    package_dir = prepare_output_directory(output_root / dirname)
    if any(package_dir.iterdir()):
        raise FileExistsError(f"refusing to reuse non-empty package directory: {package_dir}")
    jobs_root = prepare_output_directory(package_dir / "jobs")
    rows = [emit_job(jobs_root, index, cfg, metadata) for index, (cfg, metadata) in enumerate(planned)]
    finish_package(package_dir, package, rows, extra)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_root = prepare_output_directory(args.output_root)
    write_package(
        output_root,
        "ws2a_locked_package",
        WS2A_PACKAGE,
        ws2a_rows(),
        {
            "paired_seed_count": 10,
            "seeds": BRIDGE_SEEDS_10,
            "null_sharing": "eff1pM legacy null is reused across corrinoid cells because b12_growth_essential=false",
            "expected_arm_count": 90,
        },
    )
    write_package(
        output_root,
        "prophage_locked_package",
        PROPHAGE_PACKAGE,
        prophage_rows(),
        {
            "vitro_paired_seed_count": 10,
            "vivo_paired_seed_count": 5,
            "vitro_seeds": BRIDGE_SEEDS_10,
            "vivo_seeds": BRIDGE_SEEDS_5,
            "expected_arm_count": 45,
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
