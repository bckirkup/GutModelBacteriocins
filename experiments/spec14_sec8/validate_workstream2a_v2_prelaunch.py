#!/usr/bin/env python3
"""Fail-closed dry-run validation for the WS2A Confirmation v2 package."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "experiments"))
sys.path.append(str(REPO / "experiments/prophage_biocontainment"))

import prelaunch_aws
from adv023_physics_canary.physics_pins import missing_or_mismatched_pins
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare import CARBON_BOUNDARY_KEY
from prepare_workstream2a_v2 import (
    CARRIAGE_COST,
    COMPACT_MANIFEST,
    DILUTION_PER_H,
    GROUPB_BURST_SIZE,
    GROUPB_PROTEASE_HALF_LIFE,
    HORIZON_S,
    LOW_IRON,
    PACKAGE,
    SEEDS,
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-dir", type=Path, default=ROOT / "workstream2a_v2_package")
    parser.add_argument("--compact-manifest", type=Path, default=ROOT / COMPACT_MANIFEST)
    parser.add_argument("--output-json", type=Path, default=ROOT / "WORKSTREAM2A_V2_PRELAUNCH_VALIDATION.json")
    parser.add_argument("--output-md", type=Path, default=ROOT / "WORKSTREAM2A_V2_PRELAUNCH.md")
    parser.add_argument("--skip-aws", action="store_true", help="skip AWS Batch queue/CE dry-run validation")
    return parser.parse_args(argv)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def expect(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def close(actual: Any, expected: float) -> bool:
    return isinstance(actual, (int, float)) and math.isclose(float(actual), expected, rel_tol=0.0, abs_tol=1e-15)


def validate_groupb_lock(row: dict[str, Any], cfg: dict[str, Any], errors: list[str]) -> None:
    arm = str(row["arm"])
    expect(cfg.get("fixes") == ["metabolism", "bacteriocin", "receptor", "prophage", "mechanics"], f"{arm}: explicit FixProphage fix ordering drifted", errors)
    expect(close(cfg.get("sos_basal_rate"), 0.0), f"{arm}: exogenous SOS probe is nonzero", errors)
    expect(close(cfg.get("sos_lysis_prob"), 0.0), f"{arm}: SOS lysis probability is nonzero", errors)
    prophage = cfg.get("prophage")
    expect(isinstance(prophage, dict) and prophage.get("enabled") is True, f"{arm}: prophage block missing/disabled", errors)
    if isinstance(prophage, dict):
        expect(close(prophage.get("lysogen_prevalence_init"), 0.0), f"{arm}: global lysogen prevalence is not zero", errors)
        expect(close(prophage.get("damage_stimulus"), 0.0), f"{arm}: exogenous prophage damage stimulus is nonzero", errors)
    producer = cfg.get("initial_strains", [{}])[0]
    expect(close(producer.get("lysogen_prevalence"), 1.0), f"{arm}: producer/control founder is not fully lysogenized", errors)
    expect(close(producer.get("active_inducible_fraction"), 1.0), f"{arm}: producer/control lysogen is not fully inducible", errors)
    overrides = cfg.get("plasmid_overrides", {})
    for plasmid in ("ColIa", "ColB"):
        override = overrides.get(plasmid, {})
        expect(override.get("release_mode") == "phage_lysis", f"{arm}: {plasmid} release mode drifted", errors)
        expect(close(override.get("burst_size"), GROUPB_BURST_SIZE), f"{arm}: {plasmid} burst size drifted", errors)
        expect(close(override.get("protease_half_life"), GROUPB_PROTEASE_HALF_LIFE), f"{arm}: {plasmid} protease half-life drifted", errors)


def validate_rows(manifest: dict[str, Any], package_dir: Path, errors: list[str]) -> dict[str, Any]:
    rows = manifest.get("arms", [])
    expect(len(rows) == 280, f"expected 280 rows, found {len(rows)}", errors)
    indexes = sorted(int(row.get("array_index", -1)) for row in rows)
    expect(indexes == list(range(len(rows))), "array indexes are not contiguous from zero", errors)
    expect(len({row.get("arm") for row in rows}) == len(rows), "duplicate arm names", errors)
    block_counts = Counter(row.get("confirmation_block") for row in rows)
    expected_counts = {
        "corrinoid_bridge_legacy": 140,
        "sos_timing_attenuation": 40,
        "lowiron_receptor_specificity": 100,
    }
    expect(dict(block_counts) == expected_counts, f"block counts drifted: {dict(block_counts)}", errors)
    pairing: dict[tuple[str, str, str], set[int]] = defaultdict(set)
    pin_mismatches = 0
    input_hash_mismatches = 0
    input_rows = 0
    for row in rows:
        index = int(row["array_index"])
        input_path = validate_input_path(package_dir / "jobs" / str(index) / "input.json")
        cfg = read_json(input_path)
        input_rows += 1
        digest = hashlib.sha256(input_path.read_bytes()).hexdigest()
        if digest != row.get("input_sha256"):
            input_hash_mismatches += 1
        if missing_or_mismatched_pins(cfg, physical_regime="vitro_chemostat"):
            pin_mismatches += 1
        for key, expected in (
            (CARBON_BOUNDARY_KEY, 5.0e-3),
            ("total_time", HORIZON_S),
            ("culture.dilution_rate", DILUTION_PER_H / 3600.0),
            ("metabolism.plasmid_cost_per_locus", CARRIAGE_COST),
        ):
            expect(close(cfg.get(key), expected), f"{row['arm']}: {key}={cfg.get(key)!r} expected {expected!r}", errors)
        expect(cfg.get("metabolism.b12_growth_essential") is False, f"{row['arm']}: B12 growth essential drifted", errors)
        if row.get("confirmation_block") == "lowiron_receptor_specificity":
            expect(close(cfg.get("iron.initial_conc"), LOW_IRON), f"{row['arm']}: low-iron concentration drifted", errors)
            validate_groupb_lock(row, cfg, errors)
        else:
            expect("prophage" not in cfg, f"{row['arm']}: prophage lock leaked outside the low-iron block", errors)
        pairing[(str(row.get("confirmation_block")), str(row.get("effective_b12_label")), str(row.get("treatment")))].add(int(row.get("seed", -1)))
    expect(pin_mismatches == 0, f"{pin_mismatches}/{input_rows} inputs have missing/mismatched locked physics pins", errors)
    expect(input_hash_mismatches == 0, f"{input_hash_mismatches}/{input_rows} input hashes do not match manifest", errors)
    bad_seed_sets = {str(key): sorted(seeds) for key, seeds in pairing.items() if seeds != set(SEEDS)}
    expect(not bad_seed_sets, f"unpaired/incomplete seed sets: {list(bad_seed_sets)[:3]}", errors)
    return {
        "rows": input_rows,
        "block_counts": dict(block_counts),
        "paired_seed_count": len(SEEDS),
        "explicit_locked_physics_pin_fraction": 1.0 if pin_mismatches == 0 else (input_rows - pin_mismatches) / input_rows,
        "input_hash_match_fraction": 1.0 if input_hash_mismatches == 0 else (input_rows - input_hash_mismatches) / input_rows,
    }



def validate(args: argparse.Namespace) -> dict[str, Any]:
    errors: list[str] = []
    manifest = read_json(args.package_dir / "manifest.json")
    compact = read_json(args.compact_manifest)
    expect(manifest.get("package") == PACKAGE, "package identity drifted", errors)
    expect(compact.get("package") == PACKAGE, "compact package identity drifted", errors)
    expect(manifest.get("submission_authorized") is False, "submission guard missing", errors)
    expect(manifest.get("full_campaign_launch_authorized") is False, "full-launch guard missing", errors)
    expect(compact.get("submission_authorized") is False, "compact submission guard missing", errors)
    expect(compact.get("aws_region") == manifest.get("aws_region"), "compact/full AWS region mismatch", errors)
    manifest_hash = hashlib.sha256(validate_input_path(args.package_dir / "manifest.json").read_bytes()).hexdigest()
    expect(compact.get("full_manifest_sha256") == manifest_hash, "compact/full manifest hash mismatch", errors)
    row_report = validate_rows(manifest, args.package_dir, errors)
    digest = hashlib.sha256()
    for row in sorted(manifest.get("arms", []), key=lambda item: int(item["array_index"])):
        digest.update(f"{row['array_index']}:{row['input_sha256']}\n".encode())
    expect(compact.get("input_inventory_sha256") == digest.hexdigest(), "compact input inventory hash mismatch", errors)
    hdf5_paths = prelaunch_aws.committed_hdf5_paths()
    expect(not hdf5_paths, f"raw HDF5 artifacts are committed in scoped experiment paths: {hdf5_paths[:3]}", errors)
    aws_batch = prelaunch_aws.validate_gpu_campaign_queue(args.skip_aws, errors, str(manifest.get("aws_region") or ""))
    valid = not errors
    return {
        "valid": valid,
        "errors": errors,
        "package": PACKAGE,
        "array_size": manifest.get("array_size"),
        "dry_run_validated": valid,
        "submission_authorized": False,
        "raw_hdf5_committed_in_scoped_paths": bool(hdf5_paths),
        "committed_hdf5_paths": hdf5_paths,
        "full_manifest_sha256": manifest_hash,
        "input_inventory_sha256": digest.hexdigest(),
        **row_report,
        "aws_batch_dry_run": aws_batch,
        "runtime_estimate": manifest.get("runtime_estimate"),
    }


def render_markdown(report: dict[str, Any]) -> str:
    estimate = report["runtime_estimate"]
    status = "PASS" if report["valid"] else "FAIL"
    return f"""# Workstream 2A Confirmation v2 pre-launch manifest

Status: **{status}** dry-run validation; **not submitted** and not launch-authorized.

| item | value |
|---|---:|
| package | `{report['package']}` |
| array size | {report['array_size']} arms |
| paired seeds | {report['paired_seed_count']} |
| explicit locked-physics pin coverage | {100.0 * report['explicit_locked_physics_pin_fraction']:.1f}% |
| input hash coverage | {100.0 * report['input_hash_match_fraction']:.1f}% |
| raw HDF5 committed in scoped paths | {report['raw_hdf5_committed_in_scoped_paths']} |
| AWS Batch queue/CE dry-run | {'PASS' if report['aws_batch_dry_run'].get('valid') else 'FAIL/unchecked'} |

Block geometry: 140 corrinoid/B12 bridge arms (including one shared 20-seed plasmid-free null), 40 SOS timing attenuation arms, and 100 low-iron receptor-specificity arms.  All arms use the unadjusted `5.0e-3 mol/m^3` carbon feed, `0.4 h^-1` dilution, and matched `86400 s` horizon.  The low-iron ColIa/ColB block explicitly pins PR #542/GB-1 release physics: active inducible lysogeny on every producer/control founder, `FixProphage` enabled, zero exogenous SOS probe, `release_mode=phage_lysis`, burst `5.0e4` molecules/lysis, and unified `1800 s` protease half-life.  The AWS dry-run check verifies the enabled campaign queue is backed by exactly SPOT `g5.2xlarge` at `maxvCpus=16`, giving two packed 8-vCPU/1-GPU jobs; it does not upload inputs, register a job definition, or submit an array.

Cost/runtime estimate at two concurrent packed `g5.2xlarge` Spot jobs:

| basis | GPU-hours | wall hours | table cost |
|---|---:|---:|---:|
| median locked WS2A child runtime | {estimate['estimated_gpu_hours_median_basis']:.2f} | {estimate['estimated_wall_hours_at_2x_g5_2xlarge_median_basis']:.2f} | ${estimate['estimated_cost_usd_median_basis']:.2f} |
| mean locked WS2A child runtime (conservative) | {estimate['estimated_gpu_hours_mean_basis']:.2f} | {estimate['estimated_wall_hours_at_2x_g5_2xlarge_mean_basis']:.2f} | ${estimate['estimated_cost_usd_mean_basis']:.2f} |

Cost basis: {estimate['cost_basis_caveat']}.

Full-manifest SHA-256: `{report['full_manifest_sha256']}`
Input-inventory SHA-256: `{report['input_inventory_sha256']}`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_workstream2a_v2.py`; the compact manifest and this validation report are the committed handoff artifacts.
"""


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    report = validate(args)
    write_text_file(args.output_json, json.dumps(report, indent=1, sort_keys=True) + "\n", allow_external=True)
    write_text_file(args.output_md, render_markdown(report), allow_external=True)
    print(json.dumps({"valid": report["valid"], "array_size": report["array_size"], "errors": len(report["errors"])}, sort_keys=True))
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
