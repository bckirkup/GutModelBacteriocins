#!/usr/bin/env python3
"""Validate factorial geometry, seed pairing, and containment metadata."""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from design import B12_LEVELS, DEFAULT_FACTORIAL_TOXIN_ARMS, PRODUCER_STATES
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

REQUIRED_METADATA = [
    "community_context",
    "physical_regime",
    "host_regime_class",
    "mouse_niche_regime",
    "producer_state",
    "target_state",
    "toxin_arm",
    "kill_null_scope",
    "prophage_nuclease_damage_enabled",
    "prophage_scope_conjugation",
    "prophage_scope_transduction",
]
MECHANISTIC_COMMUNITIES = {"human_commensal", "murine_monoxenic"}
NICHE_COMMUNITIES = {"murine_conventional_spf", "murine_streptomycin_spf"}
FULL_TOXIN_ARMS = set(DEFAULT_FACTORIAL_TOXIN_ARMS)
TRUE_KILL_NULL_SCOPE = "mortality_bacteriocin_cross_induction_and_prophage_dnase_damage_null_carriage_matched_control"
SUBLETHAL_DNASE_SCOPE = "mortality_and_bacteriocin_cross_induction_null_prophage_dnase_damage_retained_sublethal_probe"
FULL_PRODUCER_STATES = set(PRODUCER_STATES)
FULL_COMMUNITIES = set(MECHANISTIC_COMMUNITIES)
FULL_PHYSICAL_REGIMES = {"vitro", "vivo"}
FULL_B12_LEVELS = set(B12_LEVELS)


def load_manifest(path: Path) -> dict[str, Any]:
    with validate_input_path(path).open() as handle:
        return json.load(handle)


def cell_key(row: dict[str, Any]) -> tuple:
    return (
        row.get("community_context"),
        row.get("physical_regime"),
        row.get("b12_label"),
        row.get("producer_state"),
        row.get("toxin_arm"),
    )


def validate_stress_row(row: dict[str, Any], idx: int, errors: list[str]) -> None:
    missing = [
        key for key in ("stress_name", "target_hazard_per_s", "host_regime_class")
        if key not in row
    ]
    if missing:
        errors.append(f"stress row {idx} missing metadata {missing}")


def validate_factorial_row(row: dict[str, Any], idx: int, errors: list[str]) -> None:
    missing = [key for key in REQUIRED_METADATA if key not in row]
    if missing:
        errors.append(f"row {idx} missing metadata {missing}")
        return
    arm = row.get("arm", idx)
    if row["prophage_scope_conjugation"] != 0:
        errors.append(f"{arm} conjugation scope is not 0")
    if row["prophage_scope_transduction"] != "unmodeled":
        errors.append(f"{arm} transduction scope is not unmodeled")
    b12 = float(row.get("b12_effective_free_mol_m3", math.nan))
    if not math.isfinite(b12) or b12 <= 0.0:
        errors.append(f"{arm} invalid effective B12 {b12}")
    if row.get("carriage_matched_kill_null") is True and row.get("kill_null_scope") != TRUE_KILL_NULL_SCOPE:
        errors.append(f"{arm} carriage-matched kill-null is not damage-negative")
    if row.get("sublethal_dnase_probe") is True and row.get("kill_null_scope") != SUBLETHAL_DNASE_SCOPE:
        errors.append(f"{arm} sublethal DNase probe has incorrect damage scope")
    if row.get("carriage_matched_kill_null") is True and row.get("prophage_nuclease_damage_enabled") is not False:
        errors.append(f"{arm} carriage-matched kill-null retains prophage nuclease damage")
    if (
        row["producer_state"] == "phage_immune_control"
        and row["toxin_arm"].startswith("cole2")
        and row.get("containment_axis") != "orthogonal_kill_switch_required"
    ):
        errors.append(f"{arm} missing orthogonal containment axis")
    if row["community_context"] in MECHANISTIC_COMMUNITIES and row["community_context"] in NICHE_COMMUNITIES:
        errors.append(f"{arm} impossible overlapping niche class")


def validate_row(row: dict[str, Any], idx: int, errors: list[str]) -> None:
    if row.get("kind") == "stress_probe":
        validate_stress_row(row, idx, errors)
    else:
        validate_factorial_row(row, idx, errors)


def seed_map(rows: list[dict[str, Any]]) -> dict[tuple, set[int]]:
    seeds: dict[tuple, set[int]] = defaultdict(set)
    for row in rows:
        seeds[cell_key(row)].add(int(row["seed"]))
    return seeds


def validate_seed_pairing(seeds_by_cell: dict[tuple, set[int]], errors: list[str]) -> tuple[int, bool]:
    seed_sets = {frozenset(seeds) for seeds in seeds_by_cell.values()}
    complete = len(seed_sets) <= 1
    seed_count = max((len(seeds) for seeds in seeds_by_cell.values()), default=0)
    if not complete:
        errors.append(f"unpaired seed sets across matched cells: {sorted(map(sorted, seed_sets))[:5]}")
    return seed_count, complete


def expected_full_cells() -> set[tuple]:
    return {
        (community, physical, b12, producer, toxin)
        for community in FULL_COMMUNITIES
        for physical in FULL_PHYSICAL_REGIMES
        for b12 in FULL_B12_LEVELS
        for producer in FULL_PRODUCER_STATES
        for toxin in FULL_TOXIN_ARMS
    }


def validate_b12_cells(factorial: list[dict[str, Any]], expect_full: bool, errors: list[str], warnings: list[str]) -> int:
    b12_cells = {
        (row.get("community_context"), row.get("physical_regime"), row.get("b12_label"))
        for row in factorial
    }
    required_b12_cells = {
        (community, physical, b12)
        for community in FULL_COMMUNITIES
        for physical in FULL_PHYSICAL_REGIMES
        for b12 in FULL_B12_LEVELS
    }
    missing_b12_cells = sorted(required_b12_cells - b12_cells)
    if expect_full and missing_b12_cells:
        errors.append(f"missing B12 factorial cells: {missing_b12_cells}")
    elif missing_b12_cells:
        warnings.append(f"diagnostic subset omits B12 cells: {missing_b12_cells}")
    return len(b12_cells)


def validate_matrix(factorial: list[dict[str, Any]], expect_full: bool, errors: list[str]) -> None:
    if not expect_full:
        return
    missing_cells = sorted(expected_full_cells() - {cell_key(row) for row in factorial})
    if missing_cells:
        errors.append(f"incomplete full factorial matrix; missing {len(missing_cells)} matched cells")


def validate(manifest: dict[str, Any], expect_full: bool) -> dict[str, Any]:
    rows = manifest.get("arms", [])
    errors = []
    warnings = []
    names = [row.get("arm", "") for row in rows]
    duplicate_names = sorted(name for name, count in Counter(names).items() if count > 1)
    if duplicate_names:
        errors.append(f"duplicate arm names: {duplicate_names[:5]}")

    for idx, row in enumerate(rows):
        validate_row(row, idx, errors)

    factorial = [row for row in rows if row.get("kind") == "factorial"]
    cross_probes = [row for row in rows if row.get("kind") == "cross_induction_probe"]
    seeds_by_cell = seed_map(factorial)
    seed_count, paired_seed_complete = validate_seed_pairing(seeds_by_cell, errors)
    b12_cell_count = validate_b12_cells(factorial, expect_full, errors, warnings)
    validate_matrix(factorial, expect_full, errors)

    if expect_full and seed_count < 10:
        errors.append(f"full factorial requires >=10 paired seeds, found {seed_count}")
    if manifest.get("aws_batch_authorized") is not False:
        errors.append("manifest does not explicitly keep AWS Batch unauthorized")

    return {
        "valid": not errors,
        "errors": errors,
        "warnings": warnings,
        "arm_count": len(rows),
        "factorial_arm_count": len(factorial),
        "cross_induction_probe_count": len(cross_probes),
        "matched_cell_count": len(seeds_by_cell),
        "paired_seed_count": seed_count,
        "paired_seed_complete": paired_seed_complete,
        "b12_cell_count": b12_cell_count,
        "aws_batch_authorized": manifest.get("aws_batch_authorized"),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--expect-full-factorial", action="store_true")
    parser.add_argument("--output", type=Path, default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    report = validate(load_manifest(args.manifest), args.expect_full_factorial)
    rendered = json.dumps(report, indent=1, sort_keys=True) + "\n"
    if args.output:
        write_text_file(args.output, rendered, allow_external=True)
    print(rendered, end="")
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
