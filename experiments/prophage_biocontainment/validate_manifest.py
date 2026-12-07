#!/usr/bin/env python3
"""Validate factorial geometry, seed pairing, and containment metadata."""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent

REQUIRED_METADATA = [
    "community_context",
    "physical_regime",
    "host_regime_class",
    "mouse_niche_regime",
    "producer_state",
    "target_state",
    "toxin_arm",
    "prophage_scope_conjugation",
    "prophage_scope_transduction",
]
MECHANISTIC_COMMUNITIES = {"human_commensal", "murine_monoxenic"}
NICHE_COMMUNITIES = {"murine_conventional_spf", "murine_streptomycin_spf"}


def load_manifest(path: Path) -> dict[str, Any]:
    with path.open() as handle:
        return json.load(handle)


def cell_key(row: dict[str, Any]) -> tuple:
    return (
        row.get("community_context"),
        row.get("physical_regime"),
        row.get("b12_label"),
        row.get("producer_state"),
        row.get("toxin_arm"),
    )


def validate(manifest: dict[str, Any], expect_full: bool) -> dict[str, Any]:
    rows = manifest.get("arms", [])
    errors = []
    warnings = []
    names = [row.get("arm", "") for row in rows]
    duplicate_names = sorted(name for name, count in Counter(names).items() if count > 1)
    if duplicate_names:
        errors.append(f"duplicate arm names: {duplicate_names[:5]}")

    for idx, row in enumerate(rows):
        if row.get("kind") == "stress_probe":
            missing_stress = [
                key for key in ("stress_name", "target_hazard_per_s", "host_regime_class")
                if key not in row
            ]
            if missing_stress:
                errors.append(f"stress row {idx} missing metadata {missing_stress}")
            continue
        missing = [key for key in REQUIRED_METADATA if key not in row]
        if missing:
            errors.append(f"row {idx} missing metadata {missing}")
            continue
        if row["prophage_scope_conjugation"] != 0:
            errors.append(f"{row.get('arm', idx)} conjugation scope is not 0")
        if row["prophage_scope_transduction"] != "unmodeled":
            errors.append(f"{row.get('arm', idx)} transduction scope is not unmodeled")
        b12 = float(row.get("b12_effective_free_mol_m3", math.nan))
        if not math.isfinite(b12) or b12 <= 0.0:
            errors.append(f"{row.get('arm', idx)} invalid effective B12 {b12}")
        if row.get("carriage_matched_kill_null") is True and row.get("kill_null_scope") != (
            "mortality_and_bacteriocin_cross_induction_null_prophage_dnase_damage_retained"
        ):
            errors.append(f"{row.get('arm', idx)} missing explicit kill-null damage scope")
        if (
            row["producer_state"] == "phage_immune_control"
            and row["toxin_arm"].startswith("cole2")
            and row.get("containment_axis") != "orthogonal_kill_switch_required"
        ):
            errors.append(f"{row.get('arm', idx)} missing orthogonal containment axis")
        if row["community_context"] in MECHANISTIC_COMMUNITIES and row["community_context"] in NICHE_COMMUNITIES:
            errors.append(f"{row.get('arm', idx)} impossible overlapping niche class")

    factorial = [row for row in rows if row.get("kind") == "factorial"]
    cross_probes = [row for row in rows if row.get("kind") == "cross_induction_probe"]
    seed_sets: dict[tuple, set[int]] = defaultdict(set)
    for row in factorial:
        seed_sets[cell_key(row)].add(int(row["seed"]))
    seed_counts = sorted({len(seeds) for seeds in seed_sets.values()})
    paired_seed_complete = len(seed_counts) <= 1
    if not paired_seed_complete:
        errors.append(f"unpaired seed counts across matched cells: {seed_counts}")

    b12_cells = {(row.get("community_context"), row.get("physical_regime"), row.get("b12_label")) for row in factorial}
    required_b12_cells = {
        ("human_commensal", "vitro", "1pM"),
        ("human_commensal", "vitro", "1uM"),
        ("human_commensal", "vivo", "1pM"),
        ("human_commensal", "vivo", "1uM"),
        ("murine_monoxenic", "vitro", "1pM"),
        ("murine_monoxenic", "vitro", "1uM"),
        ("murine_monoxenic", "vivo", "1pM"),
        ("murine_monoxenic", "vivo", "1uM"),
    }
    missing_b12_cells = sorted(required_b12_cells - b12_cells)
    if expect_full and missing_b12_cells:
        errors.append(f"missing B12 factorial cells: {missing_b12_cells}")
    elif missing_b12_cells:
        warnings.append(f"diagnostic subset omits B12 cells: {missing_b12_cells}")

    seed_count = max((len(seeds) for seeds in seed_sets.values()), default=0)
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
        "matched_cell_count": len(seed_sets),
        "paired_seed_count": seed_count,
        "paired_seed_complete": paired_seed_complete,
        "b12_cell_count": len(b12_cells),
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
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered)
    print(rendered, end="")
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
