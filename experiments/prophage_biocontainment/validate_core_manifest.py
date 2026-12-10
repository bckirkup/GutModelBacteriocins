#!/usr/bin/env python3
"""Validate prioritized-core geometry, seed pairing, and containment scope."""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import Any

from design import DEFAULT_FACTORIAL_TOXIN_ARMS, STRESS_BOUNDS
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from prepare_core_factorial import (
    B12_LABELS,
    COMMUNITIES,
    EXPECTED_SHARD_SIZES,
    PACKAGE,
    VITRO_PRODUCER_STATES,
    VIVO_PRODUCER_STATES,
    VIVO_TOXIN_ARMS,
)


def load_manifest(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text())


def cell_key(row: dict[str, Any]) -> tuple[str, str, str, str]:
    return (
        str(row.get("community_context")),
        str(row.get("physical_regime")),
        str(row.get("b12_label")),
        str(row.get("producer_state")),
    )


def expect(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def validate_seed_pairing(rows: list[dict[str, Any]], errors: list[str]) -> dict[str, Any]:
    by_cell: dict[tuple[str, str, str, str], set[int]] = {}
    for row in rows:
        by_cell.setdefault(cell_key(row), set()).add(int(row["seed"]))
    seed_sets = {frozenset(seeds) for seeds in by_cell.values()}
    expect(len(seed_sets) == 1, f"unpaired seed sets across cells: {len(seed_sets)}", errors)
    seed_count = len(next(iter(seed_sets), []))
    expect(seed_count == 20, f"expected 20 paired seeds, found {seed_count}", errors)
    return {"cell_count": len(by_cell), "paired_seed_count": seed_count}


def validate_shard_rows(name: str, rows: list[dict[str, Any]], errors: list[str]) -> dict[str, Any]:
    expect(len(rows) == EXPECTED_SHARD_SIZES[name], f"{name} has {len(rows)} arms", errors)
    expect(len({row["arm"] for row in rows}) == len(rows), f"{name} duplicate arm names", errors)
    indexes = sorted(int(row["array_index"]) for row in rows)
    expect(indexes == list(range(len(rows))), f"{name} array indexes are not contiguous", errors)
    for row in rows:
        expect(row.get("prophage_scope_conjugation") == 0, f"{row['arm']} conjugation scope drift", errors)
        expect(row.get("prophage_scope_transduction") == "unmodeled", f"{row['arm']} transduction scope drift", errors)
    if name == "vitro_core":
        expect({row["community_context"] for row in rows} == set(COMMUNITIES), "vitro communities drifted", errors)
        expect({row["b12_label"] for row in rows} == set(B12_LABELS), "vitro B12 levels drifted", errors)
        expect({row["producer_state"] for row in rows} == set(VITRO_PRODUCER_STATES), "vitro producer states drifted", errors)
        expect({row["toxin_arm"] for row in rows} == set(DEFAULT_FACTORIAL_TOXIN_ARMS), "vitro toxin arms drifted", errors)
        expect("cole2_sublethal_dnase" not in {row["toxin_arm"] for row in rows}, "sublethal probe leaked into vitro core", errors)
    elif name == "vivo_core":
        expect({row["producer_state"] for row in rows} == set(VIVO_PRODUCER_STATES), "vivo producer states drifted", errors)
        expect("cryptic_only" not in {row["producer_state"] for row in rows}, "redundant cryptic_only leaked into vivo core", errors)
        expect({row["toxin_arm"] for row in rows} == set(VIVO_TOXIN_ARMS), "vivo toxin arms drifted", errors)
    elif name == "vivo_targeted_sublethal":
        expect({row["toxin_arm"] for row in rows} == {"cole2_sublethal_dnase"}, "targeted probe toxin drifted", errors)
        expect({row["b12_label"] for row in rows} == {"1pM"}, "targeted probe B12 drifted", errors)
        expect({row["producer_state"] for row in rows} == {"inducible_lysogen"}, "targeted probe producer state drifted", errors)
    elif name == "acute_sos_probes":
        expect({row["stress_name"] for row in rows} == set(STRESS_BOUNDS), "stress probe set drifted", errors)
    factorial_rows = [row for row in rows if row.get("kind") == "factorial"]
    return validate_seed_pairing(factorial_rows, errors) if factorial_rows else {"cell_count": 0, "paired_seed_count": 20}


def validate(manifest: dict[str, Any]) -> dict[str, Any]:
    errors: list[str] = []
    expect(manifest.get("package") == PACKAGE, "package identity drifted", errors)
    expect(manifest.get("full_288x20_factorial_authorized") is False, "full 288x20 guard missing", errors)
    expect(manifest.get("shipped_cpp_defaults_changed") is False, "shipped-default guard missing", errors)
    shards = manifest.get("shards", {})
    shard_reports = {}
    for name in ("vitro_core", "acute_sos_probes", "vivo_core", "vivo_targeted_sublethal"):
        if name == "vivo_targeted_sublethal" and manifest.get("optional_targeted_vivo_probe_included") is False:
            continue
        if name not in shards:
            errors.append(f"missing shard {name}")
            continue
        shard_reports[name] = validate_shard_rows(name, shards[name].get("arms", []), errors)
    total = sum(int(shards[name].get("array_size", 0)) for name in shards)
    expect(total == int(manifest.get("array_size", -1)), "root array size does not equal shard sum", errors)
    expect(int(manifest.get("paired_seed_count", 0)) == 20, "root paired seed count is not 20", errors)
    all_names = [row["arm"] for shard in shards.values() for row in shard.get("arms", [])]
    duplicates = sorted(name for name, count in Counter(all_names).items() if count > 1)
    expect(not duplicates, f"duplicate arm names across shards: {duplicates[:3]}", errors)
    return {
        "valid": not errors,
        "errors": errors,
        "array_size": manifest.get("array_size"),
        "shards": shard_reports,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    report = validate(load_manifest(args.manifest))
    rendered = json.dumps(report, indent=1, sort_keys=True) + "\n"
    if args.output:
        write_text_file(args.output, rendered, allow_external=True)
    print(rendered, end="")
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
