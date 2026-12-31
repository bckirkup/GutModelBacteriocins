"""Build the F2c B4 v2 arms-index consumed by ``orchestrate.py evaluate --wave F2c``.

Joins a batch_ops Layer-2 artifact-contract collection to the per-arm final
checkpoint h5: the genotype-aware tabulated census (``/genotype_state``) is the
only place the producer/sensitive endstate exists.  The producer fraction is
the whole-segment census — patch inner + outer + pool cells per strain — pinned
here as the disclosed measurement definition.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

PRODUCER_ROLE = 1
SENSITIVE_ROLE = 2


def completion_fields(attempt_dir: Path, arm_id: str) -> dict[str, Any]:
    prov = attempt_dir / f"{arm_id}_prov.json"
    if not prov.is_file():
        raise ValueError(f"missing provenance artifact {prov}")
    payload = json.loads(prov.read_text(encoding="utf-8"))
    cause = str(payload.get("termination_cause", ""))
    if cause != "horizon_reached":
        raise ValueError(f"termination_cause={cause!r} != 'horizon_reached'")
    if payload.get("ledger_closed") is not True:
        raise ValueError("provenance ledger_closed is not true")
    out: dict[str, Any] = {"termination_cause": cause}
    for key in ("termination_reason_code", "negative_o2_excursions", "all_species_clip_to_flux_max"):
        if key in payload:
            out[key] = payload[key]
    return out


def genotype_census(checkpoint: Path) -> dict[str, Any]:
    if not checkpoint.is_file():
        raise ValueError(f"missing checkpoint artifact {checkpoint}")
    with h5py.File(checkpoint, "r") as handle:
        if "genotype_state" not in handle:
            raise ValueError(f"{checkpoint}: no /genotype_state group")
        state = handle["genotype_state"]
        roles = np.asarray(state["strain_roles"][:], dtype=np.int64)
        n_strains = int(state["n_strains"][()].reshape(-1)[0] if state["n_strains"].shape else state["n_strains"][()])
        inner = np.asarray(state["n_inner_flat"][:], dtype=np.float64)
        outer = np.asarray(state["n_outer_flat"][:], dtype=np.float64)
        # pool_by_strain is already the single+fragment total
        # (segment_lattice.cpp pool update assigns their sum back into it);
        # adding the components again would double-count the pool census.
        pool = np.asarray(state["pool_by_strain"][:], dtype=np.float64)
        cum_kills = float(np.asarray(state["cum_colicin_kills"][()]).reshape(-1)[0])
        cum_sos = float(np.asarray(state["cum_sos_lyses"][()]).reshape(-1)[0])
    if n_strains != roles.shape[0] or n_strains < 1:
        raise ValueError(f"{checkpoint}: n_strains/roles mismatch")
    if inner.size % n_strains or outer.size != inner.size:
        raise ValueError(f"{checkpoint}: flat census arrays inconsistent")
    n_patches = inner.size // n_strains
    inner_by_strain = inner.reshape(n_patches, n_strains).sum(axis=0)
    outer_by_strain = outer.reshape(n_patches, n_strains).sum(axis=0)
    totals = inner_by_strain + outer_by_strain + pool

    def strain_total(role: int) -> float:
        return float(totals[roles == role].sum())

    producer = strain_total(PRODUCER_ROLE)
    sensitive = strain_total(SENSITIVE_ROLE)
    return {
        "final_producer_cells": producer,
        "final_sensitive_cells": sensitive,
        "cum_colicin_kills": cum_kills,
        "cum_sos_lyses": cum_sos,
    }


def parse_arm_id(arm_id: str) -> tuple[int, str]:
    # f2c_b4v2_<treatment>_seed<N>
    stem = arm_id.removeprefix("f2c_b4v2_")
    seed_part = stem.rsplit("_seed", 1)
    if len(seed_part) != 2:
        raise ValueError(f"cannot parse seed from arm_id {arm_id!r}")
    return int(seed_part[1]), seed_part[0]


def final_attempt_dir(row: dict[str, Any], arm_root: Path) -> Path | None:
    """Resolve the one attempt directory the final layer2 manifest certifies.

    Never glob across attempts: retries restart from step 0 and earlier attempt
    directories (or files left by a different launch reusing the output
    directory) are stale evidence, not fallbacks.
    """
    manifest_path = row.get("layer2_manifest_path")
    if not manifest_path:
        return None
    try:
        manifest = json.loads(Path(str(manifest_path)).read_text(encoding="utf-8"))
        attempt = int(manifest["attempt"])
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None
    if attempt < 1:
        return None
    candidate = arm_root / f"attempt_{attempt}"
    return candidate if candidate.is_dir() else None


def build_arms_index(collection: dict[str, Any]) -> tuple[list[dict[str, Any]], list[str]]:
    records: list[dict[str, Any]] = []
    failures: list[str] = []
    for row in collection.get("records") or []:
        arm_id = str(row.get("arm_id"))
        if str(row.get("batch_status")) != "SUCCEEDED":
            failures.append(f"{arm_id}: batch_status={row.get('batch_status')!r}")
            continue
        if row.get("layer2_provenance_failures"):
            failures.append(f"{arm_id}: layer2 provenance failures {row['layer2_provenance_failures']}")
            continue
        arm_root = Path(str(row.get("layer2_artifact_root")))
        attempt_dir = final_attempt_dir(row, arm_root)
        if attempt_dir is None:
            failures.append(f"{arm_id}: no attempt dir under {arm_root}")
            continue
        try:
            seed, treatment = parse_arm_id(arm_id)
            conservation = completion_fields(attempt_dir, arm_id)
            census = genotype_census(attempt_dir / f"{arm_id}_checkpoint.h5")
        except ValueError as exc:
            failures.append(f"{arm_id}: {exc}")
            continue
        record: dict[str, Any] = {
            "arm_id": arm_id,
            "seed": seed,
            "treatment": treatment,
        }
        record.update(conservation)
        record.update(census)
        records.append(record)
    return records, failures


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True, help="batch_ops collection JSON")
    parser.add_argument("--output", required=True, help="arms-index JSON output path")
    parser.add_argument(
        "--allow-exclusions",
        action="store_true",
        help="permit excluded arms (fail-closed by default)",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    collection = json.loads(validate_input_path(Path(args.collection)).read_text(encoding="utf-8"))
    records, failures = build_arms_index(collection)
    if failures and not args.allow_exclusions:
        print(json.dumps({"arms": len(records), "exclusions": failures, "error": "exclusions present"}))
        return 2
    payload = {
        "schema": "wavef2-f2c-arms-index-v1",
        "producer_fraction_definition": "whole-segment census: patch inner+outer+pool cells per strain, grouped by checkpoint strain_roles (Producer=1, Sensitive=2)",
        "arms": records,
        "exclusions": failures,
    }
    write_text_file(Path(args.output), json.dumps(payload, indent=2) + "\n", allow_external=True)
    print(json.dumps({"arms": len(records), "exclusions": len(failures)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
