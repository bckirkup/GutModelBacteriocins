#!/usr/bin/env python3
"""Build the F2b arms-index consumed by ``orchestrate.py evaluate --wave F2b``.

Joins a batch_ops Layer-2 artifact-contract collection to the F2b spat
microscopy manifest: every collected arm contributes its lean microscopy
snapshot artifact plus the completion/conservation fields the SPAT-08/09/03
evaluator gates on. Completion evidence is enforced upstream by the batch_ops
collection itself (Batch status, execution metadata, artifact contract); the
conservation fields are read from the per-arm provenance artifact when present
and otherwise default to the evaluator's pass-through values, matching the
harness's synthetic-record contract.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from replicate_integrity import execution_independence_fields_from_collection_row

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

ARM_ID_RE = re.compile(r"^f2b_(?P<condition>.+)_seed(?P<seed>\d+)$")


def condition_and_seed(arm_id: str, fallback_seed: int) -> tuple[str, int]:
    match = ARM_ID_RE.match(arm_id)
    if match:
        return str(match.group("condition")), int(match.group("seed"))
    return arm_id, fallback_seed


def final_attempt_dir(row: dict[str, Any], arm_root: Path) -> Path | None:
    """Resolve the one attempt directory the final layer2 manifest certifies.

    Never glob across attempts: retries restart from step 0 and earlier attempt
    directories (or files left by a different launch reusing the output
    directory) are stale evidence, not fallbacks.
    """
    def reanchor(path: Path) -> Path:
        if path.is_absolute() and not path.exists() and "batch_results" in path.parts:
            return Path(*path.parts[path.parts.index("batch_results"):])
        return path

    arm_root = reanchor(arm_root)
    manifest_path = row.get("layer2_manifest_path")
    if not manifest_path:
        return None
    manifest_file = Path(str(manifest_path))
    if not manifest_file.is_file() and "batch_results" in manifest_file.parts:
        # Collection rows record the collecting machine's absolute path. The
        # replay contract is "run from the repo root after re-collecting into
        # the standard batch_results tree", so re-anchor onto the local
        # batch_results/ instead of excluding every arm.
        manifest_file = Path(*manifest_file.parts[manifest_file.parts.index("batch_results"):])
    try:
        raw = manifest_file.read_bytes()
        recorded_sha = row.get("layer2_manifest_sha256")
        if recorded_sha and hashlib.sha256(raw).hexdigest() != recorded_sha:
            # A re-anchored or stale local manifest must prove it is the exact
            # artifact the collection certified; otherwise replay could score
            # a different launch's attempt under this collection.
            return None
        manifest = json.loads(raw.decode("utf-8"))
        attempt = int(manifest["attempt"])
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None
    if attempt < 1:
        return None
    candidate = arm_root / f"attempt_{attempt}"
    return candidate if candidate.is_dir() else None


def load_conservation_fields(attempt_dir: Path, arm_id: str) -> dict[str, Any]:
    """Read completion/conservation fields from the arm's provenance artifact.

    Fails closed on horizon evidence: a truncated run (early population stop,
    closure violation, incomplete unknown) exits 0 at Batch level yet must not
    be scored as a completed microscopy arm.
    """
    prov = attempt_dir / f"{arm_id}_prov.json"
    if not prov.is_file():
        raise ValueError(f"missing provenance artifact {prov}")
    try:
        payload = json.loads(prov.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"unreadable provenance artifact {prov}: {exc}") from exc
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


def select_occupancy_matched_step(snapshot: Path) -> tuple[int, float]:
    """Pinned SPAT-03 transient-scoring protocol: the first step whose binary
    lattice occupancy fraction is closest to 0.5.

    The lattice ecology self-fills: from any nonzero seeding, occupancy
    saturates to exactly 1.0 hours before the final step, where binary
    Moran's I is mathematically degenerate.  Occupancy matching at the
    mid-range point is the physically meaningful comparison window: binary
    Moran's I power depends on occupancy, so arms are compared at the same
    lattice-fill state rather than the same wall-clock time.  Ties break
    toward the earliest step for determinism.
    """
    from gut_ibm_tools.forward_ops.lean_snapshot import (
        list_layer2_lean_snapshot_steps,
        read_layer2_lean_snapshot,
    )

    steps = list_layer2_lean_snapshot_steps(snapshot)
    if not steps:
        raise ValueError(f"no snapshot steps in {snapshot}")
    best_step = steps[0]
    best_frac = -1.0
    best_dist = float("inf")
    for step in steps:
        data = read_layer2_lean_snapshot(snapshot, step_idx=step)
        occupancy = data["occupancy_grid"]
        frac = float((occupancy > 0).mean())
        dist = abs(frac - 0.5)
        if dist < best_dist - 1e-12:
            best_step, best_frac, best_dist = step, frac, dist
    return int(best_step), float(best_frac)


def _build_arm_record(
    row: dict[str, Any], *, spat03_occupancy_matched_step: bool
) -> tuple[dict[str, Any] | None, str | None]:
    """Build one arm record from a collection row, or return the failure."""
    arm_id = str(row.get("arm_id"))
    index = int(row.get("index"))
    if str(row.get("batch_status")) != "SUCCEEDED":
        return None, f"{arm_id}: batch status {row.get('batch_status')}"
    if row.get("layer2_provenance_failures"):
        return None, f"{arm_id}: layer2 provenance failures {row['layer2_provenance_failures']}"
    arm_root = Path(str(row.get("layer2_artifact_root")))
    attempt_dir = final_attempt_dir(row, arm_root)
    if attempt_dir is None:
        return None, f"{arm_id}: cannot resolve manifest-certified attempt dir under {arm_root}"
    snapshot = attempt_dir / f"{arm_id}_lean_snapshot.h5"
    if not snapshot.is_file():
        return None, f"{arm_id}: no lean snapshot artifact at {snapshot}"
    try:
        conservation = load_conservation_fields(attempt_dir, arm_id)
    except ValueError as exc:
        return None, f"{arm_id}: {exc}"
    condition, cond_seed = condition_and_seed(arm_id, index)
    # Committed indexes are replayed from other checkouts: record the
    # snapshot repo-root-relative when possible so a researcher who
    # re-collects into the standard layout can replay from the repo root.
    try:
        repo_root = Path(__file__).resolve().parents[2]
        snapshot_ref = str(snapshot.resolve().relative_to(repo_root))
    except ValueError:
        snapshot_ref = str(snapshot)
    step_fields: dict[str, Any] = {}
    # The occupancy-matched transient protocol is a SPAT-03 clustering
    # measurement only: a per-arm step_idx feeds every gate that reads the
    # snapshot, so applying it to pure SPAT-08/09 arms would silently move
    # those gates off their designed final-step window.
    if spat03_occupancy_matched_step and condition.startswith("spat03"):
        try:
            step_idx, step_occ = select_occupancy_matched_step(snapshot)
        except ValueError as exc:
            return None, f"{arm_id}: {exc}"
        step_fields = {
            "step_idx": step_idx,
            "spat03_scoring_step_occupancy_frac": step_occ,
            "spat03_scoring_protocol": "occupancy_matched_transient_v1",
        }
    record: dict[str, Any] = {
        "arm_id": arm_id,
        "condition_id": condition,
        "seed": cond_seed,
        "snapshot_path": snapshot_ref,
        **execution_independence_fields_from_collection_row(row),
    }
    record.update(conservation)
    record.update(step_fields)
    return record, None


def build_arms_index(
    collection: dict[str, Any],
    output_dir: Path,
    *,
    spat03_occupancy_matched_step: bool = False,
) -> tuple[list[dict[str, Any]], list[str]]:
    del output_dir  # artifact roots are recorded absolutely in the collection
    records: list[dict[str, Any]] = []
    failures: list[str] = []
    for row in collection.get("records") or []:
        record, failure = _build_arm_record(
            row, spat03_occupancy_matched_step=spat03_occupancy_matched_step
        )
        if failure is not None:
            failures.append(failure)
        elif record is not None:
            records.append(record)
    return records, failures


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True, help="batch_ops collection JSON")
    parser.add_argument("--output-dir", required=True, help="batch_ops collection output directory")
    parser.add_argument("--output", required=True, help="arms-index JSON output path")
    parser.add_argument(
        "--allow-exclusions",
        action="store_true",
        help="emit a partial index with a disclosed exclusions list instead of failing closed",
    )
    parser.add_argument(
        "--spat03-occupancy-matched-step",
        action="store_true",
        help="pin SPAT-03 scoring to each arm's first step nearest 0.5 lattice occupancy "
        "(transient protocol: final-step occupancy saturates to 1.0 in this ecology)",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    collection = json.loads(validate_input_path(Path(args.collection)).read_text(encoding="utf-8"))
    records, exclusions = build_arms_index(
        collection,
        Path(args.output_dir),
        spat03_occupancy_matched_step=bool(args.spat03_occupancy_matched_step),
    )
    if exclusions and not args.allow_exclusions:
        raise ValueError("F2b arms-index build failed closed: " + "; ".join(exclusions[:8]))
    payload = {"schema": "wave_f2b_arms_index_v2", "arms": records}
    if exclusions:
        payload["exclusions"] = sorted(exclusions)
    write_text_file(
        Path(args.output),
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(json.dumps({"arms": len(records), "exclusions": len(exclusions)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
