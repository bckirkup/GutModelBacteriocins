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
import json
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(REPO_ROOT), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

ARM_ID_RE = re.compile(r"^f2b_(?P<condition>.+)_seed(?P<seed>\d+)$")


def condition_and_seed(arm_id: str, fallback_seed: int) -> tuple[str, int]:
    match = ARM_ID_RE.match(arm_id)
    if match:
        return str(match.group("condition")), int(match.group("seed"))
    return arm_id, fallback_seed


def find_lean_snapshot(arm_root: Path, arm_id: str) -> Path | None:
    candidates = sorted(arm_root.glob(f"attempt_*/{arm_id}_lean_snapshot.h5"))
    if candidates:
        # Later attempts supersede earlier ones (retries restart from step 0).
        return candidates[-1]
    nested = sorted(arm_root.glob(f"attempt_*/**/{arm_id}_lean_snapshot.h5"))
    return nested[-1] if nested else None


def load_conservation_fields(arm_root: Path, arm_id: str) -> dict[str, Any]:
    """Read completion/conservation fields from the arm's provenance artifact if present."""
    for prov in sorted(arm_root.glob(f"attempt_*/{arm_id}_prov.json"))[::-1]:
        try:
            payload = json.loads(prov.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        out: dict[str, Any] = {}
        if "termination_reason_code" in payload:
            out["termination_reason_code"] = payload["termination_reason_code"]
        if "negative_o2_excursions" in payload:
            out["negative_o2_excursions"] = payload["negative_o2_excursions"]
        if "all_species_clip_to_flux_max" in payload:
            out["all_species_clip_to_flux_max"] = payload["all_species_clip_to_flux_max"]
        if out:
            return out
    return {}


def build_arms_index(collection: dict[str, Any], output_dir: Path) -> list[dict[str, Any]]:
    del output_dir  # artifact roots are recorded absolutely in the collection
    records: list[dict[str, Any]] = []
    failures: list[str] = []
    for row in collection.get("records") or []:
        arm_id = str(row.get("arm_id"))
        index = int(row.get("index"))
        if str(row.get("batch_status")) != "SUCCEEDED":
            failures.append(f"{arm_id}: batch status {row.get('batch_status')}")
            continue
        if row.get("layer2_provenance_failures"):
            failures.append(f"{arm_id}: layer2 provenance failures {row['layer2_provenance_failures']}")
            continue
        arm_root = Path(str(row.get("layer2_artifact_root")))
        snapshot = find_lean_snapshot(arm_root, arm_id)
        if snapshot is None:
            failures.append(f"{arm_id}: no lean snapshot artifact under {arm_root}")
            continue
        condition, cond_seed = condition_and_seed(arm_id, index)
        record: dict[str, Any] = {
            "arm_id": arm_id,
            "condition_id": condition,
            "seed": cond_seed,
            "snapshot_path": str(snapshot),
        }
        record.update(load_conservation_fields(arm_root, arm_id))
        records.append(record)
    if failures:
        raise ValueError("F2b arms-index build failed closed: " + "; ".join(failures[:8]))
    return records


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True, help="batch_ops collection JSON")
    parser.add_argument("--output-dir", required=True, help="batch_ops collection output directory")
    parser.add_argument("--output", required=True, help="arms-index JSON output path")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    collection = json.loads(validate_input_path(Path(args.collection)).read_text(encoding="utf-8"))
    records = build_arms_index(collection, Path(args.output_dir))
    payload = {"schema": "wave_f2b_arms_index_v1", "arms": records}
    write_text_file(
        Path(args.output),
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(json.dumps({"arms": len(records)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
