#!/usr/bin/env python3
"""Build a Wave F4b evaluator arm index from a Cycle 8 collection and both production manifests.

The collection JSON must be beside its collector output tree so each arm can be
rebuilt as ``<collection-dir>/h5/<sub-wave>/<index:03d>.h5`` without relying on
absolute paths from the machine that originally ran the collection.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.experiment_packaging import sha256_file
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

_METADATA_LIFT_KEYS = ("comparator_candidate_id", "cole1_pI", "cole1_burst_size")


def _load_json(path: str) -> dict[str, Any]:
    payload = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise TypeError(f"{path}: expected a JSON object")
    return payload


def _validated_h5_segment(value: Any, *, arm_id: str) -> str:
    segment = str(value).lower()
    if not segment or segment in {".", ".."} or "/" in segment or "\\" in segment:
        raise ValueError(f"{arm_id}: invalid collection HDF5 path segment {value!r}")
    return segment


def _resolve_record_h5_path(record: dict[str, Any], collection_dir: Path, *, arm_id: str) -> str:
    if record.get("downloaded") is not True or not isinstance(record.get("scientific_integrity"), dict):
        raise ValueError(f"{arm_id}: collection record was not downloaded and validated")
    try:
        index = int(record["index"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{arm_id}: collection record has no valid array index") from exc
    if index < 0:
        raise ValueError(f"{arm_id}: collection record has negative array index")

    candidate = (
        collection_dir
        / "h5"
        / _validated_h5_segment(record.get("sub_wave", ""), arm_id=arm_id)
        / f"{index:03d}.h5"
    )
    try:
        validated = validate_input_path(candidate)
    except ValueError as exc:
        raise FileNotFoundError(
            f"{arm_id}: validated HDF5 output not found beside the collection"
        ) from exc

    expected_sha256 = record.get("output_h5_sha256")
    if not isinstance(expected_sha256, str) or len(expected_sha256) != 64:
        raise ValueError(f"{arm_id}: collection record has no valid output_h5_sha256")
    actual_sha256 = sha256_file(validated)
    if actual_sha256 != expected_sha256.lower():
        raise ValueError(
            f"{arm_id}: restored HDF5 SHA-256 does not match the validated collection record"
        )
    return str(validated)


def build_arms_index(
    collection: dict[str, Any],
    manifests: list[dict[str, Any]],
    *,
    collection_dir: Path,
) -> dict[str, Any]:
    if collection.get("complete") is not True or int(collection.get("failure_count", -1)) != 0:
        raise ValueError("F4b collection must be complete with zero failures before readout packaging")
    records = collection.get("records")
    if not isinstance(records, list):
        raise TypeError("collection records must be a list")
    manifest_arms: list[dict[str, Any]] = []
    for manifest in manifests:
        arms = manifest.get("arms")
        if not isinstance(arms, list):
            raise TypeError("manifest arms must be lists")
        manifest_arms.extend(arms)

    manifest_by_id: dict[str, dict[str, Any]] = {}
    duplicate_manifest_ids: list[str] = []
    for arm in manifest_arms:
        arm_id = str(arm.get("arm_id", ""))
        if arm_id in manifest_by_id:
            duplicate_manifest_ids.append(arm_id)
        manifest_by_id[arm_id] = arm
    if duplicate_manifest_ids:
        raise ValueError(f"duplicate arm_id(s) across F4b manifests: {sorted(set(duplicate_manifest_ids))[:5]}")
    rows: list[dict[str, Any]] = []
    missing: list[str] = []
    for record in records:
        arm_id = str(record.get("arm_id", ""))
        entry = manifest_by_id.get(arm_id)
        if entry is None:
            missing.append(arm_id)
            continue
        h5_path = _resolve_record_h5_path(record, collection_dir, arm_id=arm_id)
        metadata = dict(entry.get("metadata") or {})
        row = {
            "arm_id": arm_id,
            "seed": int(entry["seed"]),
            "treatment": str(entry["treatment"]),
            "b12_label": str(entry["b12_label"]),
            "community": str(entry["community"]),
            "producer_state": str(entry["producer_state"]),
            "group_id": str(entry.get("group_id", "")),
            "h5_path": h5_path,
            "metadata": metadata,
        }
        for key in _METADATA_LIFT_KEYS:
            if key in metadata:
                row[key] = metadata[key]
        row["sub_wave"] = str(entry["sub_wave"])
        rows.append(row)

    if missing:
        raise ValueError(f"collection arm(s) absent from manifest: {missing[:5]}")
    expected_ids = [str(arm.get("arm_id", "")) for arm in manifest_arms]
    observed_ids = {row["arm_id"] for row in rows}
    absent = [arm_id for arm_id in expected_ids if arm_id not in observed_ids]
    if absent:
        raise ValueError(f"manifest arm(s) absent from collection: {absent[:5]}")

    return {
        "schema": "wave_f4b_cycle8_arms_index.v1",
        "created_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "collection_schema": collection.get("schema"),
        "collection_launch_id": collection.get("launch_id"),
        "arms": rows,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True)
    parser.add_argument("--manifest", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    collection_path = validate_input_path(args.collection)
    collection = _load_json(args.collection)
    manifests = [_load_json(path) for path in args.manifest]
    payload = build_arms_index(collection, manifests, collection_dir=collection_path.parent)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    write_text_file(args.output, text, allow_external=True)
    print(
        json.dumps(
            {
                "arms": len(payload["arms"]),
                "output": args.output,
                "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
