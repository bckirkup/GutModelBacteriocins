"""Regression tests for Wave F4b Cycle 8 readout packaging."""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.wave_f4.package_f4b_readout import build_arms_index


def _manifest(arm_id: str, sub_wave: str) -> dict:
    return {
        "arms": [
            {
                "arm_id": arm_id,
                "sub_wave": sub_wave,
                "seed": 1,
                "treatment": "cole2",
                "b12_label": "1pM",
                "community": "human_commensal",
                "producer_state": "inducible_lysogen",
                "group_id": "group0",
                "metadata": {},
            }
        ]
    }


def _collection() -> dict:
    records = []
    for sub_wave, arm_id, index in (
        ("F4b_primary", "primary0", 0),
        ("F4b_interaction", "interaction0", 0),
    ):
        records.append(
            {
                "arm_id": arm_id,
                "sub_wave": sub_wave,
                "index": index,
                "downloaded": True,
                "scientific_integrity": {"failures": []},
                "output_h5_sha256": hashlib.sha256(f"h5-{sub_wave}".encode()).hexdigest(),
            }
        )
    return {
        "schema": "cycle8_batch_collection.v1",
        "launch_id": "test",
        "complete": True,
        "failure_count": 0,
        "records": records,
    }



def test_build_arms_index_combines_both_f4b_manifests(tmp_path: Path):
    collection_dir = tmp_path / "f4b_collection"
    for sub_wave, payload in (
        ("f4b_primary", b"h5-F4b_primary"),
        ("f4b_interaction", b"h5-F4b_interaction"),
    ):
        restored = collection_dir / "h5" / sub_wave / "000.h5"
        restored.parent.mkdir(parents=True, exist_ok=True)
        restored.write_bytes(payload)

    collection = _collection()
    collection["records"][0]["output_h5_sha256"] = hashlib.sha256(b"h5-F4b_primary").hexdigest()
    collection["records"][1]["output_h5_sha256"] = hashlib.sha256(b"h5-F4b_interaction").hexdigest()

    payload = build_arms_index(
        collection,
        [
            _manifest("primary0", "F4b_primary"),
            _manifest("interaction0", "F4b_interaction"),
        ],
        collection_dir=collection_dir,
    )

    assert payload["schema"] == "wave_f4b_cycle8_arms_index.v1"
    assert len(payload["arms"]) == 2
    assert payload["arms"][0]["sub_wave"] == "F4b_primary"
    assert payload["arms"][1]["sub_wave"] == "F4b_interaction"


def test_build_arms_index_rejects_duplicate_manifest_arm_ids(tmp_path: Path):
    with pytest.raises(ValueError, match="duplicate arm_id"):
        build_arms_index(
            _collection(),
            [_manifest("same", "F4b_primary"), _manifest("same", "F4b_interaction")],
            collection_dir=tmp_path,
        )


def test_build_arms_index_rejects_mismatched_restored_h5(tmp_path: Path):
    collection_dir = tmp_path / "f4b_collection"
    restored = collection_dir / "h5" / "f4b_primary" / "000.h5"
    restored.parent.mkdir(parents=True, exist_ok=True)
    restored.write_bytes(b"wrong launch output")
    collection = _collection()
    collection["records"] = collection["records"][:1]

    with pytest.raises(ValueError, match="SHA-256 does not match"):
        build_arms_index(
            collection,
            [_manifest("primary0", "F4b_primary")],
            collection_dir=collection_dir,
        )
