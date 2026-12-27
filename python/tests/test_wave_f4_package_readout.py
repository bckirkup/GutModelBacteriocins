"""Regression tests for Wave F4a Cycle 8 readout packaging."""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.wave_f4.package_f4a_readout import build_arms_index


def _manifest() -> dict:
    return {
        "arms": [
            {
                "arm_id": "arm0",
                "seed": 1,
                "treatment": "cole1",
                "b12_label": "1pM",
                "community": "human_commensal",
                "producer_state": "susceptible",
                "group_id": "group0",
                "metadata": {},
            }
        ]
    }


def _collection(*, downloaded: bool = True) -> dict:
    record = {
        "arm_id": "arm0",
        "sub_wave": "F4a",
        "index": 0,
        "h5_path": "/original/checkout/f4a_collection/h5/f4a/000.h5",
        "downloaded": downloaded,
    }
    if downloaded:
        record["scientific_integrity"] = {"failures": []}
        record["output_h5_sha256"] = hashlib.sha256(b"h5").hexdigest()
    return {
        "schema": "cycle8_batch_collection.v1",
        "launch_id": "test",
        "complete": True,
        "failure_count": 0,
        "records": [record],
    }


def test_build_arms_index_rebases_recorded_h5_path_to_restored_collection(tmp_path: Path):
    collection_dir = tmp_path / "f4a_collection"
    restored = collection_dir / "h5" / "f4a" / "000.h5"
    restored.parent.mkdir(parents=True)
    restored.write_bytes(b"h5")

    payload = build_arms_index(_collection(), _manifest(), collection_dir=collection_dir)

    assert payload["arms"][0]["h5_path"] == str(restored)


def test_build_arms_index_rejects_status_only_collection(tmp_path: Path):
    collection = _collection(downloaded=False)
    manifest = _manifest()

    with pytest.raises(ValueError, match="not downloaded and validated"):
        build_arms_index(collection, manifest, collection_dir=tmp_path)

def test_build_arms_index_rejects_mismatched_restored_h5(tmp_path: Path):
    collection_dir = tmp_path / "f4a_collection"
    restored = collection_dir / "h5" / "f4a" / "000.h5"
    restored.parent.mkdir(parents=True)
    restored.write_bytes(b"wrong launch output")
    collection = _collection()
    manifest = _manifest()

    with pytest.raises(ValueError, match="SHA-256 does not match"):
        build_arms_index(collection, manifest, collection_dir=collection_dir)
