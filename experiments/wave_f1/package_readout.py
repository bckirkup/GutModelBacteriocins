#!/usr/bin/env python3
"""Package Wave F1 collection outputs into committed readout JSON artifacts."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

COLLECTION_SOURCE_FILENAME = "wave_f1_collection.json"

INDEX_FILES = {
    COLLECTION_SOURCE_FILENAME: "WAVE_F1_COLLECTION.json",
    "wave_f1_output_sha256_manifest.json": "WAVE_F1_OUTPUT_SHA256_MANIFEST.json",
    "f1a_outputs.json": "F1A_OUTPUTS_INDEX.json",
    "f1b_outputs.json": "F1B_OUTPUTS_INDEX.json",
    "f1a_calibration_index.json": "F1A_CALIBRATION_INDEX.json",
}

F1C_INDEX_FILES = {
    COLLECTION_SOURCE_FILENAME: "WAVE_F1C_COLLECTION.json",
    "wave_f1_output_sha256_manifest.json": "WAVE_F1C_OUTPUT_SHA256_MANIFEST.json",
    "f1a_calibration_index.json": "F1C_COLLECTED_CALIBRATION_INDEX.json",
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--launch-id", required=True)
    parser.add_argument("--execution-sha", required=True)
    parser.add_argument("--ecr-image", required=True)
    parser.add_argument("--diagnostic", action="store_true", help="Package an incomplete/failed collection as diagnostic evidence")
    parser.add_argument("--expected-readout-valid-arms", type=int, default=400)
    parser.add_argument("--f1c-artifacts", action="store_true", help="Use Wave F1c artifact names and omit empty legacy F1a/F1b indexes")
    return parser.parse_args(argv)


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def repo_portable_path(value: str) -> str:
    path = Path(value)
    if not path.is_absolute():
        return value
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return value


def portable_h5_paths(value: Any) -> Any:
    if isinstance(value, dict):
        return {
            key: repo_portable_path(item) if key == "h5_path" and isinstance(item, str) else portable_h5_paths(item)
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [portable_h5_paths(item) for item in value]
    return value


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def package(args: argparse.Namespace) -> dict[str, Any]:
    collection_dir = prepare_output_directory(args.collection_dir)
    output_dir = prepare_output_directory(args.output_dir)
    collection = load_json(collection_dir / COLLECTION_SOURCE_FILENAME)
    expected = int(args.expected_readout_valid_arms)
    if not collection.get("complete") and not args.diagnostic:
        raise ValueError("collection is not complete; refusing to package readout")
    if not args.diagnostic and int(collection.get("readout_valid_arm_count", 0)) != expected:
        raise ValueError(f"collection does not contain {expected} readout-valid arms")
    if int(collection.get("wrong_job_mismatch_count", -1)) != 0:
        raise ValueError("collection contains wrong-job execution metadata mismatches")

    index_files = F1C_INDEX_FILES if args.f1c_artifacts else INDEX_FILES
    written: dict[str, dict[str, str | int]] = {}
    for source_name, target_name in index_files.items():
        payload = portable_h5_paths(load_json(collection_dir / source_name))
        text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
        target = output_dir / target_name
        write_text_file(target, text, allow_external=True)
        written[target_name] = {
            "sha256": sha256_text(text),
            "bytes": len(text.encode("utf-8")),
        }

    artifact_prefix = "WAVE_F1C" if args.f1c_artifacts else "WAVE_F1"
    summary = {
        "schema": "wave_f1c_readout_package.v1" if args.f1c_artifacts else "wave_f1_readout_package.v1",
        "launch_id": args.launch_id,
        "execution_sha": args.execution_sha,
        "ecr_image": args.ecr_image,
        "diagnostic": bool(args.diagnostic),
        "complete": collection["complete"],
        "readout_valid_arm_count": collection["readout_valid_arm_count"],
        "wrong_job_mismatch_count": collection["wrong_job_mismatch_count"],
        "runtime": collection["runtime"],
        "spot_cost": collection["spot_cost"],
        "checkpoint_bytes_total": collection["checkpoint_bytes_total"],
        "checkpoint_gib_total": collection["checkpoint_gib_total"],
        "sub_waves": {
            wave: {
                "array_size": data["array_size"],
                "status_counts": data["status_counts"],
                "runtime": data["runtime"],
                "spot_cost": data["spot_cost"],
                "checkpoints": data["checkpoints"],
            }
            for wave, data in collection["sub_waves"].items()
        },
        "artifact_files": written,
    }
    summary_text = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    write_text_file(output_dir / f"{artifact_prefix}_COLLECTION_SUMMARY.json", summary_text, allow_external=True)
    return summary


def main(argv: list[str] | None = None) -> int:
    summary = package(parse_args(argv))
    print(json.dumps({"packaged": True, "runtime_hours_total": summary["runtime"]["runtime_hours_total"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
