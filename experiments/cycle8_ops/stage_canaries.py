#!/usr/bin/env python3
"""Stage bounded 20-seed one-cell Cycle 8 canary packages without contacting AWS."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from copy import deepcopy
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from cycle8_ops.batch_ops import strict_json, validate_wave_prelaunch
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)

CANARY_SEED_COUNT = 20


def utc_now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_json(path: Path, payload: dict[str, Any]) -> None:
    write_text_file(path, strict_json(payload))


def repo_display_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="experiments/cycle8_ops/canaries")
    return parser.parse_args(argv)


def first_cell_arms(manifest: dict[str, Any], key_fields: tuple[str, ...]) -> list[dict[str, Any]]:
    first = manifest["arms"][0]
    first_key = tuple(first.get("metadata", {}).get(field) for field in key_fields)
    matched = [
        arm
        for arm in manifest["arms"]
        if tuple(arm.get("metadata", {}).get(field) for field in key_fields) == first_key
    ]
    return sorted(matched, key=lambda arm: int(arm["seed"])), first_key


def replace_seed_text(value: Any, old_seed: int, new_seed: int) -> Any:
    if isinstance(value, dict):
        return {key: replace_seed_text(item, old_seed, new_seed) for key, item in value.items()}
    if isinstance(value, list):
        return [replace_seed_text(item, old_seed, new_seed) for item in value]
    if isinstance(value, str):
        return value.replace(str(old_seed), str(new_seed))
    if isinstance(value, int) and value == old_seed:
        return new_seed
    return value


def extended_seed_entries(
    manifest: dict[str, Any], cell_arms: list[dict[str, Any]], config_root: Path
) -> list[tuple[dict[str, Any], dict[str, Any], str]]:
    if len(cell_arms) < 1:
        raise ValueError("no first-cell arms found")
    template = deepcopy(cell_arms[0])
    old_seed = int(template["seed"])
    rows = []
    for position in range(CANARY_SEED_COUNT):
        seed = old_seed + position
        if position < len(cell_arms) and int(cell_arms[position]["seed"]) == seed:
            entry = deepcopy(cell_arms[position])
            entry["index"] = position
            config_path = validate_input_path_within(config_root, str(entry["relative_config_path"]))
            config_text = config_path.read_text(encoding="utf-8")
            config = json.loads(config_text)
        else:
            entry = deepcopy(template)
            entry["index"] = position
            entry["seed"] = seed
            entry["arm_id"] = str(template["arm_id"]).replace(str(old_seed), str(seed))
            entry["relative_config_path"] = str(template["relative_config_path"]).replace(
                str(old_seed), str(seed)
            )
            source_path = validate_input_path_within(config_root, str(template["relative_config_path"]))
            config = json.loads(source_path.read_text(encoding="utf-8"))
            config = replace_seed_text(config, old_seed, seed)
            config_text = strict_json(config)
        entry["config_sha256"] = sha256_text(config_text)
        rows.append((entry, config, config_text))
    return rows


def scaled_compute(compute: dict[str, Any], source_arms: int) -> dict[str, Any]:
    scaled = deepcopy(compute)
    ratio = CANARY_SEED_COUNT / float(source_arms)
    for key in (
        "estimated_cpu_hours",
        "estimated_spot_cost_usd",
        "estimated_gpu_hours",
        "estimated_wall_hours_at_2x_gpu",
    ):
        if key in scaled:
            scaled[key] = float(scaled[key]) * ratio
    scaled["canary_scaling"] = {
        "method": "linear_per_arm_scaling_from_source_manifest_estimate",
        "source_arms": source_arms,
        "canary_arms": CANARY_SEED_COUNT,
    }
    return scaled


def build_canary(
    *,
    wave: str,
    source_manifest_path: Path,
    config_root: Path,
    output_root: Path,
    key_fields: tuple[str, ...],
    cell_label: str,
) -> dict[str, Any]:
    source = load_json(source_manifest_path)
    source_text = validate_input_path(source_manifest_path).read_text(encoding="utf-8")
    cell_arms, cell_key = first_cell_arms(source, key_fields)
    rows = extended_seed_entries(source, cell_arms, config_root)
    wave_dir = output_root / wave
    manifest = deepcopy(source)
    manifest["arms"] = [entry for entry, _config, _text in rows]
    manifest["total_arms"] = len(rows)
    manifest["compute"] = scaled_compute(dict(source.get("compute", {})), len(source["arms"]))
    manifest["canary"] = {
        "schema": "cycle8_one_cell_canary.v1",
        "created_at_utc": utc_now(),
        "seed_count": CANARY_SEED_COUNT,
        "cell_label": cell_label,
        "cell_key_fields": list(key_fields),
        "cell_key": list(cell_key),
        "source_manifest": str(source_manifest_path),
        "source_manifest_sha256": sha256_text(source_text),
        "source_total_arms": len(source["arms"]),
        "independent_seed_policy": "first 10 source seeds plus 10 contiguous independent seeds",
        "submission_status": "STAGED_NOT_SUBMITTED",
    }
    for entry, _config, config_text in rows:
        write_text_file(wave_dir / str(entry["relative_config_path"]), config_text)
    manifest_path = wave_dir / f"manifest_{wave}_canary.json"
    write_text_file(manifest_path, strict_json(manifest))
    validation = validate_wave_prelaunch(manifest, wave, wave_dir, skip_aws=True)
    return {
        "wave": wave,
        "manifest_path": repo_display_path(manifest_path),
        "manifest_sha256": sha256_text(strict_json(manifest)),
        "total_arms": len(rows),
        "cell_label": cell_label,
        "cell_key": list(cell_key),
        "seed_range": [int(rows[0][0]["seed"]), int(rows[-1][0]["seed"])],
        "validation": validation,
        "compute": manifest["compute"],
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_root = prepare_output_directory(args.output_dir)
    f2_root = Path("experiments/wave_f2/prelaunch_cycle8/manifests")
    f4_root = Path("experiments/wave_f4/prelaunch_cycle8/f4a")
    results = [
        build_canary(
            wave="f2",
            source_manifest_path=f2_root / "manifest_f2a_knots_anoxic.json",
            config_root=f2_root,
            output_root=output_root,
            key_fields=("stratum", "oxygen_regime", "supply_mult"),
            cell_label="Crypt anoxic supply 0.25",
        ),
        build_canary(
            wave="f4",
            source_manifest_path=f4_root / "manifest_f4a.json",
            config_root=f4_root,
            output_root=output_root,
            key_fields=("community_context", "comparator_candidate_id", "b12_label"),
            cell_label="human_commensal ColE1 pI9.0 burst1e5 1pM",
        ),
    ]
    index = {
        "schema": "cycle8_canary_stage_index.v1",
        "created_at_utc": utc_now(),
        "submission_status": "STAGED_NOT_SUBMITTED",
        "aws_mutation_performed": False,
        "canary_gate": ">=20 independent seeds at one cell; stop and report after readout",
        "canaries": results,
    }
    write_json(output_root / "CYCLE8_CANARY_STAGE_INDEX.json", index)
    print(json.dumps({"output_dir": str(output_root), "canaries": results}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
