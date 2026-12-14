#!/usr/bin/env python3
"""Prepare B4 48 h 20-seed Layer-2 ensemble sweep configs (ADV-007 / ADV-019).

Pins all locked PR #529/main physics keys and Cycle-3 numerics into every JSON
input and validates every config fail-closed through ``campaign_numerics.py``.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
from campaign_numerics import pin_and_validate_campaign_numerics

SWEEP_DIR = Path(__file__).resolve().parent
HORIZON_48H_S = 172800.0
DEFAULT_SEEDS_20 = [20261221 + i for i in range(20)]

LOCKED_PHYSICS_KEYS: dict[str, Any] = {
    "metabolism.yield_carbon": 3.18,
    "metabolism.acid_inhibition_enabled": False,
    "metabolism.acid_inhibition_Ki": 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "qssa.drift_envelope_policy": "auto",
    "closure.enforce_reaction_clip": True,
    "qssa.fmm_near_cutoff": 20.0e-6,
    "layer2.bloom_factor": 100.0,
}


def build_layer2_arm_config(
    seed: int,
    arm: str,
    *,
    output_dir: Path,
    total_time_s: float = HORIZON_48H_S,
    n_patches: int = 100,
    live_patch_indices: list[int] | None = None,
) -> dict[str, Any]:
    """Build one locked-physics Layer-2 MucusSegment config (producer or null)."""
    if arm not in ("producer", "null"):
        raise ValueError(f"arm must be 'producer' or 'null', got {arm!r}")

    tag = f"{arm}_seed{seed}"
    live_slots = list(live_patch_indices) if live_patch_indices is not None else [0, 1]

    if arm == "producer":
        strains = [
            {
                "type": 1,
                "name": "ColE2_producer",
                "count": 10,
                "plasmids": ["ColE2"],
            },
            {
                "type": 2,
                "name": "sensitive",
                "count": 10,
                "plasmids": [],
            },
        ]
    else:
        strains = [
            {
                "type": 1,
                "name": "null_control",
                "count": 10,
                "plasmids": [],
            },
            {
                "type": 2,
                "name": "sensitive",
                "count": 10,
                "plasmids": [],
            },
        ]

    cfg: dict[str, Any] = {
        "_comment": [
            f"B4 48 h Layer-2 ensemble sweep arm={arm} seed={seed}",
            "Locked PR #529/main physics explicitly pinned in every input.",
        ],
        "seed": int(seed),
        "bio_dt": 60.0,
        "total_time": float(total_time_s),
        "domain_x": 200.0e-6,
        "domain_y": 200.0e-6,
        "domain_z": 100.0e-6,
        "qssa.drift_envelope_policy": "auto",
        "closure.enforce_reaction_clip": True,
        "qssa.fmm_near_cutoff": 20.0e-6,
        "metabolism.yield_carbon": 3.18,
        "metabolism.acid_inhibition_enabled": False,
        "metabolism.acid_inhibition_Ki": 2.0,
        # Legacy flat aliases are parsed identically by input_parser.cpp and
        # are retained so the original B4 harness contract remains explicit.
        "acid_inhibition_enabled": False,
        "acid_inhibition_Ki": 2.0,
        "layer3.reattach_p0": 5.0e-4,
        "initial_strains": strains,
        "layer2": {
            "enabled": True,
            "n_patches": int(n_patches),
            "bloom_factor": 100.0,
            "initial_patch_fraction": 0.25,
            "initial_founder_cells": 20,
            "live_physics_mode": "ladder_delivery",
            "summary_interval_steps": 60,
            "timeseries_file": str(output_dir / f"{tag}_ts.csv"),
            "provenance_file": str(output_dir / f"{tag}_prov.json"),
            "checkpoint_final": False,
            "audit": {
                "patch_indices": live_slots,
                "interval_s": 21600.0,
                "halt_on_exceed": False,
                "lineage_file": str(output_dir / f"{tag}_lineage.csv"),
            },
        },
    }
    return pin_and_validate_campaign_numerics(cfg, f"layer2_48h_sweep:{tag}")


def config_key_value(cfg: dict[str, Any], key: str) -> Any:
    if key in cfg:
        return cfg[key]
    current: Any = cfg
    for part in key.split("."):
        if not isinstance(current, dict) or part not in current:
            raise KeyError(key)
        current = current[part]
    return current


def values_match(actual: Any, expected: Any) -> bool:
    if isinstance(expected, (int, float)) and not isinstance(expected, bool):
        if not isinstance(actual, (int, float)) or isinstance(actual, bool):
            return False
        return math.isfinite(float(actual)) and math.isclose(
            float(actual), float(expected), rel_tol=1.0e-12, abs_tol=0.0
        )
    return type(actual) is type(expected) and actual == expected


def validate_locked_physics_explicit(cfg: dict[str, Any], tag: str) -> None:
    failures = []
    for key, expected in LOCKED_PHYSICS_KEYS.items():
        try:
            actual = config_key_value(cfg, key)
        except KeyError:
            failures.append(f"{key}:missing")
            continue
        if not values_match(actual, expected):
            failures.append(f"{key}:{actual!r}!={expected!r}")
    if failures:
        raise ValueError(f"{tag} lacks explicit locked physics pins: {failures}")


def generate_manifest(
    *,
    seeds: list[int] | None = None,
    output_dir: Path | None = None,
    total_time_s: float = HORIZON_48H_S,
) -> dict[str, Any]:
    """Generate the paired 20-seed (40-cell) CPU Spot manifest and verify all locks."""
    seed_list = list(seeds or DEFAULT_SEEDS_20)
    if len(set(seed_list)) != len(seed_list):
        raise ValueError("seeds must be unique")
    out_root = output_dir or (SWEEP_DIR / "out")
    cells: list[dict[str, Any]] = []
    for seed in seed_list:
        for arm in ("producer", "null"):
            cfg = build_layer2_arm_config(
                seed,
                arm,
                output_dir=out_root,
                total_time_s=total_time_s,
            )
            tag = f"{arm}_seed{seed}"
            validate_locked_physics_explicit(cfg, tag)
            cells.append(
                {
                    "cell_id": tag,
                    "tag": tag,
                    "arm": arm,
                    "seed": seed,
                    "config": cfg,
                }
            )
    execution_sha = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=REPO, text=True,
    ).strip()
    return {
        "campaign": "B4_layer2_48h_20seed_sweep",
        "execution_source_sha": execution_sha,
        "compute_policy": {
            "instance_type": "c6i.large",
            "purchase_option": "SPOT",
            "gpu_allowed": False,
            "estimated_usd_per_cell": 0.28,
            "job_queue": "gutibm-cpu-spot",
        },
        "horizon_s": total_time_s,
        "n_seeds": len(seed_list),
        "n_cells": len(cells),
        "locked_physics": LOCKED_PHYSICS_KEYS,
        "cells": cells,
    }


def manifest_execution_source_sha(path: Path) -> str:
    if not path.is_file():
        return ""
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return ""
    return str(payload.get("execution_source_sha") or "") if isinstance(payload, dict) else ""


def manifest_content_equivalent(path: Path, manifest: dict[str, Any]) -> bool:
    if not path.is_file():
        return False
    try:
        existing = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return False
    if not isinstance(existing, dict):
        return False
    old_content = dict(existing)
    new_content = dict(manifest)
    old_content.pop("execution_source_sha", None)
    new_content.pop("execution_source_sha", None)
    return old_content == new_content


def generation_inputs_changed(old_sha: str, new_sha: str) -> bool:
    if not old_sha or old_sha == new_sha:
        return old_sha != new_sha
    diff = subprocess.run(
        [
            "git", "diff", "--name-only", old_sha, new_sha, "--",
            "experiments/campaign_numerics.py",
            "experiments/layer2_48h_sweep/prepare.py",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=False,
    )
    return diff.returncode != 0 or bool(diff.stdout.strip())


def write_manifest_preserving_stable_sha(path: Path, manifest: dict[str, Any], *, force: bool = False) -> bool:
    """Write a manifest only when its input-defining content changes.

    ``execution_source_sha`` is generation provenance, not a content field.  If
    regeneration at a later unrelated HEAD produces the same cells/pins/paths,
    keeping the prior SHA avoids dirtying the tracked compact manifest and
    blocking the submitter's clean-tree identity check.
    """
    rendered = json.dumps(manifest, indent=2) + "\n"
    if path.is_file() and not force:
        try:
            existing = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            existing = None
        if isinstance(existing, dict):
            old_content = dict(existing)
            new_content = dict(manifest)
            old_content.pop("execution_source_sha", None)
            new_content.pop("execution_source_sha", None)
            if old_content == new_content:
                return False
    path.write_text(rendered, encoding="utf-8")
    return True


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=SWEEP_DIR / "out")
    parser.add_argument("--horizon-s", type=float, default=HORIZON_48H_S)
    parser.add_argument("--n-seeds", type=int, default=20)
    args = parser.parse_args()

    seeds = DEFAULT_SEEDS_20[: args.n_seeds]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = generate_manifest(
        seeds=seeds,
        output_dir=args.output_dir,
        total_time_s=args.horizon_s,
    )
    configs_dir = args.output_dir / "configs"
    configs_dir.mkdir(parents=True, exist_ok=True)
    for cell in manifest["cells"]:
        cfg_path = configs_dir / f"{cell['cell_id']}.json"
        cfg_path.write_text(json.dumps(cell["config"], indent=2) + "\n", encoding="utf-8")

    full_path = args.output_dir / "manifest.full.json"
    prior_sha = manifest_execution_source_sha(full_path)
    generation_changed = generation_inputs_changed(prior_sha, str(manifest["execution_source_sha"]))
    content_changed = not manifest_content_equivalent(full_path, manifest)
    rewrite = generation_changed or content_changed
    write_manifest_preserving_stable_sha(full_path, manifest, force=rewrite)
    manifest_summary = {k: v for k, v in manifest.items() if k != "cells"}
    manifest_summary["cell_ids"] = [c["cell_id"] for c in manifest["cells"]]
    write_manifest_preserving_stable_sha(SWEEP_DIR / "manifest.json", manifest_summary, force=rewrite)
    print(f"Prepared {len(manifest['cells'])} locked Layer-2 configs in {configs_dir}")


if __name__ == "__main__":
    main()
