"""Prepare the bounded v2.2.0 Wave F3 canary/remainder launch package.

The generator writes the exact six production sub-wave manifests.  This script
performs one operational split only: the first 20 F3a arms, which are the complete
LONG-01 human longitudinal mechanistic cohort, become the campaign canary; the
remaining 71 F3a arms become a contiguous remainder array.  Arm JSON content,
seeds, arm IDs, and config hashes are not modified.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_directory,
    validate_input_path,
    write_text_file,
)

F3A = "F3a_primary_heldout"
CANARY_BENCHMARK = "LONG-01"
CANARY_COUNT = 20
OTHER_MANIFESTS = (
    "manifest_f3b_null_and_purge.json",
    "manifest_f3b_purge_controls.json",
    "manifest_f3c_global_sensitivity.json",
    "manifest_f3d_human_lysogen.json",
    "manifest_f3d_murine_lysogen.json",
)


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def rewrite_subset(
    source: dict[str, Any],
    arms: list[dict[str, Any]],
    *,
    role: str,
    source_sha256: str,
    selection_rule: str,
) -> dict[str, Any]:
    rewritten = copy.deepcopy(source)
    rewritten_arms = []
    for position, arm in enumerate(arms):
        item = copy.deepcopy(arm)
        item["index"] = position
        rewritten_arms.append(item)
    rewritten["arms"] = rewritten_arms
    rewritten["total_arms"] = len(rewritten_arms)
    rewritten["benchmark_arm_counts"] = dict(
        sorted(Counter(str(arm["benchmark_id"]) for arm in rewritten_arms).items())
    )
    rewritten["partition_arm_counts"] = dict(
        sorted(Counter(str(arm["partition"]) for arm in rewritten_arms).items())
    )
    estimated = float((source.get("compute") or {}).get("estimated_cpu_hours", 0.0))
    if estimated > 0.0 and int(source.get("total_arms", 0)) > 0:
        rewritten.setdefault("compute", {})["estimated_cpu_hours"] = round(
            estimated * len(rewritten_arms) / int(source["total_arms"]), 6
        )
    rewritten["v220_operational_split"] = {
        "schema": "release_v220_f3a_canary_split.v1",
        "role": role,
        "source_manifest": "manifest_f3a_primary_heldout.json",
        "source_manifest_sha256": source_sha256,
        "source_total_arms": int(source["total_arms"]),
        "selection_rule": selection_rule,
        "arm_content_modified": False,
        "indices_renumbered_contiguously_for_batch_array": True,
    }
    return rewritten


def write_json(path: Path, payload: dict[str, Any]) -> str:
    text = strict_json(payload)
    write_text_file(path, text)
    return sha256_text(text)


def prepare(input_dir: Path, output_dir: Path) -> dict[str, Any]:
    input_dir = validate_input_directory(input_dir)
    output_dir = prepare_output_directory(output_dir)
    source_path = validate_input_path(input_dir / "manifest_f3a_primary_heldout.json")
    source_text = source_path.read_text(encoding="utf-8")
    source = json.loads(source_text)
    source_sha = sha256_text(strict_json(source))
    arms = list(source["arms"])
    if int(source["total_arms"]) != 91 or len(arms) != 91:
        raise ValueError(f"expected 91 F3a arms, got total={source.get('total_arms')} len={len(arms)}")
    canary = arms[:CANARY_COUNT]
    remainder = arms[CANARY_COUNT:]
    if len(remainder) != 71:
        raise ValueError(f"expected 71 F3a remainder arms, got {len(remainder)}")
    if not all(str(arm["benchmark_id"]) == CANARY_BENCHMARK for arm in canary):
        raise ValueError("first 20 F3a arms are not the complete LONG-01 cohort")
    if any(str(arm["benchmark_id"]) == CANARY_BENCHMARK for arm in remainder):
        raise ValueError("LONG-01 arms appear outside the first-20 canary cohort")
    if {arm["arm_id"] for arm in canary} & {arm["arm_id"] for arm in remainder}:
        raise ValueError("canary/remainder arm IDs overlap")

    canary_manifest = rewrite_subset(
        source,
        canary,
        role="canary",
        source_sha256=source_sha,
        selection_rule="first 20 contiguous F3a arms; complete LONG-01 human longitudinal mechanistic cohort",
    )
    remainder_manifest = rewrite_subset(
        source,
        remainder,
        role="remainder",
        source_sha256=source_sha,
        selection_rule="remaining 71 contiguous F3a arms after LONG-01 canary",
    )
    canary_path = output_dir / "manifest_f3a_primary_heldout_canary20.json"
    remainder_path = output_dir / "manifest_f3a_primary_heldout_remainder71.json"
    canary_sha = write_json(canary_path, canary_manifest)
    remainder_sha = write_json(remainder_path, remainder_manifest)

    copied = {}
    copied_counts = {}
    for name in OTHER_MANIFESTS:
        src = input_dir / name
        dst = output_dir / name
        shutil.copyfile(validate_input_path(src), dst)
        copied[name] = sha256_text(dst.read_text(encoding="utf-8"))
        copied_counts[name] = int(json.loads(dst.read_text(encoding="utf-8"))["total_arms"])

    # Config files are content-addressed by relative path in the manifests. Copy
    # the config tree once; both split manifests reference disjoint subsets.
    for child in input_dir.iterdir():
        if child.is_dir() and child.name.startswith("f3"):
            dst = output_dir / child.name
            if dst.exists():
                shutil.rmtree(dst)
            shutil.copytree(child, dst)
    index = {
        "schema": "release_v220_wave_f3_launch_plan.v1",
        "canary_launch_id": "release-v2.2.0-fceb08b1-canary",
        "main_launch_id": "release-v2.2.0-fceb08b1",
        "campaign_gate": "submit canary only after explicit user authorization; stop and report after canary readout before main submission",
        "canary": {
            "sub_wave": F3A,
            "arms": 20,
            "benchmark_cell": CANARY_BENCHMARK,
            "manifest": canary_path.name,
            "manifest_sha256": canary_sha,
        },
        "main_after_canary_pass": {
            "manifests": [
                {"file": remainder_path.name, "arms": 71, "sha256": remainder_sha},
                *[
                    {"file": name, "arms": copied_counts[name], "sha256": copied[name]}
                    for name in OTHER_MANIFESTS
                ],
            ],
            "total_arms": 71 + sum(copied_counts.values()),
        },
        "total_production_f3_arms_including_canary": 91 + sum(copied_counts.values()),
        "arm_content_modified": False,
    }
    write_json(output_dir / "wave_f3_v220_launch_plan.json", index)
    return index


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    index = prepare(validate_input_directory(args.input_dir), Path(args.output_dir))
    print(json.dumps(index, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
