"""Geometry/seed gate for the split v2.2.0 Wave F3 launch package."""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    validate_input_directory,
    validate_input_path,
    write_text_file,
)

EXPECTED_TOTALS = {
    "manifest_f3a_primary_heldout_canary20.json": 20,
    "manifest_f3a_primary_heldout_remainder71.json": 71,
    "manifest_f3b_null_and_purge.json": 131,
    "manifest_f3b_purge_controls.json": 20,
    "manifest_f3c_global_sensitivity.json": 146,
    "manifest_f3d_human_lysogen.json": 140,
    "manifest_f3d_murine_lysogen.json": 80,
}
REQUIRED_L3 = {
    "enabled": True,
    "ecology_v2_enabled": True,
    "interfaces_v2_mode": True,
    "use_patch_table_v2": True,
    "n_patches_per_region": 400,
    "lumen_seed_cells": 100000000.0,
    "patch_table_v2_stratum_supply_mode": "layer2_stratum_defaults",
}


def load_json(path: Path) -> Any:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def gate(package: Path, full_dir: Path) -> dict[str, Any]:
    failures: list[str] = []
    manifests = {name: load_json(package / name) for name in EXPECTED_TOTALS}
    rows: dict[str, Any] = {}
    all_arm_ids: list[str] = []
    all_config_hashes: list[str] = []
    host_counts: Counter[str] = Counter()
    total_config_count = 0

    for name, expected_total in EXPECTED_TOTALS.items():
        manifest = manifests[name]
        arms = list(manifest["arms"])
        problems = []
        if int(manifest["total_arms"]) != expected_total or len(arms) != expected_total:
            problems.append(f"total {manifest.get('total_arms')}/{len(arms)} != {expected_total}")
        if [int(a["index"]) for a in arms] != list(range(len(arms))):
            problems.append("indices are not contiguous array positions")
        ids = [str(a["arm_id"]) for a in arms]
        if len(ids) != len(set(ids)):
            problems.append("duplicate arm IDs inside manifest")
        all_arm_ids.extend(ids)
        for arm in arms:
            cfg = load_json(package / str(arm["relative_config_path"]))
            l3 = cfg["layer3"]
            total_config_count += 1
            host_counts[str(l3.get("host_preset"))] += 1
            all_config_hashes.append(str(arm["config_sha256"]))
            for key, expected in REQUIRED_L3.items():
                if l3.get(key) != expected:
                    problems.append(f"{arm['arm_id']}: layer3.{key}={l3.get(key)!r} != {expected!r}")
            if not math.isclose(float(cfg.get("bio_dt", 0.0)), 60.0, rel_tol=0.0, abs_tol=1e-12):
                problems.append(f"{arm['arm_id']}: bio_dt != 60")
            if "layer2" in cfg:
                problems.append(f"{arm['arm_id']}: unexpected layer2 object")
        rows[name] = {"total_arms": len(arms), "problems": sorted(set(problems))}
        failures.extend(f"{name}: {p}" for p in sorted(set(problems)))

    if len(all_arm_ids) != len(set(all_arm_ids)):
        failures.append("duplicate arm IDs across launch package")
    if len(all_config_hashes) != len(set(all_config_hashes)):
        failures.append("duplicate config hashes across launch package")

    canary = manifests["manifest_f3a_primary_heldout_canary20.json"]["arms"]
    remainder = manifests["manifest_f3a_primary_heldout_remainder71.json"]["arms"]
    canary_checks = {
        "all_long01": all(a["benchmark_id"] == "LONG-01" for a in canary),
        "all_human_mri_v2": all(a["host_preset"] == "human_mri_v2" for a in canary),
        "seeds_exact_830100_830119": sorted(int(a["seed"]) for a in canary) == list(range(830100, 830120)),
        "remainder_excludes_long01": all(a["benchmark_id"] != "LONG-01" for a in remainder),
        "canary_remainder_disjoint": not ({a["arm_id"] for a in canary} & {a["arm_id"] for a in remainder}),
    }
    full_f3a = load_json(full_dir / "manifest_f3a_primary_heldout.json")
    full_map = {a["arm_id"]: a["config_sha256"] for a in full_f3a["arms"]}
    split_map = {a["arm_id"]: a["config_sha256"] for a in [*canary, *remainder]}
    canary_checks["split_union_exactly_full_f3a"] = split_map == full_map
    for name, passed in canary_checks.items():
        if not passed:
            failures.append(f"F3a canary split: {name}")

    f3d = {}
    for name in ("manifest_f3d_human_lysogen.json", "manifest_f3d_murine_lysogen.json"):
        cells: dict[str, set[int]] = defaultdict(set)
        counts: Counter[str] = Counter()
        for arm in manifests[name]["arms"]:
            cell = str((arm.get("metadata") or {}).get("f3d_cell_id"))
            cells[cell].add(int(arm["seed"]))
            counts[cell] += 1
        exact = bool(cells) and all(len(seeds) == 20 and counts[cell] == 20 for cell, seeds in cells.items())
        f3d[name] = {"cells": len(cells), "exact_20_unique_seeds_per_cell": exact}
        if not exact:
            failures.append(f"{name}: F3d cells do not each have 20 unique seeds")

    f3c_groups: dict[tuple[str, int], dict[str, Any]] = defaultdict(dict)
    for arm in manifests["manifest_f3c_global_sensitivity.json"]["arms"]:
        meta = arm.get("metadata") or {}
        if "lhs_draw_index" not in meta or "regime" not in meta:
            continue
        subblock = str(meta.get("sensitivity_subblock"))
        draw = int(meta["lhs_draw_index"])
        regime = str(meta["regime"])
        f3c_groups[(subblock, draw)][regime] = {
            "arm_id": arm["arm_id"],
            "mc_seed": meta.get("patch_table_v2_mc_replicate_seed"),
        }
    paired_draws = 0
    coupling_draws = 0
    f3c_pair_failures = []
    for (subblock, draw), group in sorted(f3c_groups.items()):
        if subblock == "single_host_mechanistic":
            if set(group) != {"human_multiguild", "murine_csr"}:
                f3c_pair_failures.append(f"draw {draw}: incomplete single-host regimes {sorted(group)}")
                continue
            seeds = {group["human_multiguild"]["mc_seed"], group["murine_csr"]["mc_seed"]}
            if len(seeds) != 1 or not isinstance(next(iter(seeds)), int) or 0 in seeds:
                f3c_pair_failures.append(f"draw {draw}: paired MC seeds invalid {sorted(seeds, key=str)}")
                continue
            paired_draws += 1
        elif subblock == "col07_cohousing_coupling":
            if set(group) != {"col07_multihost_coupling"}:
                f3c_pair_failures.append(f"draw {draw}: incomplete COL-07 coupling regimes {sorted(group)}")
                continue
            coupling_draws += 1
        else:
            f3c_pair_failures.append(f"draw {draw}: unknown sensitivity_subblock {subblock!r}")
    if paired_draws != 64 or coupling_draws != 18:
        f3c_pair_failures.append(
            f"expected 64 paired single-host draws and 18 COL-07 coupling draws; got {paired_draws}/{coupling_draws}"
        )
    if f3c_pair_failures:
        failures.extend(f"F3c MC replicate pairing: {p}" for p in f3c_pair_failures)

    report = {
        "schema": "release_v220_geometry_seed_gate.v1",
        "passed": not failures,
        "failures": failures,
        "manifest_rows": rows,
        "total_manifest_arms_including_split": sum(EXPECTED_TOTALS.values()),
        "total_config_count": total_config_count,
        "unique_arm_ids": len(set(all_arm_ids)),
        "unique_config_hashes": len(set(all_config_hashes)),
        "host_preset_counts": dict(sorted(host_counts.items())),
        "f3a_canary_checks": canary_checks,
        "f3d_seed_census": f3d,
        "f3c_paired_mc_draws_valid": paired_draws,
        "f3c_col07_coupling_draws_valid": coupling_draws,
        "required_layer3_geometry": REQUIRED_L3,
    }
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", required=True)
    parser.add_argument("--full-dir", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()
    report = gate(validate_input_directory(args.package), validate_input_directory(args.full_dir))
    write_text_file(args.report, json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": report["passed"], "failure_count": len(report["failures"])}))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
