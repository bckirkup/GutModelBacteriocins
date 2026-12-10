#!/usr/bin/env python3
"""Run and summarize the 20-seed x 12-live-patch (240 live crypts) Phase 3 Layer-2 canary."""

from __future__ import annotations

import csv
import json
import statistics as st
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[2]
BIN = REPO / "build-serial/tests/advisory_phase1"
SMOKE_DIR = Path("/tmp/p3_smoke")
CANARY_DIR = Path("/tmp/p3_l2_canary")
OUT_REPO = REPO / "experiments/advisory_cycle1_phase3"


def run_one(seed: int, horizon_h: int) -> tuple[int, float, Path]:
    out_json = CANARY_DIR / f"live_p3_s{seed:02d}_{horizon_h}h.json"
    if out_json.exists() and out_json.stat().st_size > 100:
        return 0, 0.0, out_json
    t0 = time.time()
    cp = subprocess.run(
        [
            str(BIN),
            "--mode",
            "live",
            "--live-mode",
            "inherit",
            "--bloom-factor",
            "100",
            "--n-live",
            "12",
            "--shelter-scale",
            "0",
            "--seed",
            str(seed),
            "--horizon-h",
            str(horizon_h),
            "--out",
            str(out_json),
        ],
        cwd=REPO,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return cp.returncode, time.time() - t0, out_json


def summarize_run(path: Path, target_h: int) -> dict[str, Any]:
    d = json.loads(path.read_text())
    live_ids = [p["id"] for p in d["patches"] if p["live"]]
    halts = [
        p["halt_time_s"] / 3600.0
        for p in d["patches"]
        if p["live"] and p["halt_time_s"] >= 0 and p["halt_time_s"] <= target_h * 3600.0
    ]
    sample = [x for x in d["samples"] if round(x["t"] / 3600.0) == target_h][-1]
    n1 = [sample["n1"][i] for i in live_ids]
    n2 = [sample["n2"][i] for i in live_ids]
    tot = [a + b for a, b in zip(n1, n2)]
    occ_idx = [k for k, t in enumerate(tot) if t >= 10]
    patch_excl = sum(1 for k in occ_idx if n1[k] == 0 or n2[k] == 0)
    seg_n1 = sum(n1)
    seg_n2 = sum(n2)
    seg_excl = seg_n1 == 0 or seg_n2 == 0
    return {
        "seed": d["seed"],
        "git_sha": d["git_sha"][:10],
        "bloom_factor": d["bloom_factor"],
        "horizon_h": target_h,
        "closure_failures": d["closure_failures"],
        "n_live": len(live_ids),
        "n_halted": len(halts),
        "n_occ_ge10": len(occ_idx),
        "patch_excl": patch_excl,
        "seg_n1": seg_n1,
        "seg_n2": seg_n2,
        "seg_excl": seg_excl,
        "median_N": st.median(tot),
        "max_N": max(tot),
        "pool_to_live_reached": sum(
            1 for p in d["patches"] if p["live"] and p["pool_to_live_cells"] > 0
        ),
    }


def main() -> None:
    CANARY_DIR.mkdir(parents=True, exist_ok=True)
    # Reuse already-completed 48h seed 1 and 12h seed 3 if present
    s1_src = SMOKE_DIR / "live_s1.json"
    s1_dst = CANARY_DIR / "live_p3_s01_12h.json"
    if s1_src.exists() and not s1_dst.exists():
        s1_dst.write_text(s1_src.read_text())
    s3_src = SMOKE_DIR / "live_s3_12h.json"
    s3_dst = CANARY_DIR / "live_p3_s03_12h.json"
    if s3_src.exists() and not s3_dst.exists():
        s3_dst.write_text(s3_src.read_text())

    seeds = list(range(1, 21))
    t0 = time.time()
    runtimes: list[float] = []
    paths: list[Path] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [(s, pool.submit(run_one, s, 12)) for s in seeds]
        for s, fut in futs:
            rc, rt, p = fut.result()
            if rc != 0:
                raise RuntimeError(f"seed {s} failed rc={rc}")
            if rt > 0:
                runtimes.append(rt)
            paths.append(p)

    rows = [summarize_run(p, 12) for p in sorted(paths)]
    total_live = sum(r["n_live"] for r in rows)
    total_halted = sum(r["n_halted"] for r in rows)
    total_occ = sum(r["n_occ_ge10"] for r in rows)
    total_patch_excl = sum(r["patch_excl"] for r in rows)
    total_seg_excl = sum(1 for r in rows if r["seg_excl"])
    total_closure_fail = sum(r["closure_failures"] for r in rows)
    total_reseed_reached = sum(r["pool_to_live_reached"] for r in rows)

    summary = {
        "n_seeds": len(rows),
        "horizon_h": 12,
        "total_live_patches": total_live,
        "bloom_halted_count": total_halted,
        "bloom_halted_frac": round(total_halted / total_live, 6),
        "occ_ge10_count": total_occ,
        "occ_ge10_frac": round(total_occ / total_live, 4),
        "segment_neutral_false_excl_count": total_seg_excl,
        "segment_neutral_false_excl_frac": round(total_seg_excl / len(rows), 4),
        "patch_level_neutral_excl_count": total_patch_excl,
        "patch_level_neutral_excl_frac": round(total_patch_excl / max(total_occ, 1), 4),
        "pool_to_live_reached_frac": round(total_reseed_reached / total_live, 4),
        "closure_failures": total_closure_fail,
        "median_patch_N_across_seeds": round(st.median(r["median_N"] for r in rows), 1),
        "max_patch_N": max(r["max_N"] for r in rows),
        "mean_12h_seed_wall_s": round(st.mean(runtimes), 1) if runtimes else 0.0,
        "canary_wall_s": round(time.time() - t0, 1),
        "smoke_48h_seed1": summarize_run(s1_src, 48) if s1_src.exists() else None,
        "aws_batch_48h_sizing": {
            "measured_48h_wall_s_per_seed_1vcpu": 1464.0,
            "measured_peak_rss_mb": 288.0,
            "recommended_instance": "c6i.large (2 vCPU, 4 GB RAM, Spot ~$0.034/hr)",
            "per_cell_20_seeds_core_hours": round(20 * 1464.0 / 3600.0, 2),
            "per_cell_20_seeds_spot_usd_est": round(20 * (1464.0 / 3600.0) * 0.034, 3),
            "per_cell_20_seeds_ondemand_usd_est": round(20 * (1464.0 / 3600.0) * 0.085, 3),
        },
    }

    (OUT_REPO / "phase3_locked_layer2_canary_20seed.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    with (OUT_REPO / "phase3_locked_layer2_canary_20seed.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
