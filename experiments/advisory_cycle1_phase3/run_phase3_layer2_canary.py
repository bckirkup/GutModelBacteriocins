#!/usr/bin/env python3
"""Run and summarize the 20-seed x 12-live-patch (240 live crypts) Phase 3 Layer-2 canary."""

from __future__ import annotations

import argparse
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
OUT_REPO = REPO / "experiments/advisory_cycle1_phase3"
DEFAULT_CANARY_DIR = OUT_REPO / "out" / "l2_canary"


def current_git_sha() -> str:
    cp = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    sha = cp.stdout.strip()
    dirty = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    return f"{sha}-dirty" if dirty else sha


def is_valid_cached_run(
    path: Path, expected_sha: str, expected_bloom: float, target_h: int
) -> bool:
    if expected_sha.endswith("-dirty"):
        return False
    if not path.exists() or path.stat().st_size <= 100:
        return False
    try:
        d = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    sha = str(d.get("git_sha", ""))
    if not sha or sha.endswith("-dirty") or sha != expected_sha:
        return False
    if abs(float(d.get("bloom_factor", -1.0)) - expected_bloom) > 1e-6:
        return False
    samples = d.get("samples") or []
    return any(round(float(x.get("t", -1.0)) / 3600.0) == target_h for x in samples)


def run_one(
    seed: int,
    horizon_h: int,
    canary_dir: Path,
    *,
    reuse_cache: bool,
    expected_sha: str,
) -> tuple[int, float, Path]:
    out_json = canary_dir / f"live_p3_s{seed:02d}_{horizon_h}h.json"
    if reuse_cache and is_valid_cached_run(out_json, expected_sha, 100.0, horizon_h):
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
    parser = argparse.ArgumentParser(description="Run Phase 3 Layer-2 20-seed canary.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_CANARY_DIR,
        help="Directory for per-seed raw JSON outputs (default: repo-local out/l2_canary).",
    )
    parser.add_argument(
        "--reuse-cache",
        action="store_true",
        help="Reuse existing outputs only when git_sha, bloom_factor, and horizon match.",
    )
    parser.add_argument(
        "--smoke-48h-json",
        type=Path,
        default=None,
        help="Optional path to a 48h seed-1 smoke JSON to include in the summary.",
    )
    args = parser.parse_args()
    canary_dir: Path = args.out_dir.resolve()
    canary_dir.mkdir(parents=True, exist_ok=True)
    smoke_48h_json: Path | None = (
        args.smoke_48h_json.resolve() if args.smoke_48h_json else None
    )
    expected_sha = current_git_sha()

    seeds = list(range(1, 21))
    t0 = time.time()
    runtimes: list[float] = []
    paths: list[Path] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [
            (
                s,
                pool.submit(
                    run_one,
                    s,
                    12,
                    canary_dir,
                    reuse_cache=args.reuse_cache,
                    expected_sha=expected_sha,
                ),
            )
            for s in seeds
        ]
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
        "smoke_48h_seed1": (
            summarize_run(smoke_48h_json, 48)
            if smoke_48h_json and smoke_48h_json.exists()
            else None
        ),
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
