#!/usr/bin/env python3
"""ADV-025 reattach_p0-fixed conditional LHS on locked origin/main physics.

Holds ``layer3.reattach_p0`` fixed at the locked ``human_mri`` preset value and
samples the remaining 5 Phase-3 parameters across the ADV-015 out-of-sample
ranges with ``n >= 5`` seeds per draw, checking:
  - Cross-seed Spearman rho >= 0.80
  - Cross-seed coefficient of variation (CV) < 25%
  - 100% closed Layer-3 mass/cell ledgers
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import os
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
from campaign_numerics import pin_and_validate_campaign_numerics

BASE_L3_CFG = (
    REPO
    / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
)
OUT_DIR = REPO / "experiments/advisory_cycle1_phase3"
DEFAULT_TMP = OUT_DIR / "out" / "conditional_lhs"

CHAIN_ENDPOINT_S = 259200.0
CHAIN_TOTAL_S = 259260.0
CHAIN_WINDOW_START_S = 172800.0
SEEDS_5 = [41001, 41002, 41003, 41004, 41005]


def _default_binary() -> Path:
    env_bin = os.environ.get("GUTIBM_BIN")
    if env_bin:
        return Path(env_bin)
    for candidate in (
        Path.home() / "gutibm-build-serial/gut_ibm",
        REPO / "build-serial/gut_ibm",
        REPO / "build/gut_ibm",
    ):
        if candidate.is_file():
            return candidate
    return Path.home() / "gutibm-build-serial/gut_ibm"


def latin_hypercube(n_draws: int, dims: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    u = np.empty((n_draws, dims), dtype=np.float64)
    for j in range(dims):
        perm = rng.permutation(n_draws)
        jitter = rng.uniform(0.0, 1.0, size=n_draws)
        u[:, j] = (perm + jitter) / float(n_draws)
    return u


def _rankdata(xs: list[float]) -> list[float]:
    order = sorted(range(len(xs)), key=lambda idx: xs[idx])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and math.isclose(
            xs[order[j + 1]], xs[order[i]], rel_tol=1e-12, abs_tol=1e-15
        ):
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman_rho(xs: list[float], ys: list[float]) -> float:
    rx = _rankdata(xs)
    ry = _rankdata(ys)
    mx = statistics.mean(rx)
    my = statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if math.isclose(dx, 0.0, abs_tol=1e-15) or math.isclose(dy, 0.0, abs_tol=1e-15):
        return 0.0
    return num / (dx * dy)


def build_conditional_cfg(
    draw_params: dict[str, float],
    seed: int,
    tag: str,
    tmp_dir: Path,
) -> dict[str, Any]:
    base = json.loads(BASE_L3_CFG.read_text(encoding="utf-8"))
    base["seed"] = seed
    base["total_time"] = CHAIN_TOTAL_S
    for k in [k for k in base if k.startswith("metabolism.")]:
        base.pop(k, None)

    l3 = base["layer3"]
    for k in [
        k
        for k in l3
        if k.endswith(
            ("_transit_h", "_lumen_volume_l", "_mucosal_area_m2", "_scalar_mix_h")
        )
        or k in ("reattach_p0", "stool_g_per_day", "purge_at_h", "purge_at_s")
    ]:
        l3.pop(k, None)

    # Hold reattach_p0 fixed at locked human_mri preset default (no override).
    l3["host_preset"] = "human_mri"
    l3["n_patches_per_region"] = 400
    l3["purge_at_s"] = -1.0
    l3["f_edge"] = 0.2
    l3["summary_interval_steps"] = 60
    l3["cecum_background_scfa_mol_m3"] = 125.0 * draw_params["scfa_scale"]
    l3["transverse_background_scfa_mol_m3"] = 100.0 * draw_params["scfa_scale"]
    l3["descending_background_scfa_mol_m3"] = 80.0 * draw_params["scfa_scale"]
    l3["lumen_carbon_maintenance_rate"] = draw_params["lumen_carbon_maintenance_rate"]
    l3["cecum_transit_h"] = 12.0 * draw_params["transit_scale"]
    l3["transverse_transit_h"] = 8.0 * draw_params["transit_scale"]
    l3["descending_transit_h"] = 10.0 * draw_params["transit_scale"]
    l3["timeseries_file"] = str(tmp_dir / f"{tag}_seed{seed}_ts.csv")
    l3["provenance_file"] = str(tmp_dir / f"{tag}_seed{seed}_prov.json")

    base["metabolism.yield_carbon"] = draw_params["yield_carbon"]
    base["acid_inhibition_Ki"] = draw_params["acid_inhibition_Ki"]
    base["_comment"] = [
        f"ADV-025 conditional LHS (reattach_p0 fixed) tag={tag} seed={seed}"
    ]
    return pin_and_validate_campaign_numerics(base, f"conditional_lhs:{tag}")


def extract_metrics(tag: str, seed: int, tmp_dir: Path) -> dict[str, Any]:
    ts_path = tmp_dir / f"{tag}_seed{seed}_ts.csv"
    prov_path = tmp_dir / f"{tag}_seed{seed}_prov.json"
    with ts_path.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    final = rows[-3:]
    if abs(float(final[0]["time_s"]) - CHAIN_ENDPOINT_S) > 1e-3:
        raise RuntimeError(f"{tag} seed {seed}: incomplete endpoint {final[0]['time_s']}")
    win = [r for r in rows if float(r["time_s"]) >= CHAIN_WINDOW_START_S - 1e-6]
    occ_mean = statistics.mean(float(r["occ_frac"]) for r in win)
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    l3_prov = prov.get("layer3", {})
    hsc = l3_prov.get("host_scale_consistency", {})
    stool_g_day = float(hsc.get("stool_g_per_day", 128.0))
    stool_cum = float(final[-1]["stool_cum"])
    stool_cfu_g = stool_cum / (3.0 * stool_g_day) if stool_g_day > 0 else 0.0
    ledger_ok = all(int(r.get("ledger_ok", 0)) == 1 for r in final)
    return {
        "occ_mean": occ_mean,
        "stool_cfu_g": stool_cfu_g,
        "ledger_closed": ledger_ok,
        "reattach_p0_locked": l3_prov.get("reattach_p0"),
    }


def _run_one(binary: Path, cfg_path: Path, log_path: Path) -> tuple[int, float]:
    t0 = time.time()
    with log_path.open("w", encoding="utf-8") as fh:
        cp = subprocess.run(
            [str(binary), str(cfg_path)],
            cwd=REPO,
            stdout=fh,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return cp.returncode, time.time() - t0


def _lhs_draws_and_jobs(
    u: Any,
    seed_list: list[int],
    tmp_dir: Path,
) -> tuple[list[dict[str, float]], list[tuple[int, int, str, Path, Path]]]:
    draws: list[dict[str, float]] = []
    jobs: list[tuple[int, int, str, Path, Path]] = []
    for idx, row in enumerate(u):
        params = {
            "draw": float(idx),
            "acid_inhibition_Ki": float(1.0 + row[0] * 1.5),
            "yield_carbon": float(2.5 + row[1] * 2.0),
            "scfa_scale": float(0.6 + row[2] * 0.8),
            "lumen_carbon_maintenance_rate": float(1.0e-5 + row[3] * 2.5e-5),
            "transit_scale": float(0.7 + row[4] * 0.6),
        }
        draws.append(params)
        for s_idx, seed in enumerate(seed_list):
            tag = f"clhs_{idx:02d}_s{s_idx}"
            cfg = build_conditional_cfg(params, seed, tag, tmp_dir)
            cfg_p = tmp_dir / f"{tag}.json"
            log_p = tmp_dir / f"{tag}.log"
            cfg_p.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
            jobs.append((idx, s_idx, tag, cfg_p, log_p))
    return draws, jobs


def _run_lhs_jobs(
    binary: Path,
    jobs: list[tuple[int, int, str, Path, Path]],
    seed_list: list[int],
    tmp_dir: Path,
    workers: int,
) -> tuple[dict[tuple[int, int], dict[str, Any]], float]:
    results: dict[tuple[int, int], dict[str, Any]] = {}
    t_start = time.time()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [
            (idx, s_idx, tag, pool.submit(_run_one, binary, cp, lp))
            for idx, s_idx, tag, cp, lp in jobs
        ]
        for idx, s_idx, tag, fut in futs:
            rc, wall_s = fut.result()
            if rc != 0:
                raise RuntimeError(f"Conditional LHS failed: {tag} rc={rc}")
            rec = extract_metrics(tag, seed_list[s_idx], tmp_dir)
            rec["wall_s"] = round(wall_s, 3)
            results[(idx, s_idx)] = rec
    return results, round(time.time() - t_start, 2)


def _lhs_cross_seed_rhos(
    results: dict[tuple[int, int], dict[str, Any]],
    seed_list: list[int],
    n_draws: int,
) -> tuple[list[float], list[float]]:
    # Cross-seed Spearman rho across all C(n_seeds, 2) seed pairs
    occ_rhos: list[float] = []
    stool_rhos: list[float] = []
    for a, b in itertools.combinations(range(len(seed_list)), 2):
        occ_a = [results[(i, a)]["occ_mean"] for i in range(n_draws)]
        occ_b = [results[(i, b)]["occ_mean"] for i in range(n_draws)]
        stool_a = [results[(i, a)]["stool_cfu_g"] for i in range(n_draws)]
        stool_b = [results[(i, b)]["stool_cfu_g"] for i in range(n_draws)]
        occ_rhos.append(spearman_rho(occ_a, occ_b))
        stool_rhos.append(spearman_rho(stool_a, stool_b))
    return occ_rhos, stool_rhos


def _lhs_draw_summaries(
    draws: list[dict[str, float]],
    results: dict[tuple[int, int], dict[str, Any]],
    seed_list: list[int],
) -> tuple[list[dict[str, Any]], list[float], list[float], bool]:
    draw_summaries: list[dict[str, Any]] = []
    occ_cvs: list[float] = []
    stool_cvs: list[float] = []
    all_closed = True
    for i, params in enumerate(draws):
        occs = [results[(i, s)]["occ_mean"] for s in range(len(seed_list))]
        stools = [results[(i, s)]["stool_cfu_g"] for s in range(len(seed_list))]
        closed = all(results[(i, s)]["ledger_closed"] for s in range(len(seed_list)))
        all_closed = all_closed and closed
        occ_m = statistics.mean(occs)
        occ_sd = statistics.stdev(occs)
        occ_cv = (occ_sd / occ_m) * 100.0 if occ_m > 0.0 else 0.0
        stool_m = statistics.mean(stools)
        stool_sd = statistics.stdev(stools)
        stool_cv = (stool_sd / stool_m) * 100.0 if stool_m > 0.0 else 0.0
        occ_cvs.append(occ_cv)
        stool_cvs.append(stool_cv)
        draw_summaries.append(
            {
                "draw": i,
                **{k: round(v, 7) for k, v in params.items() if k != "draw"},
                "occ_mean": round(occ_m, 6),
                "occ_cv_pct": round(occ_cv, 3),
                "stool_cfu_g_mean": round(stool_m, 3),
                "stool_cv_pct": round(stool_cv, 3),
                "all_ledgers_closed": closed,
            }
        )
    return draw_summaries, occ_cvs, stool_cvs, all_closed


def run_conditional_lhs(
    binary: Path,
    *,
    n_draws: int = 12,
    seeds: list[int] | None = None,
    workers: int = 4,
    tmp_dir: Path = DEFAULT_TMP,
) -> dict[str, Any]:
    seed_list = list(seeds or SEEDS_5)
    if len(seed_list) < 5:
        raise ValueError("conditional LHS requires n >= 5 seeds")
    safe_tmp = tmp_dir.resolve()
    if ".." in tmp_dir.parts or not (
        safe_tmp == OUT_DIR.resolve()
        or OUT_DIR.resolve() in safe_tmp.parents
        or REPO.resolve() in safe_tmp.parents
    ):
        raise ValueError(f"tmp_dir must resolve inside repository root: {tmp_dir}")
    safe_tmp.mkdir(parents=True, exist_ok=True)
    tmp_dir = safe_tmp
    u = latin_hypercube(n_draws, 5, seed=20261212)
    draws, jobs = _lhs_draws_and_jobs(u, seed_list, tmp_dir)
    results, total_wall_s = _run_lhs_jobs(binary, jobs, seed_list, tmp_dir, workers)
    occ_rhos, stool_rhos = _lhs_cross_seed_rhos(results, seed_list, n_draws)
    draw_summaries, occ_cvs, stool_cvs, all_closed = _lhs_draw_summaries(draws, results, seed_list)

    occ_rho_mean = statistics.mean(occ_rhos)
    stool_rho_mean = statistics.mean(stool_rhos)
    max_occ_cv = max(occ_cvs)
    max_stool_cv = max(stool_cvs)
    mean_occ_cv = statistics.mean(occ_cvs)
    mean_stool_cv = statistics.mean(stool_cvs)

    return {
        "campaign": "ADV-025 reattach_p0-fixed conditional LHS",
        "reattach_p0_fixed_preset": "human_mri",
        "n_draws": n_draws,
        "n_seeds": len(seed_list),
        "seeds": seed_list,
        "total_runs": n_draws * len(seed_list),
        "total_wall_s": total_wall_s,
        "all_ledgers_closed": all_closed,
        "gates": {
            "spearman_rho_threshold": 0.80,
            "cv_pct_threshold": 25.0,
            "occ_spearman_rho_mean": round(occ_rho_mean, 4),
            "occ_spearman_rho_min": round(min(occ_rhos), 4),
            "stool_spearman_rho_mean": round(stool_rho_mean, 4),
            "stool_spearman_rho_min": round(min(stool_rhos), 4),
            "occ_cv_pct_mean": round(mean_occ_cv, 3),
            "occ_cv_pct_max": round(max_occ_cv, 3),
            "stool_cv_pct_mean": round(mean_stool_cv, 3),
            "stool_cv_pct_max": round(max_stool_cv, 3),
            "occ_rho_pass": occ_rho_mean >= 0.80,
            "stool_rho_pass": stool_rho_mean >= 0.80,
            "occ_cv_pass": max_occ_cv < 25.0,
            "stool_cv_pass": max_stool_cv < 25.0,
        },
        "draws": draw_summaries,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=_default_binary())
    parser.add_argument("--n-draws", type=int, default=12)
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 2))
    parser.add_argument("--tmp-dir", type=Path, default=DEFAULT_TMP)
    args = parser.parse_args()

    summary = run_conditional_lhs(
        args.binary,
        n_draws=args.n_draws,
        workers=args.workers,
        tmp_dir=args.tmp_dir,
    )
    out_json = OUT_DIR / "conditional_lhs_summary.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary["gates"], indent=2))


if __name__ == "__main__":
    main()
