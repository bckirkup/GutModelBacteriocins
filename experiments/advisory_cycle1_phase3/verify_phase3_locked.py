#!/usr/bin/env python3
"""Phase 3 locked defaults verification:
  1) Host-preset consistency (human_mri, murine_consistent, rat_consistent,
     porcine_consistent) and mucosal occupancy checks (target mean occupancy:
     0.1%-15%).
  2) ADV-024 scalar_mix_h decoupling sweep on locked human_mri and fixed
     murine_consistent (0x, 0.25x, 1x, 2x, 4x; five seeds).
  3) P3-5/ADV-013 rat_consistent 72-h acceptance comparing
     scale_pool_exit_by_area_fraction true vs false (five seeds each).
  4) Bounded 24-run out-of-sample Latin Hypercube Sampling (LHS) check
     (ADV-015 target: <20% pairwise rank-reversal vs demographic null).
"""

from __future__ import annotations

import csv
import json
import math
import random
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
from campaign_numerics import pin_and_validate_campaign_numerics  # noqa: E402
BIN = REPO / "build-serial/gut_ibm"
BASE_L3_CFG = (
    REPO
    / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
)
OUT_REPO = REPO / "experiments/advisory_cycle1_phase3"
OUT_TMP = OUT_REPO / "out" / "phase3_locked_verify"

CHAIN_ENDPOINT_S = 259200.0      # 72 h
CHAIN_TOTAL_S = 259260.0         # one step past 72 h
CHAIN_WINDOW_START_S = 172800.0  # 48 h
VERIFICATION_SEEDS = [20261211, 20261212, 20261213, 20261214, 20261215]


def same_scale(left: float, right: float) -> bool:
    return math.isclose(left, right, rel_tol=1e-12, abs_tol=1e-12)


def fold_distance(value: float, baseline: float) -> float:
    # 1e12 is a finite total-washout sentinel, keeping summary JSON strict.
    if math.isclose(value, 0.0, abs_tol=1e-15) or math.isclose(
        baseline, 0.0, abs_tol=1e-15
    ):
        return 1.0 if math.isclose(value, baseline, abs_tol=1e-15) else 1.0e12
    return max(value / baseline, baseline / value)


def run_binary(cfg_path: Path, log_path: Path) -> tuple[int, float]:
    t0 = time.time()
    with log_path.open("w") as log:
        cp = subprocess.run(
            [str(BIN), str(cfg_path)],
            cwd=REPO,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return cp.returncode, time.time() - t0


def build_host_cfg(host_preset: str, seed: int, tag: str) -> dict[str, Any]:
    base = json.loads(BASE_L3_CFG.read_text())
    base["seed"] = seed
    base["total_time"] = CHAIN_TOTAL_S
    # Strip legacy explicit geometry/yield overrides so Phase 3 locked defaults & host_preset govern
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
    l3["host_preset"] = host_preset
    l3["n_patches_per_region"] = 400
    l3["purge_at_s"] = -1.0
    l3["f_edge"] = 0.2
    l3["summary_interval_steps"] = 60
    l3["timeseries_file"] = str(OUT_TMP / f"{tag}_seed{seed}_ts.csv")
    l3["provenance_file"] = str(OUT_TMP / f"{tag}_seed{seed}_prov.json")
    base["_comment"] = [f"Phase 3 locked verification tag={tag} host={host_preset} seed={seed}"]
    return pin_and_validate_campaign_numerics(base, f"phase3_locked:{tag}")


def extract_chain(tag: str, seed: int, rc: int, rt: float) -> dict[str, Any]:
    ts_path = OUT_TMP / f"{tag}_seed{seed}_ts.csv"
    prov_path = OUT_TMP / f"{tag}_seed{seed}_prov.json"
    with ts_path.open() as f:
        rows = list(csv.DictReader(f))
    final = rows[-3:]
    if abs(float(final[0]["time_s"]) - CHAIN_ENDPOINT_S) > 1e-3:
        raise RuntimeError(f"{tag} seed {seed}: missing 72 h endpoint (got {final[0]['time_s']})")
    win = [r for r in rows if float(r["time_s"]) >= CHAIN_WINDOW_START_S - 1e-6]
    by_reg: dict[str, list[float]] = {"cecum": [], "transverse": [], "descending": []}
    by_reg_lumen: dict[str, list[float]] = {"cecum": [], "transverse": [], "descending": []}
    for r in win:
        by_reg[r["region"]].append(float(r["occ_frac"]))
        by_reg_lumen[r["region"]].append(float(r["lumen_cells"]))
    occ_win = {k: statistics.mean(v) for k, v in by_reg.items()}
    lumen_win = {k: statistics.mean(v) for k, v in by_reg_lumen.items()}
    prov = json.loads(prov_path.read_text())
    l3_prov = prov.get("layer3", {})
    hsc = l3_prov.get("host_scale_consistency", {})
    stool_cum = float(final[-1]["stool_cum"])
    stool_g_day = float(hsc.get("stool_g_per_day", 128.0))
    stool_cfu_g = stool_cum / (3.0 * stool_g_day) if stool_g_day > 0 else 0.0
    ledger_ok = all(int(r.get("ledger_ok", 0)) == 1 for r in final)
    return {
        "tag": tag,
        "seed": seed,
        "rc": rc,
        "wall_s": round(rt, 3),
        "host_preset": l3_prov.get("host_preset", ""),
        "host_scale_warning": bool(hsc.get("host_scale_warning", True)),
        "hydraulic_to_stool_ratio": float(hsc.get("hydraulic_to_stool_ratio", math.nan)),
        "scale_pool_exit_by_area_fraction": bool(
            l3_prov.get("scale_pool_exit_by_area_fraction", False)
        ),
        "occ_cecum": occ_win["cecum"],
        "occ_transverse": occ_win["transverse"],
        "occ_descending": occ_win["descending"],
        "occ_mean": statistics.mean(occ_win.values()),
        "lumen_cecum": lumen_win["cecum"],
        "lumen_transverse": lumen_win["transverse"],
        "lumen_descending": lumen_win["descending"],
        "stool_cfu_g": stool_cfu_g,
        "ledger_closed": ledger_ok,
    }


def run_host_presets() -> dict[str, Any]:
    seeds = VERIFICATION_SEEDS
    hosts = [
        "human_mri",
        "murine_consistent",
        "rat_consistent",
        "porcine_consistent",
    ]
    jobs: list[tuple[str, int, Path, Path]] = []
    for h in hosts:
        for s in seeds:
            tag = f"host_{h}"
            cfg = build_host_cfg(h, s, tag)
            cfg_p = OUT_TMP / f"{tag}_seed{s}.json"
            log_p = OUT_TMP / f"{tag}_seed{s}.log"
            cfg_p.write_text(json.dumps(cfg, indent=2))
            jobs.append((tag, s, cfg_p, log_p))

    records: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [(tag, s, pool.submit(run_binary, cp, lp)) for tag, s, cp, lp in jobs]
        for tag, s, fut in futs:
            rc, rt = fut.result()
            if rc != 0:
                raise RuntimeError(f"host run failed: {tag} seed={s} rc={rc}")
            records.append(extract_chain(tag, s, rc, rt))

    summary: dict[str, Any] = {}
    for h in hosts:
        sub = [r for r in records if r["tag"] == f"host_{h}"]
        summary[h] = {
            "n_seeds": len(sub),
            "any_host_scale_warning": any(r["host_scale_warning"] for r in sub),
            "hydraulic_to_stool_ratio": round(sub[0]["hydraulic_to_stool_ratio"], 4),
            "scale_pool_exit_by_area_fraction": sub[0]["scale_pool_exit_by_area_fraction"],
            "all_ledgers_closed": all(r["ledger_closed"] for r in sub),
            "occ_cecum_mean": round(statistics.mean(r["occ_cecum"] for r in sub), 6),
            "occ_transverse_mean": round(statistics.mean(r["occ_transverse"] for r in sub), 6),
            "occ_descending_mean": round(statistics.mean(r["occ_descending"] for r in sub), 6),
            "occ_overall_mean": round(statistics.mean(r["occ_mean"] for r in sub), 6),
            "stool_cfu_g_mean": statistics.mean(r["stool_cfu_g"] for r in sub),
            "lumen_cecum_mean": statistics.mean(r["lumen_cecum"] for r in sub),
            "occ_cecum_ge_descending_per_seed": [
                bool(r["occ_cecum"] >= r["occ_descending"]) for r in sub
            ],
            "occ_cecum_gt_0p1pct_per_seed": [
                bool(r["occ_cecum"] > 0.001) for r in sub
            ],
            "occ_mean_within_0p1_15pct_per_seed": [
                bool(0.001 <= r["occ_mean"] <= 0.15) for r in sub
            ],
            "occ_cecum_per_seed": [r["occ_cecum"] for r in sub],
            "occ_transverse_per_seed": [r["occ_transverse"] for r in sub],
            "occ_descending_per_seed": [r["occ_descending"] for r in sub],
            "occ_mean_per_seed": [r["occ_mean"] for r in sub],
            "stool_cfu_g_per_seed": [r["stool_cfu_g"] for r in sub],
            "ledger_closed_per_seed": [r["ledger_closed"] for r in sub],
        }
    return {"records": records, "summary": summary}


def write_csv_records(path: Path, records: list[dict[str, Any]]) -> None:
    if not records:
        return
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(records[0].keys()), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)


def build_scalar_mix_jobs(
    transits: dict[str, dict[str, float]],
    scales: list[float],
    seeds: list[int],
) -> list[tuple[dict[str, Any], Path, Path]]:
    jobs: list[tuple[dict[str, Any], Path, Path]] = []
    for host, region_transits in transits.items():
        for scale in scales:
            for seed in seeds:
                scale_tag = str(scale).replace(".", "p")
                tag = f"mix_{host}_{scale_tag}_s{seed}"
                cfg = build_host_cfg(host, seed, tag)
                if scale > 0.0:
                    for region, transit_h in region_transits.items():
                        cfg["layer3"][f"{region}_scalar_mix_h"] = scale * transit_h
                cfg_p = OUT_TMP / f"{tag}.json"
                log_p = OUT_TMP / f"{tag}.log"
                cfg_p.write_text(json.dumps(cfg, indent=2))
                jobs.append(
                    (
                        {"tag": tag, "seed": seed, "host": host, "mix_scale": scale},
                        cfg_p,
                        log_p,
                    )
                )
    return jobs


def execute_scalar_mix_jobs(
    jobs: list[tuple[dict[str, Any], Path, Path]],
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            (meta, pool.submit(run_binary, cfg_p, log_p))
            for meta, cfg_p, log_p in jobs
        ]
        for meta, future in futures:
            rc, runtime = future.result()
            if rc != 0:
                raise RuntimeError(
                    f"scalar mix run failed: {meta['tag']} seed={meta['seed']} rc={rc}"
                )
            record = extract_chain(meta["tag"], meta["seed"], rc, runtime)
            record["mix_scale"] = meta["mix_scale"]
            records.append(record)
    return records


def mix_records_at_scale(
    records: list[dict[str, Any]], host: str, scale: float
) -> list[dict[str, Any]]:
    return [
        r
        for r in records
        if r["host_preset"] == host and same_scale(r["mix_scale"], scale)
    ]


def summarize_mix_scale(
    sub: list[dict[str, Any]],
    baseline: list[dict[str, Any]],
    baseline_by_seed: dict[int, dict[str, Any]],
) -> tuple[dict[str, Any], float, float, float]:
    baseline_occ = statistics.mean(r["occ_mean"] for r in baseline)
    baseline_stool = statistics.mean(r["stool_cfu_g"] for r in baseline)
    occ_mean = statistics.mean(r["occ_mean"] for r in sub)
    stool_mean = statistics.mean(r["stool_cfu_g"] for r in sub)
    occ_fold = fold_distance(occ_mean, baseline_occ)
    stool_fold = fold_distance(stool_mean, baseline_stool)
    seed_folds = [
        fold_distance(r["occ_mean"], baseline_by_seed[r["seed"]]["occ_mean"])
        for r in sub
    ]
    regional_means = {
        region: statistics.mean(r[region] for r in sub)
        for region in ("occ_cecum", "occ_transverse", "occ_descending")
    }
    regional_baseline = {
        region: statistics.mean(r[region] for r in baseline)
        for region in regional_means
    }
    regional_folds = {
        region: fold_distance(regional_means[region], regional_baseline[region])
        for region in regional_means
    }
    scale_summary = {
        "occ_mean": occ_mean,
        "occ_cecum_mean": regional_means["occ_cecum"],
        "occ_transverse_mean": regional_means["occ_transverse"],
        "occ_descending_mean": regional_means["occ_descending"],
        "stool_cfu_g_mean": stool_mean,
        "occ_fold_vs_1x": occ_fold,
        "occ_cecum_fold_vs_1x": regional_folds["occ_cecum"],
        "occ_transverse_fold_vs_1x": regional_folds["occ_transverse"],
        "occ_descending_fold_vs_1x": regional_folds["occ_descending"],
        "max_seed_occ_fold_vs_1x": max(seed_folds),
        "seed_occ_folds_vs_1x": seed_folds,
        "stool_fold_vs_1x": stool_fold,
        "all_ledgers_closed": all(r["ledger_closed"] for r in sub),
    }
    return scale_summary, occ_fold, max(seed_folds), stool_fold


def summarize_mix_host(
    records: list[dict[str, Any]], host: str, scales: list[float]
) -> dict[str, Any]:
    host_summary: dict[str, Any] = {"scales": {}}
    baseline = mix_records_at_scale(records, host, 1.0)
    baseline_by_seed = {r["seed"]: r for r in baseline}
    max_occ_fold = 1.0
    max_seed_occ_fold = 1.0
    max_stool_fold = 1.0
    for scale in scales:
        sub = mix_records_at_scale(records, host, scale)
        scale_summary, occ_fold, seed_fold, stool_fold = summarize_mix_scale(
            sub, baseline, baseline_by_seed
        )
        host_summary["scales"][str(scale)] = scale_summary
        max_occ_fold = max(max_occ_fold, occ_fold)
        max_seed_occ_fold = max(max_seed_occ_fold, seed_fold)
        max_stool_fold = max(max_stool_fold, stool_fold)

    host_summary["max_occ_fold_vs_1x"] = max_occ_fold
    host_summary["max_seed_occ_fold_vs_1x"] = max_seed_occ_fold
    host_summary["max_stool_fold_vs_1x"] = max_stool_fold
    host_summary["sensitivity_within_2x"] = max_occ_fold <= 2.0
    host_summary["paired_seed_max_is_diagnostic_not_acceptance"] = True
    host_summary["stool_response_recorded_not_bounded"] = True
    return host_summary


def run_scalar_mix_sweep(seeds: list[int]) -> dict[str, Any]:
    """ADV-024 five-seed scalar-mixing sensitivity sweep.

    The sensitivity acceptance is defined on 48-72 h mean mucosal occupancy
    relative to the explicit 1x mixing arm. The five-seed mean is the
    acceptance statistic because the advisory criterion did not define a
    worst-seed quantile and patch occupancy is a discrete demographic
    observable. Paired-seed maxima are retained as diagnostics. ADV-024 is a
    mucosal washout / colonization regression. Stool CFU/g is recorded as the
    direct luminal carbon/growth response to mixing, but is deliberately not
    part of the <=2x mucosal-sensitivity acceptance because scalar mixing is
    expected to move luminal biomass and stool strongly by design.
    """
    transits = {
        "human_mri": {"cecum": 12.0, "transverse": 8.0, "descending": 10.0},
        "murine_consistent": {"cecum": 1.5, "transverse": 2.0, "descending": 2.0},
    }
    scales = [0.0, 0.25, 1.0, 2.0, 4.0]
    jobs = build_scalar_mix_jobs(transits, scales, seeds)
    records = execute_scalar_mix_jobs(jobs)
    summary = {
        host: summarize_mix_host(records, host, scales) for host in transits
    }

    return {
        "records": records,
        "summary": summary,
        "all_ledgers_closed": all(r["ledger_closed"] for r in records),
        "acceptance": all(
            host_summary["sensitivity_within_2x"] for host_summary in summary.values()
        ),
    }

def run_rat_area_scaling_acceptance(seeds: list[int]) -> dict[str, Any]:
    """P3-5 rat_consistent 72-h acceptance for both pool-exit scaling modes."""
    jobs: list[tuple[dict[str, Any], Path, Path]] = []
    for scale_exit in (False, True):
        for seed in seeds:
            mode = "area" if scale_exit else "raw"
            tag = f"rat_{mode}_s{seed}"
            cfg = build_host_cfg("rat_consistent", seed, tag)
            cfg["layer3"]["scale_pool_exit_by_area_fraction"] = scale_exit
            cfg_p = OUT_TMP / f"{tag}.json"
            log_p = OUT_TMP / f"{tag}.log"
            cfg_p.write_text(json.dumps(cfg, indent=2))
            jobs.append(
                (
                    {"tag": tag, "seed": seed, "scale_exit": scale_exit},
                    cfg_p,
                    log_p,
                )
            )

    records: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            (meta, pool.submit(run_binary, cfg_p, log_p))
            for meta, cfg_p, log_p in jobs
        ]
        for meta, future in futures:
            rc, runtime = future.result()
            if rc != 0:
                raise RuntimeError(
                    f"rat acceptance run failed: {meta['tag']} seed={meta['seed']} rc={rc}"
                )
            record = extract_chain(meta["tag"], meta["seed"], rc, runtime)
            if record["scale_pool_exit_by_area_fraction"] != meta["scale_exit"]:
                raise RuntimeError(
                    f"rat mode override did not reach provenance: {meta['tag']} "
                    f"seed={meta['seed']}"
                )
            record["requested_scale_pool_exit_by_area_fraction"] = meta["scale_exit"]
            records.append(record)

    summary: dict[str, Any] = {}
    for scale_exit in (False, True):
        mode = "area" if scale_exit else "raw"
        sub = [r for r in records if r["scale_pool_exit_by_area_fraction"] == scale_exit]
        occ_values = [r["occ_mean"] for r in sub]
        stool_values = [r["stool_cfu_g"] for r in sub]
        summary[mode] = {
            "n_seeds": len(sub),
            "all_ledgers_closed": all(r["ledger_closed"] for r in sub),
            "any_host_scale_warning": any(r["host_scale_warning"] for r in sub),
            "hydraulic_to_stool_ratio": round(sub[0]["hydraulic_to_stool_ratio"], 4),
            "occ_mean_per_seed": occ_values,
            "occ_mean_range": [min(occ_values), max(occ_values)],
            "all_occ_mean_within_0p1_15pct": all(
                0.001 <= value <= 0.15 for value in occ_values
            ),
            "max_regional_occupancy": max(
                max(r["occ_cecum"], r["occ_transverse"], r["occ_descending"])
                for r in sub
            ),
            "stool_cfu_g_per_seed": stool_values,
            "stool_cfu_g_max": max(stool_values),
            "no_stool_cfu_g_overshoot": max(stool_values) <= 1.0e8,
        }

    acceptance = all(
        mode_summary["all_ledgers_closed"]
        and not mode_summary["any_host_scale_warning"]
        and mode_summary["all_occ_mean_within_0p1_15pct"]
        and mode_summary["no_stool_cfu_g_overshoot"]
        for mode_summary in summary.values()
    )
    return {"records": records, "summary": summary, "acceptance": acceptance}


def latin_hypercube(n: int, dims: int, seed: int) -> list[list[float]]:
    rng = random.Random(seed)
    cols: list[list[float]] = []
    for _ in range(dims):
        strata = [(i + rng.random()) / n for i in range(n)]
        rng.shuffle(strata)
        cols.append(strata)
    return [[cols[d][i] for d in range(dims)] for i in range(n)]


def spearman_rho(xs: list[float], ys: list[float]) -> float:
    def ranks(vals: list[float]) -> list[float]:
        order = sorted(range(len(vals)), key=lambda i: vals[i])
        r = [0.0] * len(vals)
        i = 0
        while i < len(vals):
            j = i
            while j + 1 < len(vals) and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx = ranks(xs)
    ry = ranks(ys)
    mx = statistics.mean(rx)
    my = statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den > 0 else 0.0


def pairwise_rank_reversal(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    discordant = 0
    total = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = xs[i] - xs[j]
            dy = ys[i] - ys[j]
            if math.isclose(dx, 0.0, abs_tol=1e-15) and math.isclose(
                dy, 0.0, abs_tol=1e-15
            ):
                continue
            total += 1
            if dx * dy < 0.0:
                discordant += 1
    return discordant / total if total > 0 else 0.0


def run_lhs_check(
    n_draws: int = 24, seed_a: int = 30001, seed_b: int = 30002
) -> dict[str, Any]:
    """Bounded 24-run out-of-sample LHS check (ADV-015).

    Samples 6 Phase-3 parameters across plausible out-of-sample ranges on human_mri,
    running 2 paired seeds (A/B) per draw to measure demographic-null rank reversal
    (target < 20% pairwise rank reversal).
    """
    u = latin_hypercube(n_draws, 6, seed=20261210)
    draws: list[dict[str, Any]] = []
    jobs: list[tuple[int, str, int, Path, Path]] = []
    for idx, row in enumerate(u):
        # 0: reattach_p0 log-uniform [1e-4, 2e-3]
        reattach_p0 = 10 ** (-4.0 + row[0] * (math.log10(2e-3) - (-4.0)))
        # 1: acid_inhibition_Ki uniform [1.0, 2.5] mM
        acid_ki = 1.0 + row[1] * 1.5
        # 2: yield_carbon uniform [2.5, 4.5] mol/kg
        yield_c = 2.5 + row[2] * 2.0
        # 3: background_scfa scale uniform [0.6, 1.4]
        scfa_scale = 0.6 + row[3] * 0.8
        # 4: lumen_carbon_maintenance_rate uniform [1.0e-5, 3.5e-5]
        maint = 1.0e-5 + row[4] * 2.5e-5
        # 5: transit scale uniform [0.7, 1.3]
        transit_scale = 0.7 + row[5] * 0.6

        draws.append(
            {
                "draw": idx,
                "reattach_p0": reattach_p0,
                "acid_inhibition_Ki": acid_ki,
                "yield_carbon": yield_c,
                "scfa_scale": scfa_scale,
                "lumen_carbon_maintenance_rate": maint,
                "transit_scale": transit_scale,
            }
        )
        for rep_label, s in (("A", seed_a + idx), ("B", seed_b + idx)):
            tag = f"lhs_{idx:02d}_{rep_label}"
            cfg = build_host_cfg("human_mri", s, tag)
            l3 = cfg["layer3"]
            l3["reattach_p0"] = reattach_p0
            l3["cecum_background_scfa_mol_m3"] = 125.0 * scfa_scale
            l3["transverse_background_scfa_mol_m3"] = 100.0 * scfa_scale
            l3["descending_background_scfa_mol_m3"] = 80.0 * scfa_scale
            l3["lumen_carbon_maintenance_rate"] = maint
            l3["cecum_transit_h"] = 12.0 * transit_scale
            l3["transverse_transit_h"] = 8.0 * transit_scale
            l3["descending_transit_h"] = 10.0 * transit_scale
            cfg["metabolism.yield_carbon"] = yield_c
            cfg["acid_inhibition_Ki"] = acid_ki
            cfg_p = OUT_TMP / f"{tag}.json"
            log_p = OUT_TMP / f"{tag}.log"
            cfg_p.write_text(json.dumps(cfg, indent=2))
            jobs.append((idx, rep_label, s, cfg_p, log_p))

    results: dict[tuple[int, str], dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [
            (idx, rep, s, pool.submit(run_binary, cp, lp))
            for idx, rep, s, cp, lp in jobs
        ]
        for idx, rep, s, fut in futs:
            rc, rt = fut.result()
            if rc != 0:
                raise RuntimeError(f"LHS run failed: draw={idx} rep={rep} rc={rc}")
            results[(idx, rep)] = extract_chain(f"lhs_{idx:02d}_{rep}", s, rc, rt)

    occ_a = [results[(i, "A")]["occ_mean"] for i in range(n_draws)]
    occ_b = [results[(i, "B")]["occ_mean"] for i in range(n_draws)]
    stool_a = [results[(i, "A")]["stool_cfu_g"] for i in range(n_draws)]
    stool_b = [results[(i, "B")]["stool_cfu_g"] for i in range(n_draws)]

    rows_out: list[dict[str, Any]] = []
    for i, d in enumerate(draws):
        rows_out.append(
            {
                **d,
                "occ_mean_A": occ_a[i],
                "occ_mean_B": occ_b[i],
                "stool_cfu_g_A": stool_a[i],
                "stool_cfu_g_B": stool_b[i],
                "ledger_closed_A": results[(i, "A")]["ledger_closed"],
                "ledger_closed_B": results[(i, "B")]["ledger_closed"],
            }
        )

    return {
        "n_draws": n_draws,
        "all_ledgers_closed": all(
            r["ledger_closed_A"] and r["ledger_closed_B"] for r in rows_out
        ),
        "occ_spearman_rho": round(spearman_rho(occ_a, occ_b), 4),
        "occ_rank_reversal_rate": round(pairwise_rank_reversal(occ_a, occ_b), 4),
        "stool_spearman_rho": round(spearman_rho(stool_a, stool_b), 4),
        "stool_rank_reversal_rate": round(pairwise_rank_reversal(stool_a, stool_b), 4),
        "occ_range": [round(min(occ_a + occ_b), 6), round(max(occ_a + occ_b), 6)],
        "rows": rows_out,
    }


def main() -> None:
    OUT_TMP.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    host_res = run_host_presets()
    mix_res = run_scalar_mix_sweep(VERIFICATION_SEEDS)
    rat_res = run_rat_area_scaling_acceptance(VERIFICATION_SEEDS)
    lhs_res = run_lhs_check(24)

    summary = {
        "wall_s": round(time.time() - t0, 2),
        "host_presets": host_res["summary"],
        "scalar_mix_sweep": {
            key: value for key, value in mix_res.items() if key != "records"
        },
        "rat_area_scaling_acceptance": {
            key: value for key, value in rat_res.items() if key != "records"
        },
        "lhs_check": {k: v for k, v in lhs_res.items() if k != "rows"},
    }
    (OUT_REPO / "phase3_locked_host_lhs_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    write_csv_records(OUT_REPO / "phase3_locked_scalar_mix_sweep.csv", mix_res["records"])
    write_csv_records(
        OUT_REPO / "phase3_locked_rat_area_scaling.csv", rat_res["records"]
    )
    write_csv_records(OUT_REPO / "phase3_locked_lhs_24.csv", lhs_res["rows"])
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
