"""Summarize advisory_phase1 JSON outputs (live null pairs, chain sweep)."""
from __future__ import annotations

import glob
import json
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

OUT = Path(__file__).resolve().parent / "out"
CHECK_H = (6, 12, 24, 48)
TYPES = ("crypt", "exposed_proximal", "exposed_distal")


def q(xs, p):
    xs = sorted(xs)
    return xs[min(len(xs) - 1, int(p * (len(xs) - 1) + 0.5))] if xs else float("nan")


def load(path: str):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        return None  # run still writing


def _live_patch_indices(run: dict[str, Any], live: bool) -> list[int]:
    return [i for i, p in enumerate(run["patches"])
            if p["live"] == live and (live or p["type"] == "crypt")]


def _record_live_patch_stats(run: dict[str, Any], idx: list[int], reseed: list[Any], halts: list[float]) -> None:
    for i in idx:
        p = run["patches"][i]
        reseed.append(p["pool_to_live_cells"])
        if p["halt_time_s"] >= 0:
            halts.append(p["halt_time_s"] / 3600)


def _accumulate_live_sample(sample: dict[str, Any], idx: list[int], by_h: dict[int, dict[str, Any]]) -> None:
    h = round(sample["t"] / 3600)
    b = by_h[h]
    for i in idx:
        n1, n2 = sample["n1"][i], sample["n2"][i]
        n = n1 + n2
        b["tot"] += 1
        b["halted"] += sample["status"][i] != 0
        if n >= 10:
            b["occ"] += 1
            f = n1 / n
            b["dev"].append(abs(f - 0.5))
            b["n"].append(n)
            b["excl"] += f in (0.0, 1.0)


def _fill_extinct_hours(run: dict[str, Any], sampled: set[int], idx: list[int], by_h: dict[int, dict[str, Any]]) -> None:
    if run["termination"] != "population_stop":
        return
    # Extinct segment: unsampled later hours count as empty patches.
    for h in CHECK_H:
        if h not in sampled:
            by_h[h]["tot"] += len(idx)


def _print_live_label(
    live: bool,
    n_patch: int,
    reseed: list[Any],
    halts: list[float],
    by_h: dict[int, dict[str, Any]],
) -> None:
    label = "live" if live else "tabulated"
    print(f"  [{label} crypt patches] n={n_patch}")
    if live:
        print(f"    pool->live cells/patch: mean={st.mean(reseed):.2f} "
              f"median={q(reseed, .5)} frac_patches>=1={sum(x > 0 for x in reseed) / len(reseed):.3f}")
    print(f"    BloomHalted: {len(halts)}/{n_patch} "
          f"halt_h median={q(halts, .5):.2f} p10={q(halts, .1):.2f} "
          f"p90={q(halts, .9):.2f} frac_halted_by_12h="
          f"{sum(h <= 12 for h in halts) / max(n_patch, 1):.3f}")
    for h in CHECK_H:
        b = by_h[h]
        if not b["tot"]:
            continue
        excl = b["excl"] / b["occ"] if b["occ"] else float("nan")
        print(f"    t={h:>2}h occ(N>=10)={b['occ']}/{b['tot']} halted={b['halted']} "
              f"false_excl={excl:.3f} mean|f-0.5|={st.mean(b['dev']) if b['dev'] else float('nan'):.3f} "
              f"median_N={q(b['n'], .5)}")


def live_cell(pattern: str) -> None:
    files = sorted(glob.glob(str(OUT / pattern)))
    if not files:
        return
    runs = [r for r in map(load, files) if r]
    if not runs:
        return
    r0 = runs[0]
    print(f"\n## live {pattern}: n_seeds={len(runs)} sha={r0['git_sha'][:10]} "
          f"bf={r0['bloom_factor']} mode={r0['live_mode']}")
    print("termination:", dict(Counter(r["termination"] for r in runs)),
          "closure_failures:", sum(r["closure_failures"] for r in runs))
    for live in (True, False):
        reseed, halts, n_patch = [], [], 0
        by_h = defaultdict(lambda: {"occ": 0, "excl": 0, "dev": [], "n": [],
                                    "halted": 0, "tot": 0})
        for r in runs:
            idx = _live_patch_indices(r, live)
            n_patch += len(idx)
            _record_live_patch_stats(r, idx, reseed, halts)
            sampled = set()
            for s in r["samples"]:
                h = round(s["t"] / 3600)
                if h not in CHECK_H:
                    continue
                sampled.add(h)
                _accumulate_live_sample(s, idx, by_h)
            _fill_extinct_hours(r, sampled, idx, by_h)
        _print_live_label(live, n_patch, reseed, halts, by_h)


def _chain_region_acc(runs: list[dict[str, Any]], reg: int) -> dict[Any, list[Any]]:
    acc = defaultdict(list)
    for r in runs:
        win = [s for s in r["samples"] if 48 * 3600 <= s["t"] <= 72 * 3600]
        for s in win:
            region = s["regions"][reg]
            for t in range(3):
                for k in range(3):
                    acc[(t, k)].append(region["occ"][t][k] / max(region["tot"][t], 1))
            acc["lumen"].append(region["lumen_cells"])
    return acc


def _print_chain_cell(key: tuple[Any, Any], runs: list[dict[str, Any]]) -> None:
    rows = [_chain_region_acc(runs, reg) for reg in range(3)]
    stool = [s["stool_cfu_g"] for r in runs for s in r["samples"]
             if 48 * 3600 <= s["t"] <= 72 * 3600]
    closed = all(s["ledger_closed"] for r in runs for s in r["samples"])
    term = {r["termination"] for r in runs}
    print(f"{key[0]:>5} {key[1]:>7} n={len(runs)} closed={closed} term={term} "
          f"stool={st.mean(stool):.3g}")
    for reg, name in enumerate(("cecum", "transverse", "descending")):
        a = rows[reg]
        o1 = "/".join(f"{st.mean(a[(t, 0)]):.4f}" for t in range(3))
        o10 = "/".join(f"{st.mean(a[(t, 1)]):.4f}" for t in range(3))
        print(f"      {name:<10} occ>=1 {o1} | occ>=10 {o10} | lumen {st.mean(a['lumen']):.3g}")


def chain() -> None:
    files = sorted(glob.glob(str(OUT / "chain_*.json")))
    if not files:
        return
    cells = defaultdict(list)
    for f in files:
        r = load(f)
        if not r:
            continue
        cells[(r["layer2_reattach"], r["reattach_p0"])].append(r)
    print("\n## chain sweep")
    print("l2_reattach p0 n | region: occ>=1 crypt/prox/dist (window 48-72h mean) | "
          "occ>=10 crypt/prox/dist | lumen | stool_cfu_g")
    for key in sorted(cells):
        _print_chain_cell(key, cells[key])


if __name__ == "__main__":
    for pat in sys.argv[1:] or ["live_inherit_bf10_sh1_s*.json", "live_inherit_bf30_sh1_s*.json", "live_inherit_bf1e6_sh1_s*.json", "live_ladder_compat_bf10_sh0_s*.json", "live_ladder_compat_bf1e6_sh0_s*.json", "live_inherit_bf10_sh0_s*.json"]:
        live_cell(pat)
    chain()
