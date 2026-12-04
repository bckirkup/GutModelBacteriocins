#!/usr/bin/env python3
"""Paired seeded Layer-3 host-transit sensitivity harness.

This is a measurement harness only: it writes scenario configs under out/, runs
the shipped Layer-3 driver, and renders a committed markdown ledger. It does not
change shipped defaults. The murine stool mass is an explicit provisional
scenario denominator, not a literature-verified parameter claim.
"""

import argparse
import csv
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "experiments/host_transit_sensitivity/out"
LEDGER = (
    REPO / "experiments/host_transit_sensitivity/HOST_TRANSIT_SENSITIVITY_LEDGER.md"
)
BIN = REPO / "build-serial/gut_ibm"
SEEDS = [20261201, 20261202]
SCENARIOS = {
    "human_reference_30h_fixed": {
        "transit": (12, 8, 10), "stool": 128.0, "f_edge": 0.2, "p0": 0.05
    },
    "human_fast_15h_fixed": {"transit": (6, 4, 5), "stool": 128.0, "f_edge": 0.2, "p0": 0.05},
    "human_fast_15h_strong_exchange": {
        "transit": (6, 4, 5), "stool": 128.0, "f_edge": 0.4, "p0": 0.1
    },
    "murine_provisional_4h_fixed": {
        "transit": (1, 1.5, 1.5), "stool": 1.5, "f_edge": 0.2, "p0": 0.05
    },
    "murine_provisional_4h_strong_exchange": {
        "transit": (1, 1.5, 1.5), "stool": 1.5, "f_edge": 0.4, "p0": 0.1
    },
}


def cfg_for(name, seed, spec):
    t = spec["transit"]
    base = json.load(
        open(  # noqa: SIM115
            REPO
            / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
        )
    )
    base["seed"] = seed
    base["total_time"] = 259200.0
    l3 = base["layer3"]
    l3["n_patches_per_region"] = 200
    l3["purge_at_s"] = -1.0
    l3.pop("purge_at_h", None)
    l3["f_edge"] = spec["f_edge"]
    l3["reattach_p0"] = spec["p0"]
    l3["stool_g_per_day"] = spec["stool"]
    for region, val in zip(("cecum", "transverse", "descending"), t):
        l3[f"{region}_transit_h"] = val
    l3["timeseries_file"] = str(OUT / f"{name}_seed{seed}_timeseries.csv")
    l3["provenance_file"] = str(OUT / f"{name}_seed{seed}_prov.json")
    base["_comment"] = [
        f"host-transit sensitivity scenario={name}, seed={seed}; generated measurement arm, not a shipped default"
    ]
    return base


def read_one(job):
    name, seed, spec = job
    rows = list(csv.DictReader(open(OUT / f"{name}_seed{seed}_timeseries.csv")))  # noqa: SIM115
    final = rows[-3:]
    days = float(final[0]["time_s"]) / 86400 or 1.0
    stool = float(final[0]["stool_cum"]) / days / spec["stool"]
    return {
        "scenario": name,
        "seed": seed,
        "runtime_s": 0.0,
        "occ": sum(float(r["occ_frac"]) for r in final) / 3,
        "patch": sum(float(r["patch_cells"]) for r in final),
        "pool": sum(float(r["pool_cells"]) for r in final),
        "lumen": sum(float(r["lumen_cells"]) for r in final),
        "stocks": float(final[0]["stocks"]),
        "stool_per_g": stool,
        "carbon_desc": float(final[2]["lumen_carbon_mol_m3"]),
        "mu_desc": float(final[2]["lumen_mu_per_s"]),
        "ledger_ok": all(r["ledger_ok"] == "1" for r in final),
        "reseeds": sum(float(r["reseeds_cum"]) for r in final),
    }


def run_one(job):
    name, seed, spec = job
    cfgp = OUT / f"{name}_seed{seed}.json"
    logp = OUT / f"{name}_seed{seed}.log"
    cfgp.write_text(json.dumps(cfg_for(name, seed, spec), indent=2))
    t0 = time.time()
    with logp.open("w") as log:
        cp = subprocess.run(check=False, args=
            [str(BIN), str(cfgp)], cwd=REPO, stdout=log, stderr=subprocess.STDOUT
        )
    if cp.returncode:
        raise RuntimeError(f"{name} seed {seed} failed rc={cp.returncode}; see {logp}")
    rows = list(csv.DictReader(open(OUT / f"{name}_seed{seed}_timeseries.csv")))  # noqa: SIM115
    final = rows[-3:]
    days = final[0]["time_s"] and float(final[0]["time_s"]) / 86400 or 1.0
    stool = float(final[0]["stool_cum"]) / days / spec["stool"]
    return {
        "scenario": name,
        "seed": seed,
        "runtime_s": time.time() - t0,
        "occ": sum(float(r["occ_frac"]) for r in final) / 3,
        "patch": sum(float(r["patch_cells"]) for r in final),
        "pool": sum(float(r["pool_cells"]) for r in final),
        "lumen": sum(float(r["lumen_cells"]) for r in final),
        "stocks": float(final[0]["stocks"]),
        "stool_per_g": stool,
        "carbon_desc": float(final[2]["lumen_carbon_mol_m3"]),
        "mu_desc": float(final[2]["lumen_mu_per_s"]),
        "ledger_ok": all(r["ledger_ok"] == "1" for r in final),
        "reseeds": sum(float(r["reseeds_cum"]) for r in final),
    }


def fmt(x):
    return f"{x:.3g}"


def render(results, elapsed):
    lines = [
        "# Host-transit sensitivity ledger",
        "",
        "Measured Layer-3 sensitivity scenarios. These are diagnostic arms only; shipped defaults are unchanged. `human_fast_15h` scales the reference regional e-folding transit times proportionally to a 15 h sum inside the literature 14–20 h fast-human sensitivity band. `murine_provisional_4h` uses the 1/1.5/1.5 h scenario from the Cycle-2 review. The murine 1.5 g/day stool denominator is a provisional sensitivity assumption, not a literature-verified parameter claim; stool mass is only an observation denominator in the current implementation and does not alter dynamics.",
        "",
    ]
    lines += [
        "| scenario | seed | final mean occ>=1 | patch cells | pool cells | luminal cells | stool cells/g | descending carbon mol/m3 | descending mean mu /s | reseeds | ledger |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in sorted(results, key=lambda x: (x["scenario"], x["seed"])):
        lines.append(
            f"| {r['scenario']} | {r['seed']} | {fmt(r['occ'])} | {fmt(r['patch'])} | {fmt(r['pool'])} | {fmt(r['lumen'])} | {fmt(r['stool_per_g'])} | {fmt(r['carbon_desc'])} | {fmt(r['mu_desc'])} | {fmt(r['reseeds'])} | {'closed' if r['ledger_ok'] else 'OPEN'} |"
        )
    lines += ["", "## Paired readout", ""]
    for base, fast, mur in [
        (
            "human_reference_30h_fixed",
            "human_fast_15h_fixed",
            "murine_provisional_4h_fixed",
        )
    ]:
        for seed in SEEDS:

            def row(s, seed=seed):
                return next(
                    r for r in results if r["scenario"] == s and r["seed"] == seed
                )

            h, f, m = row(base), row(fast), row(mur)
            lines.append(
                f"- seed {seed}: fixed-coupling luminal stock fast/human={fmt(f['lumen'] / max(1, h['lumen']))}, murine/human={fmt(m['lumen'] / max(1, h['lumen']))}; mean occupancy fast/human={fmt(f['occ'] / max(1e-12, h['occ']))}, murine/human={fmt(m['occ'] / max(1e-12, h['occ']))}."
            )
    lines += [
        "",
        "Interpretation boundary: these measurements compare first-order regional washout scenarios and mucosal exchange coupling. They do not validate host biology, do not resolve carbon molar basis/maintenance/pO2/SCFA questions, and do not authorize AWS Batch submission.",
        "",
        f"Harness wall time: {elapsed:.1f} s. Raw configs, logs, timeseries, and provenance are reproducible local artifacts under `out/`; this markdown is the committed measured readout.",
        "",
    ]
    LEDGER.write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-run", action="store_true")
    args = ap.parse_args()
    if not BIN.exists():
        print(f"missing {BIN}; build the gut_ibm target", file=sys.stderr)
        return 2
    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    jobs = [(n, s, p) for n, p in SCENARIOS.items() for s in SEEDS]
    if args.skip_run:
        results = []
        for job in jobs:
            results.append(read_one(job))
    else:
        with ThreadPoolExecutor(max_workers=5) as ex:
            results = list(ex.map(run_one, jobs))
    render(results, time.time() - t0)
    print(f"wrote {LEDGER}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
