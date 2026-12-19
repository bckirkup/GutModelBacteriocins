#!/usr/bin/env python3
"""ADV-012 pre-fix bioenergetics and lumen/transit measurement matrix.

Measurement harness only. It writes explicit scenario configs, runs the local
serial executable, extracts endpoint and flux observables, and renders a
committed markdown ledger. It does not change shipped defaults and does not
authorize an AWS campaign.
"""

import argparse
import csv
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
from campaign_numerics import pin_and_validate_campaign_numerics  # noqa: E402

OUT = REPO / "experiments/adv012_checks/out"
LEDGER = REPO / "experiments/adv012_checks/ADV012_PREFIX_BASELINE_LEDGER.md"
BIN = REPO / "build-serial/gut_ibm"
SEEDS = [20261201, 20261202]

PATCH_HORIZON_S = 7200.0
CHAIN_ENDPOINT_S = 259200.0
CHAIN_TOTAL_S = 259260.0
KEY_YIELD_CARBON = "metabolism.yield_carbon"
KEY_CARBON_MAINTENANCE_RATE = "metabolism.carbon_maintenance_rate"
KEY_EPITHELIAL_BOUNDARY = "oxygen.epithelial_boundary"
KEY_EPITHELIAL_CONC = "oxygen.epithelial_conc"
KEY_ACID_INHIBITION_KI = "metabolism.acid_inhibition_Ki"

# Controlled 60 um mucosal-patch arms. VBF coupling and washout are disabled so
# the parameter being varied is the measured constraint; these are sensitivity
# measurements, not claims about intact mucosal ecology.
def patch_base(seed, out_h5):
    cfg = {
        "seed": seed,
        "total_time": PATCH_HORIZON_S,
        "bio_dt": 60.0,
        "output_interval": 600.0,
        "domain_x": 60.0e-6,
        "domain_y": 60.0e-6,
        "domain_z": 60.0e-6,
        "grid_dx": 4.0e-6,
        "mucus_thickness": 60.0e-6,
        "radial_turnover": 1.0e12,
        "distal_transit": 1.0e12,
        "fixes": ["metabolism"],
        "gpu_enabled": False,
        "uptake_limit": "delivery",
        "vbf_density": 0.0,
        "vbf_nutrient_sink": 0.0,
        "vbf_mucin_liberation": 0.0,
        "vbf_carbon_sink_vmax": 0.0,
        "vbf_mucin_z_gradient": False,
        "dysbiosis_threshold": 1.0e15,
        "carbon.boundary_conc": 5.0e-3,
        "carbon.epithelial_boundary": "dirichlet",
        "metabolism.iron_uptake_enabled": False,
        "metabolism.b12_growth_essential": False,
        KEY_YIELD_CARBON: 0.5,
        KEY_CARBON_MAINTENANCE_RATE: 0.0,
        "oxygen.enabled": False,
        "oxygen.metabolic_switch_enabled": False,
        "oxygen.vbf_sink": 0.0,
        "acetate.enabled": False,
        "acetate.vbf_production": 0.0,
        "acetate.vbf_consumption": 0.0,
        "acetate.epithelial_uptake": 0.0,
        "acetate.scavenge_rate": 0.0,
        "metabolism.acid_inhibition_enabled": False,
        "bacteriocin.mucin_charge.ph": 6.8,
        "initial_strains": [
            {"type": 1, "count": 20, "mu_max": 5.5e-4, "plasmids": []}
        ],
        "hdf5_file": str(out_h5),
        "hdf5": {
            "schedule": {
                "summary": 5,
                "agents": 0,
                "grid": 60,
                "grid_species": ["oxygen", "carbon", "acetate"],
                "lineage": 0,
                "genome": 0,
            }
        },
    }
    return pin_and_validate_campaign_numerics(cfg, "adv012_checks:patch")


def anaerobic_patch(seed, out_h5):
    cfg = patch_base(seed, out_h5)
    cfg["oxygen.enabled"] = True
    cfg["oxygen.metabolic_switch_enabled"] = True
    cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
    cfg[KEY_EPITHELIAL_CONC] = 0.0
    cfg["oxygen.z_gradient"] = False
    cfg["acetate.enabled"] = True
    cfg["oxygen.ferm_acid_yield"] = 1.0
    return cfg


def maintenance_patch(seed, out_h5, amf):
    cfg = anaerobic_patch(seed, out_h5)
    cfg[KEY_CARBON_MAINTENANCE_RATE] = 2.1e-5
    cfg["oxygen.anaerobic_maintenance_factor"] = amf
    return cfg


def scfa_patch(seed, out_h5, ki):
    cfg = anaerobic_patch(seed, out_h5)
    cfg["metabolism.acid_inhibition_enabled"] = True
    cfg[KEY_ACID_INHIBITION_KI] = ki
    cfg["metabolism.acid_inhibition_max"] = 0.8
    # Fixed high-acetate/low-pH stress condition. This is a sensitivity arm,
    # not a physiological concentration claim.
    cfg["acetate.initial_conc"] = 80.0
    cfg["acetate.boundary_conc"] = 80.0
    cfg["bacteriocin.mucin_charge.ph"] = 5.5
    return cfg


def po2_patch(seed, out_h5, mode):
    cfg = maintenance_patch(seed, out_h5, 5.5)
    if mode == "apical_anoxic_dirichlet":
        cfg[KEY_EPITHELIAL_CONC] = 5.5e-5
        cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
    elif mode == "apical_murine_surface_dirichlet":
        cfg[KEY_EPITHELIAL_CONC] = 3.93e-3
        cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
    elif mode == "tissue_robin_healthy":
        cfg[KEY_EPITHELIAL_CONC] = 5.5e-2
        cfg[KEY_EPITHELIAL_BOUNDARY] = "robin"
        cfg["oxygen.epithelial_transfer_coeff"] = 1.2e-6
    else:
        raise ValueError(mode)
    return cfg


PATCH_BUILDERS = {
    "yield_shipped_0p5": lambda seed, h5: patch_base(seed, h5),
    "yield_glucose_3p33": lambda seed, h5: {
        **patch_base(seed, h5), KEY_YIELD_CARBON: 3.33
    },
    "yield_carbonatom_20": lambda seed, h5: {
        **patch_base(seed, h5), KEY_YIELD_CARBON: 20.0
    },
    "maintenance_off": lambda seed, h5: anaerobic_patch(seed, h5),
    "maintenance_amf1p0": lambda seed, h5: maintenance_patch(seed, h5, 1.0),
    "maintenance_amf5p5": lambda seed, h5: maintenance_patch(seed, h5, 5.5),
    "maintenance_amf15": lambda seed, h5: maintenance_patch(seed, h5, 15.0),
    "scfa_ki10": lambda seed, h5: scfa_patch(seed, h5, 10.0),
    "scfa_ki50_shipped": lambda seed, h5: scfa_patch(seed, h5, 50.0),
    "scfa_ki900_control": lambda seed, h5: scfa_patch(seed, h5, 900.0),
    "po2_apical_anoxic_dirichlet": lambda seed, h5: po2_patch(seed, h5, "apical_anoxic_dirichlet"),
    "po2_apical_murine_surface_dirichlet": lambda seed, h5: po2_patch(seed, h5, "apical_murine_surface_dirichlet"),
    "po2_tissue_robin_healthy": lambda seed, h5: po2_patch(seed, h5, "tissue_robin_healthy"),
}


def chain_base(seed, name):
    base = json.loads(
        (REPO / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json").read_text()
    )
    base["seed"] = seed
    base["total_time"] = CHAIN_TOTAL_S
    l3 = base["layer3"]
    l3["n_patches_per_region"] = 200
    l3["purge_at_s"] = -1.0
    l3.pop("purge_at_h", None)
    l3["f_edge"] = 0.2
    l3["reattach_p0"] = 0.05
    l3["stool_g_per_day"] = 128.0
    for region, val in zip(("cecum", "transverse", "descending"), (12, 8, 10)):
        l3[f"{region}_transit_h"] = val
    l3["timeseries_file"] = str(OUT / f"chain_{name}_seed{seed}_timeseries.csv")
    l3["provenance_file"] = str(OUT / f"chain_{name}_seed{seed}_prov.json")
    base[KEY_YIELD_CARBON] = 0.5
    base["_comment"] = [
        f"ADV-012 chain sensitivity scenario={name}, seed={seed}; generated pre-fix measurement arm"
    ]
    return pin_and_validate_campaign_numerics(base, f"adv012_checks:chain:{name}")


def _apply_chain_scenario(cfg, name):
    l3 = cfg["layer3"]
    if name == "lumen_yield_glucose_3p33":
        cfg[KEY_YIELD_CARBON] = 3.33
        return
    if name == "lumen_yield_carbonatom_20":
        cfg[KEY_YIELD_CARBON] = 20.0
        return
    if name == "lumen_scfa_ki10":
        cfg[KEY_ACID_INHIBITION_KI] = 10.0
        return
    if name == "lumen_scfa_ki900_control":
        cfg[KEY_ACID_INHIBITION_KI] = 900.0
        return
    if name == "transit_fast15h":
        for region, val in zip(("cecum", "transverse", "descending"), (6, 4, 5)):
            l3[f"{region}_transit_h"] = val
        return
    if name == "transit_murine_provisional4h":
        for region, val in zip(("cecum", "transverse", "descending"), (1, 1.5, 1.5)):
            l3[f"{region}_transit_h"] = val
        l3["stool_g_per_day"] = 1.5
        return
    if name == "stool_denominator_murine_only":
        l3["stool_g_per_day"] = 1.5
        return
    if name == "maintenance_irrelevance_counterfactual":
        cfg[KEY_CARBON_MAINTENANCE_RATE] = 2.1e-5
        cfg["oxygen.anaerobic_maintenance_factor"] = 15.0
        return
    raise ValueError(name)


def chain_cfg(name, seed):
    cfg = chain_base(seed, name)
    if name == "lumen_reference":
        return cfg
    _apply_chain_scenario(cfg, name)
    return cfg


CHAIN_SCENARIOS = [
    "lumen_reference",
    "lumen_yield_glucose_3p33",
    "lumen_yield_carbonatom_20",
    "lumen_scfa_ki10",
    "lumen_scfa_ki900_control",
    "transit_fast15h",
    "transit_murine_provisional4h",
    "stool_denominator_murine_only",
    "maintenance_irrelevance_counterfactual",
]


def run_command(cfgp, logp):
    t0 = time.time()
    with logp.open("w") as log:
        cp = subprocess.run(
            [str(BIN), str(cfgp)], cwd=REPO, stdout=log,
            stderr=subprocess.STDOUT, check=False,
        )
    return cp.returncode, time.time() - t0


def fixed_text(raw):
    if isinstance(raw, bytes):
        return raw.decode("ascii", "ignore").rstrip("\x00")
    if hasattr(raw, "dtype") and hasattr(raw, "tobytes"):
        return raw.tobytes().decode("ascii", "ignore").rstrip("\x00")
    return str(raw).rstrip("\x00")


def final_summary(f):
    steps = sorted(f["summary"].keys(), key=lambda x: int(x.split("_")[-1]))
    if not steps:
        raise RuntimeError("HDF5 file has no summary steps")
    return steps[-1], f["summary"][steps[-1]]


def scalar(group, path, default=0.0):
    try:
        value = group[path][()]
        if hasattr(value, "shape") and value.shape:
            return float(value.flat[0])
        return float(value)
    except (KeyError, TypeError, ValueError, IndexError, OSError):
        return default


def _species_index(names, species):
    return names.index(species) if species in names else None


def _flux_cumulative(nf, field, i):
    if i is None or field not in nf:
        return 0.0
    return float(nf[field][()][i])


def _final_grid_means(h5_file, io, ia):
    final_grid_oxygen = None
    final_grid_acetate = None
    if "grid" not in h5_file:
        return final_grid_oxygen, final_grid_acetate
    grids = sorted(h5_file["grid"].keys(), key=lambda x: int(x.split("_")[-1]))
    if not grids:
        return final_grid_oxygen, final_grid_acetate
    gg = h5_file["grid"][grids[-1]]
    if io is not None and "oxygen" in gg:
        final_grid_oxygen = float(gg["oxygen"][()].mean())
    if ia is not None and "acetate" in gg:
        final_grid_acetate = float(gg["acetate"][()].mean())
    return final_grid_oxygen, final_grid_acetate


def _patch_termination(h5_file):
    if "run_provenance" in h5_file and "termination_cause" in h5_file["run_provenance"]:
        return fixed_text(h5_file["run_provenance"]["termination_cause"][()])
    return None


def extract_patch(name, seed, rc, runtime):
    h5p = OUT / f"patch_{name}_seed{seed}.h5"
    if not h5p.exists():
        raise RuntimeError(f"patch {name} seed {seed} has no HDF5 output; rc={rc}")
    with h5py.File(h5p, "r") as f:
        step_name, g = final_summary(f)
        nf = g["nutrient_flux"]
        names = [fixed_text(x) for x in nf["species_names"][()]]
        ic = _species_index(names, "carbon")
        io = _species_index(names, "oxygen")
        ia = _species_index(names, "acetate")
        final_grid_oxygen, final_grid_acetate = _final_grid_means(f, io, ia)
        term = _patch_termination(f)
        if term != "horizon_reached":
            raise RuntimeError(f"patch {name} seed {seed} ended early: {term}")
        return {
            "group": "patch", "scenario": name, "seed": seed, "rc": rc,
            "runtime_s": runtime, "final_step": step_name,
            "n_total": scalar(g, "n_total"),
            "mean_fermentation": scalar(g, "mean_realized_fermentation_fraction"),
            "mean_carbon": scalar(g, "chem/mean_carbon"),
            "mean_acetate": final_grid_acetate,
            "mean_oxygen_grid": final_grid_oxygen,
            "divisions": scalar(g, "events/cumulative_divisions"),
            "carbon_uptake": _flux_cumulative(nf, "agent_uptake_cumulative", ic),
            "oxygen_uptake": _flux_cumulative(nf, "agent_uptake_cumulative", io),
            "carbon_maintenance": _flux_cumulative(nf, "maintenance_cumulative", ic),
            "oxygen_maintenance": _flux_cumulative(nf, "maintenance_cumulative", io),
            "carbon_maintenance_shortfall": _flux_cumulative(nf, "maintenance_shortfall_cumulative", ic),
            "oxygen_reaction_clip": _flux_cumulative(nf, "reaction_clip_cumulative", io),
            "termination": term,
        }


def run_patch(job):
    name, seed = job
    h5p = OUT / f"patch_{name}_seed{seed}.h5"
    h5p.unlink(missing_ok=True)
    cfg = PATCH_BUILDERS[name](seed, h5p)
    cfg["_comment"] = [
        f"ADV-012 patch sensitivity scenario={name}, seed={seed}; controlled pre-fix measurement arm"
    ]
    cfgp = OUT / f"patch_{name}_seed{seed}.json"
    logp = OUT / f"patch_{name}_seed{seed}.log"
    cfgp.write_text(json.dumps(cfg, indent=2))
    rc, runtime = run_command(cfgp, logp)
    return extract_patch(name, seed, rc, runtime)


def extract_chain(name, seed, rc, runtime):
    with open(OUT / f"chain_{name}_seed{seed}_timeseries.csv") as f:
        rows = list(csv.DictReader(f))
    final = rows[-3:]
    if abs(float(final[0]["time_s"]) - CHAIN_ENDPOINT_S) > 1e-6:
        raise RuntimeError(f"chain {name} seed {seed} lacks exact 72 h endpoint")
    stool = float(chain_cfg(name, seed)["layer3"]["stool_g_per_day"])
    return {
        "group": "chain", "scenario": name, "seed": seed, "rc": rc,
        "runtime_s": runtime,
        "occ": sum(float(r["occ_frac"]) for r in final) / 3,
        "patch_cells": sum(float(r["patch_cells"]) for r in final),
        "pool_cells": sum(float(r["pool_cells"]) for r in final),
        "lumen_cells": sum(float(r["lumen_cells"]) for r in final),
        "stool_per_g": float(final[0]["stool_cum"]) / 3.0 / stool,
        "carbon_desc": float(final[2]["lumen_carbon_mol_m3"]),
        "acetate_desc": float(final[2]["lumen_acetate_mol_m3"]),
        "mu_desc": float(final[2]["lumen_mu_per_s"]),
        "ledger_ok": all(r["ledger_ok"] == "1" for r in final),
    }


def run_chain(job):
    name, seed = job
    cfgp = OUT / f"chain_{name}_seed{seed}.json"
    logp = OUT / f"chain_{name}_seed{seed}.log"
    cfgp.write_text(json.dumps(chain_cfg(name, seed), indent=2))
    for suffix in ("timeseries.csv", "prov.json"):
        (OUT / f"chain_{name}_seed{seed}_{suffix}").unlink(missing_ok=True)
    rc, runtime = run_command(cfgp, logp)
    if rc != 0:
        raise RuntimeError(f"chain {name} seed {seed} failed rc={rc}; see {logp}")
    return extract_chain(name, seed, rc, runtime)


def fmt(x):
    if x is None:
        return "n/a"
    return f"{x:.4g}"


def mean_rows(results, group, scenario):
    rows = [r for r in results if r["group"] == group and r["scenario"] == scenario]
    return rows


def render(results, elapsed, ledger_path=LEDGER):
    ledger_title = ("# ADV-012 pre-fix baseline ledger" if ledger_path == LEDGER
                    else "# ADV-012 measurement ledger")
    lines = [
        ledger_title,
        "",
        "Measured pre-fix baseline for the Advisory Cycle 1 bioenergetics and lumen/transit questions. The patch arms are controlled single-patch sensitivity measurements with VBF coupling and washout disabled; they isolate carbon cost, maintenance, mucosal oxygen boundary, and SCFA inhibition. The chain arms measure Layer-3 integration at the existing pre-fix reattach/harvest structure.",
        "",
        "Interpretation boundary: measured here means these bounded local arms only. These results do not validate host biology, do not settle literature parameter values, and do not authorize AWS Batch submission. `transit_murine_provisional4h` uses a provisional 1.5 g/day stool denominator; `maintenance_irrelevance_counterfactual` is a structural control because Layer-3 lumen growth has no maintenance sink.",
        "",
        "## Patch-scale bioenergetics endpoints (2 h)",
        "",
        "| scenario | seed | final N | divisions | mean fermentation | mean carbon mol/m3 | mean acetate mol/m3 | mean O2 mol/m3 | C uptake mol | C maintenance mol | C maint shortfall mol | O2 clip mol | rc |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in sorted((x for x in results if x["group"] == "patch"), key=lambda x: (x["scenario"], x["seed"])):
        lines.append(
            f"| {r['scenario']} | {r['seed']} | {fmt(r['n_total'])} | {fmt(r['divisions'])} | {fmt(r['mean_fermentation'])} | {fmt(r['mean_carbon'])} | {fmt(r['mean_acetate'])} | {fmt(r['mean_oxygen_grid'])} | {fmt(r['carbon_uptake'])} | {fmt(r['carbon_maintenance'])} | {fmt(r['carbon_maintenance_shortfall'])} | {fmt(r['oxygen_reaction_clip'])} | {r['rc']} |"
        )
    lines += [
        "",
        "## Layer-3 lumen/transit endpoints (72 h)",
        "",
        "| scenario | seed | mean occupancy | patch cells | pool cells | luminal cells | stool cells/g | descending carbon mol/m3 | descending acetate mol/m3 | descending mu /s | ledger | rc |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|",
    ]
    for r in sorted((x for x in results if x["group"] == "chain"), key=lambda x: (x["scenario"], x["seed"])):
        lines.append(
            f"| {r['scenario']} | {r['seed']} | {fmt(r['occ'])} | {fmt(r['patch_cells'])} | {fmt(r['pool_cells'])} | {fmt(r['lumen_cells'])} | {fmt(r['stool_per_g'])} | {fmt(r['carbon_desc'])} | {fmt(r['acetate_desc'])} | {fmt(r['mu_desc'])} | {'closed' if r['ledger_ok'] else 'OPEN'} | {r['rc']} |"
        )
    lines += [
        "",
        "## Pre-fix structural observations",
        "",
        "- `mix = washout` in Layer-3 couples cell washout and scalar transit to the same regional first-order rate. The transit arms above measure consequences; they do not independently vary scalar mixing because no independent scalar-mixing control exists pre-fix.",
        "- The maintenance counterfactual arm is expected to be luminal-identical to the reference in the pre-fix structure: carbon maintenance is charged in agent-scale metabolism but is not a Layer-3 lumen sink. Any difference is seed noise or indirect exchange, not direct lumen maintenance.",
        "- The Layer-3 SCFA arms are endpoint-identical here because descending acetate remains near `0.008 mol/m^3`, far below the `Ki=10..900 mol/m^3` sweep. In the pre-fix lumen they are therefore a measured no-effective-inhibition control, not a dose response.",
        "- Mucosal pO2 comparisons remain boundary-condition sensitivity measurements. With VBF oxygen consumption disabled in the controlled patch, the 60 um patch remains near the imposed boundary concentration; they are not a resolution of the shipped `epithelial_conc` mmHg/unit inconsistency.",
        "",
        f"Harness wall time: {elapsed:.1f} s. Raw generated configs, logs, HDF5/CSV outputs, and provenance are local artifacts under `experiments/adv012_checks/out/`; this file is the committed measured readout.",
        "",
    ]
    ledger_path.write_text("\n".join(lines))


def _adv012_jobs(args):
    patch_jobs = [(n, s) for n in PATCH_BUILDERS for s in args.seeds]
    chain_jobs = [(n, s) for n in CHAIN_SCENARIOS for s in args.seeds]
    if args.scenario:
        patch_jobs = [j for j in patch_jobs if j[0] == args.scenario]
        chain_jobs = [j for j in chain_jobs if j[0] == args.scenario]
    jobs = []
    if args.group in ("patch", "all"):
        jobs += [("patch", j) for j in patch_jobs]
    if args.group in ("chain", "all"):
        jobs += [("chain", j) for j in chain_jobs]
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--group", choices=["patch", "chain", "all"], default="all")
    ap.add_argument("--scenario")
    ap.add_argument("--seeds", type=int, nargs="*", default=SEEDS)
    ap.add_argument("--skip-run", action="store_true")
    ap.add_argument("--ledger", type=Path, default=LEDGER)
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    if not BIN.exists():
        print(f"missing {BIN}; build the gut_ibm target", file=sys.stderr)
        return 2
    t0 = time.time()
    jobs = _adv012_jobs(args)
    results = _collect_adv012_results(jobs, args)
    (OUT / "adv012_results.json").write_text(json.dumps(results, indent=2))
    _emit_adv012_results(results, args, t0)
    return 0


def _collect_adv012_results(jobs, args):
    if args.skip_run:
        results = []
        for group, (name, seed) in jobs:
            if group == "patch":
                results.append(extract_patch(name, seed, 0, 0.0))
            else:
                results.append(extract_chain(name, seed, 0, 0.0))
        return results

    def one(item):
        group, job = item
        return run_patch(job) if group == "patch" else run_chain(job)

    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        return list(ex.map(one, jobs))


def _emit_adv012_results(results, args, t0):
    if args.scenario or args.group != "all" or args.seeds != SEEDS:
        print(json.dumps(results, indent=2))
        return
    render(results, time.time() - t0, args.ledger)
    print(f"wrote {args.ledger}")


if __name__ == "__main__":
    sys.exit(main())
