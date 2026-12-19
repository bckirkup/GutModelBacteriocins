#!/usr/bin/env python3
"""Advisory Cycle 1 Phase 3 sensitivity sweep harness.

Measures paired-seed sensitivity across:
  A  : Layer-3 scalar mixing vs cell washout decoupling (scalar_mix_h)
  B  : Host transit / stool-mass / mucosal-area consistency (human, murine, porcine)
  C1 : C6 vs C1 yield_carbon molar basis reconciliation (Layer-3 & Layer-1)
  C2 : Anaerobic maintenance sensitivity (VBF-active patch + Layer-3 counterfactual)
  C3 : Propionate / SCFA stress sensitivity (patch + Layer-3 background SCFA)
  C4 : Mucosal pO2 boundary mode (crypt vs exposed Layer-1 patches)

Measurement harness only; does not alter shipped defaults or authorize AWS Batch.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import h5py

KEY_YIELD_CARBON = "metabolism.yield_carbon"
KEY_CARBON_MAINTENANCE_RATE = "metabolism.carbon_maintenance_rate"
KEY_OXYGEN_ENABLED = "oxygen.enabled"
KEY_OXYGEN_METABOLIC_SWITCH = "oxygen.metabolic_switch_enabled"
KEY_OXYGEN_VBF_SINK = "oxygen.vbf_sink"
KEY_EPITHELIAL_BOUNDARY = "oxygen.epithelial_boundary"
KEY_EPITHELIAL_CONC = "oxygen.epithelial_conc"
KEY_OXYGEN_Z_GRADIENT = "oxygen.z_gradient"

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
from campaign_numerics import pin_and_validate_campaign_numerics  # noqa: E402

OUT = REPO / "experiments/advisory_cycle1_phase3/out"
BIN = REPO / "build-serial/gut_ibm"
BASE_L3_CFG = (
    REPO
    / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
)
SEEDS = [20261201, 20261202, 20261203, 20261204, 20261205]

CHAIN_ENDPOINT_S = 259200.0  # 72 h
CHAIN_TOTAL_S = 259260.0     # one step past 72 h for exact endpoint row
CHAIN_WINDOW_START_S = 172800.0  # 48 h
PATCH_HORIZON_S = 21600.0    # 6 h


def fixed_text(raw: Any) -> str:
    if isinstance(raw, bytes):
        return raw.decode("ascii", "ignore").rstrip("\x00")
    if hasattr(raw, "dtype") and hasattr(raw, "tobytes"):
        return raw.tobytes().decode("ascii", "ignore").rstrip("\x00")
    return str(raw).rstrip("\x00")


def scalar(group: Any, path: str, default: float = 0.0) -> float:
    try:
        value = group[path][()]
        if hasattr(value, "shape") and value.shape:
            return float(value.flat[0])
        return float(value)
    except (KeyError, TypeError, ValueError, IndexError, OSError):
        return default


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


def chain_base(seed: int, tag: str) -> dict[str, Any]:
    base = json.loads(BASE_L3_CFG.read_text())
    base["seed"] = seed
    base["total_time"] = CHAIN_TOTAL_S
    l3 = base["layer3"]
    l3["n_patches_per_region"] = 400
    l3["purge_at_s"] = -1.0
    l3.pop("purge_at_h", None)
    l3["f_edge"] = 0.2
    l3["reattach_p0"] = 0.05
    l3["stool_g_per_day"] = 128.0
    l3["summary_interval_steps"] = 60  # hourly
    for region, transit, vol, area in (
        ("cecum", 12.0, 0.40, 0.10),
        ("transverse", 8.0, 0.35, 0.10),
        ("descending", 10.0, 0.30, 0.10),
    ):
        l3[f"{region}_transit_h"] = transit
        l3[f"{region}_lumen_volume_l"] = vol
        l3[f"{region}_mucosal_area_m2"] = area
        l3[f"{region}_scalar_mix_h"] = 0.0
    l3["timeseries_file"] = str(OUT / f"{tag}_seed{seed}_ts.csv")
    l3["provenance_file"] = str(OUT / f"{tag}_seed{seed}_prov.json")
    base[KEY_YIELD_CARBON] = 0.5
    base["_comment"] = [f"Phase 3 chain sweep tag={tag} seed={seed}"]
    return pin_and_validate_campaign_numerics(base, f"phase3_sweeps:{tag}")


def extract_chain(tag: str, seed: int, stool_g: float, rc: int, rt: float) -> dict[str, Any]:
    ts_path = OUT / f"{tag}_seed{seed}_ts.csv"
    prov_path = OUT / f"{tag}_seed{seed}_prov.json"
    with ts_path.open() as f:
        rows = list(csv.DictReader(f))
    final = rows[-3:]
    if abs(float(final[0]["time_s"]) - CHAIN_ENDPOINT_S) > 1e-3:
        raise RuntimeError(f"{tag} seed {seed}: missing 72 h endpoint (got {final[0]['time_s']})")
    win = [r for r in rows if float(r["time_s"]) >= CHAIN_WINDOW_START_S - 1e-6]
    by_reg: dict[str, list[float]] = {"cecum": [], "transverse": [], "descending": []}
    for r in win:
        by_reg[r["region"]].append(float(r["occ_frac"]))
    occ_win = {k: statistics.mean(v) for k, v in by_reg.items()}
    prov = json.loads(prov_path.read_text())
    return {
        "kind": "chain",
        "tag": tag,
        "seed": seed,
        "rc": rc,
        "runtime_s": rt,
        "occ_mean_48_72": statistics.mean(occ_win.values()),
        "occ_cecum": occ_win["cecum"],
        "occ_transverse": occ_win["transverse"],
        "occ_descending": occ_win["descending"],
        "patch_cells": sum(float(r["patch_cells"]) for r in final),
        "pool_cells": sum(float(r["pool_cells"]) for r in final),
        "lumen_cells": sum(float(r["lumen_cells"]) for r in final),
        "stool_per_g": float(final[0]["stool_cum"]) / 3.0 / stool_g,
        "carbon_cecum": float(final[0]["lumen_carbon_mol_m3"]),
        "carbon_desc": float(final[2]["lumen_carbon_mol_m3"]),
        "acetate_cecum": float(final[0]["lumen_acetate_mol_m3"]),
        "acetate_desc": float(final[2]["lumen_acetate_mol_m3"]),
        "mu_cecum": float(final[0]["lumen_mu_per_s"]),
        "mu_desc": float(final[2]["lumen_mu_per_s"]),
        "ledger_ok": all(r["ledger_ok"] == "1" for r in final),
        "host_consistency": prov["layer3"].get("host_scale_consistency", {}),
    }


def _can_reuse(output_paths: list[Path], cfg_path: Path, cfg_text: str) -> bool:
    if not cfg_path.exists() or cfg_path.read_text() != cfg_text:
        return False
    bin_mtime = BIN.stat().st_mtime
    return all(p.exists() and p.stat().st_mtime >= bin_mtime for p in output_paths)


def run_chain_job(job: tuple[str, int, dict[str, Any], bool]) -> dict[str, Any]:
    tag, seed, cfg, resume = job
    cfg_path = OUT / f"{tag}_seed{seed}.json"
    log_path = OUT / f"{tag}_seed{seed}.log"
    ts_path = OUT / f"{tag}_seed{seed}_ts.csv"
    prov_path = OUT / f"{tag}_seed{seed}_prov.json"
    stool_g = float(cfg["layer3"]["stool_g_per_day"])
    cfg_text = json.dumps(cfg, indent=2)
    if resume and _can_reuse([ts_path, prov_path], cfg_path, cfg_text):
        try:
            return extract_chain(tag, seed, stool_g, 0, 0.0)
        except (RuntimeError, ValueError, KeyError, IndexError):
            pass
    ts_path.unlink(missing_ok=True)
    prov_path.unlink(missing_ok=True)
    cfg_path.write_text(cfg_text)
    rc, rt = run_binary(cfg_path, log_path)
    if rc != 0:
        raise RuntimeError(f"chain {tag} seed {seed} failed rc={rc}; see {log_path}")
    return extract_chain(tag, seed, stool_g, rc, rt)


def patch_base(seed: int, h5_path: Path, horizon_s: float = PATCH_HORIZON_S) -> dict[str, Any]:
    cfg = {
        "seed": seed,
        "total_time": horizon_s,
        "bio_dt": 60.0,
        "output_interval": 1800.0,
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
        "maintenance_rate": 1.0e-5,
        KEY_CARBON_MAINTENANCE_RATE: 0.0,
        KEY_OXYGEN_ENABLED: False,
        KEY_OXYGEN_METABOLIC_SWITCH: False,
        KEY_OXYGEN_VBF_SINK: 0.0,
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
        "hdf5_file": str(h5_path),
        "hdf5": {
            "schedule": {
                "summary": 30,
                "agents": 0,
                "grid": 360,
                "grid_species": ["oxygen", "carbon", "acetate"],
                "lineage": 0,
                "genome": 0,
            }
        },
    }
    return pin_and_validate_campaign_numerics(cfg, "phase3_sweeps:patch")


def extract_patch(tag: str, seed: int, h5_path: Path, rc: int, rt: float) -> dict[str, Any]:
    if not h5_path.exists():
        raise RuntimeError(f"patch {tag} seed {seed} missing HDF5; rc={rc}")
    with h5py.File(h5_path, "r") as f:
        term = fixed_text(f["run_provenance"]["termination_cause"][()])
        if term not in ("horizon_reached", "population_stop"):
            raise RuntimeError(f"patch {tag} seed {seed} ended early: {term}")
        steps = sorted(f["summary"].keys(), key=lambda x: int(x.split("_")[-1]))
        g = f["summary"][steps[-1]]
        nf = g["nutrient_flux"]
        names = [fixed_text(x) for x in nf["species_names"][()]]
        ic = names.index("carbon") if "carbon" in names else None
        io = names.index("oxygen") if "oxygen" in names else None

        def cum(field: str, idx: int | None) -> float:
            if idx is None or field not in nf:
                return 0.0
            return float(nf[field][()][idx])

        mean_o2 = None
        if "grid" in f and len(f["grid"].keys()) > 0:
            last_g = max(f["grid"].keys(), key=lambda x: int(x.split("_")[-1]))
            if "oxygen" in f["grid"][last_g]:
                mean_o2 = float(f["grid"][last_g]["oxygen"][()].mean())

        # PopulationStop triggers at global N <= 1 without writing a dedicated
        # terminal summary snapshot; keep n_total=None rather than fabricating 0.
        n_final = None if term == "population_stop" else scalar(g, "n_total")
        return {
            "kind": "patch",
            "tag": tag,
            "seed": seed,
            "rc": rc,
            "runtime_s": rt,
            "termination_cause": term,
            "n_total": n_final,
            "last_summary_n_total": scalar(g, "n_total"),
            "divisions": scalar(g, "events/cumulative_divisions"),
            "washouts": (
                scalar(g, "events/cumulative_outflow_boundary")
                + scalar(g, "events/cumulative_outflow_washout")
            ),
            "mean_fermentation": scalar(g, "mean_realized_fermentation_fraction"),
            "mean_carbon": scalar(g, "chem/mean_carbon"),
            "mean_oxygen": mean_o2,
            "carbon_uptake": cum("agent_uptake_cumulative", ic),
            "carbon_maintenance": cum("maintenance_cumulative", ic),
            "carbon_maint_shortfall": cum("maintenance_shortfall_cumulative", ic),
            "oxygen_uptake": cum("agent_uptake_cumulative", io),
            "oxygen_clip": cum("reaction_clip_cumulative", io),
            "git_sha": fixed_text(f["run_provenance"]["git_sha"][()]),
        }


def run_patch_job(job: tuple[str, int, dict[str, Any], Path, bool]) -> dict[str, Any]:
    tag, seed, cfg, h5_path, resume = job
    cfg_path = OUT / f"{tag}_seed{seed}.json"
    log_path = OUT / f"{tag}_seed{seed}.log"
    cfg_text = json.dumps(cfg, indent=2)
    if resume and _can_reuse([h5_path], cfg_path, cfg_text):
        try:
            return extract_patch(tag, seed, h5_path, 0, 0.0)
        except (RuntimeError, ValueError, KeyError, OSError):
            pass
    h5_path.unlink(missing_ok=True)
    cfg_path.write_text(cfg_text)
    rc, rt = run_binary(cfg_path, log_path)
    if rc != 0:
        raise RuntimeError(f"patch {tag} seed {seed} failed rc={rc}; see {log_path}")
    return extract_patch(tag, seed, h5_path, rc, rt)


def build_suite_a(seeds: list[int]) -> list[tuple[str, int, dict[str, Any]]]:
    jobs = []
    ratios = [
        ("r0p1", 0.1),
        ("r0p25", 0.25),
        ("r0p5", 0.5),
        ("r1p0_coupled", 0.0),
        ("r1p0_explicit", 1.0),
        ("r2p0", 2.0),
        ("r4p0", 4.0),
        ("r10p0", 10.0),
    ]
    for p0_label, p0 in (("p0_0p05", 0.05), ("p0_5e-4", 5.0e-4)):
        for rlabel, mult in ratios:
            tag = f"A_{p0_label}_{rlabel}"
            for seed in seeds:
                cfg = chain_base(seed, tag)
                cfg["layer3"]["reattach_p0"] = p0
                for region, base_t in (("cecum", 12.0), ("transverse", 8.0), ("descending", 10.0)):
                    cfg["layer3"][f"{region}_scalar_mix_h"] = base_t * mult
                jobs.append((tag, seed, cfg))
    return jobs


def build_suite_b(seeds: list[int]) -> list[tuple[str, int, dict[str, Any]]]:
    scenarios = {
        "B_human_shipped_1p05L": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 0.05, "npatch": 400
        },
        "B_human_mri_0p56L": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.203, 0.198, 0.160), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 0.05, "npatch": 400
        },
        "B_human_sender_0p40L": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.15, 0.13, 0.12), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 0.05, "npatch": 400
        },
        "B_human_fast15h_mri": {
            "transit": (6.0, 4.0, 5.0), "vol": (0.203, 0.198, 0.160), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 0.05, "npatch": 400
        },
        "B_murine_mismatched_human_vol_area": {
            "transit": (1.0, 1.5, 1.5), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 1.5, "p0": 0.05, "npatch": 400
        },
        "B_murine_mismatched_human_stool": {
            "transit": (1.0, 1.5, 1.5), "vol": (5e-4, 2.5e-4, 2.5e-4), "area": (5.4e-4, 3.5e-4, 3.6e-4), "stool": 128.0, "p0": 0.05, "npatch": 400
        },
        "B_murine_consistent_4h_1g": {
            "transit": (1.0, 1.5, 1.5), "vol": (5e-4, 2.5e-4, 2.5e-4), "area": (5.4e-4, 3.5e-4, 3.6e-4), "stool": 1.0, "p0": 0.05, "npatch": 400
        },
        "B_murine_consistent_5p5h_1g": {
            "transit": (1.5, 2.0, 2.0), "vol": (5e-4, 2.5e-4, 2.5e-4), "area": (5.4e-4, 3.5e-4, 3.6e-4), "stool": 1.0, "p0": 0.05, "npatch": 400
        },
        "B_porcine_consistent_28h": {
            "transit": (10.0, 8.0, 10.0), "vol": (1.2, 1.0, 0.8), "area": (0.20, 0.20, 0.20), "stool": 1200.0, "p0": 0.05, "npatch": 400
        },
        "B_human_p0_5e-4_n100": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 5e-4, "npatch": 100
        },
        "B_human_p0_5e-4_n200": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 5e-4, "npatch": 200
        },
        "B_human_p0_5e-4_n400": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 5e-4, "npatch": 400
        },
        "B_human_p0_5e-4_n800": {
            "transit": (12.0, 8.0, 10.0), "vol": (0.40, 0.35, 0.30), "area": (0.10, 0.10, 0.10), "stool": 128.0, "p0": 5e-4, "npatch": 800
        },
    }
    jobs = []
    for tag, spec in scenarios.items():
        for seed in seeds:
            cfg = chain_base(seed, tag)
            l3 = cfg["layer3"]
            l3["n_patches_per_region"] = spec["npatch"]
            cfg["layer2"]["n_patches"] = spec["npatch"]
            l3["reattach_p0"] = spec["p0"]
            l3["stool_g_per_day"] = spec["stool"]
            for idx, region in enumerate(("cecum", "transverse", "descending")):
                l3[f"{region}_transit_h"] = spec["transit"][idx]
                l3[f"{region}_lumen_volume_l"] = spec["vol"][idx]
                l3[f"{region}_mucosal_area_m2"] = spec["area"][idx]
            jobs.append((tag, seed, cfg))
    return jobs


def build_suite_c1(seeds: list[int]) -> tuple[list[tuple[str, int, dict[str, Any]]], list[tuple[str, int, dict[str, Any], Path]]]:
    chain_jobs = []
    yield_cases = [
        ("y0p5_shipped", 0.5, 1.0, 1.0),
        ("y3p18_c6_varma93", 3.18, 1.0, 1.0),
        ("y3p33_c6_std", 3.33, 1.0, 1.0),
        ("y4p68_c6_varma94", 4.68, 1.0, 1.0),
        ("y20p0_c1_mismatched", 20.0, 1.0, 1.0),
        # Consistent C1 stoichiometry rescaling (6x carbon pool, 1/6x ferm_acid_yield);
        # exemplar km_carbon (5e-3 mol/m^3) is not a configurable Layer-3 key, which
        # leaves a ~1% biomass residual and lower residual C_d at steady state.
        ("y20p0_c1_consistent", 20.0, 6.0, 1.0 / 6.0),
    ]
    for p0_label, p0 in (("p0_0p05", 0.05), ("p0_5e-4", 5.0e-4)):
        for ylabel, yc, c_scale, f_scale in yield_cases:
            tag = f"C1_chain_{p0_label}_{ylabel}"
            for seed in seeds:
                cfg = chain_base(seed, tag)
                cfg["layer3"]["reattach_p0"] = p0
                cfg[KEY_YIELD_CARBON] = yc
                cfg["oxygen.ferm_acid_yield"] = f_scale
                for region, base_c in (("cecum", 0.008), ("transverse", 0.005), ("descending", 0.0025)):
                    cfg["layer3"][f"{region}_lumen_carbon_mol_m3"] = base_c * c_scale
                chain_jobs.append((tag, seed, cfg))

    patch_jobs = []
    for ylabel, yc in (("y0p5", 0.5), ("y3p18", 3.18), ("y3p33", 3.33), ("y4p68", 4.68), ("y20p0", 20.0)):
        tag = f"C1_patch_vbf_{ylabel}"
        for seed in seeds:
            h5p = OUT / f"{tag}_seed{seed}.h5"
            cfg = patch_base(seed, h5p, horizon_s=PATCH_HORIZON_S)
            cfg["vbf_mucin_liberation"] = 5.0e-5
            cfg["vbf_carbon_sink_vmax"] = 5.5e-5
            cfg[KEY_YIELD_CARBON] = yc
            patch_jobs.append((tag, seed, cfg, h5p))
    return chain_jobs, patch_jobs


def build_suite_c2(seeds: list[int]) -> list[tuple[str, int, dict[str, Any], Path]]:
    # Anaerobic, VBF carbon-limited 6 h patch
    cases = [
        ("C2_maint_tax0_cm0", 0.0, 0.0, 1.0),
        ("C2_maint_tax1e-5_cm0_shipped", 1.0e-5, 0.0, 1.0),
        ("C2_maint_tax5e-5_cm0", 5.0e-5, 0.0, 1.0),
        ("C2_maint_tax1e-5_cm2p1e-5_amf1", 1.0e-5, 2.1e-5, 1.0),
        ("C2_maint_tax1e-5_cm2p1e-5_amf5p5", 1.0e-5, 2.1e-5, 5.5),
        ("C2_maint_tax1e-5_cm2p1e-5_amf15", 1.0e-5, 2.1e-5, 15.0),
    ]
    jobs = []
    for tag, mtax, cm, amf in cases:
        for seed in seeds:
            h5p = OUT / f"{tag}_seed{seed}.h5"
            cfg = patch_base(seed, h5p, horizon_s=PATCH_HORIZON_S)
            cfg["vbf_mucin_liberation"] = 5.0e-5
            cfg["vbf_carbon_sink_vmax"] = 5.5e-5
            cfg[KEY_OXYGEN_ENABLED] = True
            cfg[KEY_OXYGEN_METABOLIC_SWITCH] = True
            cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
            cfg[KEY_EPITHELIAL_CONC] = 0.0
            cfg[KEY_OXYGEN_Z_GRADIENT] = False
            cfg["maintenance_rate"] = mtax
            cfg[KEY_CARBON_MAINTENANCE_RATE] = cm
            cfg["oxygen.anaerobic_maintenance_factor"] = amf
            jobs.append((tag, seed, cfg, h5p))
    return jobs


def build_suite_c3(seeds: list[int]) -> tuple[list[tuple[str, int, dict[str, Any]]], list[tuple[str, int, dict[str, Any], Path]]]:
    # Patch SCFA arms (6 h, anaerobic, controlled imposed SCFA & pH)
    patch_cases = [
        ("C3_patch_null_off", False, 0.0, 6.25, 4.76, 50.0),
        ("C3_patch_ac75_ph6p25_ki50_shipped", True, 75.0, 6.25, 4.76, 50.0),
        ("C3_patch_ac75_ph6p25_ki2p5", True, 75.0, 6.25, 4.76, 2.5),
        ("C3_patch_tot125_ph6p25_ki50", True, 125.0, 6.25, 4.81, 50.0),
        ("C3_patch_prop125_ph6p25_ki2p5", True, 125.0, 6.25, 4.87, 2.5),
        ("C3_patch_prop125_ph6p25_ki1p0", True, 125.0, 6.25, 4.87, 1.0),
        ("C3_patch_prop125_ph6p0_ki1p0", True, 125.0, 6.00, 4.87, 1.0),
        ("C3_patch_dist80_ph6p8_ki50", True, 80.0, 6.80, 4.81, 50.0),
        ("C3_patch_dist80_ph6p8_ki1p0", True, 80.0, 6.80, 4.87, 1.0),
    ]
    patch_jobs = []
    for tag, enabled, conc, ph, pka, ki in patch_cases:
        for seed in seeds:
            h5p = OUT / f"{tag}_seed{seed}.h5"
            cfg = patch_base(seed, h5p, horizon_s=PATCH_HORIZON_S)
            cfg[KEY_OXYGEN_ENABLED] = True
            cfg[KEY_OXYGEN_METABOLIC_SWITCH] = True
            cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
            cfg[KEY_EPITHELIAL_CONC] = 0.0
            cfg[KEY_OXYGEN_Z_GRADIENT] = False
            cfg["acetate.enabled"] = True
            cfg["acetate.initial_conc"] = conc
            cfg["acetate.boundary_conc"] = conc
            cfg["bacteriocin.mucin_charge.ph"] = ph
            cfg["metabolism.acid_inhibition_enabled"] = enabled
            cfg["metabolism.acetate_pKa"] = pka
            cfg["metabolism.acid_inhibition_Ki"] = ki
            cfg["metabolism.acid_inhibition_max"] = 0.8
            patch_jobs.append((tag, seed, cfg, h5p))

    # Layer-3 extreme Ki check (confirming shipped lumen acetate=0.008 mM is inert even at Ki=0.5)
    chain_jobs = []
    for clabel, ki, pka in (("ki50_shipped", 50.0, 4.76), ("ki0p5_prop", 0.5, 4.87)):
        tag = f"C3_chain_{clabel}"
        for seed in seeds:
            cfg = chain_base(seed, tag)
            cfg["metabolism.acid_inhibition_Ki"] = ki
            cfg["metabolism.acetate_pKa"] = pka
            chain_jobs.append((tag, seed, cfg))
    return chain_jobs, patch_jobs


def build_suite_c4(seeds: list[int]) -> list[tuple[str, int, dict[str, Any], Path]]:
    # Crypt vs Exposed Layer-1 patches (100x100x100 um, dx=4 um, 6 h, funded respiration + VBF)
    o2_modes = [
        ("o2_off", {"enabled": False}),
        ("o2_dir_55nM", {"enabled": True, "mode": "dirichlet", "conc": 5.5e-5, "k": 0.0, "vbf": 1.0e-3}),
        ("o2_dir_3p93uM", {"enabled": True, "mode": "dirichlet", "conc": 3.93e-3, "k": 0.0, "vbf": 1.0e-3}),
        ("o2_robin_healthy", {"enabled": True, "mode": "robin", "conc": 5.5e-2, "k": 1.2e-6, "vbf": 1.0e-3}),
        ("o2_robin_inflamed", {"enabled": True, "mode": "robin", "conc": 5.5e-2, "k": 3.6e-6, "vbf": 2.0e-4}),
    ]
    geoms = [
        ("crypt", {"crypts": True, "zmin": 0.0, "zmax": 30.0e-6, "c_conc": 1.0e-2, "rad_turn": 1.0e12}),
        ("exposed", {"crypts": False, "zmin": 40.0e-6, "zmax": 100.0e-6, "c_conc": 5.0e-3, "rad_turn": 7200.0}),
    ]
    jobs = []
    for gname, gspec in geoms:
        for mname, mspec in o2_modes:
            tag = f"C4_{gname}_{mname}"
            for seed in seeds:
                h5p = OUT / f"{tag}_seed{seed}.h5"
                cfg = patch_base(seed, h5p, horizon_s=PATCH_HORIZON_S)
                cfg["domain_x"] = 100.0e-6
                cfg["domain_y"] = 100.0e-6
                cfg["domain_z"] = 100.0e-6
                cfg["mucus_thickness"] = 100.0e-6
                cfg["radial_turnover"] = gspec["rad_turn"]
                cfg["distal_transit"] = 1.0e12
                cfg["crypts_enabled"] = gspec["crypts"]
                cfg["crypt_depth"] = 30.0e-6
                cfg["initial_population.placement"] = "z_slab"
                cfg["initial_population.z_min"] = gspec["zmin"]
                cfg["initial_population.z_max"] = gspec["zmax"]
                cfg["initial_strains"] = [
                    {"type": 1, "count": 40, "mu_max": 5.5e-4, "plasmids": []}
                ]
                cfg["carbon.boundary_conc"] = gspec["c_conc"]
                cfg["vbf_mucin_liberation"] = 5.0e-5
                cfg["vbf_carbon_sink_vmax"] = 5.5e-5
                cfg[KEY_CARBON_MAINTENANCE_RATE] = 2.1e-5
                cfg["oxygen.anaerobic_maintenance_factor"] = 5.5
                if mspec["enabled"]:
                    cfg[KEY_OXYGEN_ENABLED] = True
                    cfg[KEY_OXYGEN_METABOLIC_SWITCH] = True
                    cfg["oxygen.delivery_uptake_enabled"] = True
                    cfg["oxygen.respiration_driver"] = "funded"
                    cfg[KEY_OXYGEN_Z_GRADIENT] = False
                    cfg[KEY_EPITHELIAL_BOUNDARY] = mspec["mode"]
                    cfg[KEY_EPITHELIAL_CONC] = mspec["conc"]
                    cfg["oxygen.epithelial_transfer_coeff"] = mspec["k"]
                    cfg[KEY_OXYGEN_VBF_SINK] = mspec["vbf"]
                else:
                    cfg[KEY_OXYGEN_ENABLED] = True
                    cfg[KEY_OXYGEN_METABOLIC_SWITCH] = True
                    cfg["oxygen.delivery_uptake_enabled"] = False
                    cfg["oxygen.respiration_driver"] = "ambient"
                    cfg[KEY_OXYGEN_Z_GRADIENT] = False
                    cfg[KEY_EPITHELIAL_BOUNDARY] = "dirichlet"
                    cfg[KEY_EPITHELIAL_CONC] = 0.0
                    cfg[KEY_OXYGEN_VBF_SINK] = 1.0e-3
                jobs.append((tag, seed, cfg, h5p))
    return jobs


def _lumen_region_step(
    *,
    n_i: float,
    c_i: float,
    a_i: float,
    inflow_c: float,
    inflow_a: float,
    reg: dict[str, float],
    dt: float,
    km_c: float,
    mu_max: float,
    anaer_mu: float,
    maint_tax: float,
    m_cell: float,
    yield_c: float,
    cost_factor: float,
    carbon_maint: float,
    amf: float,
    use_bg_scfa: bool,
    pka: float,
    ki: float,
) -> tuple[float, float, float, float]:
    w = 1.0 - math.exp(-dt / reg["tau"])
    total_acid = a_i + (reg["bg_scfa"] if use_bg_scfa else 0.0)
    undiss = total_acid / (1.0 + math.exp(math.log(10.0) * (reg["ph"] - pka)))
    acid_block = min(1.0, 0.8 * undiss / (ki + undiss)) if (undiss > 0.0 and ki > 0.0) else 0.0
    mu = mu_max * anaer_mu * (c_i / (km_c + c_i)) * (1.0 - acid_block) - maint_tax
    grown = n_i * math.exp(mu * dt)
    births = max(0.0, grown - n_i)
    out = grown * w
    res = grown - out
    c_cons = births * m_cell * yield_c * cost_factor + n_i * m_cell * carbon_maint * amf * dt
    c_mix = inflow_c + (c_i - inflow_c) * (1.0 - w)
    c_actual_mol_m3 = min(c_mix, c_cons / reg["vol"])
    a_mix = inflow_a + (a_i - inflow_a) * (1.0 - w)
    return res, c_mix - c_actual_mol_m3, a_mix + c_actual_mol_m3, out


def _simulate_lumen_odes(
    *,
    steps: int,
    dt: float,
    regions: list[dict[str, float]],
    diet_c: float,
    m_cell: float,
    km_c: float,
    mu_max: float,
    anaer_mu: float,
    cost_factor: float,
    yield_c: float,
    maint_tax: float,
    carbon_maint: float,
    amf: float,
    use_bg_scfa: bool,
    pka: float,
    ki: float,
) -> dict[str, float]:
    n = [3000.0, 3000.0, 3000.0]
    c = [0.008, 0.005, 0.0025]
    a = [0.0, 0.0, 0.0]
    stool_cum = 0.0
    for _ in range(steps):
        inflow_c = [diet_c, c[0], c[1]]
        inflow_a = [0.0, a[0], a[1]]
        next_n = [0.0, 0.0, 0.0]
        next_c = [0.0, 0.0, 0.0]
        next_a = [0.0, 0.0, 0.0]
        out_n = [0.0, 0.0, 0.0]
        for i, reg in enumerate(regions):
            next_n[i], next_c[i], next_a[i], out_n[i] = _lumen_region_step(
                n_i=n[i],
                c_i=c[i],
                a_i=a[i],
                inflow_c=inflow_c[i],
                inflow_a=inflow_a[i],
                reg=reg,
                dt=dt,
                km_c=km_c,
                mu_max=mu_max,
                anaer_mu=anaer_mu,
                maint_tax=maint_tax,
                m_cell=m_cell,
                yield_c=yield_c,
                cost_factor=cost_factor,
                carbon_maint=carbon_maint,
                amf=amf,
                use_bg_scfa=use_bg_scfa,
                pka=pka,
                ki=ki,
            )
        for i in range(1, 3):
            next_n[i] += out_n[i - 1] * regions[i - 1]["surv"]
        stool_cum += out_n[2] * regions[2]["surv"]
        n, c, a = next_n, next_c, next_a
    return {
        "lumen_total": sum(n),
        "stool_per_g": stool_cum / 3.0 / 128.0,
        "c_cecum": c[0],
        "c_desc": c[2],
        "a_desc": a[2],
    }


def counterfactual_lumen_odes() -> dict[str, Any]:
    """Deterministic steady-state counterfactual probes for LumenCompartment.

    Evaluates the exact Layer-3 LumenCompartment difference equations over 72 h
    under two structural additions not present in shipped lumen.cpp:
      (1) anaerobic luminal maintenance (growth-rate tax + carbon maintenance sink)
      (2) physiological VBF background luminal SCFA (125 / 100 / 80 mM) across
          acetate (pKa=4.76) vs propionate-class (pKa=4.87, Ki=1.0-2.5 mM).
    """
    dt = 60.0
    steps = int(CHAIN_ENDPOINT_S / dt)
    regions = [
        {"name": "cecum", "tau": 12.0 * 3600.0, "vol": 0.40e-3, "ph": 6.25, "surv": 0.92, "bg_scfa": 125.0},
        {"name": "transverse", "tau": 8.0 * 3600.0, "vol": 0.35e-3, "ph": 6.60, "surv": 0.90, "bg_scfa": 100.0},
        {"name": "descending", "tau": 10.0 * 3600.0, "vol": 0.30e-3, "ph": 6.80, "surv": 0.88, "bg_scfa": 80.0},
    ]
    m_cell = (4.0 / 3.0) * math.pi * (0.5e-6 ** 3) * 1100.0
    km_c = 5.0e-3
    mu_max = 5.0e-4
    anaer_mu = 0.55
    cost_factor = 4.1
    diet_c = 8.0e-3

    def simulate(
        yield_c: float = 0.5,
        maint_tax: float = 0.0,
        carbon_maint: float = 0.0,
        amf: float = 1.0,
        use_bg_scfa: bool = False,
        pka: float = 4.76,
        ki: float = 50.0,
    ) -> dict[str, float]:
        return _simulate_lumen_odes(
            steps=steps,
            dt=dt,
            regions=regions,
            diet_c=diet_c,
            m_cell=m_cell,
            km_c=km_c,
            mu_max=mu_max,
            anaer_mu=anaer_mu,
            cost_factor=cost_factor,
            yield_c=yield_c,
            maint_tax=maint_tax,
            carbon_maint=carbon_maint,
            amf=amf,
            use_bg_scfa=use_bg_scfa,
            pka=pka,
            ki=ki,
        )

    return {
        "maint_y0p5_null": simulate(yield_c=0.5),
        "maint_y0p5_tax1e-5": simulate(yield_c=0.5, maint_tax=1e-5),
        "maint_y0p5_cm2p1e-5_amf5p5": simulate(yield_c=0.5, carbon_maint=2.1e-5, amf=5.5),
        "maint_y0p5_cm2p1e-5_amf15": simulate(yield_c=0.5, carbon_maint=2.1e-5, amf=15.0),
        "maint_y3p33_null": simulate(yield_c=3.33),
        "maint_y3p33_tax1e-5": simulate(yield_c=3.33, maint_tax=1e-5),
        "maint_y3p33_cm2p1e-5_amf5p5": simulate(yield_c=3.33, carbon_maint=2.1e-5, amf=5.5),
        "maint_y3p33_cm2p1e-5_amf15": simulate(yield_c=3.33, carbon_maint=2.1e-5, amf=15.0),
        "scfa_shipped_no_bg": simulate(yield_c=0.5, use_bg_scfa=False, pka=4.76, ki=50.0),
        "scfa_bg_ac_ki50_shipped": simulate(yield_c=0.5, use_bg_scfa=True, pka=4.76, ki=50.0),
        "scfa_bg_ac_ki2p5": simulate(yield_c=0.5, use_bg_scfa=True, pka=4.76, ki=2.5),
        "scfa_bg_prop_ki2p5": simulate(yield_c=0.5, use_bg_scfa=True, pka=4.87, ki=2.5),
        "scfa_bg_prop_ki1p0": simulate(yield_c=0.5, use_bg_scfa=True, pka=4.87, ki=1.0),
        "scfa_bg_prop_ki0p5": simulate(yield_c=0.5, use_bg_scfa=True, pka=4.87, ki=0.5),
    }


def summarize_group(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_tag: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by_tag.setdefault(r["tag"], []).append(r)
    out = []
    for tag in sorted(by_tag):
        grp = by_tag[tag]
        kind = grp[0]["kind"]
        if kind == "chain":
            out.append({
                "tag": tag,
                "n_seeds": len(grp),
                "all_closed": all(x["ledger_ok"] for x in grp),
                "occ_mean": statistics.mean(x["occ_mean_48_72"] for x in grp),
                "occ_cecum": statistics.mean(x["occ_cecum"] for x in grp),
                "occ_transverse": statistics.mean(x["occ_transverse"] for x in grp),
                "occ_descending": statistics.mean(x["occ_descending"] for x in grp),
                "patch_cells": statistics.mean(x["patch_cells"] for x in grp),
                "lumen_cells": statistics.mean(x["lumen_cells"] for x in grp),
                "stool_per_g": statistics.mean(x["stool_per_g"] for x in grp),
                "carbon_cecum": statistics.mean(x["carbon_cecum"] for x in grp),
                "carbon_desc": statistics.mean(x["carbon_desc"] for x in grp),
                "acetate_desc": statistics.mean(x["acetate_desc"] for x in grp),
                "mu_desc": statistics.mean(x["mu_desc"] for x in grp),
                "host_consistency": grp[0].get("host_consistency", {}),
            })
        else:
            o2_vals = [x["mean_oxygen"] for x in grp if x["mean_oxygen"] is not None]
            n_vals = [x["n_total"] for x in grp if x["n_total"] is not None]
            n_pop_stop = sum(1 for x in grp if x.get("termination_cause") == "population_stop")
            out.append({
                "tag": tag,
                "n_seeds": len(grp),
                "n_population_stop": n_pop_stop,
                "n_total": statistics.mean(n_vals) if n_vals else None,
                "divisions": statistics.mean(x["divisions"] for x in grp),
                "washouts": statistics.mean(x["washouts"] for x in grp),
                "mean_fermentation": statistics.mean(x["mean_fermentation"] for x in grp),
                "mean_carbon": statistics.mean(x["mean_carbon"] for x in grp),
                "mean_oxygen": statistics.mean(o2_vals) if o2_vals else None,
                "carbon_uptake": statistics.mean(x["carbon_uptake"] for x in grp),
                "carbon_maintenance": statistics.mean(x["carbon_maintenance"] for x in grp),
                "carbon_maint_shortfall": statistics.mean(x["carbon_maint_shortfall"] for x in grp),
                "oxygen_uptake": statistics.mean(x["oxygen_uptake"] for x in grp),
                "oxygen_clip": statistics.mean(x["oxygen_clip"] for x in grp),
            })
    return out


def _phase3_jobs_for_suite(
    suite: str,
    seeds: list[int],
) -> tuple[list[tuple[str, int, dict[str, Any]]], list[tuple[str, int, dict[str, Any], Path]]]:
    chain_jobs: list[tuple[str, int, dict[str, Any]]] = []
    patch_jobs: list[tuple[str, int, dict[str, Any], Path]] = []
    if suite in ("all", "A"):
        chain_jobs += build_suite_a(seeds)
    if suite in ("all", "B"):
        chain_jobs += build_suite_b(seeds)
    if suite in ("all", "C1"):
        cj, pj = build_suite_c1(seeds)
        chain_jobs += cj
        patch_jobs += pj
    if suite in ("all", "C2"):
        patch_jobs += build_suite_c2(seeds)
    if suite in ("all", "C3"):
        cj, pj = build_suite_c3(seeds)
        chain_jobs += cj
        patch_jobs += pj
    if suite in ("all", "C4"):
        patch_jobs += build_suite_c4(seeds)
    return chain_jobs, patch_jobs


def _print_phase3_summary_row(row: dict[str, Any]) -> None:
    if "occ_mean" in row:
        print(
            f"  {row['tag']:38s} occ={row['occ_mean']:.4f} "
            f"({row['occ_cecum']:.3f}/{row['occ_transverse']:.3f}/{row['occ_descending']:.3f}) "
            f"lumen={row['lumen_cells']:.3e} stool={row['stool_per_g']:.3e} "
            f"C_d={row['carbon_desc']:.3e} A_d={row['acetate_desc']:.3e} closed={row['all_closed']}"
        )
        return
    o2s = f"{row['mean_oxygen']:.3e}" if row["mean_oxygen"] is not None else "n/a"
    ns = f"{row['n_total']:.1f}" if row["n_total"] is not None else "<=1(pop_stop)"
    print(
        f"  {row['tag']:38s} N={ns} div={row['divisions']:.1f} "
        f"wash={row['washouts']:.1f} ferm={row['mean_fermentation']:.3f} "
        f"C={row['mean_carbon']:.3e} O2={o2s} C_up={row['carbon_uptake']:.2e} C_m={row['carbon_maintenance']:.2e}"
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["all", "A", "B", "C1", "C2", "C3", "C4"], default="all")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--seeds", type=int, nargs="*", default=SEEDS)
    ap.add_argument("--resume", action="store_true", help="Reuse valid completed outputs in out/")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    if not BIN.exists():
        print(f"missing {BIN}", file=sys.stderr)
        return 2

    t0 = time.time()
    chain_jobs, patch_jobs = _phase3_jobs_for_suite(args.suite, args.seeds)

    print(
        f"Launching {len(chain_jobs)} chain + {len(patch_jobs)} patch jobs "
        f"with --jobs {args.jobs} (resume={args.resume})",
        flush=True,
    )
    results: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        if chain_jobs:
            results.extend(ex.map(run_chain_job, [(*j, args.resume) for j in chain_jobs]))
        if patch_jobs:
            results.extend(ex.map(run_patch_job, [(*j, args.resume) for j in patch_jobs]))

    elapsed = time.time() - t0
    payload = {
        "elapsed_s": elapsed,
        "seeds": args.seeds,
        "summary": summarize_group(results),
        "counterfactual_lumen_odes": counterfactual_lumen_odes(),
        "raw": results,
    }
    out_json = OUT / f"phase3_results_{args.suite}.json"
    out_json.write_text(json.dumps(payload, indent=2))
    print(f"Done in {elapsed:.1f}s -> {out_json}", flush=True)
    for row in payload["summary"]:
        _print_phase3_summary_row(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
