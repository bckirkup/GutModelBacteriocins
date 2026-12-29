#!/usr/bin/env python3
"""Build the compact committed O2 diagnostic evidence ledger from local probe artifacts."""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
O2 = ROOT / "analysis_successor/o2diag"
OUT = ROOT / "experiments/wave_f2/diagnostics/successor_followup/ledgers/o2_excursion_diagnosis.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scalar(ds) -> float:
    return float(np.asarray(ds).reshape(-1)[0])


def h5_tail(path: Path) -> dict:
    with h5py.File(path) as h:
        names = sorted(h["summary"])
        g = h["summary"][names[-1]]
        nf = g["nutrient_flux"]
        mat = np.asarray(nf["species_names"])
        species = ["".join(chr(x) for x in row if x).strip() for row in mat]
        o2 = species.index("oxygen")
        grid_stats = []
        if "grid" in h:
            for name in sorted(h["grid"]):
                arr = np.asarray(h["grid"][name]["oxygen"])
                grid_stats.append({
                    "step": int(name.split("_")[1]),
                    "min": float(arr.min()),
                    "max": float(arr.max()),
                    "mean": float(arr.mean()),
                    "negative_cells": int(np.sum(arr < 0.0)),
                })
        return {
            "final_step": int(scalar(g["step"])),
            "final_time_s": scalar(g["time"]),
            "final_n": int(scalar(g["n_total"])),
            "mean_oxygen": scalar(g["chem/mean_oxygen"]),
            "negative_o2_excursions": int(scalar(g["chem/negative_o2_excursions_cumulative"])),
            "delivery_retry_events": scalar(nf["delivery_retry_events_cumulative"][o2]),
            "delivery_rationing_factor_min": scalar(nf["delivery_rationing_factor_cumulative"][o2]),
            "delivery_infeasible": scalar(nf["delivery_infeasible_cumulative"][o2]),
            "agent_uptake_mol": scalar(nf["agent_uptake_cumulative"][o2]),
            "agent_uptake_interval_mol": scalar(nf["agent_uptake_interval"][o2]),
            "uptake_demand_mol": scalar(nf["uptake_demand_cumulative"][o2]),
            "uptake_demand_interval_mol": scalar(nf["uptake_demand_interval"][o2]),
            "boundary_mol": scalar(nf["boundary_cumulative"][o2]),
            "grid_stats": grid_stats,
        }


def parse_events(log_path: Path) -> list[dict]:
    events = []
    for line in log_path.read_text().splitlines():
        if not line.startswith("NEGATIVE_DELIVERY_EVENT"):
            continue
        row = {}
        for token in line.split()[1:]:
            if "=" not in token:
                continue
            key, val = token.split("=", 1)
            if key == "axis":
                row[key] = val
            elif key in {"step", "species", "cell", "ix", "iy", "iz"}:
                row[key] = int(val)
            else:
                row[key] = float(val)
        events.append(row)
    return events


def main() -> int:
    standard_log = O2 / "standard_run.log"
    events = parse_events(standard_log)
    standard = h5_tail(O2 / "standard_resume.h5")
    stiff = h5_tail(O2 / "stiff_resume.h5")
    created = sum(e["proportional_created_mass"] for e in events)
    probe_steps = standard["final_step"] - 1320
    if probe_steps <= 0:
        raise ValueError("checkpoint probe final step must be after step 1320")
    step_uptake_interval = standard["agent_uptake_interval_mol"] / probe_steps
    payload = {
        "schema": "wave_f2_successor_o2_excursion_diagnosis_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "execution_sha": "19568a0db9032d920e5901598af5d28ae7e4140f",
        "archival_sha": "5cef4d3617f26aee4b050fcdf96b39324a9a55b6",
        "solver_source_comparison": {
            "path": "src/fields/chemical_field.cpp",
            "sha256_both_revisions": "4313fcfe74a2280a771b7f2af45df3a171e387e73b91b65acb7d0b3d7a2e9573",
            "byte_identical_archival_vs_successor": True,
        },
        "checkpoint_probe": {
            "seed": 20262001,
            "checkpoint_step": 1320,
            "checkpoint_s3_uri": "s3://gutibm-outputs-994254241749/cycle8/wave_f2_successor_followup/19568a0d/followup_o2chk_exact_20261229T1455Z/d0_o2_successor_checkpointed/checkpoints/step_001320.h5",
            "checkpoint_sha256": sha(O2 / "step_001320.h5"),
            "probe_input_sha256": sha(O2 / "standard_input.json"),
            "instrumentation_patch_sha256": sha(ROOT / "experiments/wave_f2/diagnostics/successor_followup/o2_probe_instrumentation.patch"),
            "instrumented_binary_sha256": sha(ROOT / "analysis_successor/gut_ibm_instr_serial"),
            "absolute_event_steps": sorted({1320 + int(e["step"]) for e in events}),
            "event_count": len(events),
            "event_axes": sorted({e["axis"] for e in events}),
            "event_ix_values": sorted({e["ix"] for e in events}),
            "event_iy_count": len({e["iy"] for e in events}),
            "event_iz_values": sorted({e["iz"] for e in events}),
            "concentration_min_mol_m3": min(e["conc"] for e in events),
            "concentration_max_mol_m3": max(e["conc"] for e in events),
            "concentration_mean_mol_m3": float(np.mean([e["conc"] for e in events])),
            "initial_concentration_min_mol_m3": min(e["initial_conc"] for e in events),
            "initial_concentration_max_mol_m3": max(e["initial_conc"] for e in events),
            "prescribed_substep_concentration_max_mol_m3": max(e["prescribed_substep_conc"] for e in events),
            "proportional_sink_created_mass_mol": created,
            "probe_steps": probe_steps,
            "agent_uptake_interval_over_probe_mol": standard["agent_uptake_interval_mol"],
            "approximate_agent_uptake_per_step_mol": step_uptake_interval,
            "created_mass_over_step_uptake": created / step_uptake_interval,
            "events": events,
            "standard_resume": standard,
            "forced_stiff_z_resume": stiff,
            "final_grid_negative_cells_standard": sum(x["negative_cells"] for x in standard["grid_stats"]),
            "final_grid_min_oxygen_standard": min(x["min"] for x in standard["grid_stats"]),
            "final_grid_negative_cells_forced_stiff": sum(x["negative_cells"] for x in stiff["grid_stats"]),
            "final_grid_min_oxygen_forced_stiff": min(x["min"] for x in stiff["grid_stats"]),
            "continuous_reference_step1380_n": 1441,
            "standard_resume_step1380_n": standard["final_n"],
            "restart_parity_exact_at_step1380": standard["final_n"] == 1441,
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
