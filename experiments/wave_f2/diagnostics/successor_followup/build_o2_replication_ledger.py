#!/usr/bin/env python3
"""Build compact successor/archival O2 replication evidence ledgers."""
from __future__ import annotations

import json
import time
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "experiments/wave_f2/diagnostics/successor_followup/ledgers/o2_replication_archival_comparison.json"


def scalar(ds) -> float:
    return float(np.asarray(ds).reshape(-1)[0])


def read_row(path: Path, collection_row: dict) -> dict:
    with h5py.File(path) as h:
        names = sorted(h["summary"])
        last = h["summary"][names[-1]]
        nf = last["nutrient_flux"]
        mat = np.asarray(nf["species_names"])
        species = ["".join(chr(x) for x in row if x).strip() for row in mat]
        o2 = species.index("oxygen")
        series = []
        first_negative_step = None
        for name in names:
            g = h["summary"][name]
            neg = None
            if "negative_o2_excursions_cumulative" in g["chem"]:
                neg = int(scalar(g["chem/negative_o2_excursions_cumulative"]))
                if neg and first_negative_step is None:
                    first_negative_step = int(scalar(g["step"]))
            series.append((int(scalar(g["step"])), int(scalar(g["n_total"])), neg))
        return {
            "arm_id": collection_row["arm_id"],
            "array_index": collection_row["array_index"],
            "output_uri": collection_row["output_uri"],
            "output_sha256": collection_row["download"].get("sha256"),
            "final_step": int(scalar(last["step"])),
            "final_n": int(scalar(last["n_total"])),
            "mean_oxygen": scalar(last["chem/mean_oxygen"]),
            "negative_o2_excursions": int(scalar(last["chem/negative_o2_excursions_cumulative"])) if "negative_o2_excursions_cumulative" in last["chem"] else None,
            "first_negative_summary_step": first_negative_step,
            "delivery_retry_events": scalar(nf["delivery_retry_events_cumulative"][o2]),
            "delivery_rationing_factor_min": scalar(nf["delivery_rationing_factor_cumulative"][o2]),
            "delivery_infeasible": scalar(nf["delivery_infeasible_cumulative"][o2]),
            "delivery_reduction_mol": scalar(nf["delivery_reduction_cumulative"][o2]),
            "agent_uptake_mol": scalar(nf["agent_uptake_cumulative"][o2]),
            "uptake_demand_mol": scalar(nf["uptake_demand_cumulative"][o2]),
            "boundary_mol": scalar(nf["boundary_cumulative"][o2]),
            "hourly_step_n_neg": series,
        }


def load_collection(name: str) -> list[dict]:
    p = ROOT / "experiments/wave_f2/diagnostics/successor_followup/generated" / name
    return json.loads(p.read_text())["rows"]


def main() -> int:
    groups = {}
    for label, collection_name in [
        ("successor", "o2_successor_collection.json"),
        ("archival_default_off", "o2_baseline_collection.json"),
    ]:
        rows = []
        for cr in load_collection(collection_name):
            rows.append(read_row(Path(cr["download"]["path"]), cr))
        groups[label] = rows
    payload = {
        "schema": "wave_f2_successor_o2_replication_archival_comparison_v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "execution_sha": "19568a0db9032d920e5901598af5d28ae7e4140f",
        "archival_sha": "5cef4d3617f26aee4b050fcdf96b39324a9a55b6",
        "archival_image_digest": "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f",
        "candidate_image_digest": "sha256:9e5d14d300c0f55a0699f39d95f6b57e85b4ac5fd14b8cd926b4778749005476",
        "cell": {"stratum": "ExposedProximal", "oxygen_regime": "tissue_robin_inflamed_dtn", "supply_mult": 4.0},
        "seeds": [20262001, 20262201, 20262202, 20262203, 20262204],
        "archival_negative_counter_observability": "not_present_in_archival_hdf5_schema",
        "rows": groups,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
