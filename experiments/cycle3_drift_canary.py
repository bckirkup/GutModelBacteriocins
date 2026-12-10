"""Bounded local QSSA auto-vs-warn smoke: 20 paired seeds, no AWS."""

import argparse
import csv
import io
import json
import subprocess
from pathlib import Path

import h5py
from campaign_numerics import validate_campaign_numerics
from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_path_syntax,
    write_text_file,
)

SEEDS = range(1001, 1021)
DT_S = 60
HORIZON_S = 360


def run(binary: Path, output: Path, policy: str, seed: int) -> dict:
    config = {
        "seed": seed,
        "bio_dt": DT_S,
        "total_time": HORIZON_S,
        "output_interval": HORIZON_S,
        "domain_x": 40e-6,
        "domain_y": 40e-6,
        "domain_z": 25e-6,
        "mucus_thickness": 25e-6,
        "grid_dx": 5e-6,
        "radial_turnover": 900,
        "qssa.use_fmm": True,
        "qssa.fmm_near_cutoff": 10e-6,
        "qssa.drift_envelope_policy": "auto",
        "closure.enforce_reaction_clip": True,
        "fixes": ["bacteriocin", "receptor"],
        "sos_basal_rate": 1.0,
        "bacteriocin.sos_lysis_delay_mean_s": DT_S,
        "bacteriocin.sos_lysis_delay_cv": 0.0,
        "initial_strains": [
            {"type": 1, "count": 8, "mu_max": 0.0005, "plasmids": ["ColE1"]},
            {"type": 2, "count": 16, "mu_max": 0.0005, "plasmids": []},
        ],
        "hdf5_file": "output.h5",
        "hdf5": {"schedule": {"summary": 1, "agents": 0, "grid": 0, "lineage": 0, "genome": 0}},
    }
    validate_campaign_numerics(config, "Cycle 3 canary auto arm")
    # The warn control deliberately bypasses the production policy restriction.
    config["qssa.drift_envelope_policy"] = policy
    directory = prepare_output_directory(output / f"{seed}-{policy}")
    (directory / "input.json").write_text(json.dumps(config, indent=2) + "\n")
    with (directory / "run.log").open("w") as log:
        subprocess.run([binary, "input.json"], cwd=directory, stdout=log,
                       stderr=subprocess.STDOUT, check=True, timeout=60)
    with h5py.File(directory / "output.h5") as h5:
        provenance = h5["run_provenance"]

        def read(key):
            return provenance[key][()].item()

        code = read("termination_reason_code")
        time = read("termination_time")
        step = read("termination_step")
        if (code, time, step) != (0, HORIZON_S, HORIZON_S // DT_S):
            raise RuntimeError(f"{directory}: incomplete horizon: {(code, time, step)}")
        events = h5[f"summary/step_{step:06d}/events"]
        rows = {
            "seed": seed,
            "policy": policy,
            "git_sha": provenance["git_sha"][()].decode(),
            "termination_reason": code,
            "termination_time_s": time,
            "high_peclet_evaluations": read("neumann_drift_envelope_evaluations"),
            "auto_dispatched_sources": read("peclet_auto_dispatched_sources"),
            "drift_modal_evaluations": read("drift_modal_evaluations"),
            "lyses": events["cumulative_mortality_lysis"][()].item(),
            "receptor_kills": events["cumulative_mortality_colicin"][()].item(),
        }
        if rows["lyses"] == 0 or rows["high_peclet_evaluations"] == 0:
            raise RuntimeError(f"{directory}: high-Péclet toxin path not exercised: {rows}")
        if (rows["auto_dispatched_sources"] > 0) != (policy == "auto"):
            raise RuntimeError(f"{directory}: unexpected auto dispatch: {rows}")
        return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("output", help="new output directory under the current working directory")
    args = parser.parse_args()
    binary = validate_path_syntax(args.binary)
    output = validate_path_syntax(args.output)
    binary = binary.resolve(strict=True)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"refusing to reuse canary output directory: {output}")
    output = prepare_output_directory(output)
    rows = [run(binary, output, policy, seed)
            for seed in SEEDS for policy in ("auto", "warn")]
    with io.StringIO(newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        write_text_file(output / "pairs.csv", stream.getvalue())
    print(f"{len(rows)} runs reached {HORIZON_S} s; {len(SEEDS)} paired seeds exercised high-Péclet transport")


if __name__ == "__main__":
    main()
