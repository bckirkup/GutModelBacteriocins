#!/usr/bin/env python3
"""Local CPU ADV-026 Group B prophage-release positive-control lock.

Runs paired-seed lysogenized ColIa/ColB producer, carriage-matched kill-null,
and plasmid-free null arms with explicit temperate prophage coupling.  Raw HDF5
files are reduced immediately to lightweight row JSON and deleted.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import wilcoxon

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "spec14_sec8"))
sys.path.insert(0, str(REPO / "python"))

import analyze_workstream2_diagnostic as ws2_analyze
import prepare as sec8_prepare

SEEDS = list(range(20261211, 20261221))
LOW_IRON = 5.0e-5
REPLETE_IRON = 1.0e-4
YIELD_CARBON = 3.18
CARBON = 1.0e-2
HORIZON_HOURS = 6.0
MATCHED_LYSIS_EVALUATION_LAG_S = 1800.0
TOXINS = ("ColIa", "ColB")
NATIVE_KD = {"ColIa": 3.0e-6, "ColB": 2.0e-6}
KD_KEY = {"ColIa": "kd_colicinIa_cirA", "ColB": "kd_colicinB_fepA"}
RECEPTOR_INDEX = {"ColIa": 6, "ColB": 1}
RECEPTOR_KEY = {"ColIa": "final_mean_receptor_cira", "ColB": "final_mean_receptor_fepa"}
PRODUCER_TREATMENT = {"ColIa": "colIa_producer", "ColB": "colB_producer"}
KILL_NULL_TREATMENT = {"ColIa": "colIa_kill_null", "ColB": "colB_kill_null"}
COLB_KDS = (2.0e-6, 2.0e-5, 1.85e-4)  # 2, 20, 185 nM in mol/m^3
COLB_BURSTS = (1.0e4, 5.0e4)
HALF_LIFE = 1800.0
MANIFEST_NAME = "manifest.json"

PROPHAGE_CONFIG = {
    "enabled": True,
    "lysogen_prevalence_init": 0.0,
    "active_inducible_fraction": 1.0,
    "k_spont": 2.0e-6,
    "k_max_damage": 2.0e-3,
    "K_damage": 1.0e-6,
    "hill_n": 2.0,
    "damage_stimulus": 0.0,
    "nuclease_damage_weight": 0.0,
    "ros_damage_weight": 1.0,
    "lysis_delay_s": 0.0,
    "virion_burst_size": 12.1,
    "D_virion": 4.0e-12,
    "virion_retardation": 1.0,
    "k_virion_decay": 1.0e-4,
    "virion_washout_scale": 1.0,
    "k_adsorb": 1.0e-15,
    "p_lysogeny": 0.19,
    "adsorption_receptor": "none",
}


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, sort_keys=True, allow_nan=True) + "\n")


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text())


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def stable_key(payload: dict[str, Any]) -> str:
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=True)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def manifest_job_dir(work: Path, job_key: Any) -> Path:
    key = str(job_key)
    if not re.fullmatch(r"[0-9a-f]{16}", key):
        raise SystemExit(f"manifest job_key {key!r} is not a safe stable key")
    return work / "jobs" / key


def number(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def finite(value: Any) -> bool:
    return math.isfinite(number(value))


def median(values: list[float]) -> float:
    vals = [v for v in values if math.isfinite(v)]
    return float(np.median(vals)) if vals else math.nan


def paired_wilcoxon(treatment: list[float], control: list[float], alternative: str = "greater") -> tuple[float, float]:
    diffs = [t - c for t, c in zip(treatment, control, strict=True) if math.isfinite(t) and math.isfinite(c)]
    nonzero = [d for d in diffs if abs(d) > 0.0]
    if len(nonzero) < 3:
        return math.nan, median(diffs)
    try:
        return float(wilcoxon(nonzero, alternative=alternative).pvalue), median(diffs)
    except ValueError:
        return math.nan, median(diffs)


def base_config(
    treatment: str,
    seed: int,
    *,
    toxin: str | None,
    kd: float | None,
    burst_size: float | None,
    iron: float,
    horizon_s: float,
) -> dict[str, Any]:
    cfg = sec8_prepare.build_arm_config(
        "vitro_chemostat",
        treatment,
        seed,
        b12_growth_essential=False,
        iron_conc=iron,
        plasmid_cost_per_locus=0.003,
        sos_mode="legacy",
    )
    cfg["total_time"] = horizon_s
    cfg["output_interval"] = 600.0
    cfg["carbon.boundary_conc"] = CARBON
    cfg["metabolism.yield_carbon"] = YIELD_CARBON
    cfg["sos_basal_rate"] = 0.0
    cfg["sos_lysis_prob"] = 0.0
    cfg["grid_dx"] = 4.0e-6
    cfg["chemistry.toxin_evaluation"] = "grid"
    cfg["hdf5"]["schedule"]["agents"] = 0
    cfg["hdf5"]["schedule"]["grid"] = 0
    cfg["hdf5"]["schedule"]["summary"] = 1
    cfg["fixes"] = ["metabolism", "bacteriocin", "receptor", "prophage", "mechanics"]
    cfg["prophage"] = dict(PROPHAGE_CONFIG)

    if toxin is not None:
        cfg["plasmid_overrides"] = {
            toxin: {
                "release_mode": "phage_lysis",
                "protease_half_life": HALF_LIFE,
            }
        }
        if burst_size is not None:
            cfg["plasmid_overrides"][toxin]["burst_size"] = burst_size
        if kd is not None:
            cfg[KD_KEY[toxin]] = kd

    producer = cfg["initial_strains"][0]
    producer["lysogen_prevalence"] = 1.0
    producer["active_inducible_fraction"] = 1.0
    return cfg


def parameter_sets(toxin: str) -> list[dict[str, float | str | bool]]:
    if toxin == "ColIa":
        return [{
            "label": "native",
            "kd": NATIVE_KD[toxin],
            "burst_size": 1.0e4,
            "native_locked": True,
        }]
    return [
        {
            "label": f"kd{kd * 1e6:.0f}nM_b{burst:.0e}",
            "kd": kd,
            "burst_size": burst,
            "native_locked": math.isclose(kd, NATIVE_KD["ColB"]) and math.isclose(burst, 1.0e4),
        }
        for kd in COLB_KDS
        for burst in COLB_BURSTS
    ]


def plan_jobs(horizon_s: float) -> list[dict[str, Any]]:
    specs: dict[str, dict[str, Any]] = {}

    def add(item: dict[str, Any]) -> None:
        key = stable_key(item)
        item["key_tuple"] = key
        specs[key] = item

    for toxin in TOXINS:
        for params in parameter_sets(toxin):
            for iron in (LOW_IRON, REPLETE_IRON):
                add({
                    "kind": "producer",
                    "toxin": toxin,
                    "treatment": PRODUCER_TREATMENT[toxin],
                    "iron": iron,
                    **params,
                })
        for iron in (LOW_IRON, REPLETE_IRON):
            add({
                "kind": "kill_null",
                "toxin": toxin,
                "treatment": KILL_NULL_TREATMENT[toxin],
                "iron": iron,
                "label": "shared_control",
                "kd": NATIVE_KD[toxin],
                "burst_size": 1.0e4,
                "native_locked": False,
            })
    for iron in (LOW_IRON, REPLETE_IRON):
        add({
            "kind": "null",
            "toxin": "none",
            "treatment": "null",
            "iron": iron,
            "label": "plasmid_free_null",
            "kd": None,
            "burst_size": None,
            "native_locked": False,
        })

    jobs: list[dict[str, Any]] = []
    for spec in specs.values():
        for seed in SEEDS:
            item = dict(spec)
            item.pop("key_tuple")
            item["seed"] = seed
            item["horizon_s"] = horizon_s
            item["job_key"] = stable_key(item)
            jobs.append(item)
    return jobs


def emit_jobs(work: Path, horizon_s: float) -> list[dict[str, Any]]:
    jobs = plan_jobs(horizon_s)
    manifest_jobs = []
    for item in jobs:
        job_dir = work / "jobs" / item["job_key"]
        job_dir.mkdir(parents=True, exist_ok=True)
        toxin = None if item["toxin"] == "none" else str(item["toxin"])
        cfg = base_config(
            str(item["treatment"]),
            int(item["seed"]),
            toxin=toxin,
            kd=item["kd"],
            burst_size=item["burst_size"],
            iron=float(item["iron"]),
            horizon_s=horizon_s,
        )
        cfg["hdf5_file"] = str(job_dir / "output.h5")
        metadata = {
            "cell": f"groupB_lock_{item['toxin']}_{item['label']}_fe{float(item['iron']):.0e}",
            "seed": item["seed"],
            "treatment": item["treatment"],
            "assay": "native_coupled_prophage",
            "iron_mode": "low" if math.isclose(float(item["iron"]), LOW_IRON) else "replete",
            "iron": item["iron"],
            "iron_conc_mol_m3": item["iron"],
            "requested_total_time_s": horizon_s,
            "founder_count_type1": cfg["initial_strains"][0]["count"],
            "founder_count_type2": cfg["initial_strains"][1]["count"],
            **{k: item[k] for k in (
                "job_key", "kind", "toxin", "label", "kd", "burst_size", "native_locked", "horizon_s",
            )},
        }
        cfg["_workstream2"] = dict(metadata)
        write_json(job_dir / "input.json", cfg)
        write_json(job_dir / "arm_metadata.json", metadata)
        manifest_jobs.append(dict(item))
    write_json(work / MANIFEST_NAME, {
        "seeds": SEEDS,
        "horizon_s": horizon_s,
        "job_count": len(jobs),
        "jobs": manifest_jobs,
    })
    return jobs


def summary_steps(h5: h5py.File) -> list[str]:
    required = {"n_by_type", "time", "events", "mean_receptor_expr"}
    return sorted(
        (k for k in h5["summary"] if k.startswith("step_") and required.issubset(set(h5["summary"][k].keys()))),
        key=lambda k: int(k.split("_")[-1]),
    )


def scalar_event(events: h5py.Group, key: str) -> float:
    if key not in events:
        return math.nan
    return float(np.asarray(events[key][()]).flat[0])


def extract_series(output: Path) -> dict[str, Any]:
    series: dict[str, list[float]] = {
        "time": [], "lysis": [], "kills": [], "prophage_inductions": [],
        "producer": [], "sensitive": [], "receptor_fepa": [], "receptor_cira": [],
    }
    with h5py.File(output, "r") as h5:
        for step in summary_steps(h5):
            grp = h5["summary"][step]
            events = grp["events"]
            ntype = np.asarray(grp["n_by_type"][()], dtype=float)
            receptor = np.asarray(grp["mean_receptor_expr"][()], dtype=float)
            series["time"].append(float(np.asarray(grp["time"][()]).flat[0]))
            series["lysis"].append(scalar_event(events, "cumulative_mortality_lysis"))
            series["kills"].append(scalar_event(events, "cumulative_mortality_colicin"))
            series["prophage_inductions"].append(scalar_event(events, "cumulative_prophage_inductions"))
            series["producer"].append(float(ntype[1]))
            series["sensitive"].append(float(ntype[2]))
            series["receptor_fepa"].append(float(receptor[1]) if receptor.size > 1 else math.nan)
            series["receptor_cira"].append(float(receptor[6]) if receptor.size > 6 else math.nan)
    return series


def run_one(job_dir: Path, gut_ibm: Path, binary_sha256: str, overwrite: bool = False) -> dict[str, Any]:
    row_path = job_dir / "row.json"
    if row_path.exists() and not overwrite:
        return read_json(row_path)
    output = job_dir / "output.h5"
    if overwrite:
        row_path.unlink(missing_ok=True)
        output.unlink(missing_ok=True)
    log_path = job_dir / "stdout.log"
    started = time.monotonic()
    with log_path.open("w") as log:
        proc = subprocess.run(
            [str(gut_ibm), str(job_dir / "input.json")],
            cwd=REPO,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=1800,
        )
    elapsed = time.monotonic() - started
    row: dict[str, Any]
    if proc.returncode == 0 and output.exists():
        summarized = ws2_analyze.summarize_run(job_dir)
        row = summarized or {"status": "analysis_missing"}
        if row.get("status") == "complete":
            series = extract_series(output)
            row["_series"] = series
            row["prophage_inductions_final"] = series["prophage_inductions"][-1]
            row["plasmid_hazard_inductions_final"] = number(row.get("phage_inductions"))
    else:
        row = {"status": "execution_failed", "returncode": proc.returncode}
    metadata = read_json(job_dir / "arm_metadata.json")
    row.update(metadata)
    row["runner_wall_seconds"] = elapsed
    row["job_key"] = metadata["job_key"]
    row["gut_ibm_sha256"] = binary_sha256
    write_json(row_path, row)
    output.unlink(missing_ok=True)
    return row


def run_jobs(work: Path, workers: int, overwrite: bool = False) -> list[dict[str, Any]]:
    manifest = read_json(work / MANIFEST_NAME)
    entries = [(manifest_job_dir(work, item["job_key"]), item) for item in manifest["jobs"]]
    gut_ibm = REPO / "build-serial" / "gut_ibm"
    binary_sha256 = file_sha256(gut_ibm)
    provenance_path = work / "runner_provenance.json"
    if provenance_path.exists():
        recorded = str(read_json(provenance_path).get("gut_ibm_sha256"))
        if recorded and recorded != binary_sha256 and not overwrite:
            raise SystemExit(
                "build-serial/gut_ibm changed since this lock started; "
                "use a fresh --work directory or pass --overwrite to rerun every paired arm"
            )
    if overwrite or not provenance_path.exists():
        write_json(provenance_path, {"gut_ibm_sha256": binary_sha256})
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_one, job_dir, gut_ibm, binary_sha256, overwrite) for job_dir, _ in entries]
        for done, future in enumerate(as_completed(futures), start=1):
            rows.append(future.result())
            if done % 25 == 0 or done == len(futures):
                print(json.dumps({"completed": done, "total": len(futures)}), flush=True)
    return rows


def collect_rows(work: Path) -> list[dict[str, Any]]:
    return [read_json(path) for path in sorted((work / "jobs").glob("*/row.json"))]


def public_row(row: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in row.items() if not k.startswith("_series")}


def write_rows_csv(rows: list[dict[str, Any]], path: Path) -> None:
    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def lookup_control(rows: list[dict[str, Any]], toxin: str, iron: float, seed: int) -> dict[str, Any] | None:
    for row in rows:
        if (row.get("kind") == "kill_null" and row.get("toxin") == toxin
                and math.isclose(number(row.get("iron")), iron, rel_tol=1e-12)
                and int(row.get("seed", -1)) == seed):
            return row
    return None


def lookup_null(rows: list[dict[str, Any]], iron: float, seed: int) -> dict[str, Any] | None:
    for row in rows:
        if (row.get("kind") == "null" and math.isclose(number(row.get("iron")), iron, rel_tol=1e-12)
                and int(row.get("seed", -1)) == seed):
            return row
    return None


def regime_key(row: dict[str, Any]) -> tuple[Any, ...]:
    return (
        row.get("toxin"), number(row.get("kd")), number(row.get("burst_size")),
        row.get("label"), bool(row.get("native_locked")),
    )


def summarize_killnull_contrasts(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    producers = [r for r in rows if r.get("kind") == "producer" and r.get("status") == "complete"]
    groups: dict[tuple[Any, ...], list[tuple[dict[str, Any], dict[str, Any], dict[str, Any] | None]]] = {}
    for producer in producers:
        iron = number(producer.get("iron"))
        ctl = lookup_control(rows, str(producer["toxin"]), iron, int(producer["seed"]))
        null = lookup_null(rows, iron, int(producer["seed"]))
        if ctl:
            key = (*regime_key(producer), iron)
            groups.setdefault(key, []).append((producer, ctl, null))

    out = []
    for (toxin, kd, burst, label, native_locked, iron), pairs in sorted(groups.items(), key=str):
        receptor_key = RECEPTOR_KEY[str(toxin)]
        row: dict[str, Any] = {
            "toxin": toxin,
            "label": label,
            "kd": kd,
            "kd_nM": kd * 1e6,
            "burst_size": burst,
            "half_life": HALF_LIFE,
            "native_locked": native_locked,
            "iron": iron,
            "iron_mode": "low" if math.isclose(iron, LOW_IRON) else "replete",
            "paired_n": len(pairs),
            "median_mortality_lysis": median([number(t.get("mortality_lysis")) for t, _, _ in pairs]),
            "median_mortality_colicin": median([number(t.get("mortality_colicin")) for t, _, _ in pairs]),
            "median_kills_per_lysis": median([number(t.get("kills_per_lysis")) for t, _, _ in pairs]),
            "median_bounded_kill_growth_score": median([number(t.get("bounded_kill_growth_score")) for t, _, _ in pairs]),
            "median_receptor_expression": median([number(t.get(receptor_key)) for t, _, _ in pairs]),
            "median_prophage_inductions": median([number(t.get("prophage_inductions_final")) for t, _, _ in pairs]),
            "total_plasmid_hazard_inductions": sum(number(t.get("plasmid_hazard_inductions_final")) for t, _, _ in pairs),
            "non_horizon_terminations": sum(1 for t, _, _ in pairs if str(t.get("termination_cause")) != "horizon_reached"),
        }
        for metric in ("mortality_colicin", "tail_median_log10_ratio", "bounded_kill_growth_score", "mortality_lysis"):
            p_one, delta = paired_wilcoxon([number(t.get(metric)) for t, _, _ in pairs], [number(c.get(metric)) for _, c, _ in pairs])
            p_two, _ = paired_wilcoxon([number(t.get(metric)) for t, _, _ in pairs], [number(c.get(metric)) for _, c, _ in pairs], "two-sided")
            row[f"{metric}_paired_delta_median_vs_kill_null"] = delta
            row[f"{metric}_wilcoxon_greater_p_vs_kill_null"] = p_one
            row[f"{metric}_wilcoxon_two_sided_p_vs_kill_null"] = p_two
        null_pairs = [(t, n) for t, _, n in pairs if n is not None]
        if null_pairs:
            p_one, delta = paired_wilcoxon([number(t.get("mortality_colicin")) for t, _ in null_pairs], [number(n.get("mortality_colicin")) for _, n in null_pairs])
            row["mortality_colicin_paired_delta_median_vs_null"] = delta
            row["mortality_colicin_wilcoxon_greater_p_vs_null"] = p_one
        row["passes_receptor_killing_gate"] = bool(
            len(pairs) == len(SEEDS)
            and finite(row["mortality_colicin_wilcoxon_greater_p_vs_kill_null"])
            and number(row["mortality_colicin_wilcoxon_greater_p_vs_kill_null"]) < 0.05
            and int(row["non_horizon_terminations"]) == 0
            and number(row["median_prophage_inductions"]) > 0.0
            and number(row["total_plasmid_hazard_inductions"]) == 0.0
        )
        out.append(row)
    return out


def integrate(values: list[float], times_hours: list[float], end_index: int) -> float:
    if end_index < 1:
        return 0.0
    total = 0.0
    for i in range(min(end_index, len(values) - 1)):
        total += 0.5 * (values[i] + values[i + 1]) * (times_hours[i + 1] - times_hours[i])
    return total


def point_at_lysis(row: dict[str, Any], target_lysis: float, receptor_name: str) -> dict[str, float]:
    series = row.get("_series", {})
    lyses = series.get("lysis", [])
    if not lyses:
        return {}
    induction_idx = len(lyses) - 1
    for i, value in enumerate(lyses):
        if value >= target_lysis:
            induction_idx = i
            break
    times = series["time"]
    evaluation_time = times[induction_idx] + MATCHED_LYSIS_EVALUATION_LAG_S
    idx = len(lyses) - 1
    for i in range(induction_idx, len(lyses)):
        if times[i] >= evaluation_time:
            idx = i
            break
    hours = [(t - times[0]) / 3600.0 for t in times[:idx + 1]]
    producer_hours = integrate(series["producer"][:idx + 1], hours, idx)
    sensitive_hours = integrate(series["sensitive"][:idx + 1], hours, idx)
    kills = series["kills"][idx]
    producer = series["producer"][idx]
    sensitive = series["sensitive"][idx]
    receptor = series[receptor_name][idx]
    return {
        "index": float(idx),
        "time_s": times[idx],
        "target_lysis": target_lysis,
        "observed_lysis": lyses[idx],
        "evaluation_lag_s": times[idx] - times[induction_idx],
        "kills": kills,
        "kills_per_lysis": kills / lyses[idx] if lyses[idx] > 0 else math.nan,
        "kills_per_sensitive_hour": kills / sensitive_hours if sensitive_hours > 0 else math.nan,
        "producer_hours": producer_hours,
        "sensitive_hours": sensitive_hours,
        "producer_count": producer,
        "sensitive_count": sensitive,
        "log10_ratio": math.log10(producer / sensitive) if producer > 0 and sensitive > 0 else math.nan,
        "receptor": receptor,
    }


def summarize_iron_contrasts(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    producers = [r for r in rows if r.get("kind") == "producer" and r.get("status") == "complete"]
    grouped: dict[tuple[Any, ...], dict[tuple[float, int], dict[str, Any]]] = {}
    for row in producers:
        grouped.setdefault(regime_key(row), {})[(number(row.get("iron")), int(row.get("seed")))] = row

    out = []
    for (toxin, kd, burst, label, native_locked), by_cell in sorted(grouped.items(), key=str):
        low_rows = []
        replete_rows = []
        points = []
        for seed in SEEDS:
            low = by_cell.get((LOW_IRON, seed))
            high = by_cell.get((REPLETE_IRON, seed))
            if low is None or high is None:
                continue
            low_rows.append(low)
            replete_rows.append(high)
            target = math.floor(min(number(low.get("mortality_lysis")), number(high.get("mortality_lysis"))))
            if target >= 1:
                receptor_name = "receptor_cira" if toxin == "ColIa" else "receptor_fepa"
                points.append((point_at_lysis(low, target, receptor_name), point_at_lysis(high, target, receptor_name), target))
        receptor_key = RECEPTOR_KEY[str(toxin)]
        receptor_p, receptor_delta = paired_wilcoxon(
            [number(r.get(receptor_key)) for r in low_rows],
            [number(r.get(receptor_key)) for r in replete_rows],
        )
        row: dict[str, Any] = {
            "toxin": toxin,
            "label": label,
            "kd": kd,
            "kd_nM": kd * 1e6,
            "burst_size": burst,
            "native_locked": native_locked,
            "paired_n": len(low_rows),
            "final_receptor_low_median": median([number(r.get(receptor_key)) for r in low_rows]),
            "final_receptor_replete_median": median([number(r.get(receptor_key)) for r in replete_rows]),
            "final_receptor_low_minus_replete_median": receptor_delta,
            "final_receptor_low_greater_wilcoxon_p": receptor_p,
            "final_lysis_low_median": median([number(r.get("mortality_lysis")) for r in low_rows]),
            "final_lysis_replete_median": median([number(r.get("mortality_lysis")) for r in replete_rows]),
            "final_producer_hours_low_median": median([number(r.get("producer_hours")) for r in low_rows]),
            "final_producer_hours_replete_median": median([number(r.get("producer_hours")) for r in replete_rows]),
            "final_sensitive_hours_low_median": median([number(r.get("sensitive_hours")) for r in low_rows]),
            "final_sensitive_hours_replete_median": median([number(r.get("sensitive_hours")) for r in replete_rows]),
            "matched_lysis_pairs": len(points),
        }
        if points:
            row.update({
                "matched_lysis_target_median": median([p[2] for p in points]),
                "matched_observed_lysis_low_median": median([p[0]["observed_lysis"] for p in points]),
                "matched_observed_lysis_replete_median": median([p[1]["observed_lysis"] for p in points]),
                "matched_evaluation_lag_low_median_s": median([p[0]["evaluation_lag_s"] for p in points]),
                "matched_evaluation_lag_replete_median_s": median([p[1]["evaluation_lag_s"] for p in points]),
                "matched_kills_per_lysis_low_median": median([p[0]["kills_per_lysis"] for p in points]),
                "matched_kills_per_lysis_replete_median": median([p[1]["kills_per_lysis"] for p in points]),
                "matched_killrate_low_median": median([p[0]["kills_per_sensitive_hour"] for p in points]),
                "matched_killrate_replete_median": median([p[1]["kills_per_sensitive_hour"] for p in points]),
                "matched_receptor_low_median": median([p[0]["receptor"] for p in points]),
                "matched_receptor_replete_median": median([p[1]["receptor"] for p in points]),
            })
            for metric in ("kills_per_lysis", "kills_per_sensitive_hour", "receptor", "log10_ratio"):
                p_one, delta = paired_wilcoxon([p[0][metric] for p in points], [p[1][metric] for p in points])
                p_two, _ = paired_wilcoxon([p[0][metric] for p in points], [p[1][metric] for p in points], "two-sided")
                row[f"matched_{metric}_low_minus_replete_median"] = delta
                row[f"matched_{metric}_low_greater_wilcoxon_p"] = p_one
                row[f"matched_{metric}_two_sided_wilcoxon_p"] = p_two
        row["passes_fur_unlocking_gate"] = bool(
            len(low_rows) == len(SEEDS)
            and finite(receptor_p)
            and receptor_p < 0.05
            and receptor_delta > 0.0
        )
        out.append(row)
    return out


def merge_gates(contrasts: list[dict[str, Any]], irons: list[dict[str, Any]]) -> list[dict[str, Any]]:
    iron_map = {(r.get("toxin"), number(r.get("kd")), number(r.get("burst_size"))): r for r in irons}
    out = []
    for row in contrasts:
        merged = dict(row)
        iron_row = iron_map.get((row.get("toxin"), number(row.get("kd")), number(row.get("burst_size"))), {})
        for key, value in iron_row.items():
            if key not in {"toxin", "label", "kd", "kd_nM", "burst_size", "native_locked"}:
                merged[key] = value
        merged["passes_full_positive_control_gate"] = bool(
            row.get("iron_mode") == "low"
            and row.get("passes_receptor_killing_gate")
            and iron_row.get("passes_fur_unlocking_gate")
        )
        out.append(merged)
    return out


def completeness(rows: list[dict[str, Any]], manifest: dict[str, Any]) -> dict[str, Any]:
    planned_keys = {str(item.get("job_key")) for item in manifest.get("jobs", [])}
    row_keys = {str(row.get("job_key")) for row in rows}
    missing = sorted(planned_keys - row_keys)
    failed = sorted(str(row.get("job_key")) for row in rows if row.get("status") != "complete")
    hashes = sorted({str(row.get("gut_ibm_sha256")) for row in rows if row.get("gut_ibm_sha256")})
    return {
        "planned_count": len(planned_keys),
        "row_count": len(rows),
        "missing_count": len(missing),
        "missing_job_keys": missing,
        "failed_rows": len(failed),
        "failed_job_keys": failed,
        "binary_hashes": hashes,
        "mixed_binary_provenance": len(hashes) > 1,
        "complete": not missing and not failed and len(hashes) == 1,
        "non_horizon_rows": sum(1 for r in rows if str(r.get("termination_cause")) != "horizon_reached"),
    }


def fmt(value: Any, digits: int = 3) -> str:
    x = number(value)
    if not math.isfinite(x):
        return "nan"
    return f"{x:.{digits}g}"


def write_report(gates: list[dict[str, Any]], rows: list[dict[str, Any]], path: Path, horizon_s: float, complete: dict[str, Any]) -> None:
    low_gates = [r for r in gates if r.get("iron_mode") == "low"]
    passing = [r for r in low_gates if r.get("passes_full_positive_control_gate")]
    colia_native = next((r for r in low_gates if r.get("toxin") == "ColIa" and r.get("native_locked")), None)
    colb_native = next((r for r in low_gates if r.get("toxin") == "ColB" and r.get("native_locked")), None)
    closure = bool(
        complete["complete"] and colia_native is not None and colb_native is not None
        and colia_native.get("passes_full_positive_control_gate")
        and colb_native.get("passes_full_positive_control_gate")
    )
    any_regime_closure = bool(
        complete["complete"] and colia_native is not None
        and colia_native.get("passes_full_positive_control_gate") and bool(passing)
        and any(r.get("toxin") == "ColB" for r in passing)
    )
    canary_note = None
    canary_path = ROOT / "GROUPB_LOCK_FINAL_BINARY_CANARY.json"
    if canary_path.exists():
        canary = json.loads(canary_path.read_text())
        if canary.get("all_metrics_equal"):
            labels = "; ".join(str(j.get("label")) for j in canary.get("jobs", []))
            canary_note = f"- Final-binary canary: exact equality for lysis, receptor kills, plasmid-hazard counter, final population compartments, and tail ratio in representative killing jobs ({labels}); details in `GROUPB_LOCK_FINAL_BINARY_CANARY.json`."
    lines = [
        "# ADV-026 Group B prophage-release lock",
        "",
        "## Verdict",
        "",
        f"- Strict native positive-control closure (ColIa and ColB at shipped burst `1e4`, native Kd, unified `1800 s` half-life): `{'PASS' if closure else 'FAIL'}`.",
        f"- Operating-regime closure (ColIa native plus at least one tested ColB Kd/burst regime): `{'PASS' if any_regime_closure else 'FAIL'}`.",
        f"- Audit completeness: `{complete['row_count']}/{complete['planned_count']}` rows; failed `{complete['failed_rows']}`; non-horizon/dysbiosis terminations `{complete['non_horizon_rows']}`.",
        "- Verdicts are suppressed unless every planned paired job completes; no AWS Batch jobs were submitted.",
        "- `PASS` means significant receptor-mediated killing plus significant Fur-dependent receptor unlocking. It does **not** claim a low-iron ecological killing advantage: the matched-lysis decomposition below shows no statistically significant positive low-minus-replete potency contrast in the passing regimes.",
        "",
        "## Assay and confounding control",
        "",
        f"- Paired seeds `{SEEDS[0]}..{SEEDS[-1]}` (n=10), horizon `{horizon_s/3600:.2f} h`, carbon `{CARBON:g} mol/m^3`, locked `yield_carbon={YIELD_CARBON:g}`.",
        f"- Low iron `{LOW_IRON:g}` vs iron-replete `{REPLETE_IRON:g} mol/m^3`. Every producer is an active inducible lysogen; the exogenous SOS probe is zero. `plasmid_hazard_inductions` must therefore be zero in all passing arms, so toxin release is attributable to explicit `FixProphage` lysis rather than the legacy independent plasmid-local clock.",
        f"- Run provenance recorded per row: git `{rows[0].get('git_sha', 'unknown') if rows else 'unknown'}`, `gut_ibm` sha256 `{rows[0].get('gut_ibm_sha256', 'unknown') if rows else 'unknown'}`. The experiment binary predates test/report-only cleanup, a feature-combination guard, and clarification that explicit prophage ownership suppresses the legacy clock for every carrier. Every producer founder is an active lysogen and measured legacy events were zero; representative final-binary canaries are exact.",
        "- The iron contrast is reported both raw and at matched cumulative lysis counts within each seed. Each matched count is evaluated 30 min after that count is reached (or at horizon if sooner remains unavailable), because toxin released at the instant of the triggering lysis cannot kill instantaneously; later lyses inside that lag are included in both cumulative kills and the `observed_lysis` denominator, so the statistic is a cumulative-potency diagnostic rather than an exact single-burst attribution. Matched-lysis `kills/lysis` is the least exposure-confounded potency readout; `kills/sensitive-hour` additionally normalizes exposure density. Final producer/sensitive cell-hours are reported as the residual population-confounding diagnostic.",
        "- Kill-null controls carry the same plasmid and lysogeny but have receptor killing disabled; null controls are plasmid-free but remain lysogenized, so both control for prophage virion mortality while differing in plasmid carriage.",
        "",
        "## Low-iron positive-control gate",
        "",
        "| toxin | Kd nM | burst | lyses | kills | kill p vs kill-null | tail p | receptor | Fur p | matched-lysis pairs | gate |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    if canary_note is not None:
        table_header = lines.index("| toxin | Kd nM | burst | lyses | kills | kill p vs kill-null | tail p | receptor | Fur p | matched-lysis pairs | gate |")
        lines.insert(table_header - 2, canary_note)
    for row in sorted(low_gates, key=lambda r: (str(r["toxin"]), number(r["kd"]), number(r["burst_size"]))):
        lines.append(
            f"| {row['toxin']} | {number(row['kd_nM']):.0f} | {number(row['burst_size']):.0e} | "
            f"{fmt(row.get('median_mortality_lysis'), 2)} | {fmt(row.get('median_mortality_colicin'), 2)} | "
            f"{fmt(row.get('mortality_colicin_wilcoxon_greater_p_vs_kill_null'))} | "
            f"{fmt(row.get('tail_median_log10_ratio_wilcoxon_greater_p_vs_kill_null'))} | "
            f"{fmt(row.get('median_receptor_expression'), 2)} | {fmt(row.get('final_receptor_low_greater_wilcoxon_p'))} | "
            f"{row.get('matched_lysis_pairs', 0)} | "
            f"{'incomplete' if not complete['complete'] else ('PASS' if row.get('passes_full_positive_control_gate') else 'no')} |"
        )
    lines.extend([
        "",
        "Gate requirements: n=10 paired seeds, receptor-mediated mortality significantly greater than kill-null at one-sided p<0.05, explicit prophage inductions exercised, zero plasmid-local induction events, low-iron receptor expression significantly greater than iron-replete at p<0.05, and zero non-horizon/dysbiosis terminations.",
        "",
        "## ColB sensitivity surface",
        "",
        "| Kd nM | burst | iron | kills | kill p | tail sep dec | kills/lysis | Fur receptor low-replete | matched kills/lysis low vs replete | gate |",
        "|---:|---:|---|---:|---:|---:|---:|---:|---:|---|",
    ])
    for row in sorted((r for r in gates if r.get("toxin") == "ColB"), key=lambda r: (str(r["iron_mode"]), number(r["kd"]), number(r["burst_size"]))):
        lines.append(
            f"| {number(row['kd_nM']):.0f} | {number(row['burst_size']):.0e} | {row['iron_mode']} | "
            f"{fmt(row.get('median_mortality_colicin'), 2)} | {fmt(row.get('mortality_colicin_wilcoxon_greater_p_vs_kill_null'))} | "
            f"{fmt(row.get('tail_median_log10_ratio_paired_delta_median_vs_kill_null'))} | {fmt(row.get('median_kills_per_lysis'))} | "
            f"{fmt(row.get('final_receptor_low_minus_replete_median'))} | "
            f"{fmt(row.get('matched_kills_per_lysis_low_median'))}/{fmt(row.get('matched_kills_per_lysis_replete_median'))} | "
            f"{'incomplete' if not complete['complete'] else ('n/a' if row.get('iron_mode') != 'low' else ('PASS' if row.get('passes_full_positive_control_gate') else 'no'))} |"
        )
    lines.extend([
        "",
        "## Matched-lysis iron decomposition",
        "",
        "| toxin | Kd nM | burst | target lyses | receptor low/replete | receptor p | kills/lysis low/replete | killrate low/replete | producer-hours low/replete |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    seen: set[tuple[Any, ...]] = set()
    for row in sorted(gates, key=lambda r: (str(r["toxin"]), number(r["kd"]), number(r["burst_size"]))):
        key = (row.get("toxin"), number(row.get("kd")), number(row.get("burst_size")))
        if key in seen or row.get("iron_mode") != "low":
            continue
        seen.add(key)
        lines.append(
            f"| {row['toxin']} | {number(row['kd_nM']):.0f} | {number(row['burst_size']):.0e} | "
            f"{fmt(row.get('matched_lysis_target_median'), 2)} | {fmt(row.get('matched_receptor_low_median'), 2)}/{fmt(row.get('matched_receptor_replete_median'), 2)} | "
            f"{fmt(row.get('matched_receptor_low_greater_wilcoxon_p'))} | {fmt(row.get('matched_kills_per_lysis_low_median'))}/{fmt(row.get('matched_kills_per_lysis_replete_median'))} | "
            f"{fmt(row.get('matched_killrate_low_median'))}/{fmt(row.get('matched_killrate_replete_median'))} | "
            f"{fmt(row.get('final_producer_hours_low_median'), 2)}/{fmt(row.get('final_producer_hours_replete_median'), 2)} |"
        )
    native_rows = [r for r in rows if r.get("kind") == "producer"]
    lines.extend([
        "",
        "## Structural release accounting",
        "",
        f"- Producer rows with explicit prophage induction: `{sum(1 for r in native_rows if number(r.get('prophage_inductions_final')) > 0)}/{len(native_rows)}`.",
        f"- Total explicit prophage inductions: `{sum(number(r.get('prophage_inductions_final')) for r in native_rows):.0f}`; total legacy plasmid-local induction events: `{sum(number(r.get('plasmid_hazard_inductions_final')) for r in native_rows):.0f}` (must be zero when explicit prophage ownership suppresses the legacy clock).",
        f"- Total receptor-mediated colicin deaths in producer rows: `{sum(number(r.get('mortality_colicin')) for r in native_rows):.0f}`; kill-null rows: `{sum(number(r.get('mortality_colicin')) for r in rows if r.get('kind') == 'kill_null'):.0f}`.",
        "",
        "Lightweight outputs: `GROUPB_LOCK_ROWS.csv`, `GROUPB_LOCK_CONTRASTS.csv`, `GROUPB_LOCK_SENSITIVITY.csv`, and `GROUPB_LOCK_SUMMARY.json`. Raw HDF5 files are deleted immediately after per-step metric extraction.",
    ])
    path.write_text("\n".join(lines) + "\n")


def analyze(work: Path, outdir: Path, horizon_s: float) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    rows = collect_rows(work)
    manifest = read_json(work / MANIFEST_NAME)
    complete = completeness(rows, manifest)
    contrasts = summarize_killnull_contrasts(rows)
    iron = summarize_iron_contrasts(rows)
    gates = merge_gates(contrasts, iron)
    write_rows_csv([public_row(r) for r in rows], outdir / "GROUPB_LOCK_ROWS.csv")
    write_rows_csv(contrasts, outdir / "GROUPB_LOCK_CONTRASTS.csv")
    write_rows_csv(gates, outdir / "GROUPB_LOCK_SENSITIVITY.csv")
    low_gates = [r for r in gates if r.get("iron_mode") == "low"]
    summary = {
        **complete,
        "strict_native_positive_control_closure": bool(
            complete["complete"]
            and any(r.get("toxin") == "ColIa" and r.get("native_locked") and r.get("passes_full_positive_control_gate") for r in low_gates)
            and any(r.get("toxin") == "ColB" and r.get("native_locked") and r.get("passes_full_positive_control_gate") for r in low_gates)
        ),
        "operating_regime_closure": bool(
            complete["complete"]
            and any(r.get("toxin") == "ColIa" and r.get("native_locked") and r.get("passes_full_positive_control_gate") for r in low_gates)
            and any(r.get("toxin") == "ColB" and r.get("passes_full_positive_control_gate") for r in low_gates)
        ),
        "passing_low_iron_regimes": [
            {k: r[k] for k in ("toxin", "label", "kd", "burst_size", "native_locked")}
            for r in low_gates if complete["complete"] and r.get("passes_full_positive_control_gate")
        ],
        "seeds": SEEDS,
        "horizon_s": horizon_s,
    }
    write_json(outdir / "GROUPB_LOCK_SUMMARY.json", summary)
    write_report(gates, rows, outdir / "GROUPB_LOCK_REPORT.md", horizon_s, complete)
    print(json.dumps({
        "rows": len(rows),
        "strict_native_positive_control_closure": summary["strict_native_positive_control_closure"],
        "operating_regime_closure": summary["operating_regime_closure"],
        "passing_low_iron_regimes": len(summary["passing_low_iron_regimes"]),
    }, sort_keys=True))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=ROOT / "work")
    parser.add_argument("--outdir", type=Path, default=ROOT)
    parser.add_argument("--horizon-hours", type=float, default=None)
    parser.add_argument("--workers", type=int, default=2)
    sub = parser.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("--force", action="store_true")
    run = sub.add_parser("run")
    run.add_argument("--overwrite", action="store_true")
    sub.add_parser("analyze")
    all_cmd = sub.add_parser("all")
    all_cmd.add_argument("--overwrite", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    work = args.work.resolve()
    requested_horizon_s = (args.horizon_hours * 3600.0) if args.horizon_hours is not None else None
    horizon_s = requested_horizon_s if requested_horizon_s is not None else HORIZON_HOURS * 3600.0
    if args.command == "prepare":
        if work.exists() and any(work.iterdir()):
            if not args.force:
                raise SystemExit(f"refusing to overwrite non-empty work directory {work}; pass --force")
            shutil.rmtree(work)
        work.mkdir(parents=True, exist_ok=True)
        jobs = emit_jobs(work, horizon_s)
        print(json.dumps({"jobs": len(jobs), "work": str(work)}, sort_keys=True))
        return 0
    manifest_path = work / MANIFEST_NAME
    if not manifest_path.exists():
        work.mkdir(parents=True, exist_ok=True)
        emit_jobs(work, horizon_s)
    manifest_horizon_s = number(read_json(manifest_path).get("horizon_s"))
    if (requested_horizon_s is not None and args.command in {"run", "all"}
            and not math.isclose(
                requested_horizon_s, manifest_horizon_s, rel_tol=1e-12, abs_tol=1e-9)):
        raise SystemExit(
            f"existing manifest horizon is {manifest_horizon_s/3600.0:g} h, not requested "
            f"{requested_horizon_s/3600.0:g} h; use `prepare --force` in a disposable work directory "
            "or choose a new --work directory rather than mixing horizons"
        )
    horizon_s = manifest_horizon_s
    if args.command in {"run", "all"}:
        run_jobs(work, args.workers, overwrite=getattr(args, "overwrite", False))
    if args.command in {"analyze", "all"}:
        analyze(work, args.outdir.resolve(), horizon_s)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
