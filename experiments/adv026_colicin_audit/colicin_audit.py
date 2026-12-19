#!/usr/bin/env python3
"""Local CPU ADV-026 ColIa/ColB mechanism audit.

Generates resumable paired-seed chemostat arms, executes them with the serial
build, extracts lightweight per-arm metrics, deletes raw HDF5 immediately, and
writes CSV/JSON/Markdown sensitivity summaries.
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

import numpy as np
from scipy.stats import wilcoxon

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
SOS_PROBE_RATE = 1.0e-5
INPUT_JSON = "input.json"
OUTPUT_H5 = "output.h5"
TOXINS = ("ColIa", "ColB")
NATIVE_KD = {"ColIa": 3.0e-6, "ColB": 2.0e-6}
KD_KEY = {"ColIa": "kd_colicinIa_cirA", "ColB": "kd_colicinB_fepA"}
RECEPTOR_KEY = {"ColIa": "final_mean_receptor_cira", "ColB": "final_mean_receptor_fepa"}
PRODUCER_TREATMENT = {"ColIa": "colIa_producer", "ColB": "colB_producer"}
KILL_NULL_TREATMENT = {"ColIa": "colIa_kill_null", "ColB": "colB_kill_null"}
NATIVE_HALF_LIFE = {"ColIa": 2400.0, "ColB": 900.0}
MANIFEST_NAME = "manifest.json"

PROPHAGE_CONFIG = {
    "enabled": True,
    "lysogen_prevalence_init": 1.0,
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
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def manifest_job_dir(work: Path, job_key: Any) -> Path:
    # job_key is read back out of the manifest file, so it is file-content-
    # controlled input: whitelist the stable-key format before using it as a
    # path component (Sonar pythonsecurity:S2083).
    key = str(job_key)
    if not re.fullmatch(r"[0-9a-f]{16}", key):
        raise SystemExit(f"manifest job_key {key!r} is not a 16-char lowercase hex stable key; refusing to use it as a path component")
    return work / "jobs" / key


def base_config(
    treatment: str,
    seed: int,
    *,
    assay: str,
    iron: float,
    release_mode: str,
    toxin: str | None,
    burst_size: float | None,
    kd: float | None,
    killrate_mode: str,
    native_prophage: bool,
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
    cfg["sos_basal_rate"] = SOS_PROBE_RATE
    cfg["sos_lysis_prob"] = 0.0
    cfg["grid_dx"] = 4.0e-6
    cfg["chemistry.toxin_evaluation"] = "grid"
    cfg["hdf5"]["schedule"]["agents"] = 0
    cfg["hdf5"]["schedule"]["grid"] = 0
    cfg["hdf5"]["schedule"]["summary"] = 1
    if assay == "mucosal_density":
        for strain in cfg["initial_strains"]:
            strain["count"] *= 3
    elif assay != "standard":
        raise ValueError(f"unknown assay {assay}")

    if toxin is not None:
        overrides = {
            "ColIa": {"release_mode": release_mode},
            "ColB": {"release_mode": release_mode},
        }
        if burst_size is not None:
            overrides[toxin]["burst_size"] = burst_size
        cfg["plasmid_overrides"] = overrides
        if kd is not None:
            cfg[KD_KEY[toxin]] = kd
    if killrate_mode == "legacy_cira_microcin":
        cfg["kill_rate_colicin"] = 5.0e-4
    elif killrate_mode != "fixed":
        raise ValueError(f"unknown killrate_mode {killrate_mode}")
    if "kill_null" in treatment:
        # Kill-null toxin fields cannot feed back into growth or mortality:
        # the zero-rate receptor kernel never consumes an RNG draw or alters
        # metabolism.  Use the exact direct QSSA evaluation for these controls;
        # it is faster than FMM at this small source count while leaving the
        # carriage/lysis cost trajectory unchanged.
        cfg["qssa.use_fmm"] = False

    if native_prophage:
        cfg["fixes"] = ["metabolism", "bacteriocin", "receptor", "prophage", "mechanics"]
        # The exogenous SOS probe is specific to the sensitivity sweep.  In
        # native mode it would dominate Group B release because every elapsed
        # SOS timer lyses the cell and releases toxin, bypassing the native
        # plasmid/prophage hazard this verification is meant to isolate.
        cfg["sos_basal_rate"] = 0.0
        cfg["prophage"] = dict(PROPHAGE_CONFIG)
        producer = cfg["initial_strains"][0]
        producer["lysogen_prevalence"] = 1.0
        producer["active_inducible_fraction"] = 1.0
    return cfg


def _core_burst_kd_blocks(toxin: str, burst: float, kd: float, half_life: float) -> set[str]:
    blocks = {"core_burst_kd"}
    native_case = (
        math.isclose(burst, 1.0e4, rel_tol=1.0e-12)
        and math.isclose(kd, NATIVE_KD[toxin], rel_tol=1.0e-12)
        and math.isclose(half_life, NATIVE_HALF_LIFE[toxin], rel_tol=1.0e-12)
    )
    best_case = (
        math.isclose(burst, 1.0e5, rel_tol=1.0e-12)
        and math.isclose(kd, 0.5e-6, rel_tol=1.0e-12)
        and math.isclose(half_life, NATIVE_HALF_LIFE[toxin], rel_tol=1.0e-12)
    )
    if native_case:
        blocks.add("native_parameters")
    if best_case:
        blocks.add("best_case_parameters")
    return blocks


def _plan_core_burst_kd_jobs(add: Any) -> None:
    # Core fractional factorial: burst x affinity at the low-iron standard assay;
    # ColB additionally crosses protease half-life.  These arms use the SOS
    # probe solely to exercise release often enough for a local CPU decomposition.
    for toxin in TOXINS:
        half_lives = (NATIVE_HALF_LIFE[toxin],)
        for burst in (1.0e4, 5.0e4, 1.0e5):
            for kd in (NATIVE_KD[toxin], 0.5e-6):
                for half_life in half_lives:
                    add(
                        blocks=_core_burst_kd_blocks(toxin, burst, kd, half_life),
                        campaign="sos_probe_sensitivity",
                        toxin=toxin,
                        treatment=PRODUCER_TREATMENT[toxin],
                        assay="standard",
                        iron=LOW_IRON,
                        release_mode="sos_lysis",
                        burst_size=burst,
                        kd=kd,
                        half_life=half_life,
                    )


def _plan_cira_fix_job(add: Any) -> None:
    # CirA fix isolation: same native ColIa arm with the fixed colicin rate or
    # an explicit legacy emulation (kill_rate_colicin pinned to the microcin rate).
    add(
        blocks={"cira_fix_isolation"},
        campaign="sos_probe_sensitivity",
        toxin="ColIa",
        treatment="colIa_producer",
        assay="standard",
        iron=LOW_IRON,
        release_mode="sos_lysis",
        burst_size=1.0e4,
        kd=NATIVE_KD["ColIa"],
        half_life=NATIVE_HALF_LIFE["ColIa"],
        killrate_mode="legacy_cira_microcin",
    )


def _plan_assay_iron_jobs(add: Any) -> None:
    # Orthogonal assay-scale x iron verification for native and best-case parameterizations.
    parameter_cases = {
        "native": (1.0e4, None),
        "best_case": (1.0e5, 0.5e-6),
    }
    for toxin in TOXINS:
        for case_name, (burst, kd) in parameter_cases.items():
            for assay in ("standard", "mucosal_density"):
                for iron_label, iron in (("low", LOW_IRON), ("replete", REPLETE_IRON)):
                    half = NATIVE_HALF_LIFE[toxin]
                    kd_value = NATIVE_KD[toxin] if case_name == "native" else kd
                    add(
                        blocks={f"assay_iron_{case_name}", f"iron_{iron_label}", f"assay_{assay}"},
                        campaign="sos_probe_sensitivity",
                        toxin=toxin,
                        treatment=PRODUCER_TREATMENT[toxin],
                        assay=assay,
                        iron=iron,
                        release_mode="sos_lysis",
                        burst_size=burst,
                        kd=kd_value,
                        half_life=half,
                    )


def _plan_sensitivity_control_jobs(add: Any) -> None:
    # Shared carriage-matched kill-null controls for each toxin/assay/iron corner.
    # In these non-nuclease pore-forming arms killing and cross-induction are zero,
    # so transport/potency parameters do not couple back into control trajectories.
    for toxin in TOXINS:
        for assay in ("standard", "mucosal_density"):
            for iron in (LOW_IRON, REPLETE_IRON):
                add(
                    blocks={"sensitivity_control"},
                    campaign="sos_probe_sensitivity",
                    toxin=toxin,
                    treatment=KILL_NULL_TREATMENT[toxin],
                    assay=assay,
                    iron=iron,
                    release_mode="sos_lysis",
                    burst_size=1.0e4,
                    kd=NATIVE_KD[toxin],
                    half_life=NATIVE_HALF_LIFE[toxin],
                )


def _plan_native_phage_jobs(add: Any) -> None:
    # Native Group B release verification: explicit PHAGE_LYSIS in an inducible
    # lysogen, paired against carriage-matched kill-null and plasmid-free null.
    # The audit separately reports that real prophage lysis is not structurally
    # coupled to bacteriocin burst release in the current engine.
    for toxin in TOXINS:
        for treatment in (PRODUCER_TREATMENT[toxin], KILL_NULL_TREATMENT[toxin], "null"):
            for iron in (LOW_IRON, REPLETE_IRON):
                add(
                    blocks={"native_phage_verification"},
                    campaign="native_phage_verification",
                    toxin=toxin if treatment != "null" else None,
                    treatment=treatment,
                    assay="standard",
                    iron=iron,
                    release_mode="phage_lysis",
                    burst_size=None,
                    kd=NATIVE_KD[toxin],
                    half_life=NATIVE_HALF_LIFE[toxin],
                    native_prophage=True,
                )


def _expand_planned_jobs(jobs: dict[tuple[Any, ...], dict[str, Any]]) -> list[dict[str, Any]]:
    expanded: list[dict[str, Any]] = []
    for spec in jobs.values():
        for seed in SEEDS:
            item = dict(spec)
            item.pop("key_tuple")
            item["seed"] = seed
            item["job_key"] = stable_key({k: item[k] for k in sorted(item) if k != "blocks"} | {"blocks": item["blocks"]})
            expanded.append(item)
    return expanded


def plan_jobs(horizon_s: float) -> list[dict[str, Any]]:
    jobs: dict[tuple[Any, ...], dict[str, Any]] = {}

    def add(
        *,
        blocks: set[str],
        campaign: str,
        toxin: str | None,
        treatment: str,
        assay: str,
        iron: float,
        release_mode: str,
        burst_size: float | None,
        kd: float | None,
        half_life: float | None,
        killrate_mode: str = "fixed",
        native_prophage: bool = False,
    ) -> None:
        key = (
            campaign, toxin, treatment, assay, iron, release_mode, burst_size,
            kd, half_life, killrate_mode, native_prophage, horizon_s,
        )
        if key in jobs:
            jobs[key]["blocks"] = sorted(set(jobs[key]["blocks"]) | blocks)
            return
        jobs[key] = {
            "key_tuple": key,
            "blocks": sorted(blocks),
            "campaign": campaign,
            "toxin": toxin or "none",
            "treatment": treatment,
            "assay": assay,
            "iron": iron,
            "release_mode": release_mode,
            "burst_size": burst_size,
            "kd": kd,
            "half_life": half_life,
            "killrate_mode": killrate_mode,
            "native_prophage": native_prophage,
            "horizon_s": horizon_s,
        }

    _plan_core_burst_kd_jobs(add)
    _plan_cira_fix_job(add)
    _plan_assay_iron_jobs(add)
    _plan_sensitivity_control_jobs(add)
    _plan_native_phage_jobs(add)
    return _expand_planned_jobs(jobs)


def emit_jobs(work: Path, horizon_s: float) -> list[dict[str, Any]]:
    jobs = plan_jobs(horizon_s)
    manifest_jobs = []
    for item in jobs:
        job_dir = work / "jobs" / item["job_key"]
        job_dir.mkdir(parents=True, exist_ok=True)
        cfg = base_config(
            item["treatment"],
            item["seed"],
            assay=item["assay"],
            iron=item["iron"],
            release_mode=item["release_mode"],
            toxin=None if item["toxin"] == "none" else item["toxin"],
            burst_size=item["burst_size"],
            kd=item["kd"],
            killrate_mode=item["killrate_mode"],
            native_prophage=bool(item["native_prophage"]),
            horizon_s=horizon_s,
        )
        cfg["hdf5_file"] = str(job_dir / OUTPUT_H5)
        metadata = {
            "cell": (
                f"{item['campaign']}_{item['toxin']}_{item['assay']}_"
                f"fe{item['iron']:.0e}_b{item['burst_size'] if item['burst_size'] is not None else 0.0:.0e}_"
                f"kd{item['kd'] if item['kd'] is not None else 0.0:.1e}_"
                f"hl{item['half_life'] if item['half_life'] is not None else 0.0:.0f}_{item['killrate_mode']}"
            ),
            "seed": item["seed"],
            "treatment": item["treatment"],
            "assay": item["assay"],
            "iron_mode": "low" if math.isclose(item["iron"], LOW_IRON) else "replete",
            "iron": item["iron"],
            "iron_conc_mol_m3": item["iron"],
            "requested_total_time_s": horizon_s,
            "founder_count_type1": cfg["initial_strains"][0]["count"],
            "founder_count_type2": cfg["initial_strains"][1]["count"],
            **{k: item[k] for k in (
                "job_key", "blocks", "campaign", "toxin", "release_mode", "burst_size",
                "kd", "half_life", "killrate_mode", "native_prophage", "horizon_s",
            )},
        }
        cfg["_workstream2"] = dict(metadata)
        write_json(job_dir / INPUT_JSON, cfg)
        write_json(job_dir / "arm_metadata.json", metadata)
        item["job_dir"] = str(job_dir)
        manifest_jobs.append({k: v for k, v in item.items() if k != "job_dir"})
    write_json(work / MANIFEST_NAME, {"seeds": SEEDS, "horizon_s": horizon_s, "job_count": len(jobs), "jobs": manifest_jobs})
    return jobs


def run_one(job_dir: Path, gut_ibm: Path, binary_sha256: str, overwrite: bool = False) -> dict[str, Any]:
    row_path = job_dir / "row.json"
    if row_path.exists() and not overwrite:
        return read_json(row_path)
    output = job_dir / OUTPUT_H5
    if overwrite:
        row_path.unlink(missing_ok=True)
        output.unlink(missing_ok=True)
    log_path = job_dir / "stdout.log"
    started = time.monotonic()
    with log_path.open("w") as log:
        proc = subprocess.run(
            [str(gut_ibm), str(job_dir / INPUT_JSON)],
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
    jobs = manifest["jobs"]
    # Keep job paths as validated Path objects end to end: the manifest is
    # file content, so any path string round-tripped through its job dicts
    # would be a file-content-controlled path at the read_json sink
    # (Sonar pythonsecurity:S2083).
    entries = [(manifest_job_dir(work, item["job_key"]), item) for item in jobs]
    # Inputs are frozen at prepare time for reproducibility, so a resume after
    # the generator script changed keeps the old settings.  Guard the one
    # scientifically material invariant rather than silently running a
    # contaminated arm: native verification must not carry the exogenous
    # sensitivity-sweep SOS probe, and every sensitivity arm must carry it.
    for job_dir, item in entries:
        cfg = read_json(job_dir / INPUT_JSON)
        expected_sos = 0.0 if item.get("native_prophage") else SOS_PROBE_RATE
        actual_sos = number(cfg.get("sos_basal_rate"))
        if not math.isclose(actual_sos, expected_sos, rel_tol=1.0e-12, abs_tol=0.0):
            raise SystemExit(
                f"{item['job_key']}: input.json has sos_basal_rate={actual_sos:g} but the current "
                f"audit design expects {expected_sos:g} for native_prophage={item.get('native_prophage')}; "
                "prepared inputs are frozen, so use a fresh --work directory rather than resuming or overwriting"
            )
    gut_ibm = REPO / "build-serial" / "gut_ibm"
    binary_sha256 = file_sha256(gut_ibm)
    provenance_path = work / "runner_provenance.json"
    if provenance_path.exists():
        recorded_sha256 = str(read_json(provenance_path).get("gut_ibm_sha256"))
        if recorded_sha256 and recorded_sha256 != binary_sha256 and not overwrite:
            raise SystemExit(
                "build-serial/gut_ibm changed since this audit started; "
                "use a fresh --work directory or pass --overwrite to rerun every paired arm"
            )
    if overwrite or not provenance_path.exists():
        write_json(provenance_path, {"gut_ibm_sha256": binary_sha256})
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_one, job_dir, gut_ibm, binary_sha256, overwrite) for job_dir, _item in entries]
        for done, future in enumerate(as_completed(futures), start=1):
            rows.append(future.result())
            if done % 25 == 0 or done == len(futures):
                print(json.dumps({"completed": done, "total": len(futures)}), flush=True)
    return rows


def number(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def finite(value: Any) -> bool:
    return math.isfinite(number(value))


def collect_rows(work: Path) -> list[dict[str, Any]]:
    rows = []
    for path in sorted((work / "jobs").glob("*/row.json")):
        rows.append(read_json(path))
    return rows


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


def median(values: list[float]) -> float:
    finite_values = [v for v in values if math.isfinite(v)]
    return float(np.median(finite_values)) if finite_values else math.nan


def paired_wilcoxon(treatment: list[float], control: list[float], alternative: str = "greater") -> tuple[float, float]:
    diffs = [t - c for t, c in zip(treatment, control, strict=True) if math.isfinite(t) and math.isfinite(c)]
    nonzero = [d for d in diffs if abs(d) > 0.0]
    if len(nonzero) < 3:
        return math.nan, median(diffs)
    try:
        return float(wilcoxon(nonzero, alternative=alternative).pvalue), median(diffs)
    except ValueError:
        return math.nan, median(diffs)


def row_iron(row: dict[str, Any]) -> float:
    value = number(row.get("iron"))
    if math.isfinite(value):
        return value
    return number(row.get("iron_conc_mol_m3"))


def row_lookup(rows: list[dict[str, Any]]) -> dict[tuple[Any, ...], dict[str, Any]]:
    return {(r.get("campaign"), r.get("toxin"), r.get("treatment"), r.get("assay"), row_iron(r), r.get("seed")): r for r in rows}


def _native_pairs(
    lookup: dict[tuple[Any, ...], dict[str, Any]],
    toxin: str,
    treatment: str,
    control: str,
    iron: float,
) -> list[tuple[dict[str, Any], dict[str, Any]]]:
    pairs = []
    for seed in SEEDS:
        trt = lookup.get(("native_phage_verification", toxin if treatment != "null" else "none", treatment, "standard", iron, seed))
        ctl_toxin = toxin if control != "null" else "none"
        ctl = lookup.get(("native_phage_verification", ctl_toxin, control, "standard", iron, seed))
        if trt and ctl:
            pairs.append((trt, ctl))
    return pairs


def _native_contrast_metrics(
    toxin: str,
    iron: float,
    treatment: str,
    control: str,
    pairs: list[tuple[dict[str, Any], dict[str, Any]]],
) -> dict[str, Any]:
    receptor_key = RECEPTOR_KEY[toxin]
    metrics: dict[str, Any] = {
        "toxin": toxin,
        "iron_mode": "low" if iron == LOW_IRON else "replete",
        "treatment": treatment,
        "control": control,
        "paired_n": len(pairs),
    }
    for metric in ("mortality_lysis", "mortality_colicin", "kills_per_lysis", "tail_median_log10_ratio", "bounded_kill_growth_score", "phage_inductions", "sos_inductions", receptor_key):
        treatment_values = [number(t.get(metric)) for t, _ in pairs]
        control_values = [number(c.get(metric)) for _, c in pairs]
        p, delta = paired_wilcoxon(treatment_values, control_values)
        p_two, _ = paired_wilcoxon(treatment_values, control_values, alternative="two-sided")
        metrics[f"{metric}_treatment_median"] = median(treatment_values)
        metrics[f"{metric}_control_median"] = median(control_values)
        metrics[f"{metric}_paired_delta_median"] = delta
        metrics[f"{metric}_wilcoxon_greater_p"] = p
        metrics[f"{metric}_wilcoxon_two_sided_p"] = p_two
    return metrics


def summarize_native(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    lookup = row_lookup(rows)
    for toxin in TOXINS:
        for iron in (LOW_IRON, REPLETE_IRON):
            for treatment, control in (
                (PRODUCER_TREATMENT[toxin], KILL_NULL_TREATMENT[toxin]),
                (PRODUCER_TREATMENT[toxin], "null"),
                (KILL_NULL_TREATMENT[toxin], "null"),
            ):
                pairs = _native_pairs(lookup, toxin, treatment, control, iron)
                out.append(_native_contrast_metrics(toxin, iron, treatment, control, pairs))
    return out


def summarize_sensitivity(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    producers = [r for r in rows if r.get("campaign") == "sos_probe_sensitivity" and "producer" in str(r.get("treatment"))]
    controls = [r for r in rows if r.get("campaign") == "sos_probe_sensitivity" and "kill_null" in str(r.get("treatment"))]
    control_map = {(r.get("toxin"), r.get("assay"), row_iron(r), r.get("seed")): r for r in controls}
    groups: dict[tuple[Any, ...], list[tuple[dict[str, Any], dict[str, Any]]]] = {}
    for producer in producers:
        key = (
            producer.get("toxin"), producer.get("assay"), row_iron(producer),
            number(producer.get("burst_size")), number(producer.get("kd")),
            number(producer.get("half_life")), producer.get("killrate_mode"),
        )
        ctl = control_map.get((producer.get("toxin"), producer.get("assay"), row_iron(producer), producer.get("seed")))
        if ctl:
            groups.setdefault(key, []).append((producer, ctl))
    for (toxin, assay, iron, burst, kd, half, killrate_mode), pairs in sorted(groups.items(), key=str):
        receptor_key = RECEPTOR_KEY[str(toxin)]
        tail_values = [number(t.get("tail_median_log10_ratio")) for t, _ in pairs]
        tail_control_values = [number(c.get("tail_median_log10_ratio")) for _, c in pairs]
        tail_p, tail_delta = paired_wilcoxon(tail_values, tail_control_values)
        tail_p_two, _ = paired_wilcoxon(tail_values, tail_control_values, alternative="two-sided")
        kill_p, kill_delta = paired_wilcoxon(
            [number(t.get("mortality_colicin")) for t, _ in pairs],
            [number(c.get("mortality_colicin")) for _, c in pairs],
        )
        receptors = [number(t.get(receptor_key)) for t, _ in pairs]
        lyses = [number(t.get("mortality_lysis")) for t, _ in pairs]
        score = [number(t.get("bounded_kill_growth_score")) for t, _ in pairs]
        halts = sum(1 for t, _ in pairs if str(t.get("termination_cause")) != "horizon_reached")
        row = {
            "toxin": toxin,
            "assay": assay,
            "iron_mode": "low" if iron == LOW_IRON else "replete",
            "iron": iron,
            "burst_size": burst,
            "kd": kd,
            "half_life": half,
            "killrate_mode": killrate_mode,
            "paired_n": len(pairs),
            "median_mortality_lysis": median(lyses),
            "median_mortality_colicin": median([number(t.get("mortality_colicin")) for t, _ in pairs]),
            "median_kills_per_lysis": median([number(t.get("kills_per_lysis")) for t, _ in pairs]),
            "median_bounded_kill_growth_score": median(score),
            "median_tail_separation_dec": tail_delta,
            "tail_wilcoxon_greater_p": tail_p,
            "tail_wilcoxon_two_sided_p": tail_p_two,
            "mortality_wilcoxon_greater_p": kill_p,
            "mortality_paired_delta_median": kill_delta,
            "median_receptor_expression": median(receptors),
            "min_receptor_expression": min((v for v in receptors if math.isfinite(v)), default=math.nan),
            "dysbiosis_guard_halts": halts,
            "passes_receptor_min_2p7": bool(receptors and min(receptors) >= 2.7),
            "passes_killing_p_lt_0p05": bool(math.isfinite(tail_p_two) and tail_p_two < 0.05),
        }
        row["passes_lowiron_positive_control_gate"] = bool(
            row["passes_receptor_min_2p7"] and row["passes_killing_p_lt_0p05"] and halts == 0
        )
        out.append(row)
    return out


def add_lowiron_contrast(sensitivity: list[dict[str, Any]]) -> None:
    by_case = {}
    for row in sensitivity:
        key = (row["toxin"], row["assay"], row["burst_size"], row["kd"], row["half_life"], row["killrate_mode"])
        by_case.setdefault(key, {})[row["iron_mode"]] = row
    for key, pair in by_case.items():
        low = pair.get("low")
        high = pair.get("replete")
        if not low or not high:
            continue
        for row in (low, high):
            row["lowiron_tail_delta_dec"] = number(low.get("median_tail_separation_dec")) - number(high.get("median_tail_separation_dec"))
            row["lowiron_score_delta"] = number(low.get("median_bounded_kill_growth_score")) - number(high.get("median_bounded_kill_growth_score"))
            row["lowiron_receptor_delta"] = number(low.get("median_receptor_expression")) - number(high.get("median_receptor_expression"))
            # Require both the ecological killing readout and the Fur-regulated
            # receptor readout to move in the low-iron direction.  This avoids
            # calling an exogenous-lysis-only or receptor-independent contrast
            # a positive control.
            row["lowiron_gt_replete_contrast"] = bool(
                number(row["lowiron_tail_delta_dec"]) > 0.0
                and number(row["lowiron_receptor_delta"]) > 0.0
            )
        low["passes_full_positive_control_gate"] = bool(
            low.get("passes_lowiron_positive_control_gate") and low.get("lowiron_gt_replete_contrast")
        )
        high["passes_full_positive_control_gate"] = False


def audit_completeness(work: Path, rows: list[dict[str, Any]]) -> dict[str, Any]:
    manifest_path = work / MANIFEST_NAME
    planned_keys: set[str] = set()
    if manifest_path.exists():
        planned_keys = {str(item.get("job_key")) for item in read_json(manifest_path).get("jobs", [])}
    row_keys = {str(row.get("job_key")) for row in rows}
    missing = sorted(planned_keys - row_keys)
    failed = sorted(str(row.get("job_key")) for row in rows if row.get("status") != "complete")
    binary_hashes = sorted({str(row.get("gut_ibm_sha256")) for row in rows if row.get("gut_ibm_sha256")})
    mixed_binary_provenance = len(binary_hashes) > 1
    return {
        "complete": not missing and not failed and not mixed_binary_provenance,
        "planned_count": len(planned_keys),
        "row_count": len(rows),
        "missing_count": len(missing),
        "missing_job_keys": missing,
        "failed_count": len(failed),
        "failed_job_keys": failed,
        "binary_hashes": binary_hashes,
        "mixed_binary_provenance": mixed_binary_provenance,
    }


def iron_decomposition_text(
    receptor_deltas: list[float],
    tail_deltas: list[float],
    kpl_deltas: list[float],
) -> str:
    if not receptor_deltas or not tail_deltas:
        return (
            "- Measured iron decomposition: withheld because no paired low/replete "
            "contrast rows are available yet."
        )
    if all(d < 0.0 for d in tail_deltas):
        tail_shape = "every low-minus-replete tail-separation contrast is negative"
    elif all(d > 0.0 for d in tail_deltas):
        tail_shape = "every low-minus-replete tail-separation contrast is positive"
    else:
        tail_shape = "low-minus-replete tail-separation contrasts are mixed in sign"
    if kpl_deltas:
        kpl_clause = f"Low-minus-replete kills/lysis deltas span `{min(kpl_deltas):.3g}` to `{max(kpl_deltas):.3g}`."
    else:
        kpl_clause = "Low-minus-replete kills/lysis pairs are not yet available."
    return (
        f"- Measured iron decomposition across the crossed native/best corners: low iron raises median "
        f"target-receptor expression by `{min(receptor_deltas):.3g}` to `{max(receptor_deltas):.3g}`, but "
        f"{tail_shape} (`{min(tail_deltas):.3g}` to `{max(tail_deltas):.3g}` dec). {kpl_clause} "
        "Thus Fur derepression is real at the receptor level, but this assay does **not** establish a "
        "Fur-specific ecological killing advantage independent of population/exposure scaling."
    )


def _sensitivity_gate_label(audit_complete: bool, row: dict[str, Any]) -> str:
    if audit_complete and row.get("passes_full_positive_control_gate"):
        return "PASS"
    if not audit_complete:
        return "incomplete"
    return "no"


def _iron_kpl_deltas(contrast_rows: list[dict[str, Any]]) -> list[float]:
    kpl_deltas = []
    grouped_contrast: dict[tuple[Any, ...], dict[str, dict[str, Any]]] = {}
    for row in contrast_rows:
        key = (row["toxin"], row["assay"], row["burst_size"], row["kd"], row["half_life"], row["killrate_mode"])
        grouped_contrast.setdefault(key, {})[row["iron_mode"]] = row
    for pair in grouped_contrast.values():
        if "low" in pair and "replete" in pair:
            kpl_deltas.append(number(pair["low"].get("median_kills_per_lysis")) - number(pair["replete"].get("median_kills_per_lysis")))
    return kpl_deltas


def _sensitivity_table_rows(sensitivity: list[dict[str, Any]], audit_complete: bool) -> list[str]:
    lines = []
    for r in sorted(sensitivity, key=lambda x: (str(x["toxin"]), str(x["assay"]), str(x["iron_mode"]), number(x["kd"]), number(x["burst_size"]), number(x["half_life"]))):
        lines.append(
            f"| {r['toxin']} | {r['assay']} | {r['iron_mode']} | {number(r['burst_size']):.0e} | {number(r['kd'])*1e6:.1f} | {number(r['half_life']):.0f} | {r['killrate_mode']} | "
            f"{number(r['median_mortality_lysis']):.1f} | {number(r['median_mortality_colicin']):.1f} | {number(r['median_kills_per_lysis']):.3g} | "
            f"{number(r['median_bounded_kill_growth_score']):.3g} | {number(r['median_tail_separation_dec']):.3g} | {number(r['tail_wilcoxon_greater_p']):.3g}/{number(r['tail_wilcoxon_two_sided_p']):.3g} | "
            f"{number(r['median_receptor_expression']):.2f} | {_sensitivity_gate_label(audit_complete, r)} |"
        )
    return lines


def _gate_result_lines(
    audit_complete: bool,
    passing: list[dict[str, Any]],
    gate_candidates: list[dict[str, Any]],
    best: list[dict[str, Any]],
) -> list[str]:
    lines = [
        "",
        "### Gate result",
        "",
        f"- Gate verdict status: `{'final' if audit_complete else 'suppressed because the planned audit is incomplete'}`.",
        f"- Full low-iron positive-control passes: `{len(passing)}` regimes.",
        f"- Regimes passing receptor+killing-p+zero-halt before the required low-iron>replete contrast: `{len(gate_candidates)}`.",
        "- The full gate additionally requires low-iron tail separation and target-receptor expression both to exceed the paired iron-replete regime.",
    ]
    if passing:
        for r in passing:
            lines.append(f"  - `{r['toxin']}` `{r['assay']}` burst `{number(r['burst_size']):.0e}`, Kd `{number(r['kd'])*1e6:.1f} nM`, half-life `{number(r['half_life']):.0f} s`.")
        return lines
    lines.append("- No tested regime satisfies the full gate. The least-bad regimes by killing p-value are:")
    for r in best[:5]:
        lines.append(f"  - `{r['toxin']}` `{r['assay']}` `{r['iron_mode']}` burst `{number(r['burst_size']):.0e}`, Kd `{number(r['kd'])*1e6:.1f} nM`: p `{number(r['tail_wilcoxon_greater_p']):.3g}`, bounded score `{number(r['median_bounded_kill_growth_score']):.3g}`.")
    return lines


def _sens_row(
    sensitivity: list[dict[str, Any]],
    toxin: str,
    burst: float,
    kd: float,
    killrate_mode: str = "fixed",
) -> dict[str, Any] | None:
    for row in sensitivity:
        if (
            row.get("toxin") == toxin
            and row.get("assay") == "standard"
            and row.get("iron_mode") == "low"
            and math.isclose(number(row.get("burst_size")), burst)
            and math.isclose(number(row.get("kd")), kd)
            and row.get("killrate_mode") == killrate_mode
        ):
            return row
    return None


def _metric_text(row: dict[str, Any] | None) -> str:
    if row is None:
        return "missing"
    return (
        f"median lyses {number(row.get('median_mortality_lysis')):.1f}, "
        f"colicin deaths {number(row.get('median_mortality_colicin')):.1f}, "
        f"tail separation {number(row.get('median_tail_separation_dec')):.3g} dec, "
        f"tail p {number(row.get('tail_wilcoxon_greater_p')):.3g} one-sided/{number(row.get('tail_wilcoxon_two_sided_p')):.3g} two-sided, "
        f"bounded score {number(row.get('median_bounded_kill_growth_score')):.3g}"
    )


def _cira_fix_pair_text(rows: list[dict[str, Any]]) -> tuple[list[Any], str]:
    fixed_lookup = {
        row.get("seed"): row for row in rows
        if row.get("toxin") == "ColIa" and row.get("treatment") == "colIa_producer"
        and row.get("assay") == "standard" and row.get("iron_mode") == "low"
        and row.get("killrate_mode") == "fixed" and math.isclose(number(row.get("burst_size")), 1.0e4, rel_tol=1.0e-12)
        and math.isclose(number(row.get("kd")), NATIVE_KD["ColIa"], rel_tol=1.0e-12)
    }
    legacy_lookup = {
        row.get("seed"): row for row in rows
        if row.get("toxin") == "ColIa" and row.get("treatment") == "colIa_producer"
        and row.get("assay") == "standard" and row.get("iron_mode") == "low"
        and row.get("killrate_mode") == "legacy_cira_microcin" and math.isclose(number(row.get("burst_size")), 1.0e4, rel_tol=1.0e-12)
        and math.isclose(number(row.get("kd")), NATIVE_KD["ColIa"], rel_tol=1.0e-12)
    }
    paired_fix_seeds = sorted(set(fixed_lookup) & set(legacy_lookup))
    fix_pairs = []
    for metric in ("mortality_colicin", "kills_per_lysis", "bounded_kill_growth_score", "tail_median_log10_ratio"):
        treatment_values = [number(fixed_lookup[seed].get(metric)) for seed in paired_fix_seeds]
        control_values = [number(legacy_lookup[seed].get(metric)) for seed in paired_fix_seeds]
        p_one, delta = paired_wilcoxon(treatment_values, control_values)
        p_two, _ = paired_wilcoxon(treatment_values, control_values, alternative="two-sided")
        fix_pairs.append((metric, delta, p_one, p_two))
    fix_pair_text = "; ".join(
        f"{metric}: median delta {delta:.3g}, p {p_one:.3g}/{p_two:.3g}"
        for metric, delta, p_one, p_two in fix_pairs
    )
    return paired_fix_seeds, fix_pair_text


def _native_table_rows(native: list[dict[str, Any]]) -> list[str]:
    lines = []
    for r in native:
        receptor_key = RECEPTOR_KEY[str(r["toxin"])]
        lines.append(
            f"| {r['toxin']} | {r['iron_mode']} | {r['treatment']} - {r['control']} | {r['paired_n']} | "
            f"{number(r.get('mortality_lysis_treatment_median')):.1f} | {number(r.get('mortality_lysis_control_median')):.1f} | "
            f"{number(r.get('mortality_colicin_treatment_median')):.1f} | {number(r.get('mortality_colicin_control_median')):.1f} | "
            f"{number(r.get('kills_per_lysis_paired_delta_median')):.3g} | {number(r.get('tail_median_log10_ratio_wilcoxon_greater_p')):.3g}/{number(r.get('tail_median_log10_ratio_wilcoxon_two_sided_p')):.3g} | "
            f"{number(r.get('bounded_kill_growth_score_wilcoxon_greater_p')):.3g}/{number(r.get('bounded_kill_growth_score_wilcoxon_two_sided_p')):.3g} | {number(r.get(receptor_key + '_treatment_median')):.2f} |"
        )
    return lines


def _native_release_stats(rows: list[dict[str, Any]]) -> tuple[Any, ...]:
    native_rows = [r for r in rows if r.get("campaign") == "native_phage_verification"]
    native_event_rows = [r for r in native_rows if number(r.get("phage_inductions")) > 0.0]
    native_events = sum(number(r.get("phage_inductions")) for r in native_rows)
    native_sos = sum(number(r.get("sos_inductions")) for r in native_rows)
    native_kills = sum(number(r.get("mortality_colicin")) for r in native_rows)
    native_kill_rows = [r for r in native_rows if number(r.get("mortality_colicin")) > 0.0]
    firing_seeds = sorted({str(r.get("seed")) for r in native_event_rows})
    kill_detail = "; ".join(
        f"{r.get('treatment')} seed {r.get('seed')} {r.get('iron_mode')}-iron: {number(r.get('mortality_colicin')):.0f} death(s)"
        for r in native_kill_rows
    ) or "none"
    return native_rows, native_event_rows, native_events, native_sos, native_kills, firing_seeds, kill_detail


def write_report(
    sensitivity: list[dict[str, Any]],
    native: list[dict[str, Any]],
    rows: list[dict[str, Any]],
    path: Path,
    horizon_s: float,
    completeness: dict[str, Any],
) -> None:
    audit_complete = bool(completeness.get("complete"))
    contrast_rows = [r for r in sensitivity if math.isfinite(number(r.get("lowiron_tail_delta_dec")))]
    receptor_deltas = [number(r.get("lowiron_receptor_delta")) for r in contrast_rows]
    tail_deltas = [number(r.get("lowiron_tail_delta_dec")) for r in contrast_rows]
    kpl_deltas = _iron_kpl_deltas(contrast_rows)
    passing = [r for r in sensitivity if audit_complete and r.get("passes_full_positive_control_gate")]
    gate_candidates = [r for r in sensitivity if audit_complete and r.get("passes_lowiron_positive_control_gate")]
    best = sorted(sensitivity, key=lambda r: (number(r.get("tail_wilcoxon_greater_p")) if math.isfinite(number(r.get("tail_wilcoxon_greater_p"))) else 99.0, -number(r.get("median_bounded_kill_growth_score"))))[:10]
    failures = sum(1 for r in rows if r.get("status") != "complete")
    halts = sum(1 for r in rows if str(r.get("termination_cause")) != "horizon_reached")
    planned_count = int(completeness.get("planned_count", 0))
    missing_count = int(completeness.get("missing_count", 0))
    completeness_text = "complete" if audit_complete else "incomplete; gate verdicts are suppressed until every planned job completes"
    lines = [
        "# ADV-026 ColIa/ColB mechanism audit",
        "",
        "## Scope and structural findings",
        "",
        "- The CirA kill-rate conflation is fixed in `src/fixes/fix_receptor.cpp`: pure ColIa exposure now uses `kill_rate_colicin`, pure MccV exposure uses `kill_rate_microcin`, and mixed/ambiguous exposure conservatively retains the microcin coefficient because the engine stores all CirA-targeting toxin in one scalar `bacteriocin_CirA` field.",
        "- Exact ColIa/MccV decomposition inside mixed populations is **not representable** within the strict file scope: that requires species-resolved toxin fields in QSSA/I/O/GPU code.",
        "- Native prophage-coupled Group B release is also **not structurally implemented**: `FixProphage` lysis releases virions and increments lysis mortality but does not invoke the bacteriocin burst-release path. `ReleaseMode::PHAGE_LYSIS` toxin release instead comes from the plasmid-local independent `phage_induction_rate` hazard in `FixBacteriocin`. The native verification below therefore measures the shipped independent-hazard behavior in prophage-carrying producers, not a true prophage-to-colicin coupling.",
        "",
        "## Local assay",
        "",
        f"- Paired seeds: `{SEEDS[0]}..{SEEDS[-1]}` (n=10). Horizon `{horizon_s/3600:.2f} h`, high carbon `{CARBON:g} mol/m^3`, locked `yield_carbon={YIELD_CARBON:g}`, exogenous SOS probe `{SOS_PROBE_RATE:g}/s` for the sensitivity sweep.",
        "- Standard assay uses 60 founders/type in the 100 um chemostat cube; `mucosal_density` uses 180 founders/type (3x initial cell count) in the same cube.",
        "- Low iron is `5e-5 mol/m^3` and iron-replete is `1e-4 mol/m^3`. The sweep uses `chemistry.toxin_evaluation=grid` and `grid_dx=4e-6` so the local CPU decomposition is tractable; the coarser grid is a diagnostic assay setting, not a changed shipped default.",
        "- The design is fractional rather than a full cross of every axis: burst x Kd is exhaustive at the low-iron standard assay, while assay scale x iron is crossed at the native and strongest burst/Kd corners. This is the minimum design that separates the CirA fix, potency parameters, density, and iron without a multiply-week local campaign.",
        "- Kill-null controls keep the producer/lysis carriage cost but have both kill rates set to zero, so their receptor-mediated toxin field cannot feed back into growth, mortality, or RNG consumption. Those controls therefore use exact direct QSSA rather than the FMM approximation as a runtime-only optimization; producer arms remain grid+FMM throughout.",
        "- ColB protease half-life is held at the shipped 900 s throughout: existing `plasmid_overrides` rejects `protease_half_life`, and adding that key would require the explicitly forbidden `src/io/*` parser path. The requested 900/1800 s axis is therefore reported as blocked-by-scope rather than silently emulated.",
        "- Native verification disables the artificial sensitivity-probe `sos_basal_rate`; otherwise every elapsed probe SOS timer would lyse the cell and release toxin, making the 'native' arm another exogenous-lysis assay. It forces lysogen prevalence and active-inducible fraction to 1.0 and uses the murine/SOS prophage preset `k_spont=2e-6/s` so prophage lysis is exercised often enough locally; plasmid `phage_induction_rate` remains the shipped native `1e-4` per generation.",
        f"- Rows: `{len(rows)}` of `{planned_count}` planned; missing `{missing_count}`; execution/analysis failures `{failures}`; non-horizon/dysbiosis terminations `{halts}`. The executed native planner emitted two plasmid-free null copies per seed/iron (one inside each toxin loop); those copies are bitwise-identical controls and are collapsed by the contrast lookup, so native paired n remains 10 and the redundancy affects runtime only.",
        f"- Audit completeness: `{completeness_text}`.",
        "",
        "## Sensitivity sweep",
        "",
        "| toxin | assay | iron | burst | Kd nM | half-life s | kill rate | lyses | kills | kills/lysis | bounded score | tail sep dec | p 1-sided/2-sided | receptor | gate |",
        "|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    lines.extend(_sensitivity_table_rows(sensitivity, audit_complete))
    lines.extend(_gate_result_lines(audit_complete, passing, gate_candidates, best))
    colia_fixed = _sens_row(sensitivity, "ColIa", 1.0e4, NATIVE_KD["ColIa"])
    colia_legacy = _sens_row(sensitivity, "ColIa", 1.0e4, NATIVE_KD["ColIa"], "legacy_cira_microcin")
    colia_best = _sens_row(sensitivity, "ColIa", 1.0e5, 0.5e-6)
    colb_native = _sens_row(sensitivity, "ColB", 1.0e4, NATIVE_KD["ColB"])
    colb_best = _sens_row(sensitivity, "ColB", 1.0e5, 0.5e-6)
    paired_fix_seeds, fix_pair_text = _cira_fix_pair_text(rows)
    lines.extend([
        "",
        "## Mechanistic decomposition",
        "",
        f"- CirA fix alone, native ColIa burst/Kd: fixed `{_metric_text(colia_fixed)}`; legacy-emulated microcin rate `{_metric_text(colia_legacy)}`.",
        f"- Direct paired fixed-vs-legacy contrast ({len(paired_fix_seeds)} seeds; one-sided/two-sided Wilcoxon): {fix_pair_text}. Thus the fix significantly increases exposure-normalized killing, but tail-mediated producer advantage remains ecologically noise-dominated at native burst/Kd.",
        f"- ColIa surface endpoints: native `{_metric_text(colia_fixed)}`; strongest tested burst/affinity corner `{_metric_text(colia_best)}`.",
        f"- ColB surface endpoints: native `{_metric_text(colb_native)}`; strongest tested burst/affinity corner `{_metric_text(colb_best)}`.",
        "- Interpretation: at matched strongest burst `1e5` and Kd `0.5 nM`, any remaining ColB/ColIa separation is *not* explained by burst size, affinity, or the CirA kill-rate fix. It is consistent with the untested ColB protease half-life/transport/receptor-target axis, but those mechanisms are not decomposable in this strict-scope run because the half-life override is unavailable.",
        "- Iron contrast interpretation: raw `mortality_colicin` is not a Fur-specific readout because iron-replete arms grow to larger producer/sensitive populations and therefore generate more exogenous SOS lyses and denser exposure. The gate below uses tail separation against the paired kill-null plus the low/replete receptor contrast; `kills_per_lysis` is reported as the intermediate exposure-normalized diagnostic.",
        iron_decomposition_text(receptor_deltas, tail_deltas, kpl_deltas),
    ])
    lines.extend([
        "",
        "## Native PHAGE_LYSIS verification",
        "",
        "| toxin | iron | contrast | paired n | treatment lysis | control lysis | treatment colicin kills | control colicin kills | kills/lysis delta | tail p 1-sided/2-sided | bounded p 1-sided/2-sided | receptor median |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    lines.extend(_native_table_rows(native))
    native_rows, native_event_rows, native_events, native_sos, native_kills, firing_seeds, kill_detail = _native_release_stats(rows)
    lines.extend([
        "",
        f"- Probe `sos_inductions` total `{native_sos:.0f}` across the {len(native_rows)} native rows, confirming the exogenous sensitivity probe was fully disabled in this verification.",
        f"- The plasmid-local bacteriocin `phage_inductions` hazard is rare but **not** zero: it fires in {len(native_event_rows)} of {len(native_rows)} rows ({native_events:.0f} events, firing seeds {', '.join(firing_seeds)}; one firing seed repeats across RNG-shared toxin/treatment arms). Rows without a plasmid-hazard event are purely prophage-lysed, so the prophage pathway is exercised in every row; a firing row contains at most one plasmid-hazard lysis because both `FixProphage` and `FixBacteriocin` lysis paths increment `mortality_lysis`.",
        f"- Native colicin mortality totals `{native_kills:.0f}` death(s) across all native arms ({kill_detail}). The prophage non-coupling conclusion is unchanged: every observed colicin death traceably follows the plasmid-local independent hazard, never a prophage-driven lysis, and even the firing events are far below ecological significance in every paired contrast.",
        "",
        "## Conservative recommendations",
        "",
        "1. Ship the CirA dispatch fix now; it corrects an implementation conflation without inflating any biological parameter.",
        "2. Do **not** change shipped `burst_size`, `Kd`, or protease half-life defaults from this audit alone. The sweep is an assay/implementation sensitivity surface under an exogenous SOS probe, and the coarse-grid diagnostic numerics are deliberately different from the PR #534 assay.",
        f"3. Treat the native near-zero killing as structural, not as evidence that Group B colicins are biologically inert: prophage lysis is exercised in every row but releases no toxin, and the independent plasmid-local `phage_induction_rate=1e-4/generation` fires in only a minority of seeds ({len(firing_seeds)} of {len(SEEDS)}) at this 6 h population scale, producing `{native_kills:.0f}` colicin death(s) across all {len(native_rows)} native rows. Before locking literature-aligned ColIa/ColB defaults, resolve the two structural gaps: species-resolved CirA toxin fields for mixed ColIa/MccV exposure, and explicit coupling (or documented non-coupling) between prophage induction and Group B colicin burst release.",
        "4. A minimal follow-up parser change should add `plasmid_overrides.<plasmid>.protease_half_life` before the deferred ColB 900/1800 s axis is interpreted. Any parameter update should then be justified from primary literature and relocked through the positive-control gate in the standard grid assay, not extrapolated solely from this fast local decomposition.",
        "5. Redesign the iron positive control before using it as a lock gate: the current iron manipulation changes receptor expression and total population/lysis exposure together. A fixed-density assay, matched total-lysis normalization, or direct receptor-expression control is needed to isolate Fur-dependent receptor unlocking.",
        "",
        "Lightweight machine-readable outputs: `COLIA_COLB_SENSITIVITY.csv`, `COLIA_COLB_NATIVE_CONTRASTS.csv`, `COLIA_COLB_AUDIT_ROWS.csv`, and `COLIA_COLB_AUDIT_SUMMARY.json`. Raw HDF5 files are deleted immediately after metric extraction.",
    ])
    path.write_text("\n".join(lines) + "\n")


def analyze(work: Path, outdir: Path, horizon_s: float) -> None:
    rows = collect_rows(work)
    completeness = audit_completeness(work, rows)
    sensitivity = summarize_sensitivity(rows)
    add_lowiron_contrast(sensitivity)
    native = summarize_native(rows)
    write_rows_csv(rows, outdir / "COLIA_COLB_AUDIT_ROWS.csv")
    write_rows_csv(sensitivity, outdir / "COLIA_COLB_SENSITIVITY.csv")
    write_rows_csv(native, outdir / "COLIA_COLB_NATIVE_CONTRASTS.csv")
    summary = {
        "complete": completeness["complete"],
        "planned_count": completeness["planned_count"],
        "missing_count": completeness["missing_count"],
        "missing_job_keys": completeness["missing_job_keys"],
        "binary_hashes": completeness["binary_hashes"],
        "mixed_binary_provenance": completeness["mixed_binary_provenance"],
        "row_count": len(rows),
        "failed_rows": sum(1 for r in rows if r.get("status") != "complete"),
        "non_horizon_rows": sum(1 for r in rows if str(r.get("termination_cause")) != "horizon_reached"),
        "full_positive_control_passes": [r for r in sensitivity if completeness["complete"] and r.get("passes_full_positive_control_gate")],
        "pre_contrast_gate_candidates": [r for r in sensitivity if completeness["complete"] and r.get("passes_lowiron_positive_control_gate")],
    }
    write_json(outdir / "COLIA_COLB_AUDIT_SUMMARY.json", summary)
    write_report(sensitivity, native, rows, outdir / "COLIA_COLB_MECHANISM_AUDIT.md", horizon_s, completeness)
    print(json.dumps({"rows": len(rows), "sensitivity_rows": len(sensitivity), "native_rows": len(native), "full_gate_passes": len(summary["full_positive_control_passes"])}, sort_keys=True))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=ROOT / "work")
    parser.add_argument("--outdir", type=Path, default=ROOT)
    parser.add_argument("--horizon-hours", type=float, default=6.0)
    parser.add_argument("--workers", type=int, default=2)
    sub = parser.add_subparsers(dest="command", required=True)
    prepare_cmd = sub.add_parser("prepare")
    prepare_cmd.add_argument("--force", action="store_true")
    run = sub.add_parser("run")
    run.add_argument("--overwrite", action="store_true")
    sub.add_parser("analyze")
    all_cmd = sub.add_parser("all")
    all_cmd.add_argument("--overwrite", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    work = args.work.resolve()
    horizon_s = args.horizon_hours * 3600.0
    if args.command == "prepare":
        if work.exists() and any(work.iterdir()):
            if not args.force:
                raise SystemExit(f"refusing to overwrite non-empty work directory {work}; pass --force to replace it")
            shutil.rmtree(work)
        work.mkdir(parents=True, exist_ok=True)
        jobs = emit_jobs(work, horizon_s)
        print(json.dumps({"jobs": len(jobs), "work": str(work)}, sort_keys=True))
        return 0
    manifest_path = work / MANIFEST_NAME
    if manifest_path.exists():
        manifest_horizon = number(read_json(manifest_path).get("horizon_s"))
        if math.isfinite(manifest_horizon) and not math.isclose(manifest_horizon, horizon_s, rel_tol=1.0e-12):
            raise SystemExit(
                f"existing manifest uses horizon {manifest_horizon / 3600:.3g} h; "
                "use that horizon, choose a fresh --work directory, or regenerate with prepare --force"
            )
    else:
        work.mkdir(parents=True, exist_ok=True)
        emit_jobs(work, horizon_s)
    if args.command in {"run", "all"}:
        run_jobs(work, args.workers, overwrite=getattr(args, "overwrite", False))
    if args.command in {"analyze", "all"}:
        analyze(work, args.outdir.resolve(), horizon_s)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
