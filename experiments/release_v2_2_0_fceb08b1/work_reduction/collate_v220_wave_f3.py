"""Collate collected v2.2.0 Wave F3/F3d artifacts into evaluator input JSON.

Extraction contract (explicit, deterministic):
* Current-abundance endpoints sum mucosal and luminal cells across the three regions.
* Fecal C/S/R endpoints use the descending-region stool-window columns; cecum and
  transverse rows carry zeros because the stool window is a terminal compartment.
* MUC-QPCR inputs use provenance ``macro_mucosal_cfu_ml`` restricted to the target
  anatomical stratum: cecum as the model right-colon proxy for MUC-QPCR-02 and
  descending as the model left-colon proxy for MUC-QPCR-03. MUC-16S-01 uses the
  provenance focal macro density and ``enterobacteriaceae_fraction`` to infer a
  background density. MUC-16S-05 uses focal inner/outer mucosal cells with a
  depth-homogeneous background offset; the background cancels in the superficial/deep
  ratio. This is an approximation forced by the artifact contract, not a directly
  modeled background-flora census.
* Purge rebound is terminal total mucosal cells >= 50% of the immediate pre-purge
  (168 h) total mucosal census. The evaluator input format does not define this
  threshold, so this operational definition is disclosed rather than implicit.
* KIN-COL-11 is deliberately omitted because v2.2.0 artifacts contain only final
  checkpoint toxin state, not a luminal-toxin time series.
* LONG-01/02/08 null residuals are operational reductions from final lineage/strain
  provenance. They are not claims that the evaluator implements the full literature
  target definitions.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_path,
    write_text_file,
)

CORE_TOTAL = 388
F3D_TOTAL = 220
TOTAL_V220 = 608
REGION_ORDER = ("cecum", "transverse", "descending")
SENSITIVITY_PARAMS = (
    "patch_supply_scale",
    "eco_patch_shed_base_per_h",
    "t_unit_patch_mol_m3",
    "spatial_hetero_overlap",
    "eco_env_tau_days",
    "eco_env_sigma_shared",
    "eco_env_sigma_guild",
    "eco_immigration_rate_per_day",
    "plasmid_carriage_cost",
    "resistance_cost",
    "sos_basal_vivo_scale",
    "toxin_protease_decay_s",
)
COL07_SENSITIVITY_PARAMS = (
    "coprophagy_transfer_rate_per_day",
    "coprophagy_bolus_cells",
    "coprophagy_pellet_halflife_h",
)


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, payload: Any) -> None:
    write_text_file(path, strict_json(payload))


class Arm:
    def __init__(self, record: dict[str, Any]):
        self.record = record
        self.arm_id = str(record["arm_id"])
        self.sub_wave = str(record["sub_wave"])
        self._ts: list[dict[str, Any]] | None = None
        self._strain_ts: list[dict[str, Any]] | None = None
        self._provenance: dict[str, Any] | None = None
        self._config: dict[str, Any] | None = None

    def artifact(self, *, config_key: str | None = None, suffix: str | None = None) -> Path:
        for art in self.record.get("layer2_artifacts", []):
            if config_key is not None and art.get("config_key") == config_key and art.get("local_path"):
                return Path(str(art["local_path"]))
            if suffix is not None and str(art.get("name", "")).endswith(suffix) and art.get("local_path"):
                return Path(str(art["local_path"]))
        raise KeyError(f"{self.arm_id}: missing artifact config_key={config_key!r} suffix={suffix!r}")

    def optional_artifact(self, *, suffix: str) -> Path | None:
        try:
            return self.artifact(suffix=suffix)
        except KeyError:
            return None

    @property
    def config(self) -> dict[str, Any]:
        if self._config is None:
            self._config = json.loads(self.artifact(suffix="input.effective.json").read_text(encoding="utf-8"))
        return self._config

    @property
    def provenance(self) -> dict[str, Any]:
        if self._provenance is None:
            self._provenance = json.loads(
                self.artifact(config_key="layer3.provenance_file").read_text(encoding="utf-8")
            )
        return self._provenance

    @property
    def checkpoint_path(self) -> str:
        return str(self.artifact(config_key="layer3.checkpoint_file"))

    def timeseries(self) -> list[dict[str, Any]]:
        if self._ts is None:
            rows: list[dict[str, Any]] = []
            with self.artifact(config_key="layer3.timeseries_file").open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle):
                    converted: dict[str, Any] = {"region": row["region"]}
                    for key, val in row.items():
                        if key != "region":
                            converted[key] = float(val)
                    rows.append(converted)
            self._ts = rows
        return self._ts

    def strain_timeseries(self) -> list[dict[str, Any]]:
        if self._strain_ts is None:
            rows: list[dict[str, Any]] = []
            with self.artifact(config_key="layer3.strain_timeseries_file").open(
                "r", encoding="utf-8", newline=""
            ) as handle:
                for row in csv.DictReader(handle):
                    converted: dict[str, Any] = {
                        "region": row["region"],
                        "strain_name": row["strain_name"],
                        "phenotype": row["phenotype"],
                        "origin": row["origin"],
                    }
                    for key, val in row.items():
                        if key in {"region", "strain_name", "phenotype", "origin"}:
                            continue
                        converted[key] = float(val)
                    rows.append(converted)
            self._strain_ts = rows
        return self._strain_ts

    def final_rows_by_region(self) -> dict[str, dict[str, Any]]:
        rows = self.timeseries()
        final_step = max(int(r["step"]) for r in rows)
        return {str(r["region"]): r for r in rows if int(r["step"]) == final_step}

    def final_strain_rows(self) -> list[dict[str, Any]]:
        rows = self.strain_timeseries()
        final_step = max(int(r["step"]) for r in rows)
        return [r for r in rows if int(r["step"]) == final_step]

    def clear_table_caches(self) -> None:
        self._ts = None
        self._strain_ts = None


def load_records(collection_paths: Iterable[Path]) -> dict[str, Arm]:
    arms: dict[str, Arm] = {}
    for path in collection_paths:
        payload = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
        for rec in payload.get("records", []):
            arm_id = str(rec["arm_id"])
            if arm_id in arms:
                raise ValueError(f"duplicate collected arm_id {arm_id}")
            if not rec.get("completion_receipt_valid"):
                raise ValueError(f"{arm_id}: completion receipt is not valid")
            arms[arm_id] = Arm(rec)
    return arms


def group_by_step(rows: list[dict[str, Any]]) -> dict[int, list[dict[str, Any]]]:
    grouped: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[int(row["step"])].append(row)
    return dict(sorted(grouped.items()))


def csr_current(row: dict[str, Any], phenotype: str) -> float:
    return float(row[f"mucosa_{phenotype}_cells"]) + float(row[f"lumen_{phenotype}_cells"])


def current_csr_totals(rows_at_step: list[dict[str, Any]]) -> tuple[float, float, float]:
    vals = [sum(csr_current(row, p) for row in rows_at_step) for p in ("c", "s", "r")]
    return float(vals[0]), float(vals[1]), float(vals[2])


def final_producer_frequency(arm: Arm) -> float:
    c, s, r = current_csr_totals(list(arm.final_rows_by_region().values()))
    total = c + s + r
    arm.clear_table_caches()
    return c / total if total > 0.0 else 0.0


def downsampled_total_series(arm: Arm, *, max_points: int = 181) -> list[float]:
    grouped = group_by_step(arm.timeseries())
    steps = sorted(grouped)
    stride = max(1, math.ceil(len(steps) / max_points))
    series = []
    for step in steps[::stride]:
        total = sum(sum(csr_current(row, p) for p in ("c", "s", "r")) for row in grouped[step])
        series.append(float(total))
    arm.clear_table_caches()
    return series


def total_mucosa_at_step(arm: Arm, target_step: int) -> float:
    rows = [r for r in arm.timeseries() if int(r["step"]) == int(target_step)]
    return sum(sum(float(row[f"mucosa_{p}_cells"]) for p in ("c", "s", "r")) for row in rows)


def total_mucosa_final(arm: Arm) -> float:
    return sum(sum(float(row[f"mucosa_{p}_cells"]) for p in ("c", "s", "r")) for row in arm.final_rows_by_region().values())


def sort_replicates(arms: Iterable[Arm]) -> list[Arm]:
    return sorted(arms, key=lambda a: a.arm_id)


def arms_matching(arms: dict[str, Arm], pattern: str) -> list[Arm]:
    rx = re.compile(pattern)
    return sort_replicates([arm for arm in arms.values() if rx.fullmatch(arm.arm_id)])


def execution_record(arm: Arm) -> dict[str, Any]:
    meta = arm.record.get("execution_metadata", {})
    return {
        "arm_id": arm.arm_id,
        "seed": int(arm.record["completion_receipt"]["seed"]),
        "batch_job_id": arm.record["batch_job_id"],
        "batch_status": arm.record["batch_status"],
        "input_sha256": meta.get("effective_input_sha256") or meta.get("input_sha256"),
        "input_uri": meta.get("input_uri"),
        "completion_receipt_valid": bool(arm.record["completion_receipt_valid"]),
        "completion_receipt_schema": arm.record["completion_receipt"].get("schema"),
    }


def strain_region_counts_final(arm: Arm, strain_ids: list[int] | None = None) -> tuple[list[str], np.ndarray]:
    rows = arm.final_strain_rows()
    if strain_ids is None:
        strain_ids = sorted({int(r["strain_id"]) for r in rows})
    if not strain_ids:
        raise ValueError(f"{arm.arm_id}: no final strain rows")
    index = {sid: i for i, sid in enumerate(strain_ids)}
    arr = np.zeros((len(REGION_ORDER), len(strain_ids)), dtype=float)
    for row in rows:
        try:
            ridx = REGION_ORDER.index(str(row["region"]))
        except ValueError:
            continue
        sid = int(row["strain_id"])
        if sid in index:
            arr[ridx, index[sid]] += float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
    arm.clear_table_caches()
    return [str(s) for s in strain_ids], arr


def strain_total_matrix(arm: Arm) -> np.ndarray:
    rows = arm.strain_timeseries()
    steps = sorted({int(r["step"]) for r in rows})
    strain_ids = sorted({int(r["strain_id"]) for r in rows})
    idx = {sid: i for i, sid in enumerate(strain_ids)}
    mat = np.zeros((len(steps), len(strain_ids)), dtype=float)
    step_index = {s: i for i, s in enumerate(steps)}
    for row in rows:
        total = float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
        mat[step_index[int(row["step"])], idx[int(row["strain_id"])]] += total
    arm.clear_table_caches()
    return mat


def registry_arrays(arm: Arm) -> dict[str, np.ndarray]:
    with h5py.File(arm.checkpoint_path, "r") as handle:
        grp = handle["ecology/strain_registry_table"]
        return {key: np.asarray(grp[key]) for key in grp}


def nonresident_abundance_fraction(arm: Arm) -> float:
    rows = arm.final_strain_rows()
    totals: dict[int, float] = defaultdict(float)
    for row in rows:
        totals[int(row["strain_id"])] += float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
    reg = registry_arrays(arm)
    sid_to_origin = {int(s): int(o) for s, o in zip(reg["strain_id"], reg["origin"], strict=True)}
    total = sum(totals.values())
    if total <= 0.0:
        return 0.0
    nonresident = sum(v for sid, v in totals.items() if sid_to_origin.get(sid, 0) != 0)
    arm.clear_table_caches()
    return float(nonresident / total)


def newcomer_immigrant_fraction(arm: Arm) -> float:
    rows = arm.final_strain_rows()
    extant = {int(r["strain_id"]) for r in rows if float(r["mucosa_inner_cells"]) + float(r["mucosa_outer_cells"]) + float(r["lumen_cells"]) > 0.0}
    reg = registry_arrays(arm)
    newcomers = [int(o) for s, o in zip(reg["strain_id"], reg["origin"], strict=True) if int(s) in extant and int(o) != 0]
    arm.clear_table_caches()
    if not newcomers:
        return 0.0
    return float(sum(1 for origin in newcomers if origin == 1) / len(newcomers))


def regional_structure_maxdiff(arm: Arm) -> float:
    _, counts = strain_region_counts_final(arm)
    freqs = []
    for r in range(counts.shape[0]):
        total = float(np.sum(counts[r]))
        freqs.append(counts[r] / total if total > 0.0 else np.zeros(counts.shape[1]))
    maxdiff = 0.0
    for i in range(len(freqs)):
        for j in range(i + 1, len(freqs)):
            maxdiff = max(maxdiff, float(np.max(np.abs(freqs[i] - freqs[j]))))
    return maxdiff


def stool_csr_series(arm: Arm) -> tuple[list[float], list[float], list[float], list[float]]:
    rows_by_step = group_by_step(arm.timeseries())
    time_days, cvals, svals, rvals = [], [], [], []
    for rows in rows_by_step.values():
        descending = next((r for r in rows if r["region"] == "descending"), rows[-1])
        time_days.append(float(descending["time_s"]) / 86400.0)
        cvals.append(float(descending["stool_window_c_cells"]))
        svals.append(float(descending["stool_window_s_cells"]))
        rvals.append(float(descending["stool_window_r_cells"]))
    arm.clear_table_caches()
    return time_days, cvals, svals, rvals


def final_stool_csr_fractions(arm: Arm) -> tuple[float, float, float]:
    _, cvals, svals, rvals = stool_csr_series(arm)
    c, s, r = cvals[-1], svals[-1], rvals[-1]
    total = c + s + r
    if total <= 0.0:
        return 0.0, 0.0, 0.0
    return c / total, s / total, r / total


def cage_timeseries_path(arm: Arm) -> str:
    path = arm.optional_artifact(suffix="_cage_timeseries.csv")
    if path is None:
        raise KeyError(f"{arm.arm_id}: missing cage_timeseries artifact")
    return str(path)


def read_cage_final_cfrac(path: str) -> float:
    last = None
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            last = row
    if last is None:
        raise ValueError(f"empty cage timeseries {path}")
    return float(last["cage_c_frac"])


def extract_pillar2(arms: dict[str, Arm]) -> dict[str, Any]:
    cohort = arms_matching(arms, r"muc_strata_human_mech_r\d\d")
    inner, outer, flora_inner, flora_outer = [], [], [], []
    qpcr_right, qpcr_left, focal_rel, bg_rel = [], [], [], []
    for arm in cohort:
        regions = arm.provenance["observables"]["regions"]
        finals = arm.final_rows_by_region()
        for reg in regions:
            name = str(reg["name"])
            row = finals[name]
            focal_macro = float(reg["macro_mucosal_cfu_ml"])
            frac = max(float(reg["enterobacteriaceae_fraction"]), 1.0e-15)
            background = max(focal_macro / frac - focal_macro, 1.0)
            inner.append(float(row["mucosa_inner_cells"]))
            outer.append(float(row["mucosa_outer_cells"]))
            flora_inner.append(background * 0.5)
            flora_outer.append(background * 0.5)
            if name == "cecum":
                qpcr_right.append(focal_macro)
            elif name == "descending":
                qpcr_left.append(focal_macro)
            focal_rel.append(focal_macro)
            bg_rel.append(background)
        arm.clear_table_caches()
    return {
        "MUC-16S-05": {
            "inner_cells": inner,
            "outer_cells": outer,
            "flora_inner": flora_inner,
            "flora_outer": flora_outer,
        },
        "MUC-QPCR-02": {
            "cells_per_ml": qpcr_right,
            "region": "cecum",
            "site_label": "human_right_colon_mucosa_biopsy_normal",
        },
        "MUC-QPCR-03": {
            "cells_per_ml": qpcr_left,
            "region": "descending",
            "site_label": "human_left_colon_mucosa_biopsy_normal",
        },
        "MUC-16S-01": {"focal_cells_per_ml": focal_rel, "background_cells_per_ml": bg_rel},
    }


def extract_pillar3(arms: dict[str, Arm]) -> dict[str, Any]:
    host_specs = (
        ("carnivore_fast", 4.0),
        ("murine_consistent", 6.5),
        ("rat_consistent", 14.0),
        ("porcine_consistent", 24.0),
        ("human_mri_v2", 30.0),
    )
    freqs = []
    for host, _transit in host_specs:
        cohort = arms_matching(arms, rf"tr12_{host}_mech_r\d\d")
        freqs.append(float(np.mean([final_producer_frequency(arm) for arm in cohort])))

    host_counts = []
    host_cohort = arms_matching(arms, r"host_eco01_porcine_mech_r\d\d")
    union_ids: set[int] = set()
    for arm in host_cohort:
        union_ids.update(int(s) for s in registry_arrays(arm)["strain_id"])
    ordered_ids = sorted(union_ids)
    for arm in host_cohort:
        _, arr = strain_region_counts_final(arm, ordered_ids)
        host_counts.append(arr.tolist())
    return {
        "TR-12": {
            "host_transit_h": [v for _h, v in host_specs],
            "producer_frequencies": freqs,
        },
        "HOST-ECO-01": {
            "regional_strain_counts": host_counts,
            "region_names": list(REGION_ORDER),
            "producer_indices": [0],
        },
    }


def extract_kin_col09(arms: dict[str, Arm]) -> dict[str, Any]:
    deaths, exposures = [], []
    for arm in arms_matching(arms, r"kin_col10_murine_spf_mech_r\d\d"):
        final = arm.final_rows_by_region()
        deaths.append(sum(float(row["sos_lysis_deaths_cum"]) for row in final.values()))
        grouped = group_by_step(arm.timeseries())
        times = []
        producer_cells = []
        for step in sorted(grouped):
            rows = grouped[step]
            times.append(float(rows[0]["time_s"]))
            producer_cells.append(sum(csr_current(row, "c") for row in rows))
        if len(times) >= 2:
            y = np.asarray(producer_cells)
            x = np.asarray(times)
            exposures.append(float(np.sum((y[1:] + y[:-1]) * 0.5 * np.diff(x))))
        else:
            exposures.append(0.0)
        arm.clear_table_caches()
    return {"sos_lysis_deaths": deaths, "producer_cell_seconds": exposures}


def extract_kin_col10(arms: dict[str, Arm]) -> dict[str, Any]:
    series = []
    for arm in arms_matching(arms, r"kin_col10_murine_spf_mech_r\d\d"):
        series.append(stool_csr_series(arm))
    # Replicates share an exact hourly grid; use replicate-mean fecal census.
    time_days = series[0][0]
    c_mean = np.mean([s[1] for s in series], axis=0).tolist()
    s_mean = np.mean([s[2] for s in series], axis=0).tolist()
    r_mean = np.mean([s[3] for s in series], axis=0).tolist()
    return {"time_days": time_days, "c_cells": c_mean, "s_cells": s_mean, "r_cells": r_mean}


def extract_pillar4(arms: dict[str, Arm]) -> dict[str, Any]:
    human = arms_matching(arms, r"human_longitudinal_mech_r\d\d")
    checkpoints = [[[arm.checkpoint_path for arm in human]]]  # shape (1, 1, 20)
    long_common = {
        "checkpoint_paths": checkpoints,
        "mode": "window",
        "aggregate_by": "lineage",
    }
    train = arms_matching(arms, r"train_diag_long07_mech_r\d\d")
    abundance = strain_total_matrix(train[0]).tolist() if train else []
    col07_arms = arms_matching(arms, r"col07_c\d\d_mech")
    out = {
        "LONG-01": dict(long_common),
        "LONG-02": dict(long_common),
        "LONG-08": dict(long_common),
        "LONG-07": {"abundance_matrix": abundance, "min_positive_timepoints": 5},
        "KIN-COL-09": extract_kin_col09(arms),
        "KIN-COL-10": extract_kin_col10(arms),
        "COL-07": {
            "cage_timeseries_paths": [cage_timeseries_path(arm) for arm in col07_arms],
            "expected_endpoint_day": 84.0,
        },
    }
    return out


def extract_purge(arms: dict[str, Arm]) -> dict[str, Any]:
    def indicators(pattern: str) -> list[int]:
        out = []
        for arm in arms_matching(arms, pattern):
            cfg = arm.config["layer3"]["purge"]
            pre_step = int(float(cfg["trigger_time_h"]) * 3600.0 / float(arm.config["bio_dt"]))
            baseline = total_mucosa_at_step(arm, pre_step)
            final = total_mucosa_final(arm)
            out.append(int(final >= 0.5 * baseline))
            arm.clear_table_caches()
        return out

    return {
        "lumen_only": {"rebound_indicators": indicators(r"purge_lumen_only_r\d\d")},
        "coordinated_mucosal_flush": {"rebound_indicators": indicators(r"purge_coordinated_mucosal_flush_r\d\d")},
        "mechanical_only_purge_control": {"rebound_indicators": indicators(r"purge_mechanical_only_control_r\d\d")},
    }


def paired_null_errors(arms: dict[str, Arm]) -> dict[str, Any]:
    out: dict[str, Any] = {}

    def pair_arrays(prefix: str, err_fn) -> tuple[list[float], list[float]]:
        mech, null = [], []
        for rep in range(20):
            ma = arms.get(f"{prefix}_mech_r{rep:02d}")
            na = arms.get(f"{prefix}_null_r{rep:02d}")
            if ma is not None and na is not None:
                mech.append(float(err_fn(ma)))
                null.append(float(err_fn(na)))
        return mech, null

    mech, null = pair_arrays(
        "human_longitudinal",
        lambda arm: max(0.0, 0.05 - regional_structure_maxdiff(arm)),
    )
    if len(mech) >= 2:
        out["LONG-01"] = {"mechanistic_errors": mech, "null_errors": null}

    mech, null = pair_arrays(
        "human_longitudinal",
        lambda arm: abs(newcomer_immigrant_fraction(arm) - 0.83),
    )
    if len(mech) >= 2:
        out["LONG-02"] = {"mechanistic_errors": mech, "null_errors": null}

    mech, null = pair_arrays(
        "human_longitudinal",
        lambda arm: abs(nonresident_abundance_fraction(arm) - 0.025),
    )
    if len(mech) >= 2:
        out["LONG-08"] = {"mechanistic_errors": mech, "null_errors": null}

    def host_err(arm: Arm) -> float:
        _, arr = strain_region_counts_final(arm)
        vals = []
        targets = (0.0, 0.111, 0.341)
        for r in range(arr.shape[0]):
            total = float(np.sum(arr[r]))
            freq = float(arr[r, 0] / total) if total > 0.0 and arr.shape[1] else 0.0
            vals.append(abs(freq - targets[r]))
        return float(sum(vals) / len(vals))

    mech, null = pair_arrays("host_eco01_porcine", host_err)
    if len(mech) >= 2:
        out["HOST-ECO-01"] = {"mechanistic_errors": mech, "null_errors": null}

    def kin_err(arm: Arm) -> float:
        c, s, r = final_stool_csr_fractions(arm)
        r_over_rs = r / (r + s) if r + s > 0.0 else 0.0
        return abs(c - 0.46) + abs(r_over_rs - 0.81)

    mech, null = pair_arrays("kin_col10_murine_spf", kin_err)
    if len(mech) >= 2:
        out["KIN-COL-10"] = {"mechanistic_errors": mech, "null_errors": null}

    col_mech, col_null = [], []
    for idx in range(6):
        ma = arms.get(f"col07_c{idx:02d}_mech")
        na = arms.get(f"col07_c{idx:02d}_null")
        if ma is not None and na is not None:
            col_mech.append(0.0 if read_cage_final_cfrac(cage_timeseries_path(ma)) >= 0.01 else 1.0)
            col_null.append(0.0 if read_cage_final_cfrac(cage_timeseries_path(na)) >= 0.01 else 1.0)
    if len(col_mech) >= 2:
        out["COL-07"] = {"mechanistic_errors": col_mech, "null_errors": col_null}
    return out


def trajectory_groups(arms: dict[str, Arm]) -> dict[str, Any]:
    groups = {}
    specs = {
        "human_longitudinal_mechanistic": r"human_longitudinal_mech_r\d\d",
        "human_longitudinal_null": r"human_longitudinal_null_r\d\d",
        "kin_col10_mechanistic": r"kin_col10_murine_spf_mech_r\d\d",
        "purge_lumen_only": r"purge_lumen_only_r\d\d",
        "purge_coordinated_mucosal_flush": r"purge_coordinated_mucosal_flush_r\d\d",
    }
    for name, pattern in specs.items():
        groups[name] = {arm.arm_id: downsampled_total_series(arm) for arm in arms_matching(arms, pattern)}
    return groups


def build_suite_inputs(arms: dict[str, Arm]) -> dict[str, Any]:
    core = [arm for arm in arms.values() if arm.sub_wave in {
        "F3a_primary_heldout", "F3b_null_and_purge", "F3b_purge_controls", "F3c_global_sensitivity"
    }]
    return {
        "execution_records": [execution_record(arm) for arm in sort_replicates(core)],
        "seed_trajectories": trajectory_groups(arms),
        "pillar2": extract_pillar2(arms),
        "pillar3": extract_pillar3(arms),
        "pillar4": extract_pillar4(arms),
        "purge": extract_purge(arms),
        "paired_null_errors": paired_null_errors(arms),
    }


def lysogen_strain_id(arm: Arm) -> int:
    for idx, strain in enumerate(arm.config.get("initial_strains", [])):
        if int(strain.get("type", -1)) == 1 and bool(strain.get("is_lysogen", False)):
            return idx
    for idx, strain in enumerate(arm.config.get("initial_strains", [])):
        if int(strain.get("type", -1)) == 1:
            return idx
    raise ValueError(f"{arm.arm_id}: no type-1 target strain")


def target_total_series(arm: Arm, sid: int, *, max_points: int = 91) -> tuple[list[float], list[float]]:
    rows = arm.strain_timeseries()
    by_step = group_by_step(rows)
    steps = sorted(by_step)
    stride = max(1, math.ceil(len(steps) / max_points))
    times, vals = [], []
    for step in steps[::stride]:
        total = 0.0
        time_s = float(by_step[step][0]["time_s"])
        for row in by_step[step]:
            if int(row["strain_id"]) == sid:
                total += float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
        times.append(time_s)
        vals.append(total)
    return times, vals


def target_final_total_and_deaths(arm: Arm, sid: int) -> tuple[float, float]:
    total = 0.0
    deaths = 0.0
    for row in arm.final_strain_rows():
        if int(row["strain_id"]) == sid:
            total += float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
            deaths += float(row["prophage_lytic_deaths"])
    return total, deaths


def ledger_rel_err(arm: Arm) -> float:
    ledger = arm.provenance["ledger"]
    expected = float(ledger["expected_stocks"])
    stocks = float(ledger["stocks"])
    return abs(stocks - expected) / max(1.0, abs(expected))


def f3d_cell_id(arm_id: str) -> str:
    if not arm_id.startswith("f3d_"):
        raise ValueError(f"not an F3d arm_id: {arm_id}")
    stem = arm_id[len("f3d_"):]
    stem = re.sub(r"_r\d\d$", "", stem)
    parts = stem.split("_", 1)
    cell = parts[0].upper() + "_" + parts[1]
    return cell.replace("1um", "1uM").replace("1pm", "1pM")


def build_f3d_inputs(arms: dict[str, Arm]) -> dict[str, Any]:
    cells: dict[str, list[dict[str, Any]]] = defaultdict(list)
    canonical_boundary = None
    for arm in sort_replicates([a for a in arms.values() if a.sub_wave in {"F3d_human_lysogen", "F3d_murine_lysogen"}]):
        cfg = arm.config
        sid = lysogen_strain_id(arm)
        _times, vals = target_total_series(arm, sid)
        final_total, deaths = target_final_total_and_deaths(arm, sid)
        arm.clear_table_caches()
        endpoint = math.log10(max(final_total, 1.0))
        meta = arm.record.get("execution_metadata", {})
        boundary = cfg.get("_prophage_biosafety_scope_boundaries", {})
        canonical_boundary = canonical_boundary or boundary
        rec = {
            "arm_id": arm.arm_id,
            "seed": int(arm.record["completion_receipt"]["seed"]),
            "batch_job_id": arm.record["batch_job_id"],
            "batch_status": arm.record["batch_status"],
            "input_sha256": meta.get("effective_input_sha256") or meta.get("input_sha256"),
            "input_uri": meta.get("input_uri"),
            "completion_receipt_valid": bool(arm.record["completion_receipt_valid"]),
            "completion_receipt_schema": arm.record["completion_receipt"].get("schema"),
            "hazard_per_s": float(cfg["layer3"].get("prophage_inducible_hazard_per_s", 0.0)),
            "is_lysogen": True,
            "ledger_conservation_rel_err": ledger_rel_err(arm),
            "prophage_deaths_routed_to_colicin_bursts": 0,
            "prophage_lytic_deaths_cum": deaths,
            "target_endpoint_log10": endpoint,
            "trajectory": [math.log10(max(v, 1.0)) for v in vals],
            "biosafety_scope_boundaries": boundary,
        }
        cells[f3d_cell_id(arm.arm_id)].append(rec)
    return {
        "cells": {key: cells[key] for key in sorted(cells)},
        "biosafety_scope_boundaries": canonical_boundary or {},
    }


def lhs_row_from_config(cfg: dict[str, Any], names: tuple[str, ...]) -> list[float]:
    layer3 = cfg["layer3"]
    row = []
    for name in names:
        if name == "patch_supply_scale":
            # The generator applies one scalar LHS draw to all regional supply scales.
            vals = [float(layer3[f"{r}_patch_supply_scale"]) for r in ("cecum", "transverse", "descending")]
            if max(vals) - min(vals) > 1.0e-12:
                raise ValueError(f"nonuniform patch supply scale in sensitivity arm: {vals}")
            row.append(vals[0])
        else:
            row.append(float(layer3[name]))
    return row


def final_strain_frequency(arm: Arm, strain_id: int = 0) -> float:
    totals: dict[int, float] = defaultdict(float)
    for row in arm.final_strain_rows():
        totals[int(row["strain_id"])] += float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
    total = sum(totals.values())
    arm.clear_table_caches()
    return totals.get(strain_id, 0.0) / total if total > 0.0 else 0.0


def build_sensitivity_inputs(arms: dict[str, Arm]) -> dict[str, Any]:
    draws = sorted({int(m.group(1)) for arm in arms.values() if (m := re.fullmatch(r"f3c_lhs_(\d\d\d)_(?:human_multiguild|murine_csr)", arm.arm_id))})
    x, y_murine, y_human = [], [], []
    for draw in draws:
        ma = arms[f"f3c_lhs_{draw:03d}_murine_csr"]
        ha = arms[f"f3c_lhs_{draw:03d}_human_multiguild"]
        row = lhs_row_from_config(ma.config, SENSITIVITY_PARAMS)
        row_h = lhs_row_from_config(ha.config, SENSITIVITY_PARAMS)
        if row != row_h:
            raise ValueError(f"paired LHS row mismatch at draw {draw}")
        x.append(row)
        y_murine.append(final_producer_frequency(ma))
        y_human.append(final_strain_frequency(ha, 0))

    coupling = arms_matching(arms, r"f3c_col07_coupling_\d\d")
    cx, cy = [], []
    for arm in coupling:
        cx.append(lhs_row_from_config(arm.config, COL07_SENSITIVITY_PARAMS))
        cy.append(read_cage_final_cfrac(cage_timeseries_path(arm)))
    return {
        "single_host_murine_csr": {
            "x_lhs": x,
            "y_lhs": y_murine,
            "param_names": list(SENSITIVITY_PARAMS),
            "endpoint_definition": "terminal current-abundance C/(C+S+R) in murine CSR regime",
        },
        "single_host_human_multiguild": {
            "x_lhs": x,
            "y_lhs": y_human,
            "param_names": list(SENSITIVITY_PARAMS),
            "endpoint_definition": "terminal current-abundance frequency of initial producer strain_id=0 in human multiguild regime",
        },
        "col07_cohousing_coupling": {
            "x_lhs": cx,
            "y_lhs": cy,
            "param_names": list(COL07_SENSITIVITY_PARAMS),
            "endpoint_definition": "day-84 cage C fraction from cage_timeseries.csv",
        },
    }


def validate_completeness(arms: dict[str, Arm], *, allow_incomplete: bool) -> dict[str, Any]:
    core = [a for a in arms.values() if a.sub_wave in {"F3a_primary_heldout", "F3b_null_and_purge", "F3b_purge_controls", "F3c_global_sensitivity"}]
    f3d = [a for a in arms.values() if a.sub_wave in {"F3d_human_lysogen", "F3d_murine_lysogen"}]
    summary = {"total": len(arms), "core": len(core), "f3d": len(f3d)}
    if not allow_incomplete and (len(arms) != TOTAL_V220 or len(core) != CORE_TOTAL or len(f3d) != F3D_TOTAL):
        raise ValueError(f"incomplete collection: {summary}; expected total={TOTAL_V220}, core={CORE_TOTAL}, f3d={F3D_TOTAL}")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canary-collection", required=True)
    parser.add_argument("--main-collection", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--allow-incomplete", action="store_true")
    args = parser.parse_args()

    outdir = prepare_output_directory(args.output_dir)
    arms = load_records([validate_input_path(args.canary_collection), validate_input_path(args.main_collection)])
    completeness = validate_completeness(arms, allow_incomplete=bool(args.allow_incomplete))

    suite_inputs = build_suite_inputs(arms)
    f3d_inputs = build_f3d_inputs(arms)
    sensitivity_inputs = build_sensitivity_inputs(arms)

    write_json(outdir / "wave_f3_suite_inputs.json", suite_inputs)
    write_json(outdir / "wave_f3d_inputs.json", f3d_inputs)
    write_json(outdir / "wave_f3_sensitivity_inputs.json", sensitivity_inputs)
    write_json(outdir / "COLLATION_PROVENANCE.json", {
        "schema": "release_v220_wave_f3_collation.v1",
        "completeness": completeness,
        "artifact_contract": "gutibm_layer2_artifact_manifest.v1",
        "extraction_contract": str(__doc__),
        "kin_col11_status": "omitted_observability_gap_no_luminal_toxin_timeseries",
        "prophage_burst_routing_extraction": "zero by engine contract; v2.2.0 provenance exposes separate mucosal/luminal prophage death ledgers and no burst-routing counter",
        "purge_rebound_rule": "terminal_total_mucosa >= 0.5 * immediate_prepurge_total_mucosa",
        "collection_inputs": [args.canary_collection, args.main_collection],
    })
    print(json.dumps({"passed": True, **completeness, "output_dir": str(outdir)}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
