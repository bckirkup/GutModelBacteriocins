#!/usr/bin/env python3
"""ADV-015 quantitative held-out falsification scoring for locked physics.

The harness has two phases:

* ``--execute-all`` runs the local CPU-only evidence ensembles one job at a
  time and writes compact committed seed ledgers under ``evidence/``.  Raw
  restart HDF5 files are extracted in the ignored ``work/`` tree and deleted
  immediately after extraction; they are never deliverables.
* Without execution flags, the script scores the committed seed ledgers and
  rewrites ``HELD_OUT_LOCKED_SCORES.{csv,json}`` plus the markdown readout.

No physics parameter is fit to any empirical target.  Numerical discrepancies
are reported against fixed scoring rules documented in the readout.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import subprocess
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.stats import friedmanchisquare

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "experiments") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments"))
if str(REPO / "python") not in sys.path:
    sys.path.insert(0, str(REPO / "python"))

from campaign_numerics import pin_and_validate_campaign_numerics
from gut_ibm_tools.forward_ops.microscopy import (
    CryptLatticeConfig,
    build_crypt_lattice_fov,
    export_radial_z_slices,
)
from gut_ibm_tools.forward_ops.units import (
    AssayQuantity,
    AssayUnit,
    ConversionProvenance,
    SampleMatrix,
    TargetScope,
    convert_16s_operon_copies,
    convert_biopsy_mass,
    convert_mucus_strata,
    convert_whole_microbiome_relative_abundance,
)

ADV015_DIR = REPO / "experiments" / "adv015_held_out_scoring"
EVIDENCE_DIR = ADV015_DIR / "evidence"
WORK_DIR = ADV015_DIR / "work"
BINARY = REPO / "build-serial" / "gut_ibm"
GIT_SHA_HEADER = REPO / "build-serial" / "generated" / "gutibm_git_sha.h"
BASE_L3_CFG = (
    REPO
    / "experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json"
)
COL04_INPUT = (
    REPO
    / "experiments/spec14_sec8/workstream2a_v2_snapshot/per_arm_summary.csv"
)

SCORES_CSV = ADV015_DIR / "HELD_OUT_LOCKED_SCORES.csv"
SCORES_JSON = ADV015_DIR / "HELD_OUT_LOCKED_SCORES.json"
READOUT_MD = ADV015_DIR / "HELD_OUT_LOCKED_READOUT.md"
LAYER3_SEED_CSV = EVIDENCE_DIR / "layer3_seed_metrics.csv"
LAYER3_MANIFEST = EVIDENCE_DIR / "layer3_run_manifest.json"
SPAT_SEED_CSV = EVIDENCE_DIR / "spat08_seed_metrics.csv"
SPAT_MANIFEST = EVIDENCE_DIR / "spat08_run_manifest.json"

TARGET_IDS = [
    "COL-04",
    "MUC-QPCR-01",
    "MUC-QPCR-02",
    "MUC-QPCR-03",
    "MUC-16S-01",
    "MUC-16S-03",
    "MUC-16S-05",
    "SPAT-08",
]

LAYER3_SEEDS = [20261221 + i for i in range(20)]
SPAT_SEEDS = [20261221 + i for i in range(5)]
CHAIN_ENDPOINT_S = 259200.0
CHAIN_TOTAL_S = 259260.0
TERMINAL_WINDOW_START_S = 237600.0  # terminal 6 h of the 72 h run
SPAT_HORIZON_S = 172800.0  # 48 h, matching the locked B4 Layer-2 horizon
DT_S = 60.0
DEAD_STATE = 3

REGION_ORDER = ("cecum", "transverse", "descending")
REGION_LABELS = {
    "cecum": "right/ascending",
    "transverse": "transverse",
    "descending": "left/descending-sigmoid",
}

KEY_YIELD_CARBON = "metabolism.yield_carbon"
KEY_ACID_INHIBITION_ENABLED = "metabolism.acid_inhibition_enabled"
KEY_ACID_INHIBITION_KI = "metabolism.acid_inhibition_Ki"

# Explicit locked pins required by the ADV-015 request.  The oxygen keys are
# inert in a non-live Layer-3 chain but are still pinned so every input carries
# the complete locked-physics contract; they are active in the direct spatial
# live-patch proxy.
LOCKED_PHYSICS_PINS: dict[str, Any] = {
    KEY_YIELD_CARBON: 3.18,
    KEY_ACID_INHIBITION_ENABLED: False,
    KEY_ACID_INHIBITION_KI: 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
    "layer2.live_physics_mode": "inherit",
    "layer2.live_oxygen_preset": "tissue_robin_healthy",
}

# Engine defaults made explicit in Layer-3 inputs because the non-live chain
# resolves them into luminal physiology while the engine provenance does not
# expose them all.  They are exact parser defaults, not retuned scoring parameters.
LAYER3_EXPLICIT_ENGINE_DEFAULTS: dict[str, Any] = {
    "metabolism.acid_inhibition_max": 0.8,
    "metabolism.acetate_pKa": 4.76,
    "oxygen.anaerobic_mu_factor": 0.55,
    "oxygen.anaerobic_carbon_cost_factor": 4.1,
    "oxygen.ferm_acid_yield": 1.0,
}

# Engine-resolved constants that are not configurable through the non-live
# Layer-3 input surface at the locked execution SHA.  They determine the
# luminal Monod half-saturation and the scale of the carbon budget, so they are
# evidence provenance rather than adjustable scoring parameters.
LAYER3_HARDCODED_AGENT_CONSTANTS: dict[str, Any] = {
    "agent_km_carbon_mol_m3": 5.0e-3,
    "initial_agent_radius_m": 0.5e-6,
    "cell_density_kg_m3": 1100.0,
    "initial_agent_wet_mass_kg": 5.759586531581286e-16,
    "biomass_note": "luminal growth uses each lineage exemplar's current biomass; radius and biomass vary through growth/division",
}

PATCH_TABLE_LADDER_PROVENANCE: dict[str, Any] = {
    "source": "docs/CARBON_LADDER_CAMPAIGN.md (#314, commit a115447), compiled into src/layer2/patch_table.h",
    "ladder_domain_um": [200.0, 200.0, 100.0],
    "ladder_volume_ml": 4.0e-6,
    "supply_mult_rows": [0.25, 0.5, 1.0, 2.0, 4.0],
    "peak_agent_rows": [100, 100, 122, 1063, 9046],
    "mu_frac_rows": [0.029, 0.083, 0.082, 0.197, 0.189],
    "capacity_scaling": "linear in patch volume relative to ladder_volume_ml; log-linear in supply_mult with end clamping",
}

# Tabulated patch-table geometry/guard defaults inherited from Layer2Config at
# the locked execution SHA.  They are made explicit only to remove hidden parser
# defaults from the evidence record; the values are not scoring choices.
LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS: dict[str, Any] = {
    "patch_lateral_m": 300.0e-6,
    "patch_depth_m": 150.0e-6,
    "mucus_thickness_m": 200.0e-6,
    "occupancy_min_agents": 1,
    "bloom_sustain_s": 3600.0,
    "spatial_packing_fraction": 0.6,
    "cell_radius_m": 0.5e-6,
}
LAYER3_DEPTH_BOUNDARY_M = 0.5 * float(
    LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS["patch_depth_m"]
)
LAYER3_DEPTH_Z_M = (
    0.25 * float(LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS["patch_depth_m"]),
    0.75 * float(LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS["patch_depth_m"]),
)

LAYER3_ENGINE_SCOPE_LIMITATIONS = [
    (
        "metabolism.acid_inhibition_enabled=false is explicit in the input, but the non-live Layer-3 "
        "LumenCompartment applies undissociated-acetate inhibition unconditionally using the pinned Ki "
        "and configured acid_inhibition_max; C++ changes are outside ADV-015 scope"
    ),
    (
        "tabulated Layer-3 patches are genotype-blind demography, so the inherited ColE1 initial-strain "
        "state propagates as lineage identity but no colicin mechanism dynamics execute"
    ),
    "Layer-3 regional observables are depth-blind and provide no z coordinate",
    (
        "external Layer-3 reattachment attempts call MucusSegment::try_deposit directly; the layer2 "
        "reattach_prob_per_transit/establishment probabilities apply to local pool packets, not to those external chain deposits"
    ),
    "layer3 flora_density_cfu_ml is a fixed FISH-scale total-community denominator, not a dynamically simulated population",
]

# Canonical effective-free corrinoid keys inherited from the locked B4/Layer-2
# configuration.  They are not adjusted for scoring.
LOCKED_CORRINOID_NUMERICS: dict[str, Any] = {
    "b12.initial_conc": 1.0e-9,
    "receptor.btub_competitor_conc": 1.0e-9,
    "metabolism.b12_growth_essential": False,
}

SCORE_FIELDS = [
    "target_id",
    "pillar",
    "verdict",
    "empirical_target",
    "empirical_unit",
    "empirical_reference",
    "observed_median",
    "observed_q1",
    "observed_q3",
    "observed_unit",
    "n_replicates",
    "discrepancy",
    "discrepancy_unit",
    "operator_chain",
    "conversion_provenance_json",
    "evidence_provenance_json",
    "scope_protocol_caveat",
    "notes",
]


@dataclass
class ScoreRecord:
    target_id: str
    pillar: str
    verdict: str
    empirical_target: str
    empirical_unit: str
    empirical_reference: str
    observed_median: float | None
    observed_q1: float | None
    observed_q3: float | None
    observed_unit: str
    n_replicates: int
    discrepancy: float | None
    discrepancy_unit: str
    operator_chain: list[str]
    conversion_provenance: list[dict[str, Any]]
    evidence_provenance: dict[str, Any]
    scope_protocol_caveat: str
    notes: str
    details: dict[str, Any]

    def csv_row(self) -> dict[str, Any]:
        return {
            "target_id": self.target_id,
            "pillar": self.pillar,
            "verdict": self.verdict,
            "empirical_target": self.empirical_target,
            "empirical_unit": self.empirical_unit,
            "empirical_reference": self.empirical_reference,
            "observed_median": _format_float(self.observed_median),
            "observed_q1": _format_float(self.observed_q1),
            "observed_q3": _format_float(self.observed_q3),
            "observed_unit": self.observed_unit,
            "n_replicates": self.n_replicates,
            "discrepancy": _format_float(self.discrepancy),
            "discrepancy_unit": self.discrepancy_unit,
            "operator_chain": ";".join(self.operator_chain),
            "conversion_provenance_json": json.dumps(
                json_safe(self.conversion_provenance), sort_keys=True, separators=(",", ":"), allow_nan=False
            ),
            "evidence_provenance_json": json.dumps(
                json_safe(self.evidence_provenance), sort_keys=True, separators=(",", ":"), allow_nan=False
            ),
            "scope_protocol_caveat": self.scope_protocol_caveat,
            "notes": self.notes,
        }

    def json_obj(self) -> dict[str, Any]:
        return {
            "target_id": self.target_id,
            "pillar": self.pillar,
            "verdict": self.verdict,
            "empirical_target": self.empirical_target,
            "empirical_unit": self.empirical_unit,
            "empirical_reference": self.empirical_reference,
            "observed_median": self.observed_median,
            "observed_q1": self.observed_q1,
            "observed_q3": self.observed_q3,
            "observed_unit": self.observed_unit,
            "n_replicates": self.n_replicates,
            "discrepancy": self.discrepancy,
            "discrepancy_unit": self.discrepancy_unit,
            "operator_chain": self.operator_chain,
            "conversion_provenance": self.conversion_provenance,
            "evidence_provenance": self.evidence_provenance,
            "scope_protocol_caveat": self.scope_protocol_caveat,
            "notes": self.notes,
            "details": self.details,
        }


def _format_float(value: float | None) -> str:
    if value is None or not math.isfinite(float(value)):
        return ""
    return f"{float(value):.12g}"


def canonical_sha256(payload: dict[str, Any]) -> str:
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def binary_git_sha() -> str:
    if not GIT_SHA_HEADER.is_file():
        return "unknown"
    for line in GIT_SHA_HEADER.read_text(encoding="utf-8").splitlines():
        if "GUTIBM_GIT_SHA" in line and '"' in line:
            return line.split('"')[1]
    return "unknown"


def config_key_value(cfg: dict[str, Any], key: str) -> Any:
    if key in cfg:
        return cfg[key]
    current: Any = cfg
    for part in key.split("."):
        if not isinstance(current, dict) or part not in current:
            raise KeyError(key)
        current = current[part]
    return current


def validate_locked_physics_explicit(cfg: dict[str, Any], tag: str) -> None:
    failures = []
    for key, expected in LOCKED_PHYSICS_PINS.items():
        try:
            actual = config_key_value(cfg, key)
        except KeyError:
            failures.append(f"{key}:missing")
            continue
        if isinstance(expected, float):
            if not isinstance(actual, (int, float)) or not math.isclose(
                float(actual), expected, rel_tol=1.0e-12, abs_tol=0.0
            ):
                failures.append(f"{key}:{actual!r}!={expected!r}")
        elif actual != expected:
            failures.append(f"{key}:{actual!r}!={expected!r}")
    if failures:
        raise ValueError(f"{tag} lacks explicit locked physics pins: {failures}")


def json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        numeric = float(value)
        return numeric if math.isfinite(numeric) else None
    return value


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    safe_payload = json_safe(payload)
    path.write_text(
        json.dumps(safe_payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and fieldnames is None:
        raise ValueError(f"cannot infer CSV fields for empty output {path}")
    fields = fieldnames or list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def quantiles(values: list[float] | np.ndarray) -> tuple[float, float, float]:
    arr = np.asarray(values, dtype=np.float64)
    if arr.size == 0:
        raise ValueError("cannot summarize an empty value set")
    return (
        float(np.median(arr)),
        float(np.quantile(arr, 0.25)),
        float(np.quantile(arr, 0.75)),
    )


def provenance_dict(prov: ConversionProvenance) -> dict[str, Any]:
    return asdict(prov)


def extend_provenance(
    prov: ConversionProvenance,
    *,
    parameters: dict[str, float | str] | None = None,
    assumptions: list[str] | tuple[str, ...] = (),
) -> ConversionProvenance:
    merged_parameters = dict(prov.parameters)
    if parameters:
        merged_parameters.update(parameters)
    return ConversionProvenance(
        converter=prov.converter,
        source_unit=prov.source_unit,
        target_unit=prov.target_unit,
        parameters=merged_parameters,
        assumptions=tuple(prov.assumptions) + tuple(assumptions),
        target_ids=tuple(prov.target_ids),
    )


def layer3_config(seed: int) -> dict[str, Any]:
    base = json.loads(BASE_L3_CFG.read_text(encoding="utf-8"))
    base["seed"] = int(seed)
    base["total_time"] = CHAIN_TOTAL_S
    base["bio_dt"] = DT_S
    base["hdf5"] = {"enabled": False}

    for key in [k for k in base if k.startswith("metabolism.")]:
        base.pop(key, None)
    base[KEY_YIELD_CARBON] = 3.18
    base[KEY_ACID_INHIBITION_ENABLED] = False
    base[KEY_ACID_INHIBITION_KI] = 2.0
    base.update(LAYER3_EXPLICIT_ENGINE_DEFAULTS)

    l2 = base["layer2"]
    l2["n_patches"] = 400
    l2.update(LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS)
    l2["bloom_factor"] = 100.0
    l2["live_physics_mode"] = "inherit"
    l2["live_oxygen_preset"] = "tissue_robin_healthy"

    l3 = base["layer3"]
    strip_suffixes = (
        "_transit_h",
        "_lumen_volume_l",
        "_mucosal_area_m2",
        "_scalar_mix_h",
    )
    for key in [
        k
        for k in l3
        if k.endswith(strip_suffixes)
        or k in ("reattach_p0", "stool_g_per_day", "purge_at_h", "purge_at_s")
    ]:
        l3.pop(key, None)
    l3["enabled"] = True
    l3["host_preset"] = "human_mri"
    l3["uniform_profile"] = False
    l3["n_patches_per_region"] = 400
    l3["purge_at_s"] = -1.0
    l3["f_edge"] = 0.2
    l3["reattach_p0"] = 5.0e-4
    l3["summary_interval_steps"] = 60

    run_dir = WORK_DIR / "layer3"
    l3["timeseries_file"] = str(run_dir / f"human_mri_seed{seed}_timeseries.csv")
    l3["provenance_file"] = str(run_dir / f"human_mri_seed{seed}_prov.json")
    base["_comment"] = [
        "ADV-015 locked human_mri Layer-3 held-out mucosal scoring",
        f"seed={seed}; no purge; terminal 6 h regional medians are the assay input",
    ]
    cfg = pin_and_validate_campaign_numerics(base, f"adv015:layer3:seed{seed}")
    validate_locked_physics_explicit(cfg, f"layer3 seed {seed}")
    return cfg


def spatial_config(seed: int) -> dict[str, Any]:
    restart_dir = WORK_DIR / "spat08" / f"restart_seed{seed}"
    cfg: dict[str, Any] = {
        "_comment": [
            "ADV-015 bounded direct live-patch-equivalent spatial snapshot proxy",
            "Locked 60 um Layer-2 live-patch geometry and tissue_robin_healthy oxygen;",
            "not a coupled Layer-2 run: luminal reseeding and patch turnover are absent",
            f"seed={seed}; exposed-proximal 1x epithelial carbon supply proxy",
        ],
        "seed": int(seed),
        "bio_dt": DT_S,
        "total_time": SPAT_HORIZON_S,
        "output_interval": 3600.0,
        "domain_x": 60.0e-6,
        "domain_y": 60.0e-6,
        "domain_z": 60.0e-6,
        "mucus_thickness": 60.0e-6,
        "distal_length": 60.0e-6,
        "carbon.boundary_conc": 5.0e-3,
        "oxygen.preset": "tissue_robin_healthy",
        KEY_YIELD_CARBON: 3.18,
        KEY_ACID_INHIBITION_ENABLED: False,
        KEY_ACID_INHIBITION_KI: 2.0,
        **LOCKED_CORRINOID_NUMERICS,
        "initial_strains": [
            {"type": 1, "name": "null_control", "count": 10, "plasmids": []},
            {"type": 2, "name": "sensitive", "count": 10, "plasmids": []},
        ],
        "hdf5": {"enabled": False},
        "restart.enabled": True,
        "restart.directory": str(restart_dir),
        "restart.interval_steps": 999999,
        "layer2": {
            "enabled": False,
            "bloom_factor": 100.0,
            "live_physics_mode": "inherit",
            "live_oxygen_preset": "tissue_robin_healthy",
        },
        "layer3": {"enabled": False, "reattach_p0": 5.0e-4},
    }
    pinned = pin_and_validate_campaign_numerics(cfg, f"adv015:spat08:seed{seed}")
    validate_locked_physics_explicit(pinned, f"spat08 seed {seed}")
    return pinned


def run_binary(config: dict[str, Any], config_path: Path, log_path: Path) -> tuple[int, float]:
    config_path.parent.mkdir(parents=True, exist_ok=True)
    write_json(config_path, config)
    start = time.time()
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.run(
            [str(BINARY), str(config_path)],
            cwd=REPO,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=4 * 3600,
        )
    return proc.returncode, time.time() - start


def execute_layer3_evidence() -> None:
    if not BINARY.is_file():
        raise FileNotFoundError(f"missing local serial binary: {BINARY}")
    rows: list[dict[str, Any]] = []
    run_records: list[dict[str, Any]] = []
    total_start = time.time()
    for seed in LAYER3_SEEDS:
        cfg = layer3_config(seed)
        cfg_path = WORK_DIR / "layer3" / f"human_mri_seed{seed}.json"
        log_path = WORK_DIR / "layer3" / f"human_mri_seed{seed}.log"
        print(f"[adv015] layer3 seed {seed}", flush=True)
        rc, wall_s = run_binary(cfg, cfg_path, log_path)
        record = extract_layer3_seed(seed, cfg, rc, wall_s)
        rows.extend(record["region_rows"])
        run_records.append(record["run_record"])

    fieldnames = list(rows[0].keys())
    write_csv(LAYER3_SEED_CSV, rows, fieldnames)
    first_prov_path = (
        WORK_DIR / "layer3" / f"human_mri_seed{LAYER3_SEEDS[0]}_prov.json"
    )
    first_prov = json.loads(first_prov_path.read_text(encoding="utf-8"))
    first_cfg_path = WORK_DIR / "layer3" / f"human_mri_seed{LAYER3_SEEDS[0]}.json"
    first_cfg = json.loads(first_cfg_path.read_text(encoding="utf-8"))
    layer2_numerics = dict(first_cfg["layer2"])
    layer3_numerics = {
        key: value
        for key, value in first_cfg["layer3"].items()
        if key not in ("timeseries_file", "provenance_file")
    }
    patch_lateral_m = float(first_cfg["layer2"]["patch_lateral_m"])
    patch_count = int(first_cfg["layer3"]["n_patches_per_region"])
    simulated_patch_area_m2 = patch_count * patch_lateral_m * patch_lateral_m
    patch_grid_area_fractions = {
        region["name"]: simulated_patch_area_m2 / float(region["mucosal_area_m2"])
        for region in first_prov["layer3"]["regions"]
    }
    effective_layer3_runtime = {
        key: first_prov["layer3"].get(key)
        for key in (
            "scale_pool_exit_by_area_fraction",
            "lumen_carbon_maintenance_rate",
            "lumen_anaerobic_maintenance_factor",
            "purge_at_s",
            "purge_fraction",
        )
    }
    write_json(
        LAYER3_MANIFEST,
        {
            "schema_version": "adv015_layer3_evidence_v1",
            "execution_binary": str(BINARY),
            "execution_binary_git_sha": binary_git_sha(),
            "execution_policy": "local_cpu_serial_one_job_at_a_time",
            "base_layer3_config": str(BASE_L3_CFG.relative_to(REPO)),
            "initial_strains": first_cfg["initial_strains"],
            "layer2_patch_table_numerics": layer2_numerics,
            "layer3_chain_numerics": layer3_numerics,
            "host_preset": "human_mri",
            "host_preset_regions": first_prov["layer3"]["regions"],
            "layer3_effective_runtime": effective_layer3_runtime,
            "host_scale_consistency": first_prov["layer3"].get("host_scale_consistency"),
            "simulated_patch_area_m2_per_region": simulated_patch_area_m2,
            "patch_grid_area_fractions_unclamped": patch_grid_area_fractions,
            "horizon_s": CHAIN_ENDPOINT_S,
            "config_total_time_s": CHAIN_TOTAL_S,
            "terminal_window_start_s": TERMINAL_WINDOW_START_S,
            "n_seeds_requested": len(LAYER3_SEEDS),
            "n_seeds_completed": len(run_records),
            "seeds": LAYER3_SEEDS,
            "locked_physics_pins": LOCKED_PHYSICS_PINS,
            "explicit_engine_defaults": LAYER3_EXPLICIT_ENGINE_DEFAULTS,
            "hardcoded_agent_constants": LAYER3_HARDCODED_AGENT_CONSTANTS,
            "patch_table_ladder_provenance": PATCH_TABLE_LADDER_PROVENANCE,
            "corrinoid_numerics_note": (
                "B12/corrinoid mechanism parameters are intentionally absent from non-live "
                "Layer-3 inputs because the engine rejects mechanism-dynamics parameters there"
            ),
            "engine_scope_limitations": LAYER3_ENGINE_SCOPE_LIMITATIONS,
            "campaign_numerics": {
                "qssa.drift_envelope_policy": "not_applicable_non_live_layer3",
                "closure.enforce_reaction_clip": True,
            },
            "run_records": run_records,
            "total_wall_s": round(time.time() - total_start, 3),
        },
    )


def acid_inhibition_block(
    total_scfa_mol_m3: float,
    ph: float,
    pka: float,
    ki: float,
    maximum: float,
) -> float:
    undissociated_fraction = 1.0 / (1.0 + math.exp(2.302585092994046 * (ph - pka)))
    undissociated = total_scfa_mol_m3 * max(0.0, min(1.0, undissociated_fraction))
    if undissociated <= 0.0 or ki <= 0.0:
        return 0.0
    return max(0.0, min(1.0, maximum * undissociated / (ki + undissociated)))


def extract_layer3_seed(
    seed: int,
    cfg: dict[str, Any],
    rc: int,
    wall_s: float,
) -> dict[str, Any]:
    if rc != 0:
        raise RuntimeError(f"layer3 seed {seed} exited with rc={rc}")
    ts_path = Path(cfg["layer3"]["timeseries_file"])
    prov_path = Path(cfg["layer3"]["provenance_file"])
    rows = read_csv_rows(ts_path)
    if not rows:
        raise RuntimeError(f"layer3 seed {seed} produced an empty timeseries")
    endpoint_times = {
        float(row["time_s"])
        for row in rows
        if abs(float(row["time_s"]) - CHAIN_ENDPOINT_S) < 1.0e-6
    }
    if CHAIN_ENDPOINT_S not in endpoint_times:
        raise RuntimeError(f"layer3 seed {seed} lacks the exact 72 h endpoint")
    window = [
        row
        for row in rows
        if TERMINAL_WINDOW_START_S - 1e-6 <= float(row["time_s"]) <= CHAIN_ENDPOINT_S + 1e-6
    ]
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    region_cfg = {r["name"]: r for r in prov["layer3"]["regions"]}
    region_rows: list[dict[str, Any]] = []
    for region in REGION_ORDER:
        regional = [row for row in window if row["region"] == region]
        if len(regional) < 6:
            raise RuntimeError(
                f"layer3 seed {seed} region {region} has only {len(regional)} terminal samples"
            )
        densities = [float(row["mean_cfu_ml"]) for row in regional]
        acid_ki = float(config_key_value(cfg, KEY_ACID_INHIBITION_KI))
        acid_max = float(config_key_value(cfg, "metabolism.acid_inhibition_max"))
        acetate_pka = float(config_key_value(cfg, "metabolism.acetate_pKa"))
        acid_blocks = [
            acid_inhibition_block(
                float(region_cfg[region]["background_scfa_mol_m3"])
                + float(row["lumen_acetate_mol_m3"]),
                float(region_cfg[region]["ph"]),
                acetate_pka,
                acid_ki,
                acid_max,
            )
            for row in regional
        ]
        endpoint_row = next(
            row
            for row in rows
            if row["region"] == region
            and abs(float(row["time_s"]) - CHAIN_ENDPOINT_S) < 1e-6
        )
        region_rows.append(
            {
                "seed": seed,
                "region": region,
                "region_label": REGION_LABELS[region],
                "terminal_median_cfu_ml": f"{statistics.median(densities):.12g}",
                "terminal_mean_cfu_ml": f"{statistics.fmean(densities):.12g}",
                "endpoint_cfu_ml": f"{float(endpoint_row['mean_cfu_ml']):.12g}",
                "terminal_median_occ_frac": f"{statistics.median(float(row['occ_frac']) for row in regional):.12g}",
                "terminal_median_patch_cells": f"{statistics.median(float(row['patch_cells']) for row in regional):.12g}",
                "terminal_median_pool_cells": f"{statistics.median(float(row['pool_cells']) for row in regional):.12g}",
                "endpoint_external_arrivals_cum": f"{float(endpoint_row['external_cum']):.12g}",
                "endpoint_pool_reseeds_cum": f"{float(endpoint_row['reseeds_cum']):.12g}",
                "terminal_median_lumen_cells": f"{statistics.median(float(row['lumen_cells']) for row in regional):.12g}",
                "terminal_median_lumen_carbon_mol_m3": f"{statistics.median(float(row['lumen_carbon_mol_m3']) for row in regional):.12g}",
                "terminal_median_lumen_acetate_mol_m3": f"{statistics.median(float(row['lumen_acetate_mol_m3']) for row in regional):.12g}",
                "terminal_median_acid_inhibition_block": f"{statistics.median(acid_blocks):.12g}",
                "terminal_median_acid_growth_multiplier": f"{statistics.median(1.0 - block for block in acid_blocks):.12g}",
                "flora_density_cfu_ml": f"{float(region_cfg[region]['flora_density_cfu_ml']):.12g}",
                "mucosal_area_m2": f"{float(region_cfg[region]['mucosal_area_m2']):.12g}",
                "ledger_closed": int(all(int(row["ledger_ok"]) == 1 for row in regional)),
                "rc": rc,
                "wall_s": f"{wall_s:.3f}",
                "config_sha256": canonical_sha256(cfg),
            }
        )
    return {
        "region_rows": region_rows,
        "run_record": {
            "seed": seed,
            "rc": rc,
            "wall_s": round(wall_s, 3),
            "config_sha256": canonical_sha256(cfg),
            "termination_cause": prov.get("termination", {}).get("cause"),
            "termination_detail": prov.get("termination", {}).get("detail", ""),
        },
    }


def execute_spatial_evidence() -> None:
    if not BINARY.is_file():
        raise FileNotFoundError(f"missing local serial binary: {BINARY}")
    rows: list[dict[str, Any]] = []
    total_start = time.time()
    for seed in SPAT_SEEDS:
        cfg = spatial_config(seed)
        cfg_path = WORK_DIR / "spat08" / f"spat08_seed{seed}.json"
        log_path = WORK_DIR / "spat08" / f"spat08_seed{seed}.log"
        print(f"[adv015] spat08 seed {seed}", flush=True)
        rc, wall_s = run_binary(cfg, cfg_path, log_path)
        rows.append(extract_spatial_seed(seed, cfg, rc, wall_s, log_path))
    write_csv(SPAT_SEED_CSV, rows, list(rows[0].keys()))
    write_json(
        SPAT_MANIFEST,
        {
            "schema_version": "adv015_spat08_evidence_v1",
            "execution_binary": str(BINARY),
            "execution_binary_git_sha": binary_git_sha(),
            "execution_policy": "local_cpu_serial_one_job_at_a_time",
            "horizon_s": SPAT_HORIZON_S,
            "n_seeds_requested": len(SPAT_SEEDS),
            "n_seeds_completed": len(rows),
            "seeds": SPAT_SEEDS,
            "locked_physics_pins": LOCKED_PHYSICS_PINS,
            "locked_corrinoid_numerics": LOCKED_CORRINOID_NUMERICS,
            "spatial_proxy_caveat": (
                "direct 60 um live-patch-equivalent realization; coupled Layer-2 "
                "luminal reseeding, contraction turnover, and patch-type supply are absent"
            ),
            "founder_composition": (
                "10 null_control type-1 plus 10 sensitive type-2 founders; no ColE2 producer, matching the null-control spatial baseline"
            ),
            "patch_type_supply_proxy": "exposed_proximal supply_mult=1x, carbon boundary/initial 5e-3 mol/m3",
            "crypt_lattice_config": crypt_lattice_config_dict(),
            "run_records": [
                {
                    "seed": int(row["seed"]),
                    "rc": int(row["rc"]),
                    "wall_s": float(row["wall_s"]),
                    "config_sha256": row["config_sha256"],
                    "binary_git_sha": row["binary_git_sha"],
                    "n_alive": int(row["n_alive"]),
                    "termination_cause": row["termination_cause"],
                    "reached_time_s": float(row["reached_time_s"]),
                    "horizon_completed": int(row["horizon_completed"]),
                    "oxygen_negative_excursion_events": int(
                        row["oxygen_negative_excursion_events"]
                    ),
                }
                for row in rows
            ],
            "total_wall_s": round(time.time() - total_start, 3),
        },
    )


def crypt_lattice_config() -> CryptLatticeConfig:
    return CryptLatticeConfig(
        fov_width_m=60.0e-6,
        fov_height_m=60.0e-6,
        mucus_thickness_m=60.0e-6,
        deep_mucus_boundary_m=30.0e-6,
        z_slice_centers_m=(10.0e-6, 20.0e-6, 40.0e-6, 50.0e-6),
    )


def crypt_lattice_config_dict() -> dict[str, Any]:
    return asdict(crypt_lattice_config())


def _decode_h5_scalar(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    arr = np.asarray(value)
    if arr.dtype.kind == "S":
        return arr.tobytes().decode("utf-8", errors="replace").rstrip("\x00")
    return str(arr.item() if arr.ndim == 0 else arr)


def parse_simulation_termination(log_path: Path, requested_time_s: float) -> dict[str, Any]:
    text = log_path.read_text(encoding="utf-8", errors="replace")
    early = re.search(
        r"Simulation ended early: cause=(?P<cause>\S+)\s+reached_time=(?P<reached>[0-9.eE+-]+)s\s+requested_time=(?P<requested>[0-9.eE+-]+)s",
        text,
    )
    oxygen_warning = re.search(
        r"delivery species oxygen had (?P<count>\d+) negative-concentration excursion events",
        text,
    )
    if early:
        cause = early.group("cause")
        reached = float(early.group("reached"))
        requested = float(early.group("requested"))
    else:
        cause = "completed"
        reached = requested_time_s
        requested = requested_time_s
    return {
        "termination_cause": cause,
        "reached_time_s": reached,
        "requested_time_s": requested,
        "horizon_completed": int(reached >= requested_time_s - 1e-6),
        "oxygen_negative_excursion_events": (
            int(oxygen_warning.group("count")) if oxygen_warning else 0
        ),
    }


def load_spatial_restart_snapshot(restart_path: Path, seed: int) -> dict[str, Any]:
    with h5py.File(restart_path, "r") as handle:
        agent_steps = sorted(
            [name for name in handle["agents"] if name.startswith("step_")],
            key=lambda name: int(name.split("_")[1]),
        )
        if not agent_steps:
            raise RuntimeError(f"spat08 seed {seed} restart has no agents layer")
        group = handle["agents"][agent_steps[-1]]
        states = np.asarray(group["state"])
        alive = states != DEAD_STATE
        positions = np.column_stack(
            [
                np.asarray(group["x"])[alive],
                np.asarray(group["y"])[alive],
                np.asarray(group["z"])[alive],
            ]
        )
        provenance_group = handle["run_provenance"]
        termination_time = (
            float(provenance_group["termination_time"][()])
            if "termination_time" in provenance_group
            else None
        )
        if termination_time is None and "summary" in handle:
            summary_steps = sorted(
                [name for name in handle["summary"] if name.startswith("step_")],
                key=lambda name: int(name.split("_")[1]),
            )
            if summary_steps and "time" in handle["summary"][summary_steps[-1]]:
                termination_time = float(
                    np.asarray(handle["summary"][summary_steps[-1]]["time"]).ravel()[0]
                )
        return {
            "positions": positions,
            "mu_realized": np.asarray(group["mu_realized"])[alive],
            "mu_max": np.asarray(group["mu_max"])[alive],
            "git_sha": _decode_h5_scalar(provenance_group["git_sha"][()]),
            "termination_time": termination_time,
        }


def cleanup_restart_artifacts(restart_dir: Path) -> None:
    for path in restart_dir.glob("*.h5"):
        path.unlink()
    try:
        restart_dir.rmdir()
    except OSError:
        pass


def focal_superficial_to_deep_ratio(
    n_positions: int,
    deep_count: int,
    superficial_count: int,
) -> float:
    if n_positions == 0 or superficial_count == 0:
        return 0.0
    if deep_count == 0:
        return math.inf
    return float(superficial_count / deep_count)


def extract_spatial_seed(
    seed: int,
    cfg: dict[str, Any],
    rc: int,
    wall_s: float,
    log_path: Path,
) -> dict[str, Any]:
    if rc != 0:
        raise RuntimeError(f"spat08 seed {seed} exited with rc={rc}")
    restart_dir = Path(cfg["restart.directory"])
    restart_files = sorted(restart_dir.glob("step_*.h5"))
    if len(restart_files) != 1:
        raise RuntimeError(
            f"spat08 seed {seed} expected one final restart HDF5, found {len(restart_files)}"
        )
    snapshot = load_spatial_restart_snapshot(restart_files[0], seed)
    positions = snapshot["positions"]
    termination_time = snapshot["termination_time"]
    lattice_cfg = crypt_lattice_config()
    lattice = build_crypt_lattice_fov(
        positions,
        snapshot["mu_realized"],
        snapshot["mu_max"],
        config=lattice_cfg,
        rng=np.random.default_rng(seed),
    )
    radial = export_radial_z_slices(
        lattice["combined_positions_m"],
        lattice["combined_intensities"],
        config=lattice_cfg,
        rng=np.random.default_rng(seed + 1),
    )
    termination = parse_simulation_termination(log_path, SPAT_HORIZON_S)
    if termination_time is not None:
        termination["reached_time_s"] = termination_time
    termination["requested_time_s"] = float(cfg["total_time"])
    termination["horizon_completed"] = int(
        termination["reached_time_s"] >= float(cfg["total_time"]) - 1e-6
    )
    deep_to_sup = float(radial["deep_to_superficial_intensity_ratio"])
    sup_to_deep = float(1.0 / deep_to_sup) if deep_to_sup > 0.0 else 0.0
    z_values = positions[:, 2] if len(positions) else np.asarray([], dtype=np.float64)
    deep_count = int(np.sum(z_values < lattice_cfg.deep_mucus_boundary_m))
    superficial_count = int(len(positions) - deep_count)
    focal_sup_to_deep_density = focal_superficial_to_deep_ratio(
        len(positions),
        deep_count,
        superficial_count,
    )

    # Raw restart HDF5 is an execution artifact only.  Delete it immediately
    # after extraction so the ADV-015 tree never contains committed or reusable
    # binary snapshots.
    cleanup_restart_artifacts(restart_dir)

    return {
        "seed": seed,
        "rc": rc,
        "wall_s": f"{wall_s:.3f}",
        "config_sha256": canonical_sha256(cfg),
        "binary_git_sha": snapshot["git_sha"],
        "termination_cause": termination["termination_cause"],
        "reached_time_s": f"{termination['reached_time_s']:.3f}",
        "requested_time_s": f"{termination['requested_time_s']:.3f}",
        "horizon_completed": termination["horizon_completed"],
        "oxygen_negative_excursion_events": termination["oxygen_negative_excursion_events"],
        "n_alive": len(positions),
        "deep_count": deep_count,
        "superficial_count": superficial_count,
        "focal_sup_to_deep_density_ratio": f"{focal_sup_to_deep_density:.12g}",
        "crypt_to_exposed_density_ratio": f"{float(lattice['crypt_to_exposed_density_ratio']):.12g}",
        "n_in_crypt": int(lattice["n_in_crypt"]),
        "n_exposed": int(lattice["n_exposed"]),
        "total_flora_cells": int(lattice["total_flora_cells"]),
        "focal_ecoli_fraction": f"{float(lattice['focal_ecoli_fraction']):.12g}",
        "radial_deep_to_superficial_intensity_ratio": f"{deep_to_sup:.12g}",
        "radial_superficial_to_deep_ratio": f"{sup_to_deep:.12g}",
        "radial_log2fc_outer_vs_inner": f"{math.log2(sup_to_deep) if sup_to_deep > 0.0 else 0.0:.12g}",
        "total_detected_objects": int(radial["total_detected_objects"]),
    }


def load_layer3_evidence() -> tuple[list[dict[str, str]], dict[str, Any]]:
    if not LAYER3_SEED_CSV.is_file() or not LAYER3_MANIFEST.is_file():
        raise FileNotFoundError(
            "missing Layer-3 evidence; run score_held_out_locked.py --execute-all first"
        )
    return read_csv_rows(LAYER3_SEED_CSV), json.loads(LAYER3_MANIFEST.read_text(encoding="utf-8"))


def load_spatial_evidence() -> tuple[list[dict[str, str]], dict[str, Any]]:
    if not SPAT_SEED_CSV.is_file() or not SPAT_MANIFEST.is_file():
        raise FileNotFoundError(
            "missing SPAT-08 evidence; run score_held_out_locked.py --execute-all first"
        )
    return read_csv_rows(SPAT_SEED_CSV), json.loads(SPAT_MANIFEST.read_text(encoding="utf-8"))


def values_by_region(rows: list[dict[str, str]]) -> dict[str, list[float]]:
    return {
        region: [
            float(row["terminal_median_cfu_ml"])
            for row in rows
            if row["region"] == region
        ]
        for region in REGION_ORDER
    }


def regional_terminal_state(rows: list[dict[str, str]]) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    for region in REGION_ORDER:
        regional = [row for row in rows if row["region"] == region]
        endpoint_ratios = []
        for row in regional:
            median_density = float(row["terminal_median_cfu_ml"])
            endpoint_density = float(row["endpoint_cfu_ml"])
            endpoint_ratios.append(endpoint_density / median_density if median_density > 0.0 else 0.0)
        out[region] = {
            "terminal_median_occ_frac_across_seeds": statistics.median(
                float(row["terminal_median_occ_frac"]) for row in regional
            ),
            "terminal_median_patch_cells_across_seeds": statistics.median(
                float(row["terminal_median_patch_cells"]) for row in regional
            ),
            "terminal_median_pool_cells_across_seeds": statistics.median(
                float(row["terminal_median_pool_cells"]) for row in regional
            ),
            "endpoint_external_arrivals_across_seeds": statistics.median(
                float(row["endpoint_external_arrivals_cum"]) for row in regional
            ),
            "endpoint_pool_reseeds_across_seeds": statistics.median(
                float(row["endpoint_pool_reseeds_cum"]) for row in regional
            ),
            "endpoint_to_terminal_median_ratio_across_seeds": statistics.median(endpoint_ratios),
            "terminal_median_acid_growth_multiplier_across_seeds": statistics.median(
                float(row["terminal_median_acid_growth_multiplier"]) for row in regional
            ),
            "terminal_median_acid_inhibition_block_across_seeds": statistics.median(
                float(row["terminal_median_acid_inhibition_block"]) for row in regional
            ),
        }
    return out


def first_by_region(rows: list[dict[str, str]], field: str) -> dict[str, float]:
    out: dict[str, float] = {}
    for region in REGION_ORDER:
        matches = [row for row in rows if row["region"] == region]
        if matches:
            out[region] = float(matches[0][field])
    return out


def score_col04() -> ScoreRecord:
    rows = read_csv_rows(COL04_INPUT)
    complete = [row for row in rows if row.get("status") == "complete"]
    if len(complete) != 280:
        raise RuntimeError(f"COL-04 input expected 280 complete rows, found {len(complete)}")

    def lookup(label: str, block: str, treatment: str) -> dict[int, float]:
        out: dict[int, float] = {}
        for row in complete:
            if (
                row["effective_b12_label"] == label
                and row["confirmation_block"] == block
                and row["treatment"] == treatment
            ):
                out[int(row["seed"])] = float(row["tail_median_log10_ratio"])
        return out

    def contrast(label: str, block: str) -> dict[int, float]:
        prod = lookup(label, block, "producer")
        null = lookup(label, block, "kill_null")
        seeds = sorted(set(prod) & set(null))
        if len(seeds) != 20:
            raise RuntimeError(f"{label}/{block} has {len(seeds)} paired seeds, expected 20")
        return {seed: prod[seed] - null[seed] for seed in seeds}

    arm_specs = {
        "eff1pM": ("eff1pM", "corrinoid_bridge_legacy"),
        "eff3nM": ("eff3nM", "corrinoid_bridge_legacy"),
        "eff44p3nM": ("eff44p3nM", "corrinoid_bridge_legacy"),
        "nutrient_hetero60": ("eff1pM", "sos_timing_attenuation"),
    }
    contrasts = {name: contrast(*spec) for name, spec in arm_specs.items()}
    arm_stats = {}
    for name, values_by_seed in contrasts.items():
        vals = list(values_by_seed.values())
        med, q1, q3 = quantiles(vals)
        arm_stats[name] = {
            "median_decades": med,
            "q1_decades": q1,
            "q3_decades": q3,
            "positive_seed_fraction": float(np.mean(np.asarray(vals) > 0.0)),
            "n": len(vals),
        }
    dose_arrays = [
        [contrasts[name][seed] for seed in sorted(contrasts[name])]
        for name in ("eff1pM", "eff3nM", "eff44p3nM")
    ]
    friedman = friedmanchisquare(*dose_arrays)
    target_w = 1.94
    target_sd = 0.38
    target_logw = math.log10(target_w)
    target_logw_lo = math.log10(target_w - target_sd)
    target_logw_hi = math.log10(target_w + target_sd)
    primary = arm_stats["nutrient_hetero60"]
    discrepancy = primary["median_decades"] - target_logw
    dose_hits = {
        name: bool(target_logw_lo <= stats["median_decades"] <= target_logw_hi)
        for name, stats in arm_stats.items()
    }
    within_two_fold_of_target = abs(discrepancy) <= math.log10(2.0)
    verdict = (
        "partial"
        if primary["median_decades"] > 0.0 and within_two_fold_of_target
        else "fail"
    )
    prov = ConversionProvenance(
        converter="identity_paired_tail_log10_contrast",
        source_unit="tail_median_log10_ratio",
        target_unit="paired_log10_decades",
        parameters={
            "n_paired_seeds": 20.0,
            "primary_arm": "nutrient_hetero60",
            "empirical_w_center": target_w,
            "empirical_w_sd": target_sd,
        },
        assumptions=(
            "producer_minus_kill_null_paired_tail_contrast",
            "empirical_relative_fitness_interpreted_as_log10_w",
            "no_unit_conversion_beyond_identity_log10_interpretation",
        ),
        target_ids=("COL-04",),
    )
    return ScoreRecord(
        target_id="COL-04",
        pillar="pillar4_colicin_ecology",
        verdict=verdict,
        empirical_target="w = 1.94 +/- 0.38 (24 h, 1:100 batch M9)",
        empirical_unit="dimensionless relative fitness w",
        empirical_reference="Ghazaryan et al. 2019, doi:10.3390/microorganisms7110564",
        observed_median=primary["median_decades"],
        observed_q1=primary["q1_decades"],
        observed_q3=primary["q3_decades"],
        observed_unit="paired producer-vs-kill-null log10 decades (nutrient_hetero60 primary)",
        n_replicates=20,
        discrepancy=discrepancy,
        discrepancy_unit="log10 decades relative to log10(w)",
        operator_chain=["committed_ws2a_v2_tail_median_log10_ratio", "paired_seed_contrast"],
        conversion_provenance=[provenance_dict(prov)],
        evidence_provenance={
            "input_csv": str(COL04_INPUT.relative_to(REPO)),
            "input_rows_complete": len(complete),
            "collection_execution_sha": "50905c067a4189915baacf687bf1c0784098045b",
            "paired_seed_count": 20,
        },
        scope_protocol_caveat=(
            "Simulation is a 1:1 producer:null chemostat-like mucosal patch contrast, not "
            "Ghazaryan's 1:100 batch M9 relative-fitness assay; protocol mismatch caps the verdict at partial."
        ),
        notes=(
            "nutrient_hetero60 is the primary protocol-nearest arm by fixed convention; "
            "all dose arms are reported and no dose was selected to improve agreement."
        ),
        details={
            "arm_stats": arm_stats,
            "dose_arm_within_empirical_logw_sd_band": dose_hits,
            "empirical_log10_w_center": target_logw,
            "empirical_log10_w_sd_band": [target_logw_lo, target_logw_hi],
            "friedman_dose_response": {
                "statistic": float(friedman.statistic),
                "p_value": float(friedman.pvalue),
                "doses": ["eff1pM", "eff3nM", "eff44p3nM"],
                "n_blocks": 20,
            },
        },
    )


def qpcr_verdict(
    observed_log10: float,
    target_mean_log10: float,
    target_sd_log10: float | None,
    *,
    numerator_scope_exact: bool,
) -> tuple[str, str]:
    if target_sd_log10 is not None:
        lo = target_mean_log10 - target_sd_log10
        hi = target_mean_log10 + target_sd_log10
        if lo <= observed_log10 <= hi:
            verdict = "pass" if numerator_scope_exact else "partial"
            rationale = "median lies inside the empirical mean +/- SD interval"
            return verdict, rationale
    log_diff = abs(observed_log10 - target_mean_log10)
    if log_diff <= 1.0:
        return "partial", "same order of magnitude but outside the empirical central interval"
    return "fail", "more than one log10 unit from the empirical target"


def score_qpcr_targets(
    layer3_rows: list[dict[str, str]],
    layer3_manifest: dict[str, Any],
) -> list[ScoreRecord]:
    densities = values_by_region(layer3_rows)
    flora = first_by_region(layer3_rows, "flora_density_cfu_ml")
    terminal_state = regional_terminal_state(layer3_rows)
    records: list[ScoreRecord] = []

    # Earley target is explicitly total bacterial 16S.  The Layer-3 flora
    # density is the declared FISH-scale total-community denominator, so this
    # row intentionally does not use the focal Enterobacteriaceae density.
    total_density = np.asarray(
        [flora[region] for region in REGION_ORDER], dtype=np.float64
    )
    total_mean_density = float(np.mean(total_density))
    total_values = np.full(len(layer3_rows) // len(REGION_ORDER), total_mean_density)
    q_total = AssayQuantity(
        total_values,
        AssayUnit.CELLS_PER_ML,
        SampleMatrix.MUCUS,
        TargetScope.WHOLE_MICROBIOME,
        label="layer3_total_community_denominator",
    )
    biopsy_total = convert_biopsy_mass(q_total, label="earley_total_biopsy_mass")
    copies_total = convert_16s_operon_copies(
        biopsy_total,
        copies_per_genome=4.2,
        label="earley_total_16s",
    )
    prov_biopsy_total = extend_provenance(
        biopsy_total.provenance,
        assumptions=("fixed_fish_scale_total_community_density_not_live_only_census",),
    )
    prov_copies_total = extend_provenance(
        copies_total.provenance,
        assumptions=(
            "total_community_input_is_fixed_across_seeds",
            "community_mean_4p2_16s_operons_per_genome_from_forward_ops",
        ),
    )
    observed_total = np.asarray(copies_total.value, dtype=np.float64)
    med, q1, q3 = quantiles(observed_total)
    target = 4.25e7
    fold = max(target / med, med / target) if med > 0.0 else math.inf
    if fold <= 2.0:
        verdict = "pass"
    elif fold <= 10.0:
        verdict = "partial"
    else:
        verdict = "fail"
    records.append(
        ScoreRecord(
            target_id="MUC-QPCR-01",
            pillar="pillar2_mucosal_qpcr",
            verdict=verdict,
            empirical_target="median 4.25e7 total bacterial 16S copies/mg mucus (healthy controls; Earley Table 1 IQR width 1.26e8)",
            empirical_unit="qpcr_copies_per_mg",
            empirical_reference=(
                "Earley 2019 doi:10.1038/s41598-019-51878-3 Table 1 (median 4.25e7, IQR width 1.26e8); Earley 2021 doi:10.1038/s41598-021-86166-6"
            ),
            observed_median=med,
            observed_q1=q1,
            observed_q3=q3,
            observed_unit="qpcr_copies_per_mg",
            n_replicates=len(observed_total),
            discrepancy=fold,
            discrepancy_unit="fold distance from empirical median",
            operator_chain=["convert_biopsy_mass", "convert_16s_operon_copies"],
            conversion_provenance=[
                provenance_dict(prov_biopsy_total),
                provenance_dict(prov_copies_total),
            ],
            evidence_provenance={
                "layer3_manifest": str(LAYER3_MANIFEST.relative_to(REPO)),
                "total_community_density_cells_ml": total_mean_density,
                "execution_binary_git_sha": layer3_manifest.get("execution_binary_git_sha"),
                "literature_target_definition": "Earley 2019 Table 1: median total bacterial 16S copy number per mg mucus, HC n=20, median 4.25e7, IQR width 1.26e8",
                "host_preset_regions": layer3_manifest.get("host_preset_regions"),
                "layer3_effective_runtime": layer3_manifest.get("layer3_effective_runtime"),
                "host_scale_consistency": layer3_manifest.get("host_scale_consistency"),
                "simulated_patch_area_m2_per_region": layer3_manifest.get("simulated_patch_area_m2_per_region"),
                "patch_grid_area_fractions_unclamped": layer3_manifest.get("patch_grid_area_fractions_unclamped"),
                "base_layer3_config": layer3_manifest.get("base_layer3_config"),
                "initial_strains": layer3_manifest.get("initial_strains"),
                "layer2_patch_table_numerics": layer3_manifest.get("layer2_patch_table_numerics"),
                "layer3_chain_numerics": layer3_manifest.get("layer3_chain_numerics"),
                "explicit_engine_defaults": layer3_manifest.get("explicit_engine_defaults"),
                "hardcoded_agent_constants": layer3_manifest.get("hardcoded_agent_constants"),
                "patch_table_ladder_provenance": layer3_manifest.get("patch_table_ladder_provenance"),
                "engine_scope_limitations": layer3_manifest.get("engine_scope_limitations", LAYER3_ENGINE_SCOPE_LIMITATIONS),
                "regional_terminal_state": terminal_state,
            },
            scope_protocol_caveat=(
                "Uses the fixed Layer-3 FISH-scale total-community denominator; qPCR detects DNA from live and dead cells, so the census is an upper-bound-like assay relative to viable model cells. The non-live Layer-3 lumen applies acid inhibition unconditionally despite the explicit disabled pin."
            ),
            notes="Total-community target is denominator-limited rather than dynamically responsive to seed noise.",
            details={
                "regional_total_density_cells_ml": {r: flora[r] for r in REGION_ORDER},
                "predicted_copies_per_mg_by_seed": observed_total.tolist(),
            },
        )
    )

    lyra_specs = {
        "MUC-QPCR-02": {
            "region": "cecum",
            "target_mean": 4.68,
            "target_sd": 1.21,
            "site": "right colon",
        },
        "MUC-QPCR-03": {
            "region": "descending",
            "target_mean": 4.71,
            "target_sd": 0.83,
            "site": "left colon",
        },
    }
    lyra_details: dict[str, Any] = {}
    for target_id, spec in lyra_specs.items():
        focal_values = np.asarray(densities[spec["region"]], dtype=np.float64)
        quantity = AssayQuantity(
            focal_values,
            AssayUnit.CELLS_PER_ML,
            SampleMatrix.MUCUS,
            TargetScope.FOCAL_E_COLI,
            label=f"layer3_{spec['region']}_focal_terminal6h",
        )
        biopsy = convert_biopsy_mass(quantity, label=f"{target_id}_biopsy_mass")
        copies = convert_16s_operon_copies(biopsy, label=f"{target_id}_16s")
        copies_per_mg = np.asarray(copies.value, dtype=np.float64)
        copies_per_g = copies_per_mg * 1000.0
        mg_to_g_prov = ConversionProvenance(
            converter="scale_qpcr_mg_to_g",
            source_unit=AssayUnit.QPCR_COPIES_PER_MG.value,
            target_unit=AssayUnit.QPCR_COPIES_PER_G.value,
            parameters={"mg_per_g": 1000.0},
            assumptions=("exact_metric_mass_scaling_no_biological_conversion",),
            target_ids=(target_id,),
        )
        raw_copy_log10 = np.log10(copies_per_g)
        genome_equivalent_log10 = np.log10(copies_per_g / 7.0)
        genome_correction_prov = ConversionProvenance(
            converter="operon_correct_qpcr_copies_to_genome_equivalents",
            source_unit=AssayUnit.QPCR_COPIES_PER_G.value,
            target_unit="genome_equivalents_per_g",
            parameters={"copies_per_genome": 7.0},
            assumptions=(
                "lyra_reports_operon_corrected_genome_equivalents_per_wet_g",
                "same_fixed_copy_number_used_to_invert_the_forward_copy_conversion",
            ),
            target_ids=(target_id,),
        )
        observed_log10 = genome_equivalent_log10
        med, q1, q3 = quantiles(observed_log10)
        raw_copy_med, raw_copy_q1, raw_copy_q3 = quantiles(raw_copy_log10)
        verdict, rationale = qpcr_verdict(
            med,
            spec["target_mean"],
            spec["target_sd"],
            numerator_scope_exact=False,
        )
        prov_biopsy = extend_provenance(
            biopsy.provenance,
            assumptions=(
                "focal_e_coli_used_as_enterobacteriaceae_lower_bound_proxy",
                "lyra_genomes_per_g_are_operon_corrected_genome_equivalents",
            ),
        )
        prov_copies = extend_provenance(
            copies.provenance,
            assumptions=(
                "fixed_7_16s_operons_per_focal_genome",
                "no_dead_dna_or_extraction_loss_correction",
            ),
        )
        lyra_details[target_id] = {
            "site": spec["site"],
            "copies_per_mg_median": float(np.median(copies_per_mg)),
            "observed_log10_by_seed": observed_log10.tolist(),
            "verdict_rationale": rationale,
        }
        records.append(
            ScoreRecord(
                target_id=target_id,
                pillar="pillar2_mucosal_qpcr",
                verdict=verdict,
                empirical_target=(
                    f"Lyra 2012 {spec['site']}: {spec['target_mean']:.2f} +/- {spec['target_sd']:.2f} log10 genomes/g"
                ),
                empirical_unit="log10 genomes/g mucosa",
                empirical_reference=(
                    "Lyra et al. 2012, doi:10.3748/wjg.v18.i32.4404; Methods: wet-weight genomes/g corrected for genome size and 16S rDNA copy number"
                ),
                observed_median=med,
                observed_q1=q1,
                observed_q3=q3,
                observed_unit="log10 operon-corrected genome equivalents/g",
                n_replicates=len(observed_log10),
                discrepancy=med - spec["target_mean"],
                discrepancy_unit="log10 units relative to target mean",
                operator_chain=[
                    "convert_biopsy_mass",
                    "convert_16s_operon_copies",
                    "scale_qpcr_mg_to_g",
                    "operon_correct_qpcr_copies_to_genome_equivalents",
                ],
                conversion_provenance=[
                    provenance_dict(prov_biopsy),
                    provenance_dict(prov_copies),
                    provenance_dict(mg_to_g_prov),
                    provenance_dict(genome_correction_prov),
                ],
                evidence_provenance={
                    "layer3_manifest": str(LAYER3_MANIFEST.relative_to(REPO)),
                    "region": spec["region"],
                    "region_label": REGION_LABELS[spec["region"]],
                    "terminal_window": "66-72 h median per seed",
                    "execution_binary_git_sha": layer3_manifest.get("execution_binary_git_sha"),
                    "literature_target_definition": "Lyra Methods: log10 genomes per gram wet weight, accounting for standard-species genome size and 16S rDNA copy number",
                    "host_preset_regions": layer3_manifest.get("host_preset_regions"),
                    "layer3_effective_runtime": layer3_manifest.get("layer3_effective_runtime"),
                    "host_scale_consistency": layer3_manifest.get("host_scale_consistency"),
                    "simulated_patch_area_m2_per_region": layer3_manifest.get("simulated_patch_area_m2_per_region"),
                    "patch_grid_area_fractions_unclamped": layer3_manifest.get("patch_grid_area_fractions_unclamped"),
                    "base_layer3_config": layer3_manifest.get("base_layer3_config"),
                    "initial_strains": layer3_manifest.get("initial_strains"),
                    "layer2_patch_table_numerics": layer3_manifest.get("layer2_patch_table_numerics"),
                    "layer3_chain_numerics": layer3_manifest.get("layer3_chain_numerics"),
                    "explicit_engine_defaults": layer3_manifest.get("explicit_engine_defaults"),
                    "hardcoded_agent_constants": layer3_manifest.get("hardcoded_agent_constants"),
                    "patch_table_ladder_provenance": layer3_manifest.get("patch_table_ladder_provenance"),
                    "engine_scope_limitations": layer3_manifest.get("engine_scope_limitations", LAYER3_ENGINE_SCOPE_LIMITATIONS),
                    "regional_terminal_state": terminal_state,
                },
                scope_protocol_caveat=(
                    "Model numerator is focal E. coli used as an Enterobacteriaceae proxy, not the whole Enterobacteriaceae family; Lyra's operon-corrected genome-equivalent convention is matched by explicit inverse 16S copy correction, with wet mucosal sample mass approximated as mucus at 1 g/mL."
                ),
                notes=rationale,
                details={
                    "site": spec["site"],
                    "copies_per_mg_median": float(np.median(copies_per_mg)),
                    "copies_per_mg_by_seed": copies_per_mg.tolist(),
                    "observed_log10_by_seed": observed_log10.tolist(),
                    "raw_copy_log10_by_seed": raw_copy_log10.tolist(),
                    "raw_copy_log10_median": raw_copy_med,
                    "raw_copy_log10_q1": raw_copy_q1,
                    "raw_copy_log10_q3": raw_copy_q3,
                    "operon_correction_shift_log10": math.log10(7.0),
                },
            )
        )

    right = np.asarray(densities["cecum"], dtype=np.float64)
    left = np.asarray(densities["descending"], dtype=np.float64)
    ratio = np.divide(left, right, out=np.zeros_like(left), where=right > 0.0)
    ratio_med, ratio_q1, ratio_q3 = quantiles(ratio)
    gradient_details = {
        "model_left_to_right_density_ratio_median": ratio_med,
        "model_left_to_right_density_ratio_q1": ratio_q1,
        "model_left_to_right_density_ratio_q3": ratio_q3,
        "lyra_left_to_right_ratio_from_means": float(10.0 ** (4.71 - 4.68)),
        "per_seed_left_to_right_ratio": ratio.tolist(),
    }
    for record in records:
        if record.target_id in lyra_details:
            record.details["left_right_gradient"] = gradient_details
    return records


def pooled_layer3_density(rows: list[dict[str, str]]) -> dict[str, Any]:
    by_seed: dict[int, dict[str, dict[str, float]]] = {}
    for row in rows:
        seed = int(row["seed"])
        region = row["region"]
        by_seed.setdefault(seed, {})[region] = {
            "density": float(row["terminal_median_cfu_ml"]),
            "flora": float(row["flora_density_cfu_ml"]),
            "area": float(row["mucosal_area_m2"]),
        }
    pooled: dict[int, dict[str, float]] = {}
    for seed, regions in by_seed.items():
        area_total = sum(regions[r]["area"] for r in REGION_ORDER)
        focal = sum(regions[r]["density"] * regions[r]["area"] for r in REGION_ORDER) / area_total
        flora = sum(regions[r]["flora"] * regions[r]["area"] for r in REGION_ORDER) / area_total
        pooled[seed] = {
            "focal_density": focal,
            "total_density": flora,
            "background_density": max(flora - focal, 0.0),
        }
    return {
        "seeds": sorted(pooled),
        "focal_density": [pooled[s]["focal_density"] for s in sorted(pooled)],
        "total_density": [pooled[s]["total_density"] for s in sorted(pooled)],
        "background_density": [pooled[s]["background_density"] for s in sorted(pooled)],
    }


def depth_blind_strata_values(
    focal_values: list[float],
    background_values: list[float],
    *,
    label: str,
    numerator_note: str,
    extra_assumptions: tuple[str, ...] = (),
) -> dict[str, Any]:
    deep_rel: list[float] = []
    superficial_rel: list[float] = []
    ratios: list[float] = []
    provs: list[ConversionProvenance] = []
    z = list(LAYER3_DEPTH_Z_M)
    for idx, (focal, background) in enumerate(zip(focal_values, background_values, strict=True)):
        strata = convert_mucus_strata(
            z,
            [focal, focal],
            mucus_thickness_m=float(LAYER3_EXPLICIT_PATCH_TABLE_DEFAULTS["patch_depth_m"]),
            deep_boundary_m=LAYER3_DEPTH_BOUNDARY_M,
            unit=AssayUnit.CELLS_PER_ML,
            target_scope=TargetScope.FOCAL_E_COLI,
            label=f"{label}_seed{idx}",
        )
        for name, values in (("deep", deep_rel), ("superficial", superficial_rel)):
            focal_q = strata[name]
            background_q = AssayQuantity(
                background,
                AssayUnit.CELLS_PER_ML,
                focal_q.matrix,
                TargetScope.WHOLE_MICROBIOME,
                label=f"{label}_{name}_background",
            )
            rel = convert_whole_microbiome_relative_abundance(
                focal_q,
                background_q,
                label=f"{label}_{name}_relative_abundance",
            )
            values.append(float(np.asarray(rel.value)))
            if idx == 0 and name == "deep":
                provs.append(rel.provenance)
        deep_val = deep_rel[-1]
        superficial_val = superficial_rel[-1]
        ratios.append(superficial_val / deep_val if deep_val > 0.0 else 0.0)
        if idx == 0:
            provs.insert(0, strata["deep"].provenance)
    augmented = [
        extend_provenance(
            prov,
            assumptions=(
                "layer3_is_depth_blind_flat_z_profile",
                numerator_note,
                "background_is_total_flora_density_minus_focal_density_to_avoid_double_counting",
                *extra_assumptions,
            ),
        )
        for prov in provs
    ]
    return {
        "deep_rel": deep_rel,
        "superficial_rel": superficial_rel,
        "ratios": ratios,
        "provenance": [provenance_dict(prov) for prov in augmented],
    }


def equal_strata_biopsy_provenance(target_id: str) -> ConversionProvenance:
    return ConversionProvenance(
        converter="mean_equal_thickness_deep_superficial_strata",
        source_unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT.value,
        target_unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT.value,
        parameters={"deep_weight": 0.5, "superficial_weight": 0.5},
        assumptions=(
            "biopsy_integrates_equal_thickness_deep_and_superficial_strata",
            "depth_blind_layer3_profile_makes_the_two_strata_identical",
        ),
        target_ids=(target_id,),
    )


def score_16s_targets(
    layer3_rows: list[dict[str, str]],
    layer3_manifest: dict[str, Any],
) -> list[ScoreRecord]:
    pooled = pooled_layer3_density(layer3_rows)
    strata = depth_blind_strata_values(
        pooled["focal_density"],
        pooled["background_density"],
        label="layer3_pooled_depth_blind",
        numerator_note="focal_e_coli_used_as_enterobacteriaceae_or_proteobacteria_proxy",
    )
    deep = np.asarray(strata["deep_rel"], dtype=np.float64)
    superficial = np.asarray(strata["superficial_rel"], dtype=np.float64)
    # A biopsy integrates the two equal-thickness strata.  Since the Layer-3
    # profile is explicitly depth-blind, deep and superficial are identical;
    # averaging them is still the declared biopsy operator.
    biopsy_rel = 0.5 * (deep + superficial)
    ratio_vals = np.asarray(strata["ratios"], dtype=np.float64)
    med, q1, q3 = quantiles(biopsy_rel)
    operator_chain = ["convert_mucus_strata", "convert_whole_microbiome_relative_abundance"]
    operator_chain_biopsy = operator_chain + ["mean_equal_thickness_deep_superficial_strata"]
    evidence = {
        "layer3_manifest": str(LAYER3_MANIFEST.relative_to(REPO)),
        "pooling": "mucosal-area-weighted cecum+transverse+descending terminal 6 h medians",
        "depth_profile": (
            "flat depth-blind Layer-3 profile at z=37.5 and 112.5 um within the inherited "
            "150 um tabulated patch depth (boundary at 75 um)"
        ),
        "simulated_patch_area_m2_per_region": layer3_manifest.get("simulated_patch_area_m2_per_region"),
        "patch_grid_area_fractions_unclamped": layer3_manifest.get("patch_grid_area_fractions_unclamped"),
        "execution_binary_git_sha": layer3_manifest.get("execution_binary_git_sha"),
        "host_preset_regions": layer3_manifest.get("host_preset_regions"),
        "layer3_effective_runtime": layer3_manifest.get("layer3_effective_runtime"),
        "host_scale_consistency": layer3_manifest.get("host_scale_consistency"),
        "base_layer3_config": layer3_manifest.get("base_layer3_config"),
        "initial_strains": layer3_manifest.get("initial_strains"),
        "layer2_patch_table_numerics": layer3_manifest.get("layer2_patch_table_numerics"),
        "layer3_chain_numerics": layer3_manifest.get("layer3_chain_numerics"),
        "explicit_engine_defaults": layer3_manifest.get("explicit_engine_defaults"),
        "hardcoded_agent_constants": layer3_manifest.get("hardcoded_agent_constants"),
        "patch_table_ladder_provenance": layer3_manifest.get("patch_table_ladder_provenance"),
        "engine_scope_limitations": layer3_manifest.get("engine_scope_limitations", LAYER3_ENGINE_SCOPE_LIMITATIONS),
        "regional_terminal_state": regional_terminal_state(layer3_rows),
    }
    records: list[ScoreRecord] = []

    hong_lo, hong_hi = 0.68, 3.81
    in_hong = hong_lo <= med <= hong_hi
    nearest_fold = max(med / hong_hi, hong_lo / med) if med > 0.0 else math.inf
    hong_verdict = "partial" if in_hong or nearest_fold <= 10.0 else "fail"
    records.append(
        ScoreRecord(
            target_id="MUC-16S-01",
            pillar="pillar2_mucosal_16s",
            verdict=hong_verdict,
            empirical_target="0.68%-3.81% unclassified Enterobacteriaceae individual means",
            empirical_unit="relative_abundance_percent",
            empirical_reference=(
                "Hong et al. 2011, doi:10.1371/journal.pone.0025042, Table 2 individual means across right colon/left colon/rectum duplicate biopsies"
            ),
            observed_median=med,
            observed_q1=q1,
            observed_q3=q3,
            observed_unit="relative_abundance_percent",
            n_replicates=len(biopsy_rel),
            discrepancy=nearest_fold,
            discrepancy_unit="fold outside nearest empirical range boundary",
            operator_chain=operator_chain_biopsy,
            conversion_provenance=strata["provenance"]
            + [provenance_dict(equal_strata_biopsy_provenance("MUC-16S-01"))],
            evidence_provenance=evidence,
            scope_protocol_caveat=(
                "Model numerator is focal E. coli used as an Enterobacteriaceae proxy; the Hong numerator is unclassified Enterobacteriaceae, so exact scope agreement is impossible."
            ),
            notes="Central-range agreement would still be partial because of the numerator proxy.",
            details={
                "deep_relative_abundance_by_seed": deep.tolist(),
                "superficial_relative_abundance_by_seed": superficial.tolist(),
                "pooled_focal_density_cells_ml": pooled["focal_density"],
                "pooled_background_density_cells_ml": pooled["background_density"],
            },
        )
    )

    densities = values_by_region(layer3_rows)
    flora = first_by_region(layer3_rows, "flora_density_cfu_ml")
    descending_focal = densities["descending"]
    descending_background = [
        max(flora["descending"] - focal, 0.0) for focal in descending_focal
    ]
    ringel_strata = depth_blind_strata_values(
        descending_focal,
        descending_background,
        label="layer3_descending_depth_blind",
        numerator_note="focal_e_coli_used_as_proteobacteria_lower_bound_proxy",
        extra_assumptions=("distal_descending_region_only_for_ringel",),
    )
    ringel_deep = np.asarray(ringel_strata["deep_rel"], dtype=np.float64)
    ringel_superficial = np.asarray(ringel_strata["superficial_rel"], dtype=np.float64)
    ringel_biopsy_rel = 0.5 * (ringel_deep + ringel_superficial)
    ringel_med, ringel_q1, ringel_q3 = quantiles(ringel_biopsy_rel)
    ringel_evidence = {
        **evidence,
        "pooling": "descending-region terminal 6 h medians only, matching the distal Ringel target",
    }
    ringel_target = 19.3
    fold_ringel = (
        max(ringel_target / ringel_med, ringel_med / ringel_target)
        if ringel_med > 0.0
        else math.inf
    )
    ringel_verdict = "partial" if fold_ringel <= 10.0 else "fail"
    records.append(
        ScoreRecord(
            target_id="MUC-16S-03",
            pillar="pillar2_mucosal_16s",
            verdict=ringel_verdict,
            empirical_target="19.3% Proteobacteria in distal colonic mucosa-associated microbiota",
            empirical_unit="relative_abundance_percent",
            empirical_reference=(
                "Ringel et al. 2015, doi:10.1080/19490976.2015.1044711, Results/Figure 3 distal mucosa 19.3% vs feces 9.3%"
            ),
            observed_median=ringel_med,
            observed_q1=ringel_q1,
            observed_q3=ringel_q3,
            observed_unit="relative_abundance_percent",
            n_replicates=len(ringel_biopsy_rel),
            discrepancy=fold_ringel,
            discrepancy_unit="fold distance from empirical value",
            operator_chain=operator_chain_biopsy,
            conversion_provenance=ringel_strata["provenance"]
            + [provenance_dict(equal_strata_biopsy_provenance("MUC-16S-03"))],
            evidence_provenance=ringel_evidence,
            scope_protocol_caveat=(
                "Explicit denominator/scope mismatch: the model numerator is focal E. coli only, whereas Ringel's numerator is the entire Proteobacteria phylum; background is fixed total flora minus focal cells."
            ),
            notes="This is a lower-bound proxy for phylum Proteobacteria and cannot legitimately pass as an exact phylum measurement.",
            details={
                "focal_vs_phylum_scope_mismatch": True,
                "deep_relative_abundance_by_seed": ringel_deep.tolist(),
                "superficial_relative_abundance_by_seed": ringel_superficial.tolist(),
                "descending_focal_density_cells_ml": descending_focal,
                "descending_background_density_cells_ml": descending_background,
            },
        )
    )

    ratio_med, ratio_q1, ratio_q3 = quantiles(ratio_vals)
    if ratio_q1 > 1.0:
        ratio_verdict = "pass"
    elif ratio_med > 1.0:
        ratio_verdict = "partial"
    else:
        ratio_verdict = "fail"
    records.append(
        ScoreRecord(
            target_id="MUC-16S-05",
            pillar="pillar2_mucosal_16s",
            verdict=ratio_verdict,
            empirical_target="post-cleansing Enterobacteriaceae expansion enriched in superficial versus deep human colonic mucus",
            empirical_unit="superficial_to_deep_ratio",
            empirical_reference="Yilmaz 2026, doi:10.1080/19490976.2026.2635866, Figure 7 post-bowel-cleansing mucus spatial mapping",
            observed_median=ratio_med,
            observed_q1=ratio_q1,
            observed_q3=ratio_q3,
            observed_unit="superficial_to_deep_ratio",
            n_replicates=len(ratio_vals),
            discrepancy=ratio_med - 1.0,
            discrepancy_unit="enrichment above flat null ratio",
            operator_chain=operator_chain,
            conversion_provenance=strata["provenance"],
            evidence_provenance=evidence,
            scope_protocol_caveat=(
                "Layer-3 output has no z coordinate and the evidence ensemble is explicitly no-purge baseline, whereas Yilmaz's superficial enrichment is a post-bowel-cleansing perturbation phenotype; the mandated strata transform is applied to an explicitly flat two-point depth profile rather than fabricating z resolution."
            ),
            notes="A ratio of exactly 1 is the structural depth-blind prediction, not evidence of biological mixing.",
            details={
                "superficial_to_deep_ratio_by_seed": ratio_vals.tolist(),
                "deep_relative_abundance_by_seed": deep.tolist(),
                "superficial_relative_abundance_by_seed": superficial.tolist(),
            },
        )
    )
    return records


def score_spat08(
    spat_rows: list[dict[str, str]],
    spat_manifest: dict[str, Any],
) -> ScoreRecord:
    b4_analysis_path = REPO / "experiments" / "layer2_48h_sweep" / "B4_LAYER2_ANALYSIS.json"
    b4_analysis = json.loads(b4_analysis_path.read_text(encoding="utf-8"))
    b4_coupled_context = {
        "path": str(b4_analysis_path.relative_to(REPO)),
        "execution_source_sha": b4_analysis["execution_source_sha"],
        "paired_seed_count": b4_analysis["paired_seed_count"],
        "both_horizon_reached_pairs": b4_analysis["pair_diagnostic_summary"]["both_horizon_reached_pairs"],
        "hdf5_outputs_present": b4_analysis["hdf5_outputs_present"],
        "hdf5_note": b4_analysis["hdf5_note"],
    }
    ratios = np.asarray(
        [float(row["radial_superficial_to_deep_ratio"]) for row in spat_rows],
        dtype=np.float64,
    )
    med, q1, q3 = quantiles(ratios)
    target_fold = 29.2
    target_log2fc = 4.87
    observed_log2fc = math.log2(med) if med > 0.0 else 0.0
    fold_shortfall = target_fold / med if med > 0.0 else math.inf
    paired_strata_seeds = sum(
        int(row["deep_count"]) > 0 and int(row["superficial_count"]) > 0
        for row in spat_rows
    )
    horizon_completed_count = sum(int(row["horizon_completed"]) for row in spat_rows)
    verdict = (
        "fail"
        if fold_shortfall > 10.0 or paired_strata_seeds == 0 or horizon_completed_count == 0
        else "partial"
    )
    cfg = crypt_lattice_config()
    prov = ConversionProvenance(
        converter="build_crypt_lattice_fov+export_radial_z_slices",
        source_unit="agent_positions_m_plus_mu_realized",
        target_unit="superficial_to_deep_ratio",
        parameters={
            "fov_width_m": cfg.fov_width_m,
            "fov_height_m": cfg.fov_height_m,
            "crypt_pitch_m": cfg.crypt_pitch_m,
            "crypt_radius_m": cfg.crypt_radius_m,
            "mucus_thickness_m": cfg.mucus_thickness_m,
            "deep_mucus_boundary_m": cfg.deep_mucus_boundary_m,
            "max_focal_ecoli_fraction": cfg.max_focal_ecoli_fraction,
            "unprobed_flora_fraction": cfg.unprobed_flora_fraction,
            "rrna_basal_fluorescence": cfg.rrna_basal_fluorescence,
            "rrna_growth_gain": cfg.rrna_growth_gain,
            "unprobed_background_intensity": cfg.unprobed_background_intensity,
            "z_slice_centers_m": ",".join(f"{z:.3e}" for z in cfg.z_slice_centers_m),
        },
        assumptions=(
            "epithelial_origin_at_z_zero_deep_is_inner_mucus",
            "superficial_is_lumen_facing_outer_mucus",
            "growth_coupled_rrna_fish_proxy_for_gammaproteobacteria_enrichment",
            "direct_live_patch_proxy_lacks_coupled_layer2_reseeding",
            "exposed_proximal_1x_supply_proxy_not_b4_crypt_first_audit_slot",
            "unprobed_uniform_flora_included_in_optical_background",
            "optical_ratio_is_degenerate_without_focal_cells_in_both_strata",
            "measured_proxy_ensemble_population_stop_before_nominal_horizon",
        ),
        target_ids=("SPAT-08",),
    )
    crypt_ratios = [float(row["crypt_to_exposed_density_ratio"]) for row in spat_rows]
    alive_counts = [int(row["n_alive"]) for row in spat_rows]
    return ScoreRecord(
        target_id="SPAT-08",
        pillar="pillar2_spatial_fish",
        verdict=verdict,
        empirical_target="29.2-fold outer vs inner mucus Gammaproteobacteria enrichment (log2FC = +4.87)",
        empirical_unit="outer/inner fold enrichment",
        empirical_reference=(
            "Duncan et al. 2021, doi:10.1080/19490976.2021.1874815; mouse LCM Figure 2, DESeq2 log2FC=4.87, padj=1.39e-7"
        ),
        observed_median=med,
        observed_q1=q1,
        observed_q3=q3,
        observed_unit="superficial/deep radial optical intensity ratio",
        n_replicates=len(ratios),
        discrepancy=fold_shortfall,
        discrepancy_unit="fold shortfall below 29.2x target",
        operator_chain=["build_crypt_lattice_fov", "export_radial_z_slices"],
        conversion_provenance=[provenance_dict(prov)],
        evidence_provenance={
            "spat08_manifest": str(SPAT_MANIFEST.relative_to(REPO)),
            "execution_binary_git_sha": spat_manifest.get("execution_binary_git_sha"),
            "spatial_proxy_caveat": spat_manifest.get("spatial_proxy_caveat"),
            "founder_composition": spat_manifest.get("founder_composition"),
            "patch_type_supply_proxy": spat_manifest.get("patch_type_supply_proxy"),
            "crypt_lattice_config": crypt_lattice_config_dict(),
            "empirical_strata_geometry": "mouse LCM inner dense first 100 um plus outer sparse subsequent 50 um",
            "b4_coupled_layer2_context": b4_coupled_context,
        },
        scope_protocol_caveat=(
            "Duncan is mouse mucosal 16S/DESeq2 outer-vs-inner enrichment over 100 um inner plus 50 um outer LCM strata; the forward assay is growth-coupled rRNA optical intensity over a locked 60 um direct live-patch proxy split at 30 um without coupled Layer-2 reseeding and with exposed-proximal 1x carbon supply rather than the crypt-first B4 audit-slot microenvironment, so exact agreement cannot be interpreted as a pass."
        ),
        notes=(
            "Every seed hit the engine population-stop before the nominal 48 h horizon, and no seed had focal cells in both deep and superficial strata; the nominal optical ratio is therefore a background/PSF artifact rather than a measurable enrichment. Even taken at face value, the fold shortfall exceeds one order of magnitude. The committed coupled B4 summary cannot substitute because it contains no z-resolved positions or HDF5 output."
        ),
        details={
            "observed_log2fc_outer_vs_inner_median": observed_log2fc,
            "target_log2fc": target_log2fc,
            "log2fc_shortfall": target_log2fc - observed_log2fc,
            "ratios_by_seed": ratios.tolist(),
            "alive_counts_by_seed": alive_counts,
            "crypt_to_exposed_density_ratio_by_seed": crypt_ratios,
            "deep_counts_by_seed": [int(row["deep_count"]) for row in spat_rows],
            "superficial_counts_by_seed": [int(row["superficial_count"]) for row in spat_rows],
            "paired_strata_seed_count": paired_strata_seeds,
            "nominal_outer_direction_seed_fraction": float(np.mean(ratios > 1.0)),
            "termination_cause_by_seed": [row["termination_cause"] for row in spat_rows],
            "reached_time_h_by_seed": [float(row["reached_time_s"]) / 3600.0 for row in spat_rows],
            "requested_time_h": float(spat_rows[0]["requested_time_s"]) / 3600.0,
            "horizon_completed_count": horizon_completed_count,
            "oxygen_negative_excursion_events_by_seed": [
                int(row["oxygen_negative_excursion_events"]) for row in spat_rows
            ],
            "total_detected_objects_by_seed": [int(row["total_detected_objects"]) for row in spat_rows],
            "synthetic_total_flora_cells_by_seed": [int(row["total_flora_cells"]) for row in spat_rows],
            "focal_ecoli_fraction_by_seed": [float(row["focal_ecoli_fraction"]) for row in spat_rows],
            "b4_coupled_layer2_context": b4_coupled_context,
        },
    )


def make_score_records() -> list[ScoreRecord]:
    layer3_rows, layer3_manifest = load_layer3_evidence()
    spat_rows, spat_manifest = load_spatial_evidence()
    records = [score_col04()]
    records.extend(score_qpcr_targets(layer3_rows, layer3_manifest))
    records.extend(score_16s_targets(layer3_rows, layer3_manifest))
    records.append(score_spat08(spat_rows, spat_manifest))
    order = {target_id: idx for idx, target_id in enumerate(TARGET_IDS)}
    records.sort(key=lambda record: order[record.target_id])
    if [record.target_id for record in records] != TARGET_IDS:
        raise RuntimeError(f"score target IDs mismatch: {[r.target_id for r in records]}")
    return records


def scoring_rubric() -> dict[str, str]:
    return {
        "pass": (
            "Observed median lies inside the empirical central interval or satisfies the qualitative direction with replicate consistency, and the numerator, denominator, matrix, and protocol are directly comparable."
        ),
        "partial": (
            "Central-interval agreement or correct qualitative direction is present but a material protocol/scope mismatch exists, or the discrepancy remains within one order of magnitude. Protocol-mismatched targets are capped at partial."
        ),
        "fail": (
            "Wrong direction, no signal, or a discrepancy larger than one log10 unit/order of magnitude after the declared forward conversion."
        ),
        "fold_rule_without_central_interval": (
            "When the empirical target supplies no central interval, fold distance <=2 is pass, <=10 is partial, and >10 is fail before any protocol/scope cap. These thresholds are fixed scoring rules, not fitted values."
        ),
        "evidence_sufficiency_rule": (
            "A nominal ratio produced without focal evidence in both compared strata, or after early termination before the requested horizon, is not eligible for pass or partial credit."
        ),
        "col04_rule": (
            "COL-04 is scored only from the fixed nutrient_hetero60 primary arm. Because the 1:1 mucosal-patch contrast is protocol-mismatched to the 1:100 batch assay, it is capped at partial; partial requires positive producer direction and discrepancy <=log10(2) from log10(w). Dose-arm central-band hits are reported but never used to select or improve the verdict."
        ),
    }


def write_score_outputs(records: list[ScoreRecord]) -> None:
    write_csv(SCORES_CSV, [record.csv_row() for record in records], SCORE_FIELDS)
    write_json(
        SCORES_JSON,
        {
            "schema_version": "adv015_held_out_scores_v1",
            "target_ids": TARGET_IDS,
            "scoring_rubric": scoring_rubric(),
            "records": [record.json_obj() for record in records],
        },
    )
    READOUT_MD.write_text(render_readout(records), encoding="utf-8")


def fmt_num(value: float | None, digits: int = 4) -> str:
    if value is None or not math.isfinite(float(value)):
        return "NA"
    return f"{float(value):.{digits}g}"


def fmt_interval(record: ScoreRecord) -> str:
    return (
        f"{fmt_num(record.observed_median)} "
        f"[{fmt_num(record.observed_q1)}, {fmt_num(record.observed_q3)}] "
        f"{record.observed_unit}"
    )


def format_host_preset_line(record: ScoreRecord) -> str:
    regions = record.evidence_provenance.get("host_preset_regions") or []
    scale = record.evidence_provenance.get("host_scale_consistency") or {}
    if not regions:
        return "- Layer-3 host geometry: unavailable in the committed evidence manifest."
    region_text = "; ".join(
        (
            f"{region['name']}: transit {fmt_num(region['transit_h'])} h, volume {fmt_num(region['lumen_volume_L'])} L, "
            f"mucosal area {fmt_num(region['mucosal_area_m2'])} m2, accessibility {fmt_num(region['mucus_accessibility'])}, "
            f"pH {fmt_num(region['ph'])}, lumen carbon {fmt_num(region['lumen_carbon_mol_m3'])} mol/m3, "
            f"background SCFA {fmt_num(region['background_scfa_mol_m3'])} mol/m3"
        )
        for region in regions
    )
    return (
        f"- Layer-3 `human_mri` host geometry: {region_text}; total transit {fmt_num(scale.get('total_transit_h'))} h, "
        f"stool input {fmt_num(scale.get('stool_g_per_day'))} g/day, hydraulic/stool ratio {fmt_num(scale.get('hydraulic_to_stool_ratio'))}."
    )


def format_layer3_numerics_line(record: ScoreRecord) -> str:
    prov = record.evidence_provenance
    strains = prov.get("initial_strains") or []
    strain_text = "none"
    if strains:
        strain = strains[0]
        strain_text = (
            f"type {strain.get('type')} count {strain.get('count')}, mu_max {fmt_num(strain.get('mu_max'))} /s, "
            f"plasmids {strain.get('plasmids', [])}"
        )
    l2 = prov.get("layer2_patch_table_numerics") or {}
    l3 = prov.get("layer3_chain_numerics") or {}
    coverage = prov.get("patch_grid_area_fractions_unclamped") or {}
    coverage_text = "; ".join(
        f"{region} {float(coverage[region]):.4%}"
        for region in REGION_ORDER
        if region in coverage
    ) or "unavailable"
    patch_volume_ml = (
        float(l2.get("patch_lateral_m", 0.0)) ** 2
        * float(l2.get("patch_depth_m", 0.0))
        * 1.0e6
    )
    runtime = prov.get("layer3_effective_runtime") or {}
    engine = prov.get("explicit_engine_defaults") or {}
    hardcoded = prov.get("hardcoded_agent_constants") or {}
    ladder = prov.get("patch_table_ladder_provenance") or {}
    ladder_domain = ladder.get("ladder_domain_um") or []
    ladder_text = (
        f"{fmt_num(ladder_domain[0])} x {fmt_num(ladder_domain[1])} x {fmt_num(ladder_domain[2])} um"
        if len(ladder_domain) == 3
        else "unavailable"
    )
    return (
        f"- Layer-3 chain numerics: base config `{prov.get('base_layer3_config')}`, initial strain {strain_text}; "
        f"tabulated patch geometry {fmt_num(float(l2.get('patch_lateral_m', 0.0)) * 1e6)} x {fmt_num(float(l2.get('patch_lateral_m', 0.0)) * 1e6)} x {fmt_num(float(l2.get('patch_depth_m', 0.0)) * 1e6)} um "
        f"(volume {fmt_num(patch_volume_ml)} mL), occupancy threshold {fmt_num(l2.get('occupancy_min_agents'))} cell; "
        f"compiled patch-table ladder domain {ladder_text}, volume {fmt_num(ladder.get('ladder_volume_ml'))} mL, with linear volume capacity scaling; "
        f"simulated patch-grid mucosal coverage for reattachment scaling is {coverage_text}; "
        f"human preset scale_pool_exit_by_area_fraction={runtime.get('scale_pool_exit_by_area_fraction')}, "
        f"lumen carbon maintenance {fmt_num(runtime.get('lumen_carbon_maintenance_rate'))} mol/(s kg) x anaerobic factor {fmt_num(runtime.get('lumen_anaerobic_maintenance_factor'))}; "
        f"explicit luminal engine defaults acid inhibition max {fmt_num(engine.get('metabolism.acid_inhibition_max'))}, acetate pKa {fmt_num(engine.get('metabolism.acetate_pKa'))}, anaerobic mu factor {fmt_num(engine.get('oxygen.anaerobic_mu_factor'))}, anaerobic carbon cost factor {fmt_num(engine.get('oxygen.anaerobic_carbon_cost_factor'))}, fermentation acid yield {fmt_num(engine.get('oxygen.ferm_acid_yield'))}; "
        f"hardcoded exemplar Km_carbon {fmt_num(hardcoded.get('agent_km_carbon_mol_m3'))} mol/m3 and initial wet mass {fmt_num(hardcoded.get('initial_agent_wet_mass_kg'))} kg (lineage biomass is dynamic); "
        f"lumen_seed_cells {fmt_num(l3.get('lumen_seed_cells'))}, HAPC {fmt_num(l3.get('hapc_rate_per_day'))}/day, "
        f"layer2 reattach_prob_per_transit {fmt_num(l2.get('reattach_prob_per_transit'))}, establish_prob_single {fmt_num(l2.get('establish_prob_single'))}, "
        f"initial_patch_fraction {fmt_num(l2.get('initial_patch_fraction'))}, initial_founder_cells {fmt_num(l2.get('initial_founder_cells'))}."
    )


def format_patch_grid_caveat_line(record: ScoreRecord) -> str:
    prov = record.evidence_provenance
    coverage = prov.get("patch_grid_area_fractions_unclamped") or {}
    if not coverage:
        return "- Layer-3 patch-grid structural caveat: unavailable in the committed evidence manifest."
    coverage_text = "; ".join(
        f"{region} {float(coverage[region]):.4%}"
        for region in REGION_ORDER
        if region in coverage
    ) or "unavailable"
    runtime = prov.get("layer3_effective_runtime") or {}
    return (
        "- Layer-3 structural numerics caveat: reattachment attempts are multiplied by the simulated "
        f"patch-grid area fractions ({coverage_text}), while the human preset has "
        f"scale_pool_exit_by_area_fraction={runtime.get('scale_pool_exit_by_area_fraction')}. "
        "The mucosal scores therefore measure the engine's reduced patch-grid representation, not a "
        "full regional mucosal surface realization; this provenance does not establish how scores would change under another geometry."
    )


def format_regional_terminal_state_line(record: ScoreRecord) -> str:
    states = record.evidence_provenance.get("regional_terminal_state") or {}
    if not states:
        return "- Layer-3 terminal occupancy state: unavailable in the committed evidence manifest."
    parts = []
    for region in REGION_ORDER:
        state = states[region]
        parts.append(
            f"{region} occupancy {state['terminal_median_occ_frac_across_seeds']:.3%}, "
            f"total patch cells {fmt_num(state['terminal_median_patch_cells_across_seeds'])}, "
            f"pool cells {fmt_num(state['terminal_median_pool_cells_across_seeds'])}, "
            f"endpoint external arrivals {fmt_num(state['endpoint_external_arrivals_across_seeds'])}, "
            f"endpoint local pool reseeds {fmt_num(state['endpoint_pool_reseeds_across_seeds'])}, "
            f"endpoint/terminal-median ratio {fmt_num(state['endpoint_to_terminal_median_ratio_across_seeds'])}, "
            f"terminal acid growth multiplier {fmt_num(state['terminal_median_acid_growth_multiplier_across_seeds'])}"
        )
    return "- Layer-3 terminal occupancy state (seed medians): " + "; ".join(parts) + "."


def render_readout(records: list[ScoreRecord]) -> str:
    lines: list[str] = [
        "# ADV-015 held-out locked-physics scoring readout",
        "",
        "This readout reports locked-physics predictions without retuning. The execution policy was local CPU-only, serial `build-serial/gut_ibm`, one simulation at a time. No AWS Batch or GPU resource was used.",
        "",
        "## Fixed scoring rubric",
        "",
    ]
    for verdict, text in scoring_rubric().items():
        lines.append(f"- **{verdict}**: {text}")
    lines.extend(
        [
            "",
            "The rubric is intentionally conservative: numerator or denominator mismatches are disclosed rather than hidden, and protocol-mismatched rows cannot be upgraded to pass merely because a numeric median overlaps a target band.",
            "",
            "## Summary",
            "",
            "| Target | Verdict | Empirical target | Observed median [IQR] | Discrepancy | Key caveat |",
            "|---|---|---|---|---|---|",
        ]
    )
    for record in records:
        discrepancy = (
            f"{fmt_num(record.discrepancy)} {record.discrepancy_unit}"
            if record.discrepancy is not None
            else "NA"
        )
        caveat = record.scope_protocol_caveat.split(";")[0]
        if len(caveat) > 160:
            caveat = caveat[:157].rstrip() + "..."
        lines.append(
            "| "
            + " | ".join(
                [
                    record.target_id,
                    record.verdict,
                    record.empirical_target,
                    fmt_interval(record),
                    discrepancy,
                    caveat,
                ]
            )
            + " |"
        )
    lines.extend(
        [
            "",
            "## Per-target quantitative detail",
            "",
        ]
    )
    for record in records:
        lines.extend(render_record_section(record))
    spat_record = next(record for record in records if record.target_id == "SPAT-08")
    spat_details = spat_record.details
    reached_times = spat_details["reached_time_h_by_seed"]
    oxygen_events = sum(spat_details["oxygen_negative_excursion_events_by_seed"])
    spat_execution_line = (
        f"- SPAT-08 evidence: {spat_record.n_replicates} seeds, nominal {fmt_num(spat_details['requested_time_h'])} h horizon, direct 60 um live-patch-equivalent spatial snapshot proxy. "
        f"{spat_details['horizon_completed_count']} of {spat_record.n_replicates} seeds completed the horizon; termination causes were {sorted(set(spat_details['termination_cause_by_seed']))}, reaching {fmt_num(min(reached_times))}-{fmt_num(max(reached_times))} h. "
        f"The proxy lacks coupled Layer-2 luminal reseeding and patch turnover; oxygen directional-delivery clipping reported {oxygen_events} negative-concentration excursion events across the ensemble."
    )
    spat_founder_line = (
        "- SPAT-08 initial/proxy composition: "
        f"{spat_record.evidence_provenance.get('founder_composition')}; "
        f"{spat_record.evidence_provenance.get('patch_type_supply_proxy')}."
    )
    b4_context = spat_record.details["b4_coupled_layer2_context"]
    b4_context_line = (
        "- Committed coupled B4 context: "
        f"{b4_context['both_horizon_reached_pairs']} of {b4_context['paired_seed_count']} paired seeds reached 48 h, "
        f"but `hdf5_outputs_present={b4_context['hdf5_outputs_present']}` and the committed sidecars contain no z-resolved live-agent positions, so they cannot score SPAT-08 through the required microscopy operators."
    )
    qpcr_record = next(record for record in records if record.target_id == "MUC-QPCR-01")
    lines.extend(
        [
            "## Execution and conversion provenance",
            "",
            "- Locked pins explicit in every newly generated input: `metabolism.yield_carbon=3.18`, `metabolism.acid_inhibition_enabled=false`, `metabolism.acid_inhibition_Ki=2.0`, `layer3.reattach_p0=5e-4`, `layer2.bloom_factor=100`, `layer2.live_physics_mode=inherit`, and `layer2.live_oxygen_preset=tissue_robin_healthy`.",
            "- Every new input passed `experiments/campaign_numerics.py::pin_and_validate_campaign_numerics` fail-closed validation.",
            "- Layer-3 evidence: 20 seeds, `human_mri`, 72 h endpoint, no purge, 400 tabulated patches per region, terminal 66-72 h median per seed and region; configured total_time is one 60 s step past the endpoint so the exact 72 h row is emitted. The terminal median is used rather than a single final sample because synchronized division waves make final-step densities phase-dependent.",
            "- Layer-3 engine scope limitation: `metabolism.acid_inhibition_enabled=false` is explicit in every input but is inert in the non-live chain because `LumenCompartment` applies undissociated-acetate inhibition unconditionally with the pinned Ki and configured acid_inhibition_max. C++ correction is outside ADV-015 scope, so mucosal rows are engine-of-record locked-input measurements, not a clean acid-inhibition-off counterfactual.",
            "- Layer-3 reattachment scope limitation: external chain reattachment attempts call `MucusSegment::try_deposit` directly, so the tabulated layer2 `reattach_prob_per_transit` and establishment probabilities govern local pool recycling rather than those external deposits.",
            format_host_preset_line(qpcr_record),
            format_layer3_numerics_line(qpcr_record),
            format_patch_grid_caveat_line(qpcr_record),
            format_regional_terminal_state_line(qpcr_record),
            spat_execution_line,
            spat_founder_line,
            b4_context_line,
            "- Raw HDF5 restart snapshots were used only as transient extraction artifacts and deleted immediately after operator extraction. No raw HDF5 file is part of the deliverable.",
            "- `ConversionProvenance` chains are embedded verbatim in both CSV and JSON score outputs for every target, including explicit numerator/denominator mismatch assumptions.",
        ]
    )
    text = "\n".join(lines) + "\n"
    if "$" in text:
        raise RuntimeError("markdown readout contains a forbidden dollar sign")
    return text


def render_record_section(record: ScoreRecord) -> list[str]:
    lines = [
        f"### {record.target_id}",
        "",
        f"**Verdict: {record.verdict}**",
        "",
        f"- Empirical target: {record.empirical_target} ({record.empirical_unit}); {record.empirical_reference}.",
        f"- Observed median [IQR]: {fmt_interval(record)} across n={record.n_replicates} replicates.",
        f"- Discrepancy: {fmt_num(record.discrepancy)} {record.discrepancy_unit}.",
        f"- Scope/protocol caveat: {record.scope_protocol_caveat}",
        f"- Notes: {record.notes}",
    ]
    details = record.details
    if record.target_id == "COL-04":
        arms = details["arm_stats"]
        lines.append("- Locked paired tail contrasts:")
        for arm in ("eff1pM", "eff3nM", "eff44p3nM", "nutrient_hetero60"):
            stats = arms[arm]
            lines.append(
                f"  - `{arm}`: median {fmt_num(stats['median_decades'])} decades, IQR [{fmt_num(stats['q1_decades'])}, {fmt_num(stats['q3_decades'])}], positive seeds {stats['positive_seed_fraction']:.2%}."
            )
        friedman = details["friedman_dose_response"]
        lines.append(
            f"- Friedman dose-response across eff1pM/eff3nM/eff44p3nM: statistic {fmt_num(friedman['statistic'])}, p {fmt_num(friedman['p_value'])}."
        )
    elif record.target_id in {"MUC-QPCR-02", "MUC-QPCR-03"}:
        gradient = details["left_right_gradient"]
        lines.extend(
            [
                f"- Model left/right terminal-density ratio: median {fmt_num(gradient['model_left_to_right_density_ratio_median'])}, IQR [{fmt_num(gradient['model_left_to_right_density_ratio_q1'])}, {fmt_num(gradient['model_left_to_right_density_ratio_q3'])}]; Lyra mean-implied ratio {fmt_num(gradient['lyra_left_to_right_ratio_from_means'])}.",
                f"- Raw-copy sensitivity before operon correction: median {fmt_num(details['raw_copy_log10_median'])} log10 16S copies/g; the scored estimand divides those copies by 7 operons/genome because Lyra's Methods state that genome equivalents account for genome size and 16S rDNA copy number.",
            ]
        )
    elif record.target_id == "MUC-16S-05":
        lines.append(
            f"- Depth-blind strata ratio by seed: {', '.join(fmt_num(v) for v in details['superficial_to_deep_ratio_by_seed'])}."
        )
    elif record.target_id == "SPAT-08":
        lines.extend(
            [
                f"- Observed outer/inner log2FC median: {fmt_num(details['observed_log2fc_outer_vs_inner_median'])}; target +4.87; log2FC shortfall {fmt_num(details['log2fc_shortfall'])}.",
                f"- Alive final cells by seed: {details['alive_counts_by_seed']}; seeds with focal cells in both strata: {details['paired_strata_seed_count']} of {len(details['alive_counts_by_seed'])}.",
                f"- Reached time by seed: {[round(v, 3) for v in details['reached_time_h_by_seed']]} h versus requested {fmt_num(details['requested_time_h'])} h; termination causes: {details['termination_cause_by_seed']}.",
                f"- Oxygen negative-concentration excursion events by seed: {details['oxygen_negative_excursion_events_by_seed']}.",
                f"- Optical detected objects by seed: {details['total_detected_objects_by_seed']}; synthetic total-flora denominator by seed: {details['synthetic_total_flora_cells_by_seed']}.",
                f"- Nominal outer-direction seed fraction before evidence-sufficiency screening: {details['nominal_outer_direction_seed_fraction']:.2%}.",
                f"- Secondary crypt/exposed density ratios by seed (not the Duncan estimand): {[fmt_num(v) for v in details['crypt_to_exposed_density_ratio_by_seed']]}.",
            ]
        )
    lines.append("")
    return lines


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute-layer3", action="store_true", help="run the 20-seed Layer-3 evidence ensemble")
    parser.add_argument("--execute-spat08", action="store_true", help="run the 5-seed spatial evidence ensemble")
    parser.add_argument("--execute-all", action="store_true", help="run all local CPU evidence ensembles")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    execute_layer3 = args.execute_layer3 or args.execute_all
    execute_spat = args.execute_spat08 or args.execute_all
    if execute_layer3:
        execute_layer3_evidence()
    if execute_spat:
        execute_spatial_evidence()
    records = make_score_records()
    write_score_outputs(records)
    print(f"[adv015] wrote {SCORES_CSV.relative_to(REPO)}")
    print(f"[adv015] wrote {SCORES_JSON.relative_to(REPO)}")
    print(f"[adv015] wrote {READOUT_MD.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
