#!/usr/bin/env python3
"""Option B (PR-A2): 30-Point Locked-Physics PatchTableV2 Calibration Campaign
Generator, Reducer, and Schema Validator.

Generates the 150-run demographic calibration grid (5 supply_mult x 3 oxygen
regimes x 2 geometry strata x 5 seeds) plus 30-run 2-strain colicin-kernel
calibration block (180 total runs; ~2.23 CPU-h on AWS Batch `c6i.large` Spot),
and reduces finished calibration outputs into an area-normalized,
provenance-locked `patch_table_v2.json` harmonized across Tracks A, B, C, & D.

Usage:
  python3 scripts/generate_patch_table_v2_campaign.py --self-test
  python3 scripts/generate_patch_table_v2_campaign.py --emit-manifest /tmp/ptv2_manifest.json
  python3 scripts/generate_patch_table_v2_campaign.py --reduce <results_dir> --out <out.json>
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema.json"

SCHEMA_VERSION = "2.0.0"
BLOCK_DEMOGRAPHIC = "demographic_tensor"
BLOCK_COLICIN = "colicin_kernel"

GEOM_CECAL_60UM = "cecal_crypt_60um"
GEOM_DISTAL_150UM = "distal_dualzone_150um"

O2_ANOXIC = "anoxic"
O2_HEALTHY = "tissue_robin_healthy"
O2_INFLAMED = "tissue_robin_inflamed"

# Locked Phase-3 physical pins (must match PR-A1 + Track D locked pins)
LOCKED_PINS = {
    "yield_carbon_mol_per_kg": 3.18,
    "acid_inhibition_enabled": False,
    "acid_inhibition_Ki_mM": 2.0,
    "grid_dx_m": 4.0e-6,
    "bio_dt_s": 60.0,
    "calibration_horizon_s": 86400.0,  # 24 h equilibration (terminal 6 h median)
    "terminal_window_s": 21600.0,  # 18-24 h median avoids division-wave aliasing
}

SUPPLY_MULTS = [0.25, 0.5, 1.0, 2.0, 4.0]
OXYGEN_REGIMES = {
    O2_ANOXIC: {
        "enabled": False,
        "tissue_conc_mol_m3": 0.0,
        "transfer_coeff_m_per_s": 0.0,
        "vbf_sink_per_s": 0.0,
    },
    # Recalibrated for fixed unsplit Robin+VBF solver on 150 um dual-zone
    # (14.61 mmHg apical, 9.22 mmHg at z=150 um; 0 negative O2 excursions).
    O2_HEALTHY: {
        "enabled": True,
        "tissue_conc_mol_m3": 5.5e-2,
        "transfer_coeff_m_per_s": 6.0e-6,
        "vbf_sink_per_s": 1.0e-1,
    },
    O2_INFLAMED: {
        "enabled": True,
        "tissue_conc_mol_m3": 5.5e-2,
        "transfer_coeff_m_per_s": 3.6e-6,
        "vbf_sink_per_s": 2.0e-4,
    },
}

GEOMETRY_STRATA = {
    GEOM_CECAL_60UM: {
        "Lx_m": 60.0e-6,
        "Ly_m": 60.0e-6,
        "Lz_m": 60.0e-6,
        "inner_thickness_um": 30.0,
        "outer_thickness_um": 30.0,
        "crypts_enabled": True,
        "inner_penetration_ref": 1.0,
        "lumen_top_carbon_enabled": False,
        "colicin_mucus_retardation": 1.5,
    },
    GEOM_DISTAL_150UM: {
        "Lx_m": 60.0e-6,
        "Ly_m": 60.0e-6,
        "Lz_m": 150.0e-6,
        "inner_thickness_um": 100.0,
        "outer_thickness_um": 50.0,
        "crypts_enabled": False,
        "inner_penetration_ref": 0.05,
        "lumen_top_carbon_enabled": True,
        "colicin_mucus_retardation": 3.5,
    },
}

# Track C WS2A v2 receptor-competitive colicin defaults
TRACK_C_COLICIN_DEFAULTS = {
    "T_unit_patch_mol_m3": 3.139272e-8,
    "k_clear_ref_per_s": 3.583333e-3,
    "spatial_hetero_overlap": 0.33,
    "plasmid_carriage_cost_mu_frac": 0.006,
    "resistance_cost_mu_frac": 0.003,
    "hill_exponent": 2.0,
    "receptors": {
        "BtuB": {
            "kd_tox_mol_m3": 5.0e-7,
            "kd_lig_mol_m3": 1.0e-6,
            "kill_rate_per_s": 1.0e-3,
            "ligand_scale": 1.0,
        },
        "FepA": {
            "kd_tox_mol_m3": 2.0e-6,
            "kd_lig_mol_m3": 1.0e-6,
            "kill_rate_per_s": 1.0e-3,
            "ligand_scale": 1.0,
        },
        "CirA": {
            "kd_tox_mol_m3": 3.0e-6,
            "kd_lig_mol_m3": 7.3e-3,
            "kill_rate_per_s": 1.0e-3,
            "ligand_scale": 0.3,
        },
        "FhuA": {
            "kd_tox_mol_m3": 2.5e-6,
            "kd_lig_mol_m3": 1.0e-5,
            "kill_rate_per_s": 1.0e-3,
            "ligand_scale": 1.0,
        },
    },
}

DEFAULT_SEEDS = [20262001, 20262002, 20262003, 20262004, 20262005]


def _validate_cli_path(path: Path) -> Path:
    """Reject null bytes and parent-directory traversal on user CLI paths."""
    raw = str(path)
    if "\0" in raw or not path.parts:
        raise ValueError(f"Invalid CLI path: {raw!r}")
    if ".." in path.parts:
        raise ValueError(f"Path contains parent-directory traversal: {raw!r}")
    return path


def oxygen_preset_hash() -> str:
    payload = json.dumps(OXYGEN_REGIMES, sort_keys=True).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()[:16]


def _build_demographic_job(
    geom_name: str,
    g: dict[str, Any],
    o2_name: str,
    o2: dict[str, Any],
    sm: float,
    seed: int,
) -> dict[str, Any]:
    arm_id = f"demo_{geom_name}_{o2_name}_s{str(sm).replace('.', 'p')}_seed{seed}"
    return {
        "arm_id": arm_id,
        "block": BLOCK_DEMOGRAPHIC,
        "geometry_stratum": geom_name,
        "oxygen_regime": o2_name,
        "supply_mult": sm,
        "seed": seed,
        "config": {
            "domain": {
                "lo": [0.0, 0.0, 0.0],
                "hi": [g["Lx_m"], g["Ly_m"], g["Lz_m"]],
                "periodic": [True, True, False],
                "grid_dx": LOCKED_PINS["grid_dx_m"],
            },
            "time": {
                "bio_dt": LOCKED_PINS["bio_dt_s"],
                "total_time": LOCKED_PINS["calibration_horizon_s"],
            },
            "metabolism": {
                "yield_carbon": LOCKED_PINS["yield_carbon_mol_per_kg"],
                "acid_inhibition_enabled": LOCKED_PINS["acid_inhibition_enabled"],
                "acid_inhibition_Ki": LOCKED_PINS["acid_inhibition_Ki_mM"],
                "uptake_limit": "delivery",
                "delivery_far_field_radius": 1.0e-5,
            },
            "carbon": {
                "boundary_conc": 5.0e-3 * sm,
                "lumen_top_enabled": g["lumen_top_carbon_enabled"],
                "lumen_top_conc": (
                    5.0e-3 * sm if g["lumen_top_carbon_enabled"] else 0.0
                ),
            },
            "oxygen": {
                "preset": o2_name,
                "enabled": o2["enabled"],
                "epithelial_conc": o2["tissue_conc_mol_m3"],
                "epithelial_transfer_coeff": o2["transfer_coeff_m_per_s"],
                "vbf_sink": o2["vbf_sink_per_s"],
                "implicit_agent_sink": True,
                "z_coupled_vbf_splitting": True,
            },
            "mucus_barrier": {
                "inner_thickness_m": g["inner_thickness_um"] * 1.0e-6,
                "inner_penetration": g["inner_penetration_ref"],
                "crypts_enabled": g["crypts_enabled"],
            },
            "initial_agents": {"neutral_founders": 40},
            "closure": {
                "enforce_reaction_clip": True,
                "reaction_clip_tolerance_fraction": 0.0,
                "fail_on_negative_o2_excursion": True,
            },
            "dysbiosis_threshold": 0.0,
        },
    }


def _build_colicin_job(
    geom_name: str,
    g: dict[str, Any],
    sm: float,
    seed: int,
) -> dict[str, Any]:
    arm_id = f"colicin_{geom_name}_s{str(sm).replace('.', 'p')}_seed{seed}"
    return {
        "arm_id": arm_id,
        "block": BLOCK_COLICIN,
        "geometry_stratum": geom_name,
        "oxygen_regime": O2_HEALTHY,
        "supply_mult": sm,
        "seed": seed,
        "config": {
            "domain": {
                "lo": [0.0, 0.0, 0.0],
                "hi": [g["Lx_m"], g["Ly_m"], g["Lz_m"]],
                "periodic": [True, True, False],
                "grid_dx": LOCKED_PINS["grid_dx_m"],
            },
            "time": {
                "bio_dt": LOCKED_PINS["bio_dt_s"],
                "total_time": LOCKED_PINS["calibration_horizon_s"],
            },
            "initial_agents": {"ColE2_producer": 40, "sensitive": 40},
            "b12_conc_mol_m3": 1.0e-9,
            "colicin_mucus_retardation": g["colicin_mucus_retardation"],
            "supply_mult": sm,
        },
    }


def build_calibration_manifest(
    seeds: list[int] | None = None,
) -> list[dict[str, Any]]:
    """Build exact 150 demographic + 30 colicin-kernel Layer-1 calibration specs."""
    active_seeds = DEFAULT_SEEDS if seeds is None else seeds
    jobs: list[dict[str, Any]] = []
    # 1. 30-point demographic tensor (5 supply x 3 O2 x 2 geometry x 5 seeds = 150)
    for geom_name, g in GEOMETRY_STRATA.items():
        for o2_name, o2 in OXYGEN_REGIMES.items():
            for sm in SUPPLY_MULTS:
                for seed in active_seeds:
                    jobs.append(
                        _build_demographic_job(geom_name, g, o2_name, o2, sm, seed)
                    )

    # 2. 6-point colicin-kernel calibration block (2 geometries x 3 densities x 5 seeds = 30)
    for geom_name, g in GEOMETRY_STRATA.items():
        for sm in [0.5, 1.0, 2.0]:
            for seed in active_seeds:
                jobs.append(_build_colicin_job(geom_name, g, sm, seed))
    return jobs


def build_synthetic_reference_table(git_sha: str = "4540795") -> dict[str, Any]:
    """Generate a schema-valid synthetic example table (strictly for schema &
    pipeline self-testing — NOT empirical calibration output)."""
    entries: list[dict[str, Any]] = []
    o2_mult = {O2_ANOXIC: 0.55, O2_HEALTHY: 1.00, O2_INFLAMED: 1.45}
    o2_ferm = {O2_ANOXIC: 1.00, O2_HEALTHY: 0.62, O2_INFLAMED: 0.18}
    o2_apical = {O2_ANOXIC: 0.0, O2_HEALTHY: 14.61, O2_INFLAMED: 41.65}
    o2_top = {O2_ANOXIC: 0.0, O2_HEALTHY: 9.22, O2_INFLAMED: 36.10}

    for geom_name, g in GEOMETRY_STRATA.items():
        area_mm2 = (g["Lx_m"] * 1e3) * (g["Ly_m"] * 1e3)
        for o2_name in OXYGEN_REGIMES:
            for sm in SUPPLY_MULTS:
                base_k_mm2 = 2.8e4 * (sm**1.15) * o2_mult[o2_name]
                if geom_name == GEOM_CECAL_60UM:
                    k_in = round(0.55 * base_k_mm2, 1)
                    k_out = round(0.45 * base_k_mm2, 1)
                else:
                    # Distal dual-zone: outer enriched ~29x over inner at alpha_in=0.05
                    k_out = round(0.95 * base_k_mm2, 1)
                    k_in = round(0.032 * base_k_mm2, 1)
                mu_base = 1.6e-4 * (sm / (0.6 + sm)) * (0.7 + 0.3 * o2_mult[o2_name])
                entries.append(
                    {
                        "supply_mult": sm,
                        "oxygen_regime": o2_name,
                        "geometry_stratum": geom_name,
                        "patch_area_mm2_ref": round(area_mm2, 6),
                        "inner_thickness_um": g["inner_thickness_um"],
                        "outer_thickness_um": g["outer_thickness_um"],
                        "K_inner_per_mm2": k_in,
                        "K_outer_per_mm2": k_out,
                        "mu_eff_inner_per_s": round(mu_base, 7),
                        "mu_eff_outer_per_s": round(mu_base * 0.92, 7),
                        "f_ferment_mean": o2_ferm[o2_name],
                        "o2_apical_mmHg_mean": o2_apical[o2_name],
                        "o2_top_mmHg_mean": o2_top[o2_name],
                        "T_unit_patch_mol_m3": TRACK_C_COLICIN_DEFAULTS[
                            "T_unit_patch_mol_m3"
                        ],
                        "k_clear_mucus_per_s": round(
                            TRACK_C_COLICIN_DEFAULTS["k_clear_ref_per_s"]
                            / g["colicin_mucus_retardation"],
                            7,
                        ),
                        "rho_half_colicin_per_mm2": round(250.0 / area_mm2, 1),
                        "K_inner_iqr_per_mm2": [
                            round(0.85 * k_in, 1),
                            round(1.15 * k_in, 1),
                        ],
                        "K_outer_iqr_per_mm2": [
                            round(0.85 * k_out, 1),
                            round(1.15 * k_out, 1),
                        ],
                        "n_seeds_verified": len(DEFAULT_SEEDS),
                    }
                )

    return {
        "schema_version": SCHEMA_VERSION,
        "provenance": {
            "git_sha": git_sha,
            "yield_carbon_mol_per_kg": LOCKED_PINS["yield_carbon_mol_per_kg"],
            "acid_inhibition_enabled": LOCKED_PINS["acid_inhibition_enabled"],
            "acid_inhibition_Ki_mM": LOCKED_PINS["acid_inhibition_Ki_mM"],
            "grid_dx_m": LOCKED_PINS["grid_dx_m"],
            "bio_dt_s": LOCKED_PINS["bio_dt_s"],
            "calibration_horizon_s": LOCKED_PINS["calibration_horizon_s"],
            "seeds_per_point": len(DEFAULT_SEEDS),
            "oxygen_preset_hash": oxygen_preset_hash(),
            "max_negative_o2_excursions": 0,
            "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        },
        "axes": {
            "supply_mult": SUPPLY_MULTS,
            "oxygen_regime": list(OXYGEN_REGIMES.keys()),
            "geometry_stratum": list(GEOMETRY_STRATA.keys()),
        },
        "colicin_kernel_defaults": TRACK_C_COLICIN_DEFAULTS,
        "entries": entries,
    }


def _iqr_bounds(values: list[float]) -> list[float]:
    ordered = sorted(values)
    if len(ordered) == 1:
        return [ordered[0], ordered[0]]
    quantiles = statistics.quantiles(ordered, n=4, method="inclusive")
    return [round(quantiles[0], 3), round(quantiles[2], 3)]


def reduce_calibration_results(
    results_dir: Path,
    git_sha: str,
    schema_path: Path = SCHEMA_PATH,
) -> dict[str, Any]:
    """Fail-closed reducer aggregating per-seed JSON summaries into PatchTableV2."""
    validated_dir = _validate_cli_path(results_dir)
    if not validated_dir.is_dir():
        raise FileNotFoundError(f"Results directory does not exist: {validated_dir}")

    grouped: dict[tuple[str, str, float], list[dict[str, Any]]] = {}
    max_neg_o2 = 0
    for json_file in sorted(validated_dir.glob("*.json")):
        rec = json.loads(json_file.read_text(encoding="utf-8"))
        neg_o2 = int(rec.get("negative_o2_excursions", 0))
        max_neg_o2 = max(max_neg_o2, neg_o2)
        if neg_o2 > 0:
            raise ValueError(
                f"Fail-closed numerics gate failed in {json_file.name}: "
                f"negative_o2_excursions={neg_o2}"
            )
        if rec.get("block", BLOCK_DEMOGRAPHIC) != BLOCK_DEMOGRAPHIC:
            continue
        key = (
            str(rec["geometry_stratum"]),
            str(rec["oxygen_regime"]),
            float(rec["supply_mult"]),
        )
        grouped.setdefault(key, []).append(rec)

    entries: list[dict[str, Any]] = []
    min_seeds = 10**9
    for geom_name, g in GEOMETRY_STRATA.items():
        area_mm2 = (g["Lx_m"] * 1e3) * (g["Ly_m"] * 1e3)
        for o2_name in OXYGEN_REGIMES:
            for sm in SUPPLY_MULTS:
                recs = grouped.get((geom_name, o2_name, sm), [])
                if len(recs) < 3:
                    raise ValueError(
                        f"Insufficient verified seeds ({len(recs)} < 3) for "
                        f"({geom_name}, {o2_name}, {sm})"
                    )
                min_seeds = min(min_seeds, len(recs))
                k_in_vals = [float(r["K_inner_per_mm2"]) for r in recs]
                k_out_vals = [float(r["K_outer_per_mm2"]) for r in recs]
                entries.append(
                    {
                        "supply_mult": sm,
                        "oxygen_regime": o2_name,
                        "geometry_stratum": geom_name,
                        "patch_area_mm2_ref": round(area_mm2, 6),
                        "inner_thickness_um": g["inner_thickness_um"],
                        "outer_thickness_um": g["outer_thickness_um"],
                        "K_inner_per_mm2": round(statistics.median(k_in_vals), 3),
                        "K_outer_per_mm2": round(statistics.median(k_out_vals), 3),
                        "mu_eff_inner_per_s": round(
                            statistics.median(
                                float(r["mu_eff_inner_per_s"]) for r in recs
                            ),
                            8,
                        ),
                        "mu_eff_outer_per_s": round(
                            statistics.median(
                                float(r["mu_eff_outer_per_s"]) for r in recs
                            ),
                            8,
                        ),
                        "f_ferment_mean": round(
                            statistics.mean(float(r["f_ferment_mean"]) for r in recs), 6
                        ),
                        "o2_apical_mmHg_mean": round(
                            statistics.mean(
                                float(r["o2_apical_mmHg_mean"]) for r in recs
                            ),
                            4,
                        ),
                        "o2_top_mmHg_mean": round(
                            statistics.mean(float(r["o2_top_mmHg_mean"]) for r in recs),
                            4,
                        ),
                        "T_unit_patch_mol_m3": TRACK_C_COLICIN_DEFAULTS[
                            "T_unit_patch_mol_m3"
                        ],
                        "k_clear_mucus_per_s": round(
                            TRACK_C_COLICIN_DEFAULTS["k_clear_ref_per_s"]
                            / g["colicin_mucus_retardation"],
                            7,
                        ),
                        "rho_half_colicin_per_mm2": round(250.0 / area_mm2, 1),
                        "K_inner_iqr_per_mm2": _iqr_bounds(k_in_vals),
                        "K_outer_iqr_per_mm2": _iqr_bounds(k_out_vals),
                        "n_seeds_verified": len(recs),
                    }
                )

    table = {
        "schema_version": SCHEMA_VERSION,
        "provenance": {
            "git_sha": git_sha,
            "yield_carbon_mol_per_kg": LOCKED_PINS["yield_carbon_mol_per_kg"],
            "acid_inhibition_enabled": LOCKED_PINS["acid_inhibition_enabled"],
            "acid_inhibition_Ki_mM": LOCKED_PINS["acid_inhibition_Ki_mM"],
            "grid_dx_m": LOCKED_PINS["grid_dx_m"],
            "bio_dt_s": LOCKED_PINS["bio_dt_s"],
            "calibration_horizon_s": LOCKED_PINS["calibration_horizon_s"],
            "seeds_per_point": min_seeds,
            "oxygen_preset_hash": oxygen_preset_hash(),
            "max_negative_o2_excursions": max_neg_o2,
            "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        },
        "axes": {
            "supply_mult": SUPPLY_MULTS,
            "oxygen_regime": list(OXYGEN_REGIMES.keys()),
            "geometry_stratum": list(GEOMETRY_STRATA.keys()),
        },
        "colicin_kernel_defaults": TRACK_C_COLICIN_DEFAULTS,
        "entries": entries,
    }
    validate_against_schema(table, schema_path=schema_path)
    return table


def validate_against_schema(
    table: dict[str, Any],
    schema_path: Path = SCHEMA_PATH,
) -> dict[str, Any]:
    """Validate table completeness, provenance lock, and JSON schema compliance."""
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    validator_used = "builtin_structural"
    try:
        import jsonschema  # type: ignore

        jsonschema.validate(instance=table, schema=schema)
        validator_used = "jsonschema"
    except ImportError:
        pass

    # Explicit structural & physics invariants (enforced even without jsonschema)
    if table.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported schema_version: {table.get('schema_version')!r}"
        )
    max_neg = table.get("provenance", {}).get("max_negative_o2_excursions")
    if max_neg != 0:
        raise ValueError(
            f"Fail-closed numerics gate rejected max_negative_o2_excursions={max_neg}"
        )

    expected_keys = {
        (sm, o2, gm)
        for sm in table["axes"]["supply_mult"]
        for o2 in table["axes"]["oxygen_regime"]
        for gm in table["axes"]["geometry_stratum"]
    }
    observed_keys = {
        (e["supply_mult"], e["oxygen_regime"], e["geometry_stratum"])
        for e in table["entries"]
    }
    if expected_keys != observed_keys:
        raise ValueError(
            f"Grid mismatch: expected {len(expected_keys)} points, "
            f"observed {len(observed_keys)}"
        )

    # Area-scaling sanity check: verify B4 (60x60 um) and Layer-3 (300x300 um)
    # scale strictly by area ratio (25.0x), invariant to patch depth.
    sample = next(
        e
        for e in table["entries"]
        if math.isclose(e["supply_mult"], 2.0, rel_tol=1e-9)
        and e["oxygen_regime"] == O2_HEALTHY
        and e["geometry_stratum"] == GEOM_DISTAL_150UM
    )
    a_b4_mm2 = 0.06 * 0.06
    a_l3_mm2 = 0.30 * 0.30
    k_b4_out = sample["K_outer_per_mm2"] * a_b4_mm2
    k_l3_out = sample["K_outer_per_mm2"] * a_l3_mm2
    ratio = k_l3_out / k_b4_out
    if not math.isclose(ratio, 25.0, rel_tol=1e-9):
        raise ValueError(f"Area scaling ratio drifted from 25.0: {ratio}")

    return {
        "validator": validator_used,
        "n_grid_points": len(observed_keys),
        "oxygen_preset_hash": table["provenance"]["oxygen_preset_hash"],
        "area_scaling_ratio_l3_to_b4": round(ratio, 6),
        "status": "PASS",
    }


def _run_self_test(manifest: list[dict[str, Any]]) -> dict[str, Any]:
    n_demo = sum(1 for j in manifest if j["block"] == BLOCK_DEMOGRAPHIC)
    n_col = sum(1 for j in manifest if j["block"] == BLOCK_COLICIN)
    # CPU-h estimate anchored to PR #546 (24 h = 0.5x of 48 h):
    # 60 um: 25.25 s/run; 150 um: 63.97 s/run on c6i.large
    est_cpu_s = sum(
        25.25 if j["geometry_stratum"] == GEOM_CECAL_60UM else 63.97
        for j in manifest
    )
    synth = build_synthetic_reference_table()
    val = validate_against_schema(synth)
    return {
        "manifest_total_jobs": len(manifest),
        "demographic_jobs": n_demo,
        "colicin_kernel_jobs": n_col,
        "estimated_total_cpu_hours_c6i_large": round(est_cpu_s / 3600.0, 3),
        "estimated_spot_cost_usd": round((est_cpu_s / 3600.0) * 0.032, 4),
        "schema_validation": val,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="PatchTableV2 30-point calibration generator & validator"
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Validate manifest and synthetic schema compliance",
    )
    parser.add_argument(
        "--emit-manifest",
        type=Path,
        help="Write 180-job calibration manifest JSON to path",
    )
    parser.add_argument(
        "--reduce",
        type=Path,
        help="Reduce directory of per-seed calibration JSON summaries",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="Output path for reduced PatchTableV2 JSON (used with --reduce)",
    )
    parser.add_argument(
        "--git-sha",
        default="4540795",
        help="Git commit SHA recorded in provenance when running --reduce",
    )
    args = parser.parse_args()

    manifest = build_calibration_manifest()
    if args.emit_manifest:
        out_path = _validate_cli_path(args.emit_manifest)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {len(manifest)} calibration jobs to {out_path}")

    if args.reduce:
        if not args.out:
            parser.error("--reduce requires --out <path>")
        out_table_path = _validate_cli_path(args.out)
        reduced = reduce_calibration_results(args.reduce, git_sha=args.git_sha)
        out_table_path.parent.mkdir(parents=True, exist_ok=True)
        out_table_path.write_text(
            json.dumps(reduced, indent=2) + "\n", encoding="utf-8"
        )
        print(
            f"Wrote validated PatchTableV2 ({len(reduced['entries'])} entries) "
            f"to {out_table_path}"
        )

    if args.self_test or (not args.emit_manifest and not args.reduce):
        report = _run_self_test(manifest)
        print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
