#!/usr/bin/env python3
"""Design constants and config builders for the Spec 14 prophage factorial.

The builders are experiment-only: they never alter shipped C++ defaults.  B12 is
an explicit effective-free-ligand shielding axis, with growth coupling disabled
so 1 pM arms do not confound receptor shielding with auxotrophic growth arrest.
"""
from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from adv023_physics_canary.physics_pins import (
    apply_locked_physics_pins,
    validate_locked_physics_pins,
)
from campaign_numerics import validate_campaign_numerics

QSSA_USE_FMM_KEY = "qssa.use_fmm"
INITIAL_Z_MAX_KEY = "initial_population.z_max"
CULTURE_DILUTION_KEY = "culture.dilution_rate"
CARBON_BOUNDARY_KEY = "carbon.boundary_conc"
CARBON_EPITHELIAL_TRANSFER_KEY = "carbon.epithelial_transfer_coeff"
TARGET_BATCH_INSTANCE_TYPE = "g5.2xlarge"

# Explicit locked-physics operating points for replacement campaigns.  The
# vitro point is the ADV-023 bounded calibration winner: it preserves the
# original 1.0e-2 mol/m^3 feed but raises continuous dilution to 0.6 h^-1 so
# null, active-ColE2, and kill-null arms remain below the 1e10 cells/mL
# dysbiosis guard through a 24 h stress horizon while retaining positive
# colicin mortality and prophage induction.  The core vitro assay itself keeps
# its shorter mechanistic horizon; the 24 h calibration horizon is a stricter
# censoring stress test, not a change of the core endpoint.
VITRO_CALIBRATED_OPERATING_POINT = {
    "name": "vitro_calibrated_locked_feed10_dil0p6",
    "carbon_feed_mol_m3": 1.0e-2,
    "dilution_per_h": 0.6,
    "calibration_horizon_s": 86400.0,
    "calibration_record": "experiments/adv023_vitro_calibration/VITRO_OPERATING_POINT.md",
    "target_batch_instance_type": TARGET_BATCH_INSTANCE_TYPE,
}
VIVO_REANCHORED_OPERATING_POINT = {
    "name": "vivo_reanchored_locked_y6p36x",
    # The original finite-transfer operating coefficient was calibrated under
    # yield_carbon=0.5.  Multiplying it by the locked yield ratio 3.18/0.5
    # preserves the carbon-delivery flux needed for the same biomass potential.
    "epithelial_transfer_coeff_m_per_s": 8.55102e-7,
    "unreanchored_transfer_coeff_m_per_s": 1.3445e-7,
    "yield_reanchor_ratio": 3.18 / 0.5,
    "target_batch_instance_type": TARGET_BATCH_INSTANCE_TYPE,
}

# Legacy defaults remain the backward-compatible builder contract used by the
# original v1 harness and its design-contract tests.  Prophage Core v2 opts in
# explicitly to the calibrated/re-anchored points above rather than relying on
# a silent global default change.
VITRO_LEGACY_OPERATING_POINT = {
    "name": "vitro_legacy_feed10_dil0p4",
    "carbon_feed_mol_m3": 1.0e-2,
    "dilution_per_h": 0.4,
    "target_batch_instance_type": TARGET_BATCH_INSTANCE_TYPE,
}
VIVO_LEGACY_OPERATING_POINT = {
    "name": "vivo_legacy_unreanchored_y0p5",
    "epithelial_transfer_coeff_m_per_s": 1.3445e-7,
    "target_batch_instance_type": TARGET_BATCH_INSTANCE_TYPE,
}
OPERATING_POINT_VERSIONS = {
    "legacy": {
        "vitro": VITRO_LEGACY_OPERATING_POINT,
        "vivo": VIVO_LEGACY_OPERATING_POINT,
    },
    "v2_locked": {
        "vitro": VITRO_CALIBRATED_OPERATING_POINT,
        "vivo": VIVO_REANCHORED_OPERATING_POINT,
    },
}

B12_LEVELS = {
    "1pM": 1.0e-9,   # mol/m^3 effective free ligand
    "1uM": 1.0e-3,   # mol/m^3 effective free ligand; numerical shipped bulk pool
}

COMMUNITY_CONTEXTS = {
    "human_commensal": {
        "lysogen_prevalence_init": 0.8,
        "active_inducible_fraction": 0.375,
        "k_spont": 1.2e-7,
        "k_max_damage": 1.0e-3,
        "host_regime_class": "human_community_context",
        "mouse_niche_regime": "not_applicable_human_community",
        "vbf_density": 1.0e11,
        "niche_density_modeling": "complex_community_background_VBF",
    },
    "murine_monoxenic": {
        "lysogen_prevalence_init": 1.0,
        "active_inducible_fraction": 1.0,
        "k_spont": 2.0e-6,
        "k_max_damage": 2.0e-3,
        "host_regime_class": "germfree_dixenic_mechanistic",
        "mouse_niche_regime": "germfree_monoxenic_dixenic_mechanistic",
        "vbf_density": 0.0,
        "niche_density_modeling": "no_complex_background_VBF_in_mechanistic_mono_dixenic_template",
    },
    # Template-only niche-density expansion contexts. They are intentionally
    # not part of the default mechanistic factorial and must never be merged
    # with germ-free/dixenic arms in analysis.
    "murine_streptomycin_spf": {
        "lysogen_prevalence_init": 1.0,
        "active_inducible_fraction": 1.0,
        "k_spont": 2.0e-6,
        "k_max_damage": 2.0e-3,
        "host_regime_class": "streptomycin_spf_niche_expansion",
        "mouse_niche_regime": "streptomycin_spf_niche_expansion",
        "vbf_density": 1.0e9,
        "niche_density_modeling": "template_only_reduced_complex_background_VBF_unvalidated_niche_proxy",
    },
    "murine_conventional_spf": {
        "lysogen_prevalence_init": 1.0,
        "active_inducible_fraction": 1.0,
        "k_spont": 2.0e-6,
        "k_max_damage": 2.0e-3,
        "host_regime_class": "conventional_spf_niche",
        "mouse_niche_regime": "conventional_spf_niche",
        "vbf_density": 1.0e11,
        "niche_density_modeling": "template_only_complex_background_VBF_unvalidated_niche_proxy",
    },
}

PRODUCER_STATES = {
    "susceptible": {
        "lysogen_prevalence": 0.0,
        "active_inducible_fraction": 0.0,
        "state_modeling": "no_prophage_immunity",
    },
    "inducible_lysogen": {
        "lysogen_prevalence": 1.0,
        "active_inducible_fraction": 1.0,
        "state_modeling": "has_prophage_immunity_and_inducible_prophage",
    },
    "cryptic_only": {
        "lysogen_prevalence": 1.0,
        "active_inducible_fraction": 0.0,
        "state_modeling": "cryptic_prophage_superinfection_immune_not_inducible",
    },
    # There is no independent non-prophage phage-immunity bit in the engine.
    # This control is therefore a phenocopy of cryptic superinfection immunity,
    # useful only as a design/control arm and explicitly labelled as such.
    "phage_immune_control": {
        "lysogen_prevalence": 1.0,
        "active_inducible_fraction": 0.0,
        "state_modeling": "phenocopy_of_cryptic_superinfection_immunity_no_independent_agent_bit",
    },
}

TOXIN_ARMS = {
    "null": {"plasmid": None, "kill_null": False, "dnase": False, "prophage_dnase_damage": False},
    "cole2": {"plasmid": "ColE2", "kill_null": False, "dnase": True, "prophage_dnase_damage": True},
    "cole2_kill_null": {"plasmid": "ColE2", "kill_null": True, "dnase": True, "prophage_dnase_damage": False},
    "cole2_sublethal_dnase": {"plasmid": "ColE2", "kill_null": True, "dnase": True, "prophage_dnase_damage": True},
    "cole1": {"plasmid": "ColE1", "kill_null": False, "dnase": False, "prophage_dnase_damage": False},
    "cole1_kill_null": {"plasmid": "ColE1", "kill_null": True, "dnase": False, "prophage_dnase_damage": False},
    "colia": {"plasmid": "ColIa", "kill_null": False, "dnase": False, "prophage_dnase_damage": False},
    "colia_kill_null": {"plasmid": "ColIa", "kill_null": True, "dnase": False, "prophage_dnase_damage": False},
    "colb": {"plasmid": "ColB", "kill_null": False, "dnase": False, "prophage_dnase_damage": False},
    "colb_kill_null": {"plasmid": "ColB", "kill_null": True, "dnase": False, "prophage_dnase_damage": False},
}

# The sublethal-DNase probe is available for targeted contrasts but is not part
# of the 288-cell core factorial sizing baseline.
DEFAULT_FACTORIAL_TOXIN_ARMS = [
    "null",
    "cole2",
    "cole2_kill_null",
    "cole1",
    "cole1_kill_null",
    "colia",
    "colia_kill_null",
    "colb",
    "colb_kill_null",
]

STRESS_BOUNDS = {
    "depaepe_mouse_low": {"hazard_per_s": 1.70e-6, "source": "De Paepe 2016 monoxenic mouse lower regression hazard"},
    "depaepe_mouse_high": {"hazard_per_s": 4.44e-6, "source": "De Paepe 2016 monoxenic mouse central ODE hazard"},
    "mitc_exvivo_low": {"hazard_per_s": 1.03e-4, "source": "Frazao 2022 ex vivo MitC OD lysis lower bound"},
    "mitc_exvivo_high": {"hazard_per_s": 1.92e-4, "source": "Frazao 2022 ex vivo MitC OD lysis upper bound"},
}

COMMON: dict[str, Any] = {
    "bio_dt": 60,
    "grid_dx": 4e-6,
    "vbf_density": 1.0e11,
    "vbf_viscosity": 0.01,
    "vbf_mucin_liberation": 5.0e-5,
    "vbf_carbon_sink_vmax": 5.5e-5,
    "metabolism.uptake_limit": "delivery",
    "metabolism.b12_growth_essential": False,
    "oxygen.k_ROS": 0.0,
    "qssa.drift_envelope_policy": "auto",
    "closure.enforce_reaction_clip": True,
    "closure.reaction_clip_tolerance_fraction": 0.0,
    QSSA_USE_FMM_KEY: True,
    "qssa.fmm_theta": 0.3,
    "qssa.fmm_expansion_order": 2,
    "qssa.fmm_near_cutoff": 20e-6,
    "dysbiosis_threshold": 1.0e10,
    "fixes": ["metabolism", "bacteriocin", "receptor", "prophage", "mechanics"],
    "hdf5": {"schedule": {"summary": 1, "agents": 10, "grid": 0, "lineage": 0, "genome": 0, "provenance": 0}},
}

VITRO = {
    "total_time": 21600.0,
    "output_interval": 300.0,
    "domain_x": 0.0001,
    "domain_y": 0.0001,
    "domain_z": 0.0001,
    "grid_dx": 2e-6,
    "mucus_thickness": 0.0001,
    "radial_turnover": 1.0e9,
    "distal_transit": 1.0e9,
    "peristaltic_enabled": False,
    "crypts_enabled": False,
    "motility.enabled": False,
    "carbon_z_gradient": False,
    # Legacy unjammed chemostat assay default.  This is experiment-only; the
    # shipped C++ dilution default remains zero.  Core v2 explicitly overlays
    # the calibrated operating point in build_factorial_config.
    CULTURE_DILUTION_KEY: VITRO_LEGACY_OPERATING_POINT["dilution_per_h"] / 3600.0,
    CARBON_BOUNDARY_KEY: VITRO_LEGACY_OPERATING_POINT["carbon_feed_mol_m3"],
    "initial_population.placement": "z_slab",
    "initial_population.z_min": 0.0,
    INITIAL_Z_MAX_KEY: 0.0001,
}

VIVO = {
    "total_time": 864000.0,
    "output_interval": 3600.0,
    "domain_x": 0.0002,
    "domain_y": 0.0002,
    "domain_z": 0.0001,
    "mucus_thickness": 0.0001,
    "radial_turnover": 5400,
    "distal_transit": 43200,
    "peristaltic_enabled": True,
    "peristaltic_period": 20.0,
    "peristaltic_amplitude": 0.5,
    "peristaltic_wavelength": 0.001,
    "crypts_enabled": True,
    "motility.enabled": True,
    # Finite-rate experiment-only carbon feed. A pinned Dirichlet z-profile is
    # an inexhaustible reservoir and, with the monoxenic VBF sink zeroed, has
    # no density-dependent brake. Robin delivery unpins the near-wall
    # concentration without allowing fixed-flux carbon accumulation.  The
    # coefficient remains the legacy unreanchored default here; Core v2
    # explicitly overlays the 8.55102e-7 m/s re-anchored coefficient.
    "carbon_z_gradient": False,
    CARBON_BOUNDARY_KEY: 0.005,
    "carbon.epithelial_boundary": "robin",
    CARBON_EPITHELIAL_TRANSFER_KEY: VIVO_LEGACY_OPERATING_POINT["epithelial_transfer_coeff_m_per_s"],
    "carbon_z_lambda": 2.5e-5,
    "initial_population.placement": "z_slab",
    "initial_population.z_min": 0.0,
    INITIAL_Z_MAX_KEY: 2e-5,
}

PHYSICAL_REGIMES = {"vitro": VITRO, "vivo": VIVO}


def containment_metadata(producer_state: str, toxin_arm: str) -> dict[str, str]:
    if producer_state == "phage_immune_control" and toxin_arm.startswith("cole2"):
        return {
            "containment_axis": "orthogonal_kill_switch_required",
            "containment_modeling_status": "metadata_only_no_dynamic_kill_switch_in_engine",
            "dual_use_guardrail": "do_not_frame_as_standalone_uncontained_immune_producer",
        }
    return {
        "containment_axis": "not_applicable_no_phage_immune_cole2_design",
        "containment_modeling_status": "not_applicable",
        "dual_use_guardrail": "standard_scope_flags_only",
    }


def strain_block(producer_state: str, toxin_arm: str, community: str) -> list[dict[str, Any]]:
    toxin = TOXIN_ARMS[toxin_arm]
    state = PRODUCER_STATES[producer_state]
    comm = COMMUNITY_CONTEXTS[community]
    producer_plasmids = [] if toxin["plasmid"] is None else [toxin["plasmid"]]
    return [
        {
            "type": 1,
            "count": 60,
            "mu_max": 5.5e-4,
            "plasmids": producer_plasmids,
            "conjugative": False,
            "lysogen_prevalence": state["lysogen_prevalence"],
            "active_inducible_fraction": state["active_inducible_fraction"],
        },
        {
            "type": 2,
            "count": 60,
            "mu_max": 5.5e-4,
            "plasmids": [],
            "conjugative": False,
            "lysogen_prevalence": 0.0,
            "active_inducible_fraction": 0.0,
        },
        {
            "type": 3,
            "count": 60,
            "mu_max": 5.0e-4,
            "plasmids": [],
            "conjugative": False,
            "lysogen_prevalence": comm["lysogen_prevalence_init"],
            "active_inducible_fraction": comm["active_inducible_fraction"],
        },
    ]


def kill_null_scope(toxin: dict[str, Any]) -> str:
    if not toxin["kill_null"]:
        return "not_a_kill_null_arm"
    if toxin["prophage_dnase_damage"]:
        return "mortality_and_bacteriocin_cross_induction_null_prophage_dnase_damage_retained_sublethal_probe"
    return "mortality_bacteriocin_cross_induction_and_prophage_dnase_damage_null_carriage_matched_control"


def build_factorial_config(
    *,
    community: str,
    physical_regime: str,
    b12_label: str,
    producer_state: str,
    toxin_arm: str,
    seed: int,
    local_diagnostic: bool = False,
    operating_point_version: str = "legacy",
) -> tuple[dict[str, Any], dict[str, Any]]:
    comm = COMMUNITY_CONTEXTS[community]
    toxin = TOXIN_ARMS[toxin_arm]
    state = PRODUCER_STATES[producer_state]
    prophage_dnase_damage = bool(toxin["prophage_dnase_damage"])
    try:
        operating_point = OPERATING_POINT_VERSIONS[operating_point_version][physical_regime]
    except KeyError as exc:
        raise ValueError(
            f"unknown operating point selection {operating_point_version!r}/{physical_regime!r}"
        ) from exc
    cfg = deepcopy(COMMON)
    cfg.update(deepcopy(PHYSICAL_REGIMES[physical_regime]))
    if physical_regime == "vitro":
        cfg[CULTURE_DILUTION_KEY] = operating_point["dilution_per_h"] / 3600.0
        cfg[CARBON_BOUNDARY_KEY] = operating_point["carbon_feed_mol_m3"]
    elif physical_regime == "vivo":
        cfg[CARBON_EPITHELIAL_TRANSFER_KEY] = operating_point["epithelial_transfer_coeff_m_per_s"]
    if local_diagnostic:
        cfg.update({
            "total_time": 1800.0,
            "output_interval": 300.0,
            "domain_x": 60.0e-6,
            "domain_y": 60.0e-6,
            "domain_z": 40.0e-6,
            "grid_dx": 5.0e-6,
            INITIAL_Z_MAX_KEY: 30.0e-6,
            QSSA_USE_FMM_KEY: False,
            "qssa.toxin_cutoff": 100.0e-6,
        })
    elif physical_regime == "vivo":
        # Full vivo arms do not need every-step frames on disk: induction rates
        # are cumulative observables, so hourly summary rows preserve their
        # integrals exactly while daily agent snapshots keep spatial spot-checks
        # without the multi-GiB HDF5 payloads seen in the first canary.
        cfg["hdf5"]["schedule"]["summary"] = 60
        cfg["hdf5"]["schedule"]["agents"] = 1440
    b12 = B12_LEVELS[b12_label]
    cfg["vbf_density"] = comm["vbf_density"]
    if comm["vbf_density"] <= 0.0:
        # VBF density alone scales mucin liberation but not every continuum
        # flux coefficient.  Mechanistic mono/dixenic templates therefore also
        # zero the background-flux coefficients explicitly instead of letting
        # a phantom complex-community sink/source persist.
        cfg["vbf_nutrient_sink"] = 0.0
        cfg["vbf_mucin_liberation"] = 0.0
        cfg["vbf_carbon_sink_vmax"] = 0.0
        cfg["oxygen.vbf_sink"] = 0.0
        cfg["acetate.vbf_production"] = 0.0
        cfg["acetate.vbf_consumption"] = 0.0
    cfg["b12_initial_conc"] = b12
    cfg["receptor.btub_competitor_conc"] = b12
    cfg["seed"] = seed
    cfg["prophage"] = {
        "enabled": True,
        "lysogen_prevalence_init": comm["lysogen_prevalence_init"],
        "active_inducible_fraction": comm["active_inducible_fraction"],
        "k_spont": comm["k_spont"],
        "k_max_damage": comm["k_max_damage"],
        "K_damage": 1.0e-6,
        "hill_n": 2.0,
        "damage_stimulus": 0.0,
        "nuclease_damage_weight": 1.0 if prophage_dnase_damage else 0.0,
        "ros_hazard_scale": 1.0,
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
    if toxin["kill_null"]:
        cfg["kill_rate_colicin"] = 0.0
        cfg["kill_rate_microcin"] = 0.0
        cfg["sos_cross_induction_rate_per_occ"] = 0.0
    cfg["initial_strains"] = strain_block(producer_state, toxin_arm, community)
    if local_diagnostic:
        for strain in cfg["initial_strains"]:
            strain["count"] = 20
    metadata = {
        "arm_kind": "factorial",
        "community_context": community,
        "physical_regime": physical_regime,
        "physical_regime_modeling": (
            "unjammed_chemostat_culture_dilution" if physical_regime == "vitro" else "mucosal_transient_vivo"
        ),
        "culture_dilution_rate_per_s": float(cfg.get(CULTURE_DILUTION_KEY, 0.0)),
        "operating_point": operating_point["name"],
        "operating_point_version": operating_point_version,
        "carbon_feed_mol_m3": float(cfg.get(CARBON_BOUNDARY_KEY, 0.0)),
        "carbon_epithelial_transfer_coeff_m_per_s": float(cfg.get(CARBON_EPITHELIAL_TRANSFER_KEY, 0.0)),
        "target_batch_instance_type": TARGET_BATCH_INSTANCE_TYPE,
        "b12_label": b12_label,
        "b12_effective_free_mol_m3": b12,
        "producer_state": producer_state,
        "producer_state_modeling": state["state_modeling"],
        "target_state": "susceptible_sensitive_reference",
        "target_state_modeling": "focal_sensitive_starts_without_prophage_immunity",
        "toxin_arm": toxin_arm,
        "toxin_plasmid": toxin["plasmid"] or "none",
        "toxin_is_dnase": toxin["dnase"],
        "prophage_nuclease_damage_enabled": prophage_dnase_damage,
        "carriage_matched_kill_null": bool(toxin["kill_null"] and not prophage_dnase_damage),
        "sublethal_dnase_probe": bool(toxin["kill_null"] and prophage_dnase_damage),
        "kill_null_scope": kill_null_scope(toxin),
        "host_regime_class": comm["host_regime_class"],
        "mouse_niche_regime": comm["mouse_niche_regime"],
        "niche_density_modeling": comm["niche_density_modeling"],
        "template_vbf_density": comm["vbf_density"],
        "prophage_scope_conjugation": 0,
        "prophage_scope_transduction": "unmodeled",
        "henrot_2026_status": "unreviewed_observational_context_never_hard_gate",
        "majeed_cole7_status": "blocked_missing_ColE7_plasmid_model",
        "hu2023_status": "copy_abundance_multiplier_not_direct_hazard",
        **containment_metadata(producer_state, toxin_arm),
    }
    cfg["_comment"] = [
        "Spec14 prophage/biocontainment factorial arm; experiment-only config.",
        "B12 is effective free receptor-accessible ligand with growth coupling disabled.",
        "conjugation=0; host-cargo transduction is unmodeled.",
        f"arm metadata: {metadata}",
    ]
    apply_locked_physics_pins(cfg, physical_regime=physical_regime)
    validate_locked_physics_pins(cfg, physical_regime=physical_regime)
    validate_campaign_numerics(cfg, "Spec 14 prophage factorial")
    return cfg, metadata


def build_stress_probe_config(*, stress_name: str, seed: int) -> tuple[dict[str, Any], dict[str, Any]]:
    bound = STRESS_BOUNDS[stress_name]
    cfg = deepcopy(COMMON)
    cfg.update(deepcopy(VITRO))
    cfg.update({
        "total_time": 21600.0,
        "output_interval": 3600.0,
        # Acute hazard probes remain closed batch assays even though the
        # ecological vitro regime is now an unjammed chemostat.
        CULTURE_DILUTION_KEY: 0.0,
        "domain_x": 60.0e-6,
        "domain_y": 60.0e-6,
        "domain_z": 40.0e-6,
        "grid_dx": 5.0e-6,
        INITIAL_Z_MAX_KEY: 30.0e-6,
        QSSA_USE_FMM_KEY: False,
        "fixes": ["prophage"],
        "seed": seed,
        "b12_initial_conc": 1.0e-9,
        "receptor.btub_competitor_conc": 1.0e-9,
        "prophage": {
            "enabled": True,
            "lysogen_prevalence_init": 1.0,
            "active_inducible_fraction": 1.0,
            "k_spont": 0.0,
            "k_max_damage": bound["hazard_per_s"],
            "K_damage": 1.0e-6,
            "hill_n": 2.0,
            "damage_stimulus": 1.0e-3,
            "nuclease_damage_weight": 0.0,
            "ros_hazard_scale": 0.0,
            "lysis_delay_s": 0.0,
            "virion_burst_size": 12.1,
            "D_virion": 4.0e-12,
            "virion_retardation": 1.0,
            "k_virion_decay": 1.0e-4,
            "virion_washout_scale": 0.0,
            "k_adsorb": 0.0,
            "p_lysogeny": 0.19,
            "adsorption_receptor": "none",
        },
        "initial_strains": [{
            "type": 2,
            "count": 1000,
            "mu_max": 0.0,
            "plasmids": [],
            "conjugative": False,
            "lysogen_prevalence": 1.0,
            "active_inducible_fraction": 1.0,
        }],
    })
    metadata = {
        "arm_kind": "stress_probe",
        "stress_name": stress_name,
        "target_hazard_per_s": bound["hazard_per_s"],
        "initial_cell_count": 1000,
        "stress_horizon_s": 21600.0,
        "source": bound["source"],
        "physical_regime": "exvivo_or_effective_stress_probe",
        "host_regime_class": "stress_assay_not_ecological_regime",
        "mouse_niche_regime": "not_applicable_stress_probe",
        "prophage_scope_conjugation": 0,
        "prophage_scope_transduction": "unmodeled",
    }
    cfg["_comment"] = [
        "Effective acute-SOS hazard sensitivity probe, not an ecological regime claim.",
        "damage_stimulus saturates the Hill term so k_max_damage is the measured effective hazard bound.",
    ]
    apply_locked_physics_pins(cfg, physical_regime="stress_probe")
    validate_locked_physics_pins(cfg, physical_regime="stress_probe")
    validate_campaign_numerics(cfg, "Spec 14 prophage stress probe")
    return cfg, metadata
