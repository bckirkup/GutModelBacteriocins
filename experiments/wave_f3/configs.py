"""Frozen mechanistic, demographic-null, purge, and sensitivity configs for Wave F3.

Encodes the pre-declared Train vs. Held-Out benchmark partition from
``benchmark_partition_manifest.json`` (Track C anti-circularity remediation):

- **Train Calibration Fits** (excluded from held-out pass counts):
  ``LONG-07``, ``LONG-04``, ``LONG-06`` (plus quarantined upstream
  ``WS2A-v2-BtuB-Titration``).
- **Held-Out Frozen Validation** (zero per-benchmark overrides):
  Pillar 2 (``MUC-QPCR-02``, ``MUC-QPCR-03``, ``MUC-16S-01``, ``MUC-16S-05``),
  Pillar 3 (``TR-12``, ``HOST-ECO-01``),
  Pillar 4 (``LONG-01``, ``LONG-02``, ``LONG-08``, ``KIN-COL-09``,
  ``KIN-COL-10``, ``KIN-COL-11``, ``COL-07``), and ``PurgeProtocol``.
- **Matched 3-Parameter Demographic-Null Baseline**:
  Neutral OU demography (``env_tau_days=2.5``, ``env_sigma_shared=0.14``,
  ``immigration_rate_per_day=0.026``) with ``guild_partition_alpha=0.0``,
  ``eco_env_sigma_guild=0.0``, ``eco_mutation_enabled=False``, and
  ``colicin_enabled=False`` on identical host presets and PRNG seeds.

Calibration hooks ``t_unit_patch_mol_m3`` and ``prophage_inducible_hazard_per_s``
are NEVER hardcoded; they must be injected strictly via explicit provenance
objects loaded from locked post-Wave-F1 / Wave-F4b JSON artifacts (or explicit
``NOT_FOR_PRODUCTION`` dry-run test fixtures).
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any

from wave_f3 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    DEFAULT_BIO_DT_S,
    DEFAULT_ECOLOGICAL_MACRO_DT_S,
    DEFAULT_LHS_DRAWS,
    DEFAULT_STOOL_WINDOW_S,
    EXCLUDED_POSITIVE_CONTROLS,
    F3D_PAIRED_SEEDS_PER_CELL,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_BIO_DT_S,
    MIN_LHS_DRAWS,
)

# Pre-declared Train vs. Held-Out partition (benchmark_partition_manifest.json)
TRAIN_CALIBRATION_BENCHMARKS: tuple[str, ...] = (
    "LONG-07",
    "LONG-04",
    "LONG-06",
)
UPSTREAM_QUARANTINED_TRAIN_BENCHMARKS: tuple[str, ...] = (
    "WS2A-v2-BtuB-Titration",
)
HELDOUT_PILLAR2_BENCHMARKS: tuple[str, ...] = (
    "MUC-QPCR-02",
    "MUC-QPCR-03",
    "MUC-16S-01",
    "MUC-16S-05",
)
HELDOUT_PILLAR3_BENCHMARKS: tuple[str, ...] = (
    "TR-12",
    "HOST-ECO-01",
)
HELDOUT_PILLAR4_BENCHMARKS: tuple[str, ...] = (
    "LONG-01",
    "LONG-02",
    "LONG-08",
    "KIN-COL-09",
    "KIN-COL-10",
    "KIN-COL-11",
    "COL-07",
)
PURGE_PROTOCOL_BENCHMARKS: tuple[str, ...] = (
    "PurgeProtocol",
)
ALL_HELDOUT_BENCHMARKS: tuple[str, ...] = (
    HELDOUT_PILLAR2_BENCHMARKS
    + HELDOUT_PILLAR3_BENCHMARKS
    + HELDOUT_PILLAR4_BENCHMARKS
)

# Canonical 32-target held-out exit-gate roster (explicitly excludes Train fits,
# upstream quarantined WS2A-v2-BtuB-Titration, and excluded negative control
# WS2A-ColB-FepA; COL-07 graduated to coupled 3-mouse co-housed cages via MultiHostCageDriver).
DIAGNOSTIC_UNCOUPLED_BENCHMARKS: tuple[str, ...] = ()

# Literature-grounded murine fecal-oral coprophagy defaults for COL-07 (Kirkup & Riley 2004):
# 3 co-housed mice per cage (Mouse 0 = C, Mouse 1 = R, Mouse 2 = S), ~0.2 transfer events/day
# (~1 cross-colonization bolus per 5 days across 84 days) with 6.0e6 viable E. coli cells/bolus.
COL07_COHOUSING_N_HOSTS: int = 3
COL07_COPROPHAGY_RATE_PER_DAY: float = 0.2
COL07_COPROPHAGY_BOLUS_CELLS: float = 6.0e6
COL07_COPROPHAGY_PELLET_HALFLIFE_H: float = 12.0
COL07_INITIAL_HOST_STRAINS: tuple[tuple[int, ...], ...] = ((0,), (2,), (1,))
DEFAULT_COHOUSING_SENSITIVITY_DRAWS: int = 18

# Locked upstream F4b (human) & F4a (murine) prophage handoff provenance constants
LOCKED_F4B_HANDOFF_PATH: str = (
    "experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/"
    "F4B_PROPHAGE_HAZARD_HANDOFF.json"
)
LOCKED_F4B_HANDOFF_SHA256: str = (
    "fd7a39edf432a62bb328d307f5f98f6beb7ecc793961f6a88230f3d0ae5613ac"
)
LOCKED_F4A_EVALUATION_PATH: str = (
    "experiments/cycle8_ops/f4a_full_launch_20261226T184214Z/"
    "WAVE_F4A_EVALUATION.json"
)
LOCKED_F4A_EVALUATION_SHA256: str = (
    "c1f65c6f950aea6f68a66b3d0425c8c8597cde06465eb7b0f806df1f8708cedc"
)

# Reference locked F4b / F4a hazard scalars (s^-1) used for F3d dry-run fixtures and provenance cross-checks
F4B_REF_H_1UM_SHIELDED_PER_S: float = 1.20000e-7
F4B_REF_H_1PM_UNSHIELDED_PER_S: float = 1.83305e-7
F4B_REF_PRO04_5X_PER_S: float = 9.16524e-7
F4B_REF_PRO04_11X_PER_S: float = 2.01635e-6
F4B_REF_CI95_LOW_PER_S: float = 1.72319e-7
F4B_REF_CI95_HIGH_PER_S: float = 1.93950e-7
F4A_MURINE_H_1UM_SHIELDED_PER_S: float = 2.000e-6
F4A_MURINE_H_1PM_UNSHIELDED_PER_S: float = 2.166e-6

# F3b PurgeProtocol paired seeds & MUC-16S-05 post-cleansing expansion f_ecoli
F3B_PURGE_SEED_BASE: int = 830800
F3B_PURGE_N_REPLICATES: int = 20
F3B_COORDINATED_POST_PURGE_F_ECOLI: float = 0.02

# Branch C (v2.2.0) PatchTableV2-to-ColicinEcologyEngine coupling defaults
PATCH_TABLE_V2_STRATUM_SUPPLY_MODES: tuple[str, ...] = (
    "layer2_stratum_defaults",
    "uniform_regional",
)
DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE: str = "layer2_stratum_defaults"
# Deterministic non-zero PatchTableV2 MC replicate seed base for F3c single-host LHS
F3C_PATCH_TABLE_V2_MC_SEED_BASE: int = 931000

# F3d Lysogen Campaign paired seed bases (strictly disjoint from F3a-F3c seeds)
F3D_HUMAN_SEED_BASE: int = 834100
F3D_MURINE_SEED_BASE: int = 834200
F3D_HUMAN_CELL_ORDER: tuple[str, ...] = (
    "D1_ctrl_0",
    "D1_f4b_1uM_shielded",
    "D1_f4b_1pM_unshielded",
    "D3_pro04_5x",
    "D3_pro04_11x",
    "D4_f4b_ci95_low",
    "D4_f4b_ci95_high",
)
F3D_MURINE_CELL_ORDER: tuple[str, ...] = (
    "D2_ctrl_0",
    "D2_f4a_murine_1uM_shielded",
    "D2_f4a_murine_1pM_unshielded",
    "D2_human_1pM_comparator",
)
F3D_ALL_CELL_IDS: tuple[str, ...] = F3D_HUMAN_CELL_ORDER + F3D_MURINE_CELL_ORDER
ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS: frozenset[str] = frozenset(
    {
        # Pillar 1 / spatial & biofilm benchmarks (from upstream Wave F1/F2)
        "SPAT-01",
        "SPAT-02",
        "SPAT-04",
        "SPAT-08",
        # Pillar 2 mucosal stratification & purge recovery
        "MUC-01",
        "MUC-02",
        "MUC-03",
        "MUC-04",
        "MUC-16S-01",
        "MUC-16S-02",
        "MUC-16S-03",
        "MUC-16S-04",
        "MUC-16S-05",
        "MUC-QPCR-02",
        "MUC-QPCR-03",
        "PurgeProtocol",
        "lumen_only",
        "coordinated_mucosal_flush",
        "PURGE-LUMEN-ONLY",
        "PURGE-MUCOSAL-FLUSH",
        # Pillar 3 comparative host ecology & turnover
        "TR-01",
        "TR-05",
        "TR-09",
        "TR-12",
        "HOST-ECO-01",
        "HOST-ECO-02",
        # Pillar 4 longitudinal & colicin kinetics (held-out only)
        "LONG-01",
        "LONG-02",
        "LONG-08",
        "KIN-COL-01",
        "KIN-COL-03",
        "KIN-COL-05",
        "KIN-COL-06",
        "KIN-COL-07",
        "KIN-COL-08",
        "KIN-COL-09",
        "KIN-COL-10",
        "KIN-COL-11",
        "COL-01",
        "COL-03",
        "COL-04",
        "COL-05",
        "COL-06",
        "COL-07",
        "PROPHAGE-01",
        "PROPHAGE-02",
    }
)

# Authoritative TR-12 5-host comparative transit suite (Barnes et al. 2007)
TR12_HOST_SUITE: tuple[tuple[str, float], ...] = (
    ("carnivore_fast", 4.0),
    ("murine_consistent", 6.5),
    ("rat_consistent", 14.0),
    ("porcine_consistent", 24.0),
    ("human_mri_v2", 30.0),
)

# Single frozen global mechanistic vector (0 per-benchmark overrides).
# Source: benchmark_partition_manifest.json + parameter_provenance_table_v2.csv.
FROZEN_GLOBAL_MECHANISTIC_PARAMS: Mapping[str, float | bool] = MappingProxyType(
    {
        "per_benchmark_cost_override_prohibited": True,
        "eco_env_stoch_enabled": True,
        "eco_env_tau_days": 2.5,
        "eco_env_sigma_shared": 0.14,
        "eco_env_sigma_guild": 0.40,
        "guild_partition_alpha_multiguild": 0.80,
        "guild_partition_alpha_isogenic_csr": 0.0,
        "eco_host_load_log_sigma": 0.90,
        "eco_immigration_rate_per_day": 0.026,
        "eco_immigration_bolus_cells": 1.0e5,
        "eco_immigrant_fitness_mean": -0.105,
        "eco_immigrant_fitness_sd": 0.060,
        "eco_mutation_rate_per_day": 0.011,
        "eco_mutant_fitness_mean": -0.045,
        "eco_mutant_fitness_sd": 0.042,
        "plasmid_carriage_cost": 0.006,
        "resistance_cost": 0.003,
        "sos_basal_vivo_scale": 0.15,
        "sos_lysis_prob_div": 0.01,
        "spatial_hetero_overlap": 0.33,
        "toxin_protease_decay_s": 2.5e-4,
    }
)

# Matched 3-parameter demographic-null vector (fitted ONLY on Train LONG-07/04/06)
DEMOGRAPHIC_NULL_PARAMS: Mapping[str, float | bool] = MappingProxyType(
    {
        "n_free_params": 3,
        "per_benchmark_cost_override_prohibited": True,
        "eco_env_stoch_enabled": True,
        "eco_env_tau_days": 2.5,
        "eco_env_sigma_shared": 0.14,
        "eco_env_sigma_guild": 0.0,
        "guild_partition_alpha": 0.0,
        "eco_host_load_log_sigma": 0.90,
        "eco_immigration_rate_per_day": 0.026,
        "eco_immigration_bolus_cells": 1.0e5,
        "eco_immigrant_fitness_mean": 0.0,
        "eco_immigrant_fitness_sd": 0.0,
        "eco_neutral_immigrant_regions": True,
        "eco_mutation_enabled": False,
        "eco_mutation_rate_per_day": 0.0,
        "eco_mutant_fitness_mean": 0.0,
        "eco_mutant_fitness_sd": 0.0,
        "colicin_enabled": False,
        "plasmid_carriage_cost": 0.0,
        "resistance_cost": 0.0,
        "sos_basal_vivo_scale": 0.0,
        "sos_lysis_prob_div": 0.0,
        "spatial_hetero_overlap": 0.0,
        "toxin_protease_decay_s": 2.5e-4,
    }
)

# Keys that MUST remain strictly identical across all mechanistic Train/Held-Out arms
FROZEN_INVARIANT_LAYER3_KEYS: tuple[str, ...] = (
    "per_benchmark_cost_override_prohibited",
    "eco_env_tau_days",
    "eco_env_sigma_shared",
    "eco_env_sigma_guild",
    "eco_host_load_log_sigma",
    "eco_immigration_rate_per_day",
    "eco_immigrant_fitness_mean",
    "eco_immigrant_fitness_sd",
    "eco_mutation_rate_per_day",
    "eco_mutant_fitness_mean",
    "eco_mutant_fitness_sd",
    "plasmid_carriage_cost",
    "resistance_cost",
    "sos_basal_vivo_scale",
    "sos_lysis_prob_div",
    "spatial_hetero_overlap",
    "toxin_protease_decay_s",
    "t_unit_patch_mol_m3",
    "patch_table_v2_stratum_supply_mode",
    "patch_table_v2_t_unit_scale",
    "prophage_inducible_hazard_per_s",
)
FROZEN_INVARIANT_F3D_LAYER3_KEYS: tuple[str, ...] = tuple(
    k for k in FROZEN_INVARIANT_LAYER3_KEYS if k != "prophage_inducible_hazard_per_s"
)
# Branch C (v2.2.0) keys that may be uniformly absent on pre-Branch-C legacy manifests
OPTIONAL_BRANCH_C_INVARIANT_KEYS: frozenset[str] = frozenset(
    {
        "patch_table_v2_stratum_supply_mode",
        "patch_table_v2_t_unit_scale",
    }
)

_SOURCE_DEPTH_ABSTRACT_ONLY = "Abstract-Only (secondary/directional bound)"

BENCHMARK_PARTITION_SPECS: Mapping[str, Mapping[str, Any]] = MappingProxyType(
    {
        "LONG-07": {
            "partition": "train_calibration_fit",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": True,
            "reference": "Wolff, Shoemaker & Garud 2023 mBio (DOI:10.1128/mbio.02502-22)",
        },
        "LONG-04": {
            "partition": "train_calibration_fit",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": True,
            "reference": "Garud et al. 2019 PLoS Biol (DOI:10.1371/journal.pbio.3000102)",
        },
        "LONG-06": {
            "partition": "train_calibration_fit",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": True,
            "reference": "Hildebrand et al. 2021 Cell Host Microbe (DOI:10.1016/j.chom.2021.05.008)",
        },
        "MUC-QPCR-02": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar2_mucosal_qpcr",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Biopsy qPCR 16S operon copies/mg mucosal E. coli",
        },
        "MUC-QPCR-03": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar2_mucosal_qpcr",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Regional biopsy qPCR proximal-distal mucosal E. coli copies/mg",
        },
        "MUC-16S-01": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar2_mucosal_16s",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Whole-microbiome mucosal 16S Enterobacteriaceae relative abundance (%)",
        },
        "MUC-16S-05": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar2_mucosal_16s",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Yilmaz et al. 2026 (DOI:10.1080/19490976.2026.2635866)",
        },
        "TR-12": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar3_transit_turnover",
            "host_preset": "5_host_comparative_suite",
            "source_depth": _SOURCE_DEPTH_ABSTRACT_ONLY,
            "excluded_from_heldout_pass_count": False,
            "reference": "Barnes, Sidhu & Gordon 2007 Microbiology (DOI:10.1099/mic.2007/007120-0)",
        },
        "HOST-ECO-01": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar3_host_ecology",
            "host_preset": "porcine_consistent",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Abraham, Gordon et al. 2012 AEM (DOI:10.1128/aem.01688-12)",
        },
        "LONG-01": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": _SOURCE_DEPTH_ABSTRACT_ONLY,
            "excluded_from_heldout_pass_count": False,
            "reference": "Gordon et al. 2015 Environ Microbiol Rep (DOI:10.1111/1758-2229.12300)",
        },
        "LONG-02": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": _SOURCE_DEPTH_ABSTRACT_ONLY,
            "excluded_from_heldout_pass_count": False,
            "reference": "Dixit et al. 2018 Environ Microbiol (DOI:10.1111/1462-2920.14028)",
        },
        "LONG-08": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar3_longitudinal",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Chen & Garud 2022 Genome Research (DOI:10.1101/gr.276306.121)",
        },
        "KIN-COL-09": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar4_colicin_kinetics",
            "host_preset": "murine_conventional_spf",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Majeed, Gillor, Kerr & Riley 2010 ISME J (DOI:10.1038/ismej.2010.90)",
        },
        "KIN-COL-10": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar4_colicin_kinetics",
            "host_preset": "murine_conventional_spf",
            "source_depth": _SOURCE_DEPTH_ABSTRACT_ONLY,
            "excluded_from_heldout_pass_count": False,
            "reference": "Gordon, Riley & Pinou 1998 Microbiology (DOI:10.1099/00221287-144-8-2233)",
        },
        "KIN-COL-11": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar4_colicin_kinetics",
            "host_preset": "murine_conventional_spf",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "Bosak et al. 2018 Sci Rep (DOI:10.1038/s41598-018-30729-7)",
        },
        "COL-07": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar4_colicin_ecology",
            "host_preset": "murine_strep_spf",
            "source_depth": "Abstract-Only (Paywalled)",
            "cohousing_coupling_implemented": True,
            "excluded_from_heldout_pass_count": False,
            "reference": "Kirkup & Riley 2004 Nature (DOI:10.1038/nature02429)",
        },
        "PurgeProtocol": {
            "partition": "held_out_frozen_validation",
            "pillar": "pillar2_mucosal_perturbation",
            "host_preset": "human_mri_v2",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": False,
            "reference": "PR-B2 / C1-05 lumen_only vs coordinated_mucosal_flush recovery + mechanical_only negative control (MUC-16S-05)",
        },
        "F3D-LYSOGEN": {
            "partition": "lysogen_hazard_campaign",
            "pillar": "pillar4_prophage_biocontainment",
            "host_preset": "human_mri_v2+murine_strep_spf",
            "source_depth": "Full-Text",
            "excluded_from_heldout_pass_count": True,
            "reference": "Wave F4b human & Wave F4a murine prophage hazard handoffs + PRO-04 (Hu et al. 2023, DOI:10.1038/s41522-023-00445-w)",
        },
    }
)


@dataclass(frozen=True)
class CalibrationProvenance:
    """Strictly injected calibration & PatchTableV2 provenance for Wave F3.

    Never populated with hardcoded calibration defaults. Production runs must
    load verified post-Wave-F2 ``PatchTableV2`` (Schema v2, ``format_version=4``)
    and post-Wave-F1 ``T_unit_patch`` (``CALIBRATED_POST_WAVE_F1``) artifacts.
    Unit tests may pass ``dry_run_fixture=True`` which unconditionally tags
    outputs ``NOT_FOR_PRODUCTION`` and keeps ``ready_for_launch=False``.
    """

    patch_table_v2_path: str
    patch_table_v2_sha256: str
    patch_table_v2_format_version: int
    patch_table_v2_validation_passed: bool
    t_unit_patch_mol_m3: float
    t_unit_ci95_low_mol_m3: float
    t_unit_ci95_high_mol_m3: float
    t_unit_recalibration_status: str
    t_unit_artifact_path: str
    t_unit_artifact_sha256: str
    prophage_inducible_hazard_per_s: float = 0.0
    prophage_recalibration_status: str = "PENDING_POST_FIXPROPHAGE_RECALIBRATION"
    prophage_artifact_path: str | None = None
    prophage_artifact_sha256: str | None = None
    patch_table_v2_selftest: bool = False
    prophage_hazard_components: Mapping[str, Any] = field(
        default_factory=lambda: MappingProxyType({})
    )
    prophage_biosafety_scope_boundaries: Mapping[str, Any] = field(
        default_factory=lambda: MappingProxyType(dict(BIOSAFETY_SCOPE_BOUNDARIES))
    )
    f4a_murine_h_1uM_per_s: float = F4A_MURINE_H_1UM_SHIELDED_PER_S
    f4a_murine_h_1pM_per_s: float = F4A_MURINE_H_1PM_UNSHIELDED_PER_S
    f4a_artifact_path: str = LOCKED_F4A_EVALUATION_PATH
    f4a_artifact_sha256: str = LOCKED_F4A_EVALUATION_SHA256
    f4a_recalibration_status: str = "LOCKED_WAVE_F4A_MURINE_READOUT"
    spatial_hetero_overlap: float = 0.33
    spatial_hetero_ci95_low: float = 0.25
    spatial_hetero_ci95_high: float = 0.42
    spatial_hetero_overlap_source: str = "unit_interval_mucosal_overlap_prior_f2_derived"
    raw_spatial_hetero_overlap_ratio: float | None = None
    raw_spatial_hetero_ci95_low_ratio: float | None = None
    raw_spatial_hetero_ci95_high_ratio: float | None = None
    patch_knot_rel_se: Mapping[str, float] = field(
        default_factory=lambda: MappingProxyType(
            {
                "k_micro_per_mm2": 0.06,
                "mu_gross_per_s": 0.05,
                "shed_rate_per_s": 0.07,
            }
        )
    )
    dry_run_fixture: bool = False
    production_status: str = "CALIBRATED_READY_PENDING_ECR"

    def __post_init__(self) -> None:
        if not self.patch_table_v2_path:
            raise ValueError("patch_table_v2_path must be non-empty")
        if self.patch_table_v2_format_version != 4:
            raise ValueError(
                f"PatchTableV2 format_version must be 4, got {self.patch_table_v2_format_version}"
            )
        if not math.isfinite(self.t_unit_patch_mol_m3) or self.t_unit_patch_mol_m3 <= 0.0:
            raise ValueError(
                f"t_unit_patch_mol_m3 must be finite and > 0, got {self.t_unit_patch_mol_m3!r}"
            )
        if (
            not math.isfinite(self.t_unit_ci95_low_mol_m3)
            or not math.isfinite(self.t_unit_ci95_high_mol_m3)
            or self.t_unit_ci95_low_mol_m3 <= 0.0
            or self.t_unit_ci95_low_mol_m3 > self.t_unit_patch_mol_m3
            or self.t_unit_patch_mol_m3 > self.t_unit_ci95_high_mol_m3
        ):
            raise ValueError("t_unit_patch 95% CI must satisfy 0 < low <= median <= high")
        if (
            not math.isfinite(self.prophage_inducible_hazard_per_s)
            or self.prophage_inducible_hazard_per_s < 0.0
        ):
            raise ValueError("prophage_inducible_hazard_per_s must be finite and >= 0")
        if (
            not math.isfinite(self.f4a_murine_h_1uM_per_s)
            or not math.isfinite(self.f4a_murine_h_1pM_per_s)
            or self.f4a_murine_h_1uM_per_s < 0.0
            or self.f4a_murine_h_1pM_per_s < self.f4a_murine_h_1uM_per_s
        ):
            raise ValueError(
                "F4a murine hazards must be finite with 0 <= f4a_murine_h_1uM_per_s <= f4a_murine_h_1pM_per_s"
            )
        if not math.isfinite(self.spatial_hetero_overlap) or not (0.0 <= self.spatial_hetero_overlap <= 1.0):
            raise ValueError("spatial_hetero_overlap must lie in [0, 1]")
        invalid_raw_ratios = [
            name
            for name in (
                "raw_spatial_hetero_overlap_ratio",
                "raw_spatial_hetero_ci95_low_ratio",
                "raw_spatial_hetero_ci95_high_ratio",
            )
            if (value := getattr(self, name)) is not None
            and (not math.isfinite(float(value)) or float(value) < 0.0)
        ]
        if invalid_raw_ratios:
            raise ValueError(f"{invalid_raw_ratios[0]} must be finite and >= 0 when present")
        if self.dry_run_fixture and self.production_status != "NOT_FOR_PRODUCTION":
            object.__setattr__(self, "production_status", "NOT_FOR_PRODUCTION")


@dataclass(frozen=True)
class WaveF3ArmSpec:
    """One deterministic Layer-3 simulation arm inside a Wave F3 sub-wave."""

    arm_id: str
    sub_wave: str
    benchmark_id: str
    model_variant: str  # "mechanistic_frozen" | "demographic_null" | "purge_protocol" | "global_sensitivity"
    partition: str  # "held_out_frozen_validation" | "train_calibration_fit" | "global_sensitivity"
    host_preset: str
    seed: int
    config: dict[str, Any]
    target_ids: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)


def validate_bio_dt(bio_dt_s: float, macro_dt_s: float = DEFAULT_ECOLOGICAL_MACRO_DT_S) -> float:
    """Enforce bio_dt <= 60.0 s and exact divisibility into ecological_macro_dt_s and stool_window_s."""
    dt = float(bio_dt_s)
    if not math.isfinite(dt) or dt <= 0.0 or dt > MAX_BIO_DT_S:
        raise ValueError(f"Wave F3 requires 0 < bio_dt_s <= {MAX_BIO_DT_S}, got {bio_dt_s!r}")
    for name, span in (("ecological_macro_dt_s", macro_dt_s), ("stool_window_s", DEFAULT_STOOL_WINDOW_S)):
        ratio = span / dt
        if abs(ratio - round(ratio)) > 1.0e-9 or round(ratio) < 1:
            raise ValueError(f"{name}={span} must be a positive integer multiple of bio_dt_s={dt}")
    return dt


def _make_strain(
    *,
    strain_type: int,
    name: str,
    phenotype: str,
    receptor: str,
    is_immune: bool,
    toxin_affinity: float,
    sos_lysis_enabled: bool,
    is_lysogen: bool,
    guild_id: int,
    count: int,
    phylogroup: str = "A",
) -> dict[str, Any]:
    return {
        "type": strain_type,
        "name": name,
        "count": count,
        "mu_max": 2.0e-4,
        "phylogroup": phylogroup,
        "guild_id": guild_id,
        "phenotype": phenotype,
        "target_receptor": receptor,
        "is_immune": is_immune,
        "toxin_affinity": toxin_affinity,
        "sos_lysis_enabled": sos_lysis_enabled,
        "is_lysogen": is_lysogen,
    }


def _multiguild_human_strains(
    *,
    colicin_active: bool,
    lysogen_strain_types: frozenset[int] = frozenset(),
) -> list[dict[str, Any]]:
    s1_lysogen = 1 in lysogen_strain_types
    return [
        _make_strain(
            strain_type=0,
            name="Resident_Guild0_ColE2",
            phenotype="C" if colicin_active else "S",
            receptor="BtuB",
            is_immune=colicin_active,
            toxin_affinity=0.0 if colicin_active else 1.0,
            sos_lysis_enabled=colicin_active,
            is_lysogen=0 in lysogen_strain_types,
            guild_id=0,
            count=120,
            phylogroup="B2",
        ),
        _make_strain(
            strain_type=1,
            name="Resident_Guild1_Sens_Lysogen" if s1_lysogen else "Resident_Guild1_Sens",
            phenotype="S",
            receptor="BtuB",
            is_immune=False,
            toxin_affinity=1.0,
            sos_lysis_enabled=False,
            is_lysogen=s1_lysogen,
            guild_id=1,
            count=120,
            phylogroup="A",
        ),
        _make_strain(
            strain_type=2,
            name="Resident_Guild2_Res",
            phenotype="R",
            receptor="BtuB",
            is_immune=False,
            toxin_affinity=0.0,
            sos_lysis_enabled=False,
            is_lysogen=2 in lysogen_strain_types,
            guild_id=2,
            count=120,
            phylogroup="D",
        ),
        _make_strain(
            strain_type=3,
            name="Resident_Guild3_Comm",
            phenotype="S",
            receptor="BtuB",
            is_immune=False,
            toxin_affinity=1.0,
            sos_lysis_enabled=False,
            is_lysogen=3 in lysogen_strain_types,
            guild_id=3,
            count=120,
            phylogroup="B1",
        ),
    ]


def _isogenic_csr_strains(
    *,
    colicin_active: bool,
    lysogen_strain_types: frozenset[int] = frozenset(),
) -> list[dict[str, Any]]:
    s1_lysogen = 1 in lysogen_strain_types
    return [
        _make_strain(
            strain_type=0,
            name="ColE2_Producer_C",
            phenotype="C" if colicin_active else "S",
            receptor="BtuB",
            is_immune=colicin_active,
            toxin_affinity=0.0 if colicin_active else 1.0,
            sos_lysis_enabled=colicin_active,
            is_lysogen=0 in lysogen_strain_types,
            guild_id=0,
            count=120,
            phylogroup="A",
        ),
        _make_strain(
            strain_type=1,
            name="ColE2_Sensitive_S_Lysogen" if s1_lysogen else "ColE2_Sensitive_S",
            phenotype="S",
            receptor="BtuB",
            is_immune=False,
            toxin_affinity=1.0,
            sos_lysis_enabled=False,
            is_lysogen=s1_lysogen,
            guild_id=0,
            count=120,
            phylogroup="A",
        ),
        _make_strain(
            strain_type=2,
            name="ColE2_Resistant_R",
            phenotype="R",
            receptor="BtuB",
            is_immune=False,
            toxin_affinity=0.0,
            sos_lysis_enabled=False,
            is_lysogen=2 in lysogen_strain_types,
            guild_id=0,
            count=120,
            phylogroup="A",
        ),
    ]


def _build_base_layer3_config(
    *,
    arm_id: str,
    host_preset: str,
    seed: int,
    total_days: float,
    provenance: CalibrationProvenance,
    bio_dt_s: float,
    is_isogenic_csr: bool,
    demographic_null: bool,
    immigration_enabled: bool,
    mutation_enabled: bool,
    coprophagy_rate_per_day: float = 0.0,
    coprophagy_bolus_cells: float = 1.0e5,
    coprophagy_pellet_halflife_h: float = COL07_COPROPHAGY_PELLET_HALFLIFE_H,
    cohousing_n_hosts: int = 1,
    cohousing_initial_host_strains: Sequence[Sequence[int]] | None = None,
    purge_cfg: dict[str, Any] | None = None,
    sensitivity_overrides: Mapping[str, float] | None = None,
    lysogen_strain_types: frozenset[int] = frozenset(),
    prophage_hazard_override: float | None = None,
    extra_prophage_provenance: Mapping[str, Any] | None = None,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
    patch_table_v2_mc_replicate_seed: int = 0,
) -> dict[str, Any]:
    dt = validate_bio_dt(bio_dt_s)
    total_time_s = float(total_days) * 86400.0
    if patch_table_v2_stratum_supply_mode not in PATCH_TABLE_V2_STRATUM_SUPPLY_MODES:
        raise ValueError(
            f"Invalid patch_table_v2_stratum_supply_mode={patch_table_v2_stratum_supply_mode!r}; "
            f"expected one of {PATCH_TABLE_V2_STRATUM_SUPPLY_MODES}"
        )
    if isinstance(patch_table_v2_mc_replicate_seed, bool) or int(patch_table_v2_mc_replicate_seed) < 0:
        raise ValueError(
            f"patch_table_v2_mc_replicate_seed must be a non-negative integer, "
            f"got {patch_table_v2_mc_replicate_seed!r}"
        )
    mc_rep_seed = int(patch_table_v2_mc_replicate_seed)

    if demographic_null:
        l3_eco: dict[str, Any] = {
            "ecology_v2_enabled": True,
            "per_benchmark_cost_override_prohibited": True,
            "colicin_enabled": False,
            "eco_env_stoch_enabled": True,
            "eco_env_tau_days": float(DEMOGRAPHIC_NULL_PARAMS["eco_env_tau_days"]),
            "eco_env_sigma_shared": float(DEMOGRAPHIC_NULL_PARAMS["eco_env_sigma_shared"]),
            "eco_env_sigma_guild": 0.0,
            "guild_partition_alpha": 0.0,
            "eco_host_load_log_sigma": float(DEMOGRAPHIC_NULL_PARAMS["eco_host_load_log_sigma"]),
            "eco_neutral_immigrant_regions": True,
            "eco_immigration_enabled": bool(immigration_enabled),
            "eco_immigration_rate_per_day": float(DEMOGRAPHIC_NULL_PARAMS["eco_immigration_rate_per_day"]),
            "eco_immigration_bolus_cells": float(DEMOGRAPHIC_NULL_PARAMS["eco_immigration_bolus_cells"]),
            "eco_immigrant_fitness_mean": 0.0,
            "eco_immigrant_fitness_sd": 0.0,
            "eco_mutation_enabled": False,
            "eco_mutation_rate_per_day": 0.0,
            "eco_mutant_fitness_mean": 0.0,
            "eco_mutant_fitness_sd": 0.0,
            "plasmid_carriage_cost": 0.0,
            "resistance_cost": 0.0,
            "sos_basal_vivo_scale": 0.0,
            "sos_lysis_prob_div": 0.0,
            "spatial_hetero_overlap": 0.0,
            "toxin_protease_decay_s": float(DEMOGRAPHIC_NULL_PARAMS["toxin_protease_decay_s"]),
            "t_unit_patch_mol_m3": 0.0,
            "patch_table_v2_t_unit_scale": 1.0,
            "t_unit_recalibration_status": provenance.t_unit_recalibration_status,
            "prophage_inducible_hazard_per_s": 0.0,
            "prophage_recalibration_status": provenance.prophage_recalibration_status,
        }
        strains = (
            _isogenic_csr_strains(colicin_active=False)
            if is_isogenic_csr
            else _multiguild_human_strains(colicin_active=False)
        )
    else:
        alpha = (
            float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["guild_partition_alpha_isogenic_csr"])
            if is_isogenic_csr
            else float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["guild_partition_alpha_multiguild"])
        )
        l3_eco = {
            "ecology_v2_enabled": True,
            "per_benchmark_cost_override_prohibited": True,
            "colicin_enabled": True,
            "eco_env_stoch_enabled": True,
            "eco_env_tau_days": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_env_tau_days"]),
            "eco_env_sigma_shared": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_env_sigma_shared"]),
            "eco_env_sigma_guild": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_env_sigma_guild"]),
            "guild_partition_alpha": alpha,
            "eco_host_load_log_sigma": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_host_load_log_sigma"]),
            "eco_neutral_immigrant_regions": False,
            "eco_immigration_enabled": bool(immigration_enabled),
            "eco_immigration_rate_per_day": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_immigration_rate_per_day"]),
            "eco_immigration_bolus_cells": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_immigration_bolus_cells"]),
            "eco_immigrant_fitness_mean": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_immigrant_fitness_mean"]),
            "eco_immigrant_fitness_sd": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_immigrant_fitness_sd"]),
            "eco_mutation_enabled": bool(mutation_enabled),
            "eco_mutation_rate_per_day": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_mutation_rate_per_day"]),
            "eco_mutant_fitness_mean": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_mutant_fitness_mean"]),
            "eco_mutant_fitness_sd": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["eco_mutant_fitness_sd"]),
            "plasmid_carriage_cost": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["plasmid_carriage_cost"]),
            "resistance_cost": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["resistance_cost"]),
            "sos_basal_vivo_scale": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["sos_basal_vivo_scale"]),
            "sos_lysis_prob_div": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["sos_lysis_prob_div"]),
            "spatial_hetero_overlap": float(provenance.spatial_hetero_overlap),
            "toxin_protease_decay_s": float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["toxin_protease_decay_s"]),
            "t_unit_patch_mol_m3": float(provenance.t_unit_patch_mol_m3),
            "patch_table_v2_t_unit_scale": 1.0,
            "t_unit_recalibration_status": provenance.t_unit_recalibration_status,
            "prophage_inducible_hazard_per_s": float(provenance.prophage_inducible_hazard_per_s),
            "prophage_recalibration_status": provenance.prophage_recalibration_status,
        }
        if prophage_hazard_override is not None:
            h_override = float(prophage_hazard_override)
            if not math.isfinite(h_override) or h_override < 0.0:
                raise ValueError(
                    f"prophage_hazard_override must be finite and >= 0, got {prophage_hazard_override!r}"
                )
            l3_eco["prophage_inducible_hazard_per_s"] = h_override
        strains = (
            _isogenic_csr_strains(colicin_active=True, lysogen_strain_types=lysogen_strain_types)
            if is_isogenic_csr
            else _multiguild_human_strains(
                colicin_active=True, lysogen_strain_types=lysogen_strain_types
            )
        )

    eff_copro_rate = float(coprophagy_rate_per_day)
    eff_copro_bolus = float(coprophagy_bolus_cells)
    eff_copro_halflife_h = float(coprophagy_pellet_halflife_h)
    regional_patch_overrides: dict[str, float] = {}
    any_lysogen = any(bool(s.get("is_lysogen", False)) for s in strains)
    if sensitivity_overrides:
        for key, value in sensitivity_overrides.items():
            fval = float(value)
            if key == "prophage_inducible_hazard_per_s" and not any_lysogen:
                raise ValueError(
                    f"Arm {arm_id}: vacuous prophage_inducible_hazard_per_s perturbation is forbidden "
                    "on non-lysogenic (is_lysogen=False) arms (dead knob with PRCC=0)"
                )
            if key == "patch_supply_scale":
                regional_patch_overrides["cecum_patch_supply_scale"] = fval
                regional_patch_overrides["transverse_patch_supply_scale"] = fval
                regional_patch_overrides["descending_patch_supply_scale"] = fval
            elif key == "eco_patch_shed_base_per_h":
                regional_patch_overrides["eco_patch_shed_base_per_h"] = fval
            elif key == "coprophagy_transfer_rate_per_day" and int(cohousing_n_hosts) > 1:
                eff_copro_rate = fval
            elif key == "coprophagy_bolus_cells" and int(cohousing_n_hosts) > 1:
                eff_copro_bolus = fval
            elif key == "coprophagy_pellet_halflife_h" and int(cohousing_n_hosts) > 1:
                eff_copro_halflife_h = fval
            elif key == "t_unit_patch_mol_m3":
                l3_eco["t_unit_patch_mol_m3"] = fval
                l3_eco["patch_table_v2_t_unit_scale"] = (
                    fval / float(provenance.t_unit_patch_mol_m3)
                )
            elif key in l3_eco:
                l3_eco[key] = fval
            else:
                raise ValueError(
                    f"Inactive sensitivity override {key!r} has no active Layer-3 engine target"
                )

    layer3_section: dict[str, Any] = {
        "enabled": True,
        "host_preset": host_preset,
        "interfaces_v2_mode": True,
        "coupling_mode": "sparse_microcolony_occupancy",
        "mucosal_ph_mode": "juxtamucosal_hco3_buffered",
        "use_patch_table_v2": True,
        "patch_table_v2_path": provenance.patch_table_v2_path,
        "patch_table_v2_stratum_supply_mode": patch_table_v2_stratum_supply_mode,
        "patch_table_v2_mc_replicate_seed": mc_rep_seed,
        "allow_reference_patch_table_v2": bool(provenance.dry_run_fixture),
        "allow_deprecated_mucus_accessibility": False,
        "n_patches_per_region": 400,
        "lumen_seed_cells": 1.0e8,
        "ecological_macro_dt_s": DEFAULT_ECOLOGICAL_MACRO_DT_S,
        "stool_window_s": DEFAULT_STOOL_WINDOW_S,
        "summary_interval_steps": 60,
        "checkpoint_final": True,
        "checkpoint_file": f"outputs/{arm_id}_final_v4.h5",
        "timeseries_file": f"outputs/{arm_id}_timeseries.csv",
        "strain_timeseries_file": f"outputs/{arm_id}_strain_timeseries.csv",
        "provenance_file": f"outputs/{arm_id}_provenance.json",
        **regional_patch_overrides,
        **l3_eco,
    }
    if (int(cohousing_n_hosts) > 1 or eff_copro_rate > 0.0) and (
        not math.isfinite(eff_copro_halflife_h) or eff_copro_halflife_h <= 0.0
    ):
        raise ValueError(
            f"coprophagy_pellet_halflife_h must be finite and > 0, got {eff_copro_halflife_h!r}"
        )
    if int(cohousing_n_hosts) > 1:
        layer3_section["cohousing_n_hosts"] = int(cohousing_n_hosts)
        if cohousing_initial_host_strains is not None:
            layer3_section["cohousing_initial_host_strains"] = [
                [int(s) for s in row] for row in cohousing_initial_host_strains
            ]
        layer3_section["coprophagy_transfer_rate_per_day"] = eff_copro_rate
        layer3_section["coprophagy_bolus_cells"] = eff_copro_bolus
        layer3_section["coprophagy_pellet_halflife_h"] = eff_copro_halflife_h
    elif eff_copro_rate > 0.0:
        layer3_section["coprophagy_transfer_rate_per_day"] = eff_copro_rate
        layer3_section["coprophagy_bolus_cells"] = eff_copro_bolus
        layer3_section["coprophagy_pellet_halflife_h"] = eff_copro_halflife_h
    if purge_cfg is not None:
        layer3_section["purge"] = dict(purge_cfg)

    hazard_components = dict(provenance.prophage_hazard_components)
    biosafety_boundaries = dict(BIOSAFETY_SCOPE_BOUNDARIES)
    if provenance.prophage_biosafety_scope_boundaries:
        biosafety_boundaries.update(dict(provenance.prophage_biosafety_scope_boundaries))
        biosafety_boundaries["secondary_amplification_modeled_layer3"] = False
    handoff_prov: dict[str, Any] = {
        "artifact_sha256": provenance.prophage_artifact_sha256,
        "status": provenance.prophage_recalibration_status,
        "layer3_scalar_source": "h_total_1pM_per_s",
        "h_nuclease_1pM_per_s": hazard_components.get("h_nuclease_1pM_per_s"),
        "h_total_1pM_per_s": hazard_components.get("h_total_1pM_per_s"),
        "b12_shielded_h_nuclease_1uM_per_s": hazard_components.get("h_nuclease_1uM_per_s"),
        "b12_shielded_1uM_components_directly_consumed": False,
    }
    if extra_prophage_provenance:
        handoff_prov.update(dict(extra_prophage_provenance))
    return {
        "seed": int(seed),
        "bio_dt": dt,
        "total_time": total_time_s,
        "closure.enforce_reaction_clip": True,
        "layer3": layer3_section,
        "initial_strains": strains,
        # ``_`` keys are the engine parser's explicit metadata/comment channel;
        # they are provenance for audit, not active model knobs.
        "_prophage_biosafety_scope_boundaries": biosafety_boundaries,
        "_prophage_hazard_handoff_provenance": handoff_prov,
    }


def _primary_cohort_blueprints() -> list[dict[str, Any]]:
    """Shared deterministic cohort specifications paired 1:1 between F3a and F3b null."""
    return [
        {
            "prefix": "human_longitudinal",
            "benchmark_id": "LONG-01",
            "target_ids": ("LONG-01", "LONG-02", "LONG-08"),
            "partition": "held_out_frozen_validation",
            "host_preset": "human_mri_v2",
            "n_arms": 20,
            "seed_base": 830100,
            "total_days": 180.0,
            "is_isogenic_csr": False,
            "immigration_enabled": True,
            "mutation_enabled": True,
        },
        {
            "prefix": "muc_strata_human",
            "benchmark_id": "MUC-16S-05",
            "target_ids": ("MUC-QPCR-02", "MUC-QPCR-03", "MUC-16S-01", "MUC-16S-05"),
            "partition": "held_out_frozen_validation",
            "host_preset": "human_mri_v2",
            "n_arms": 10,
            "seed_base": 830200,
            "total_days": 30.0,
            "is_isogenic_csr": False,
            "immigration_enabled": False,
            "mutation_enabled": False,
        },
        {
            "prefix": "host_eco01_porcine",
            "benchmark_id": "HOST-ECO-01",
            "target_ids": ("HOST-ECO-01",),
            "partition": "held_out_frozen_validation",
            "host_preset": "porcine_consistent",
            "n_arms": 10,
            "seed_base": 830300,
            "total_days": 60.0,
            "is_isogenic_csr": False,
            "immigration_enabled": True,
            "mutation_enabled": False,
        },
        {
            "prefix": "kin_col10_murine_spf",
            "benchmark_id": "KIN-COL-10",
            "target_ids": ("KIN-COL-09", "KIN-COL-10", "KIN-COL-11"),
            "partition": "held_out_frozen_validation",
            "host_preset": "murine_conventional_spf",
            "n_arms": 10,
            "seed_base": 830500,
            "total_days": 210.0,
            "is_isogenic_csr": True,
            "immigration_enabled": False,
            "mutation_enabled": False,
        },
        {
            "prefix": "train_diag_long07",
            "benchmark_id": "LONG-07",
            "target_ids": ("LONG-07", "LONG-04", "LONG-06"),
            "partition": "train_calibration_fit",
            "host_preset": "human_mri_v2",
            "n_arms": 10,
            "seed_base": 830700,
            "total_days": 365.0,
            "is_isogenic_csr": False,
            "immigration_enabled": True,
            "mutation_enabled": True,
        },
    ]


def _build_cohort_arms(
    *,
    sub_wave: str,
    provenance: CalibrationProvenance,
    bio_dt_s: float,
    demographic_null: bool,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    variant = "demographic_null" if demographic_null else "mechanistic_frozen"
    suffix = "null" if demographic_null else "mech"
    arms: list[WaveF3ArmSpec] = []

    for bp in _primary_cohort_blueprints():
        for idx in range(bp["n_arms"]):
            seed = bp["seed_base"] + idx
            arm_id = f"{bp['prefix']}_{suffix}_r{idx:02d}"
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset=bp["host_preset"],
                seed=seed,
                total_days=bp["total_days"],
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=bp["is_isogenic_csr"],
                demographic_null=demographic_null,
                immigration_enabled=bp["immigration_enabled"],
                mutation_enabled=bp["mutation_enabled"],
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave=sub_wave,
                    benchmark_id=bp["benchmark_id"],
                    model_variant=variant,
                    partition=bp["partition"],
                    host_preset=bp["host_preset"],
                    seed=seed,
                    config=cfg,
                    target_ids=bp["target_ids"],
                    metadata={
                        "cohort_prefix": bp["prefix"],
                        "replicate_index": idx,
                        "paired_seed": seed,
                        "is_isogenic_csr": bp["is_isogenic_csr"],
                    },
                )
            )

    # TR-12: 5-host comparative suite x 5 replicates = 25 arms
    for host_idx, (host_preset, transit_h) in enumerate(TR12_HOST_SUITE):
        for rep in range(5):
            seed = 830400 + host_idx * 10 + rep
            arm_id = f"tr12_{host_preset}_{suffix}_r{rep:02d}"
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset=host_preset,
                seed=seed,
                total_days=60.0,
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=True,
                demographic_null=demographic_null,
                immigration_enabled=False,
                mutation_enabled=False,
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave=sub_wave,
                    benchmark_id="TR-12",
                    model_variant=variant,
                    partition="held_out_frozen_validation",
                    host_preset=host_preset,
                    seed=seed,
                    config=cfg,
                    target_ids=("TR-12",),
                    metadata={
                        "host_transit_h": transit_h,
                        "replicate_index": rep,
                        "paired_seed": seed,
                        "is_isogenic_csr": True,
                    },
                )
            )

    # COL-07: 6 coupled 3-mouse co-housed cages (84-day murine_strep_spf,
    # Mouse 0 = C, Mouse 1 = R, Mouse 2 = S) via MultiHostCageDriver.
    # Both mechanistic F3a cages and matched demographic-null F3b cages share identical
    # coprophagy coupling rates and host assignments (colicin_enabled=False in null).
    for cage in range(6):
        seed = 830600 + cage * 10
        arm_id = f"col07_c{cage:02d}_{suffix}"
        cfg = _build_base_layer3_config(
            arm_id=arm_id,
            host_preset="murine_strep_spf",
            seed=seed,
            total_days=84.0,
            provenance=provenance,
            bio_dt_s=bio_dt_s,
            is_isogenic_csr=True,
            demographic_null=demographic_null,
            immigration_enabled=False,
            mutation_enabled=False,
            coprophagy_rate_per_day=COL07_COPROPHAGY_RATE_PER_DAY,
            coprophagy_bolus_cells=COL07_COPROPHAGY_BOLUS_CELLS,
            coprophagy_pellet_halflife_h=COL07_COPROPHAGY_PELLET_HALFLIFE_H,
            cohousing_n_hosts=COL07_COHOUSING_N_HOSTS,
            cohousing_initial_host_strains=COL07_INITIAL_HOST_STRAINS,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
        arms.append(
            WaveF3ArmSpec(
                arm_id=arm_id,
                sub_wave=sub_wave,
                benchmark_id="COL-07",
                model_variant=variant,
                partition="held_out_frozen_validation",
                host_preset="murine_strep_spf",
                seed=seed,
                config=cfg,
                target_ids=("COL-07",),
                metadata={
                    "cage_id": cage,
                    "cohousing_n_hosts": COL07_COHOUSING_N_HOSTS,
                    "host_initial_phenotypes": ["C", "R", "S"],
                    "paired_seed": seed,
                    "is_isogenic_csr": True,
                    "cohousing_coupling_implemented": True,
                    "cohousing_status": "COUPLED_MULTIHOST_COHOUSING_CAGE_ENGINE",
                    "source_depth": BENCHMARK_PARTITION_SPECS["COL-07"]["source_depth"],
                },
            )
        )

    return arms


def build_f3a_primary_heldout_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3a (91 CPU arms): frozen mechanistic Held-Out + Train diagnostic arms."""
    return _build_cohort_arms(
        sub_wave="F3a_primary_heldout",
        provenance=provenance,
        bio_dt_s=bio_dt_s,
        demographic_null=False,
        patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
    )


def build_f3b_null_and_purge_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3b (131 CPU arms): matched 3-param demographic null + PurgeProtocol."""
    arms = _build_cohort_arms(
        sub_wave="F3b_null_and_purge",
        provenance=provenance,
        bio_dt_s=bio_dt_s,
        demographic_null=True,
        patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
    )

    purge_protocols = (
        ("lumen_only", 10.0, 1.0, -1.0, ("PurgeProtocol",)),
        (
            "coordinated_mucosal_flush",
            10.0,
            6.0,
            F3B_COORDINATED_POST_PURGE_F_ECOLI,
            ("PurgeProtocol", "MUC-16S-05"),
        ),
    )
    for proto_idx, (protocol_name, wash_mult, shear_mult, f_post, target_ids) in enumerate(
        purge_protocols
    ):
        for rep in range(F3B_PURGE_N_REPLICATES):
            seed = F3B_PURGE_SEED_BASE + rep
            arm_id = f"purge_{protocol_name}_r{rep:02d}"
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset="human_mri_v2",
                seed=seed,
                total_days=21.0,
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=False,
                demographic_null=False,
                immigration_enabled=False,
                mutation_enabled=False,
                purge_cfg={
                    "enabled": True,
                    "protocol": protocol_name,
                    "trigger_time_h": 168.0,
                    "duration_h": 6.0,
                    "lumen_wash_mult": wash_mult,
                    "mucosa_shear_mult": shear_mult,
                    "f_ecoli_post_purge": f_post,
                },
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave="F3b_null_and_purge",
                    benchmark_id="PurgeProtocol",
                    model_variant="purge_protocol",
                    partition="held_out_frozen_validation",
                    host_preset="human_mri_v2",
                    seed=seed,
                    config=cfg,
                    target_ids=target_ids,
                    metadata={
                        "purge_protocol": protocol_name,
                        "protocol_index": proto_idx,
                        "f_ecoli_post_purge": f_post,
                        "replicate_index": rep,
                        "paired_seed": seed,
                    },
                )
            )
    return arms


def build_f3b_purge_controls_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3b_purge_controls (20 CPU arms): mechanical-only purge negative control.

    Holds ``f_ecoli_post_purge = -1.0`` (baseline ``f_ecoli = 0.003`` retained after purge)
    under the identical hydrodynamic flush (``protocol = coordinated_mucosal_flush``,
    ``lumen_wash_mult = 10.0``, ``mucosa_shear_mult = 6.0``) across ``n = 20`` seeds paired
    1:1 with ``F3b_null_and_purge`` (``830800..830819``) so ``MUC-16S-05`` post-cleansing
    dysbiotic expansion is cleanly separated from purely mechanical washout/shear while
    keeping every AWS Batch sub-wave strictly ``<= 150`` arms.
    """
    arms: list[WaveF3ArmSpec] = []
    for rep in range(F3B_PURGE_N_REPLICATES):
        seed = F3B_PURGE_SEED_BASE + rep
        arm_id = f"purge_mechanical_only_control_r{rep:02d}"
        cfg = _build_base_layer3_config(
            arm_id=arm_id,
            host_preset="human_mri_v2",
            seed=seed,
            total_days=21.0,
            provenance=provenance,
            bio_dt_s=bio_dt_s,
            is_isogenic_csr=False,
            demographic_null=False,
            immigration_enabled=False,
            mutation_enabled=False,
            purge_cfg={
                "enabled": True,
                "protocol": "coordinated_mucosal_flush",
                "trigger_time_h": 168.0,
                "duration_h": 6.0,
                "lumen_wash_mult": 10.0,
                "mucosa_shear_mult": 6.0,
                "f_ecoli_post_purge": -1.0,
            },
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
        arms.append(
            WaveF3ArmSpec(
                arm_id=arm_id,
                sub_wave="F3b_purge_controls",
                benchmark_id="PurgeProtocol",
                model_variant="purge_protocol_control",
                partition="held_out_frozen_validation",
                host_preset="human_mri_v2",
                seed=seed,
                config=cfg,
                target_ids=("PurgeProtocol", "MUC-16S-05"),
                metadata={
                    "purge_protocol": "mechanical_only_purge_control",
                    "engine_purge_protocol": "coordinated_mucosal_flush",
                    "control_type": "mechanical_only_negative_control",
                    "f_ecoli_post_purge": -1.0,
                    "f_ecoli_post_purge_held_at_baseline": True,
                    "matched_treatment_protocol": "coordinated_mucosal_flush",
                    "replicate_index": rep,
                    "paired_seed": seed,
                },
            )
        )
    return arms


def build_f3c_global_sensitivity_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    n_lhs_draws: int = DEFAULT_LHS_DRAWS,
    n_cohousing_draws: int = DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    lhs_seed: int = 20280301,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3c (<=150 CPU arms): single-host LHS + COL-07 coupling sensitivity."""
    if n_lhs_draws < MIN_LHS_DRAWS:
        raise ValueError(f"Wave F3c requires n_lhs_draws >= {MIN_LHS_DRAWS}, got {n_lhs_draws}")
    if n_cohousing_draws < 0:
        raise ValueError(f"Wave F3c requires n_cohousing_draws >= 0, got {n_cohousing_draws}")
    total_f3c_arms = 2 * n_lhs_draws + n_cohousing_draws
    if total_f3c_arms > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Wave F3c total arms ({total_f3c_arms} = 2*{n_lhs_draws} + {n_cohousing_draws}) "
            f"exceeds MAX_ARMS_PER_SUB_WAVE={MAX_ARMS_PER_SUB_WAVE}"
        )

    from wave_f3.sensitivity import (
        build_col07_cohousing_uncertainty_specs,
        build_wave_f3_uncertainty_specs,
        generate_cohousing_lhs_design,
        generate_lhs_design,
    )

    specs = build_wave_f3_uncertainty_specs(provenance)
    design = generate_lhs_design(specs, n_draws=n_lhs_draws, seed=lhs_seed)
    regimes: tuple[tuple[str, str, bool, float], ...] = (
        ("human_multiguild", "human_mri_v2", False, 90.0),
        ("murine_csr", "murine_conventional_spf", True, 120.0),
    )

    arms: list[WaveF3ArmSpec] = []
    for draw_idx, draw_row in enumerate(design["draws"]):
        layer3_overrides = {k: float(v) for k, v in draw_row.items()}
        # Deterministic non-zero PatchTableV2 MC replicate seed shared across
        # the paired human/murine arms for this LHS draw so Layer-2 knot
        # posterior uncertainty propagates into PRCC/Sobol cleanly.
        mc_replicate_seed = F3C_PATCH_TABLE_V2_MC_SEED_BASE + draw_idx + 1
        for regime_idx, (regime_name, host_preset, is_csr, days) in enumerate(regimes):
            seed = 831000 + draw_idx * 4 + regime_idx
            arm_id = f"f3c_lhs_{draw_idx:03d}_{regime_name}"
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset=host_preset,
                seed=seed,
                total_days=days,
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=is_csr,
                demographic_null=False,
                immigration_enabled=not is_csr,
                mutation_enabled=not is_csr,
                sensitivity_overrides=layer3_overrides,
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
                patch_table_v2_mc_replicate_seed=mc_replicate_seed,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave="F3c_global_sensitivity",
                    benchmark_id="GLOBAL-SENSITIVITY",
                    model_variant="global_sensitivity",
                    partition="global_sensitivity",
                    host_preset=host_preset,
                    seed=seed,
                    config=cfg,
                    target_ids=("PRCC", "Sobol", "VIF"),
                    metadata={
                        "lhs_draw_index": draw_idx,
                        "lhs_seed": int(lhs_seed),
                        "patch_table_v2_mc_replicate_seed": mc_replicate_seed,
                        "regime": regime_name,
                        "sensitivity_subblock": "single_host_mechanistic",
                        "lhs_parameters": dict(draw_row),
                        "all_lhs_parameters_applied_to_simulator": True,
                    },
                )
            )

    if n_cohousing_draws > 0:
        cohousing_specs = build_col07_cohousing_uncertainty_specs()
        cohousing_seed = int(lhs_seed) + 17
        cohousing_design = generate_cohousing_lhs_design(
            cohousing_specs, n_draws=n_cohousing_draws, seed=cohousing_seed
        )
        for draw_idx, draw_row in enumerate(cohousing_design["draws"]):
            coupling_overrides = {k: float(v) for k, v in draw_row.items()}
            seed = 832000 + draw_idx * 10
            arm_id = f"f3c_col07_coupling_{draw_idx:02d}"
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset="murine_strep_spf",
                seed=seed,
                total_days=84.0,
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=True,
                demographic_null=False,
                immigration_enabled=False,
                mutation_enabled=False,
                coprophagy_rate_per_day=COL07_COPROPHAGY_RATE_PER_DAY,
                coprophagy_bolus_cells=COL07_COPROPHAGY_BOLUS_CELLS,
                coprophagy_pellet_halflife_h=COL07_COPROPHAGY_PELLET_HALFLIFE_H,
                cohousing_n_hosts=COL07_COHOUSING_N_HOSTS,
                cohousing_initial_host_strains=COL07_INITIAL_HOST_STRAINS,
                sensitivity_overrides=coupling_overrides,
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave="F3c_global_sensitivity",
                    benchmark_id="GLOBAL-SENSITIVITY",
                    model_variant="global_sensitivity",
                    partition="global_sensitivity",
                    host_preset="murine_strep_spf",
                    seed=seed,
                    config=cfg,
                    target_ids=("COL-07", "PRCC", "VIF"),
                    metadata={
                        "lhs_draw_index": draw_idx,
                        "lhs_seed": cohousing_seed,
                        "regime": "col07_multihost_coupling",
                        "sensitivity_subblock": "col07_cohousing_coupling",
                        "cohousing_n_hosts": COL07_COHOUSING_N_HOSTS,
                        "host_initial_phenotypes": ["C", "R", "S"],
                        "lhs_parameters": dict(draw_row),
                        "all_lhs_parameters_applied_to_simulator": True,
                    },
                )
            )
    return arms


def resolve_f3d_cell_hazards(
    provenance: CalibrationProvenance,
) -> dict[str, dict[str, Any]]:
    """Resolve exact host-matched Wave F3d lysogen cell hazards from locked F4b & F4a handoffs.

    Returns all 11 prespecified cells across blocks D1 (human 90 d, 3 cells),
    D2 (murine 30 d, 4 cells), D3 (human 90 d PRO-04 brackets, 2 cells), and
    D4 (human 90 d F4b CI95 envelope, 2 cells). Each cell runs ``n = 20`` paired
    seeds for a total of 220 CPU-Spot arms chunked into ``F3d_human_lysogen``
    (140 arms) and ``F3d_murine_lysogen`` (80 arms).
    """
    comp = dict(provenance.prophage_hazard_components)
    ci = dict(comp.get("h_nuclease_1pM_bootstrap_ci95") or {})
    if comp and "h_total_1pM_per_s" in comp and "h_total_1uM_per_s" in comp and ci:
        h_1um = float(comp["h_total_1uM_per_s"])
        h_1pm = float(comp["h_total_1pM_per_s"])
        h_bg = float(comp.get("h_spont_per_s", 0.0)) + float(comp.get("h_ros_per_s", 0.0))
        h_ci_low = h_bg + float(ci["ci_low"])
        h_ci_high = h_bg + float(ci["ci_high"])
        h_pro04_5x = 5.0 * h_1pm
        h_pro04_11x = 11.0 * h_1pm
        f4b_source = "locked_wave_f4b_handoff"
    else:
        h_1um = F4B_REF_H_1UM_SHIELDED_PER_S
        h_1pm = F4B_REF_H_1PM_UNSHIELDED_PER_S
        h_ci_low = F4B_REF_CI95_LOW_PER_S
        h_ci_high = F4B_REF_CI95_HIGH_PER_S
        h_pro04_5x = F4B_REF_PRO04_5X_PER_S
        h_pro04_11x = F4B_REF_PRO04_11X_PER_S
        f4b_source = "dry_run_fixture_locked_f4b_reference"

    h_mur_1um = float(provenance.f4a_murine_h_1uM_per_s)
    h_mur_1pm = float(provenance.f4a_murine_h_1pM_per_s)
    scale_ratio = h_mur_1pm / h_1pm if h_1pm > 0.0 else math.nan

    return {
        "D1_ctrl_0": {
            "block": "D1",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": 0.0,
            "hazard_label": "prophage_free_control",
            "handoff_source": "control_zero_hazard",
            "f4_source_wave": "none",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D1_f4b_1uM_shielded": {
            "block": "D1",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_1um,
            "hazard_label": "f4b_human_1uM_b12_shielded",
            "handoff_source": f4b_source,
            "f4_source_wave": "F4b",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D1_f4b_1pM_unshielded": {
            "block": "D1",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_1pm,
            "hazard_label": "f4b_human_1pM_unshielded",
            "handoff_source": f4b_source,
            "f4_source_wave": "F4b",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D2_ctrl_0": {
            "block": "D2",
            "sub_wave": "F3d_murine_lysogen",
            "host_preset": "murine_strep_spf",
            "total_days": 30.0,
            "is_isogenic_csr": True,
            "hazard_per_s": 0.0,
            "hazard_label": "prophage_free_control",
            "handoff_source": "control_zero_hazard",
            "f4_source_wave": "none",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D2_f4a_murine_1uM_shielded": {
            "block": "D2",
            "sub_wave": "F3d_murine_lysogen",
            "host_preset": "murine_strep_spf",
            "total_days": 30.0,
            "is_isogenic_csr": True,
            "hazard_per_s": h_mur_1um,
            "hazard_label": "f4a_murine_1uM_b12_shielded",
            "handoff_source": provenance.f4a_recalibration_status,
            "f4_source_wave": "F4a",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D2_f4a_murine_1pM_unshielded": {
            "block": "D2",
            "sub_wave": "F3d_murine_lysogen",
            "host_preset": "murine_strep_spf",
            "total_days": 30.0,
            "is_isogenic_csr": True,
            "hazard_per_s": h_mur_1pm,
            "hazard_label": "f4a_murine_1pM_unshielded",
            "handoff_source": provenance.f4a_recalibration_status,
            "f4_source_wave": "F4a",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D2_human_1pM_comparator": {
            "block": "D2",
            "sub_wave": "F3d_murine_lysogen",
            "host_preset": "murine_strep_spf",
            "total_days": 30.0,
            "is_isogenic_csr": True,
            "hazard_per_s": h_1pm,
            "hazard_label": "human_1pM_comparator_in_murine_host",
            "handoff_source": f4b_source,
            "f4_source_wave": "F4b_vs_F4a_scale_comparator",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D3_pro04_5x": {
            "block": "D3",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_pro04_5x,
            "hazard_label": "pro04_secondary_amplification_5x_h_total_1pM",
            "handoff_source": f"{f4b_source}:pro04_5x_bracket",
            "f4_source_wave": "F4b_PRO04_5x",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D3_pro04_11x": {
            "block": "D3",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_pro04_11x,
            "hazard_label": "pro04_secondary_amplification_11x_h_total_1pM",
            "handoff_source": f"{f4b_source}:pro04_11x_bracket",
            "f4_source_wave": "F4b_PRO04_11x",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D4_f4b_ci95_low": {
            "block": "D4",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_ci_low,
            "hazard_label": "f4b_ci95_low_envelope",
            "handoff_source": f"{f4b_source}:ci95_low",
            "f4_source_wave": "F4b_CI95_low",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
        "D4_f4b_ci95_high": {
            "block": "D4",
            "sub_wave": "F3d_human_lysogen",
            "host_preset": "human_mri_v2",
            "total_days": 90.0,
            "is_isogenic_csr": False,
            "hazard_per_s": h_ci_high,
            "hazard_label": "f4b_ci95_high_envelope",
            "handoff_source": f"{f4b_source}:ci95_high",
            "f4_source_wave": "F4b_CI95_high",
            "cross_host_scale_ratio_murine_vs_human_1pM": scale_ratio,
        },
    }


def _build_f3d_cells(
    *,
    sub_wave: str,
    cell_ids: tuple[str, ...],
    seed_base: int,
    provenance: CalibrationProvenance,
    bio_dt_s: float,
    n_paired_seeds: int = F3D_PAIRED_SEEDS_PER_CELL,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    if n_paired_seeds < 2:
        raise ValueError(f"Wave F3d requires n_paired_seeds >= 2, got {n_paired_seeds}")
    resolved = resolve_f3d_cell_hazards(provenance)
    total_arms = len(cell_ids) * n_paired_seeds
    if total_arms > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Wave F3d sub-wave {sub_wave} has {total_arms} arms > MAX_ARMS_PER_SUB_WAVE={MAX_ARMS_PER_SUB_WAVE}"
        )

    arms: list[WaveF3ArmSpec] = []
    for cell_id in cell_ids:
        spec = resolved[cell_id]
        hazard = float(spec["hazard_per_s"])
        for rep in range(n_paired_seeds):
            seed = seed_base + rep
            arm_id = f"f3d_{cell_id.lower()}_r{rep:02d}"
            extra_prov = {
                "f3d_campaign": True,
                "f3d_block": spec["block"],
                "f3d_cell_id": cell_id,
                "f3d_hazard_label": spec["hazard_label"],
                "f3d_applied_hazard_per_s": hazard,
                "f3d_handoff_source": spec["handoff_source"],
                "f3d_f4_source_wave": spec["f4_source_wave"],
                "f4b_artifact_path": provenance.prophage_artifact_path or LOCKED_F4B_HANDOFF_PATH,
                "f4b_artifact_sha256": provenance.prophage_artifact_sha256 or LOCKED_F4B_HANDOFF_SHA256,
                "f4a_artifact_path": provenance.f4a_artifact_path,
                "f4a_artifact_sha256": provenance.f4a_artifact_sha256,
                "f4a_murine_h_1uM_per_s": float(provenance.f4a_murine_h_1uM_per_s),
                "f4a_murine_h_1pM_per_s": float(provenance.f4a_murine_h_1pM_per_s),
                "cross_host_scale_ratio_murine_vs_human_1pM": float(
                    spec["cross_host_scale_ratio_murine_vs_human_1pM"]
                ),
                "secondary_amplification_modeled_layer3": False,
                "lysogen_target_strain_type": 1,
            }
            cfg = _build_base_layer3_config(
                arm_id=arm_id,
                host_preset=str(spec["host_preset"]),
                seed=seed,
                total_days=float(spec["total_days"]),
                provenance=provenance,
                bio_dt_s=bio_dt_s,
                is_isogenic_csr=bool(spec["is_isogenic_csr"]),
                demographic_null=False,
                immigration_enabled=False,
                mutation_enabled=False,
                lysogen_strain_types=frozenset({1}),
                prophage_hazard_override=hazard,
                extra_prophage_provenance=extra_prov,
                patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
            )
            arms.append(
                WaveF3ArmSpec(
                    arm_id=arm_id,
                    sub_wave=sub_wave,
                    benchmark_id="F3D-LYSOGEN",
                    model_variant="lysogen_hazard_sweep",
                    partition="lysogen_hazard_campaign",
                    host_preset=str(spec["host_preset"]),
                    seed=seed,
                    config=cfg,
                    target_ids=("PROPHAGE-01", "PROPHAGE-02", "PRO-04"),
                    metadata={
                        "f3d_block": spec["block"],
                        "f3d_cell_id": cell_id,
                        "hazard_per_s": hazard,
                        "hazard_label": spec["hazard_label"],
                        "handoff_source": spec["handoff_source"],
                        "f4_source_wave": spec["f4_source_wave"],
                        "total_days": float(spec["total_days"]),
                        "is_isogenic_csr": bool(spec["is_isogenic_csr"]),
                        "lysogen_target_strain_type": 1,
                        "is_lysogen_active": True,
                        "replicate_index": rep,
                        "paired_seed": seed,
                        "n_paired_seeds": int(n_paired_seeds),
                    },
                )
            )
    return arms


def build_f3d_human_lysogen_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    n_paired_seeds: int = F3D_PAIRED_SEEDS_PER_CELL,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3d_human_lysogen (140 CPU arms <= 150): D1 (60) + D3 (40) + D4 (40)."""
    return _build_f3d_cells(
        sub_wave="F3d_human_lysogen",
        cell_ids=F3D_HUMAN_CELL_ORDER,
        seed_base=F3D_HUMAN_SEED_BASE,
        provenance=provenance,
        bio_dt_s=bio_dt_s,
        n_paired_seeds=n_paired_seeds,
        patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
    )


def build_f3d_murine_lysogen_configs(
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    n_paired_seeds: int = F3D_PAIRED_SEEDS_PER_CELL,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Build Sub-Wave F3d_murine_lysogen (80 CPU arms <= 150): D2 murine + human comparator."""
    return _build_f3d_cells(
        sub_wave="F3d_murine_lysogen",
        cell_ids=F3D_MURINE_CELL_ORDER,
        seed_base=F3D_MURINE_SEED_BASE,
        provenance=provenance,
        bio_dt_s=bio_dt_s,
        n_paired_seeds=n_paired_seeds,
        patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
    )


def build_wave_f3_sub_wave(
    sub_wave: str,
    provenance: CalibrationProvenance,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    n_lhs_draws: int = DEFAULT_LHS_DRAWS,
    n_cohousing_draws: int = DEFAULT_COHOUSING_SENSITIVITY_DRAWS,
    lhs_seed: int = 20280301,
    patch_table_v2_stratum_supply_mode: str = DEFAULT_PATCH_TABLE_V2_STRATUM_SUPPLY_MODE,
) -> list[WaveF3ArmSpec]:
    """Dispatch builder for one bounded Wave F3 sub-wave."""
    if sub_wave == "F3a_primary_heldout":
        return build_f3a_primary_heldout_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    if sub_wave == "F3b_null_and_purge":
        return build_f3b_null_and_purge_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    if sub_wave == "F3b_purge_controls":
        return build_f3b_purge_controls_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    if sub_wave == "F3c_global_sensitivity":
        return build_f3c_global_sensitivity_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            n_lhs_draws=n_lhs_draws,
            n_cohousing_draws=n_cohousing_draws,
            lhs_seed=lhs_seed,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    if sub_wave == "F3d_human_lysogen":
        return build_f3d_human_lysogen_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    if sub_wave == "F3d_murine_lysogen":
        return build_f3d_murine_lysogen_configs(
            provenance,
            bio_dt_s=bio_dt_s,
            patch_table_v2_stratum_supply_mode=patch_table_v2_stratum_supply_mode,
        )
    raise ValueError(f"Unknown Wave F3 sub-wave: {sub_wave!r}")


def _assert_single_invariant_key(
    arm: WaveF3ArmSpec,
    key: str,
    val: Any,
    ref_val: Any,
) -> None:
    if ref_val is None:
        if key in OPTIONAL_BRANCH_C_INVARIANT_KEYS and val is None:
            return
        raise ValueError(
            f"Per-benchmark override on {arm.arm_id} ({arm.benchmark_id}) "
            f"for {key}: expected {ref_val!r}, got {val!r}"
        )
    if isinstance(ref_val, bool):
        if val is not ref_val:
            raise ValueError(
                f"Per-benchmark override on {arm.arm_id} ({arm.benchmark_id}) "
                f"for {key}: expected {ref_val!r}, got {val!r}"
            )
        return
    if isinstance(ref_val, str):
        if not isinstance(val, str) or val != ref_val:
            raise ValueError(
                f"Per-benchmark override on {arm.arm_id} ({arm.benchmark_id}) "
                f"for {key}: expected {ref_val!r}, got {val!r}"
            )
        return
    if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isclose(
        float(val), float(ref_val), rel_tol=1.0e-12, abs_tol=1.0e-15
    ):
        raise ValueError(
            f"Per-benchmark override on {arm.arm_id} ({arm.benchmark_id}) "
            f"for {key}: expected {ref_val!r}, got {val!r}"
        )


def _assert_single_mechanistic_arm_invariants(
    arm: WaveF3ArmSpec,
    reference: dict[str, Any],
    *,
    invariant_keys: Sequence[str] = FROZEN_INVARIANT_LAYER3_KEYS,
) -> None:
    l3 = arm.config.get("layer3", {})
    if l3.get("per_benchmark_cost_override_prohibited") is not True:
        raise ValueError(
            f"Anti-circularity violation on {arm.arm_id}: "
            "per_benchmark_cost_override_prohibited must be true"
        )
    if arm.benchmark_id in EXCLUDED_POSITIVE_CONTROLS:
        raise ValueError(
            f"Excluded control {arm.benchmark_id!r} cannot enter Wave F3 arm {arm.arm_id}"
        )
    expected_alpha = (
        float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["guild_partition_alpha_isogenic_csr"])
        if arm.metadata.get("is_isogenic_csr", False)
        else float(FROZEN_GLOBAL_MECHANISTIC_PARAMS["guild_partition_alpha_multiguild"])
    )
    actual_alpha = float(l3.get("guild_partition_alpha", math.nan))
    if abs(actual_alpha - expected_alpha) > 1.0e-12:
        raise ValueError(
            f"Per-benchmark guild_partition_alpha override on {arm.arm_id}: "
            f"expected {expected_alpha}, got {actual_alpha}"
        )
    for key in invariant_keys:
        _assert_single_invariant_key(arm, key, l3.get(key), reference[key])


def assert_no_per_benchmark_overrides(arms: Sequence[WaveF3ArmSpec]) -> None:
    """Fail closed if any mechanistic Train/Held-Out/F3d arm alters the frozen global vector."""
    mech_arms = [
        arm
        for arm in arms
        if arm.model_variant
        in {"mechanistic_frozen", "purge_protocol", "purge_protocol_control", "lysogen_hazard_sweep"}
    ]
    if not mech_arms:
        return

    first_l3 = mech_arms[0].config.get("layer3", {})
    reference = {key: first_l3.get(key) for key in FROZEN_INVARIANT_LAYER3_KEYS}
    for key in ("plasmid_carriage_cost", "resistance_cost", "sos_basal_vivo_scale", "eco_env_sigma_guild"):
        expected = float(FROZEN_GLOBAL_MECHANISTIC_PARAMS[key])
        if not isinstance(reference[key], (int, float)) or not math.isclose(
            float(reference[key]), expected, rel_tol=1.0e-12, abs_tol=1.0e-15
        ):
            raise ValueError(
                f"Frozen global parameter {key} drifted from locked value {expected}: "
                f"got {reference[key]!r}"
            )

    for arm in mech_arms:
        keys = (
            FROZEN_INVARIANT_F3D_LAYER3_KEYS
            if arm.model_variant == "lysogen_hazard_sweep"
            else FROZEN_INVARIANT_LAYER3_KEYS
        )
        _assert_single_mechanistic_arm_invariants(arm, reference, invariant_keys=keys)


def assert_demographic_null_parity(
    mech_arms: Sequence[WaveF3ArmSpec],
    null_arms: Sequence[WaveF3ArmSpec],
) -> None:
    """Verify every demographic-null arm matches its mechanistic pair's host preset & seed."""
    mech_by_pair = {
        (arm.benchmark_id, arm.host_preset, arm.seed): arm
        for arm in mech_arms
        if arm.model_variant == "mechanistic_frozen"
    }
    null_filtered = [arm for arm in null_arms if arm.model_variant == "demographic_null"]
    if len(null_filtered) != len(mech_by_pair):
        raise ValueError(
            f"Demographic-null arm count ({len(null_filtered)}) does not match "
            f"mechanistic cohort count ({len(mech_by_pair)})"
        )
    for null_arm in null_filtered:
        pair_key = (null_arm.benchmark_id, null_arm.host_preset, null_arm.seed)
        if pair_key not in mech_by_pair:
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} lacks matched mechanistic pair {pair_key}"
            )
        l3 = null_arm.config.get("layer3", {})
        if l3.get("colicin_enabled") is not False:
            raise ValueError(f"Demographic-null arm {null_arm.arm_id} must disable colicin")
        if not math.isclose(float(l3.get("guild_partition_alpha", -1.0)), 0.0, abs_tol=1.0e-12):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} must set guild_partition_alpha=0.0"
            )
        if not math.isclose(float(l3.get("eco_env_sigma_guild", -1.0)), 0.0, abs_tol=1.0e-12):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} must set eco_env_sigma_guild=0.0"
            )
        mech_l3 = mech_by_pair[pair_key].config.get("layer3", {})
        if int(l3.get("cohousing_n_hosts", 1)) != int(mech_l3.get("cohousing_n_hosts", 1)):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} cohousing_n_hosts mismatch vs mechanistic pair"
            )
        if not math.isclose(
            float(l3.get("coprophagy_transfer_rate_per_day", 0.0)),
            float(mech_l3.get("coprophagy_transfer_rate_per_day", 0.0)),
            rel_tol=1.0e-12,
            abs_tol=1.0e-15,
        ):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} coprophagy_transfer_rate_per_day mismatch vs mechanistic pair"
            )
        for copro_key, default_val in (
            ("coprophagy_bolus_cells", 1.0e5),
            ("coprophagy_pellet_halflife_h", COL07_COPROPHAGY_PELLET_HALFLIFE_H),
        ):
            if not math.isclose(
                float(l3.get(copro_key, default_val)),
                float(mech_l3.get(copro_key, default_val)),
                rel_tol=1.0e-12,
                abs_tol=1.0e-15,
            ):
                raise ValueError(
                    f"Demographic-null arm {null_arm.arm_id} {copro_key} mismatch vs mechanistic pair"
                )
        if l3.get("cohousing_initial_host_strains") != mech_l3.get("cohousing_initial_host_strains"):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} cohousing_initial_host_strains mismatch vs mechanistic pair"
            )
        if l3.get("patch_table_v2_stratum_supply_mode") != mech_l3.get(
            "patch_table_v2_stratum_supply_mode"
        ):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} patch_table_v2_stratum_supply_mode "
                "mismatch vs mechanistic pair"
            )
        if int(l3.get("patch_table_v2_mc_replicate_seed", 0)) != int(
            mech_l3.get("patch_table_v2_mc_replicate_seed", 0)
        ):
            raise ValueError(
                f"Demographic-null arm {null_arm.arm_id} patch_table_v2_mc_replicate_seed "
                "mismatch vs mechanistic pair"
            )
