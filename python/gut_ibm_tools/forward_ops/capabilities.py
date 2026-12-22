"""Machine-readable forward_ops capability summary for held-out empirical scoring.

Maps all 32 authoritative held-out falsification targets to their forward
operators, target scopes, and evaluability status so Workbench can re-score
targets cleanly without silent denominator pooling. Calibration or purely
observational rows are not counted as held-out targets.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from ..path_utils import prepare_output_file

SCHEMA_VERSION = "2.0.0"

_UNITS_MOD = "gut_ibm_tools.forward_ops.units"
_MICROSCOPY_MOD = "gut_ibm_tools.forward_ops.microscopy"
_LEAN_SNAPSHOT_MOD = "gut_ibm_tools.forward_ops.lean_snapshot"
_HIERARCHY_MOD = "gut_ibm_tools.forward_ops.hierarchy"
_ECOLOGY_OPS_MOD = "gut_ibm_tools.forward_ops.layer3_ecology_ops"


def _target_entry(
    target_id: str,
    pillar: str,
    *,
    evaluable: bool,
    operator_module: str | None,
    operator_function: str | None,
    target_scope: str,
    required_unit: str,
    required_matrix: str,
    notes: str,
) -> dict[str, Any]:
    return {
        "target_id": target_id,
        "pillar": pillar,
        "evaluable": evaluable,
        "operator_module": operator_module,
        "operator_function": operator_function,
        "target_scope": target_scope,
        "required_unit": required_unit,
        "required_matrix": required_matrix,
        "notes": notes,
    }


def _pillar2_qpcr_targets() -> list[dict[str, Any]]:
    return [
        _target_entry(
            f"MUC-QPCR-{idx:02d}",
            "pillar2_mucosal_qpcr",
            evaluable=True,
            operator_module=_UNITS_MOD,
            operator_function="convert_16s_operon_copies",
            target_scope="focal_e_coli",
            required_unit="qpcr_copies_per_mg",
            required_matrix="biopsy",
            notes="Biopsy-mass + 16S operon copy-number + deep/superficial mucus strata converters.",
        )
        for idx in range(1, 4)
    ]


def _pillar2_16s_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in (1, 3, 5):
        if idx == 5:
            targets.append(
                _target_entry(
                    "MUC-16S-05",
                    "pillar2_mucosal_16s",
                    evaluable=True,
                    operator_module=_UNITS_MOD,
                    operator_function="convert_depth_resolved_mucus_16s",
                    target_scope="whole_microbiome",
                    required_unit="superficial_to_deep_ratio",
                    required_matrix="mucus",
                    notes=(
                        "Depth-resolved superficial/deep mucus 16S converter consuming "
                        "mucosa_inner_cells/mucosa_outer_cells or lean-snapshot z-profiles "
                        "(Yilmaz et al. 2026)."
                    ),
                )
            )
        else:
            targets.append(
                _target_entry(
                    f"MUC-16S-{idx:02d}",
                    "pillar2_mucosal_16s",
                    evaluable=True,
                    operator_module=_UNITS_MOD,
                    operator_function="convert_whole_microbiome_relative_abundance",
                    target_scope="whole_microbiome",
                    required_unit="relative_abundance_percent",
                    required_matrix="mucus",
                    notes="Whole-microbiome compositional 16S converter + mucus strata partition.",
                )
            )
    return targets


def _pillar2_spatial_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in (2, 3, 4, 5, 8):
        if idx == 8:
            targets.append(
                _target_entry(
                    "SPAT-08",
                    "pillar2_spatial_fish",
                    evaluable=True,
                    operator_module=_LEAN_SNAPSHOT_MOD,
                    operator_function="score_lean_snapshot_spat08_spat09_spat03",
                    target_scope="focal_e_coli",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes=(
                        "Lean-snapshot 75 um 2D open-FOV crypt lattice (<12.2% E. coli), "
                        "growth-coupled rRNA + 17% unprobed flora, radial z-slice export "
                        "(Duncan, Carey-Ewend & Vaishnava 2021)."
                    ),
                )
            )
        elif idx == 3:
            targets.append(
                _target_entry(
                    "SPAT-03",
                    "pillar2_spatial_fish",
                    evaluable=True,
                    operator_module=_LEAN_SNAPSHOT_MOD,
                    operator_function="score_lean_snapshot_spat08_spat09_spat03",
                    target_scope="focal_e_coli",
                    required_unit="morans_i_occupancy",
                    required_matrix="mucus",
                    notes=(
                        "Single-genus 2D patch-lattice Moran's I and occupancy clustering "
                        "from packed 18 B LeanLatticePatchRecord (Mondragon-Palomino et al. "
                        "2022; multi-taxon co-localization remains outside single-continuum VBF)."
                    ),
                )
            )
        elif idx == 2:
            targets.append(
                _target_entry(
                    "SPAT-02",
                    "pillar2_spatial_fish",
                    evaluable=True,
                    operator_module=_MICROSCOPY_MOD,
                    operator_function="export_radial_z_slices",
                    target_scope="focal_e_coli",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes="Optical z-sectioning + radial mucus depth profile (Taguer et al. 2024).",
                )
            )
        else:
            targets.append(
                _target_entry(
                    f"SPAT-{idx:02d}",
                    "pillar2_spatial_fish",
                    evaluable=False,
                    operator_module=None,
                    operator_function=None,
                    target_scope="multi_species_gut",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes=(
                        "Protocol-Capped: requires explicit multi-taxon FISH co-localization "
                        "beyond single-continuum VBF (Mondragon-Palomino et al. 2022)."
                    ),
                )
            )
    return targets


def _pillar3_longitudinal_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in (1, 2, 4, 5, 6, 7, 8):
        scope = "strain_within_e_coli" if idx <= 5 else "multi_species_gut"
        unit = "strain_fraction" if idx <= 5 else "relative_abundance_percent"
        if idx == 7:
            targets.append(
                _target_entry(
                    "LONG-07",
                    "pillar3_longitudinal",
                    evaluable=True,
                    operator_module=_HIERARCHY_MOD,
                    operator_function="score_long07_dual_taylor_law",
                    target_scope=scope,
                    required_unit=unit,
                    required_matrix="feces",
                    notes=(
                        "Dual absolute-count and simplex Taylor-law scorer paired with "
                        "format_version=4 /stool/ lineage export (Wolff, Shoemaker & Garud 2023)."
                    ),
                )
            )
        else:
            extra = (
                " Explicitly tagged model_scope_limit for Bacteroides fragilis."
                if idx == 5
                else " Backed by format_version=4 /stool/ flux export."
            )
            targets.append(
                _target_entry(
                    f"LONG-{idx:02d}",
                    "pillar3_longitudinal",
                    evaluable=True,
                    operator_module=_HIERARCHY_MOD,
                    operator_function="split_hierarchical_scoring",
                    target_scope=scope,
                    required_unit=unit,
                    required_matrix="feces",
                    notes=f"Explicit {scope} hierarchical detection/censoring scoring.{extra}",
                )
            )
    return targets


def _pillar4_colicin_targets() -> list[dict[str, Any]]:
    col_evaluable = {
        4: (
            _ECOLOGY_OPS_MOD,
            "score_col04_paired_advantage",
            "strain_within_e_coli",
            "paired_log10_decades",
            "feces",
            "Protocol-bounded paired producer-vs-kill-null log10 abundance advantage (Ghazaryan et al. 2019).",
        ),
        7: (
            _HIERARCHY_MOD,
            "split_hierarchical_scoring",
            "strain_within_e_coli",
            "strain_fraction",
            "feces",
            "Cage/mouse/pellet 1% LOD dominant-strain replacement via format_version=4 /stool/ flux (Kirkup & Riley 2004).",
        ),
    }
    targets: list[dict[str, Any]] = []
    for idx in (1, 4, 5, 6, 7):
        if idx in col_evaluable:
            mod, fn, scope, unit, matrix, note = col_evaluable[idx]
            targets.append(
                _target_entry(
                    f"COL-{idx:02d}",
                    "pillar4_colicin_ecology",
                    evaluable=True,
                    operator_module=mod,
                    operator_function=fn,
                    target_scope=scope,
                    required_unit=unit,
                    required_matrix=matrix,
                    notes=note,
                )
            )
        else:
            targets.append(
                _target_entry(
                    f"COL-{idx:02d}",
                    "pillar4_colicin_ecology",
                    evaluable=False,
                    operator_module=None,
                    operator_function=None,
                    target_scope="strain_within_e_coli",
                    required_unit="strain_fraction",
                    required_matrix="simulation_snapshot",
                    notes=(
                        "Protocol-Capped: Layer-1 in-vitro/agar or pairwise microcosm assay "
                        "outside Layer-3 whole-gut forward_ops scope."
                    ),
                )
            )
    return targets


def _authoritative_extended_targets() -> list[dict[str, Any]]:
    """Extended authoritative held-out targets spanning spatial, transit, host, and kinetic pillars."""
    czi_capped_note = (
        "Protocol-Capped: off-sandbox 7.22 GB raw CZI confocal microscopy archive "
        "(Shi et al. 2019 Zenodo 3457273 / 3458641-3458642); unwired from convert_mucus_strata "
        "to prevent false-positive operator coverage."
    )
    return [
        _target_entry(
            "SPAT-09",
            "pillar1_spatial_organization",
            evaluable=True,
            operator_module=_LEAN_SNAPSHOT_MOD,
            operator_function="score_lean_snapshot_spat08_spat09_spat03",
            target_scope="whole_microbiome",
            required_unit="sterile_inner_mucus_depth",
            required_matrix="mucus",
            notes=(
                "Measures sterile inner-mucus depth (spat09_sterile_inner_mucus_depth_um, "
                "distance in um from epithelium z=0 to deepest observed agent) alongside "
                "diagnostic z >= 50 um exclusion fraction from packed 30 B LeanAgentRecord "
                "(Sharba et al. 2019)."
            ),
        ),
        _target_entry(
            "SPAT-DS-01",
            "pillar1_spatial_organization",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="whole_microbiome",
            required_unit="raw_czi_confocal_stack",
            required_matrix="mucus",
            notes=czi_capped_note,
        ),
        _target_entry(
            "SPAT-DS-02",
            "pillar1_spatial_organization",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="whole_microbiome",
            required_unit="raw_czi_confocal_stack",
            required_matrix="mucus",
            notes=czi_capped_note,
        ),
        _target_entry(
            "TR-12",
            "pillar3_transit_turnover",
            evaluable=True,
            operator_module=_ECOLOGY_OPS_MOD,
            operator_function="score_tr12_turnover_gradient",
            target_scope="focal_e_coli",
            required_unit="producer_frequency",
            required_matrix="feces",
            notes=(
                "Cross-host transit-time vs colicin-producer frequency gradient (Barnes, Sidhu "
                "& Gordon 2007, tau=3.96 h switch); quantitative threshold awaits Wave F1 T_unit_patch."
            ),
        ),
        _target_entry(
            "HOST-ECO-01",
            "pillar3_host_ecology",
            evaluable=True,
            operator_module=_ECOLOGY_OPS_MOD,
            operator_function="score_host_eco01_porcine_amova",
            target_scope="focal_e_coli",
            required_unit="regional_amova_variance_pct",
            required_matrix="biopsy",
            notes=(
                "Porcine regional AMOVA variance partitioning (25.3% target) and proximal-to-distal "
                "ColE2 gradient from per-region Layer-3 strain census (Abraham, Gordon et al. 2012)."
            ),
        ),
        _target_entry(
            "HOST-ECO-02",
            "pillar3_host_ecology",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="phylogroup_distribution",
            required_matrix="host_sample",
            notes=(
                "Protocol-Capped: cross-species wildlife phylogroup survey (Smati et al. 2015) "
                "lacking a parameterized Layer-3 host morphometry preset."
            ),
        ),
        _target_entry(
            "KIN-COL-09",
            "pillar4_colicin_kinetics",
            evaluable=True,
            operator_module=_ECOLOGY_OPS_MOD,
            operator_function="score_kin_col09_sos_induction_fraction",
            target_scope="colicin_e2_operon",
            required_unit="sos_lysis_rate_per_s",
            required_matrix="mucus",
            notes=(
                "Protocol-bounded SOS-lysis rate proxy (sos_lysis_deaths / producer_cell_seconds) "
                "for Majeed, Gillor, Kerr & Riley 2010; does not model GFP operon fluorescence kinetics."
            ),
        ),
        _target_entry(
            "KIN-COL-10",
            "pillar4_colicin_kinetics",
            evaluable=True,
            operator_module=_ECOLOGY_OPS_MOD,
            operator_function="score_kin_col10_csr_dynamics",
            target_scope="focal_e_coli",
            required_unit="strain_fraction",
            required_matrix="feces",
            notes=(
                "7-month C/S/R prevalence and R/(R+S) resistance trajectory from format_version=4 "
                "/stool/ flux (Gordon, Riley & Pinou 1998); quantitative calibration awaits Wave F1 T_unit_patch."
            ),
        ),
        _target_entry(
            "KIN-COL-11",
            "pillar4_colicin_kinetics",
            evaluable=True,
            operator_module=_ECOLOGY_OPS_MOD,
            operator_function="score_kin_col11_luminal_toxin_persistence",
            target_scope="focal_e_coli",
            required_unit="half_life_min",
            required_matrix="lumen",
            notes=(
                "Protocol-bounded first-order luminal protease decay half-life (>=45 min target, "
                "Bosak et al. 2018); quarantined prophage secondary lysis excluded."
            ),
        ),
    ]


def _build_target_catalog() -> list[dict[str, Any]]:
    return (
        _pillar2_qpcr_targets()
        + _pillar2_16s_targets()
        + _pillar2_spatial_targets()
        + _pillar3_longitudinal_targets()
        + _pillar4_colicin_targets()
        + _authoritative_extended_targets()
    )


def build_forward_ops_capability_summary() -> dict[str, Any]:
    """Return machine-readable forward_ops capability summary across 32 held-out targets."""
    targets = _build_target_catalog()
    total = len(targets)
    evaluable = sum(1 for item in targets if item["evaluable"])
    protocol_capped = total - evaluable
    miswired_czi = sum(
        1
        for item in targets
        if item["target_id"] in {"SPAT-DS-01", "SPAT-DS-02"}
        and (item["evaluable"] or item["operator_function"] is not None)
    )
    return {
        "schema_version": SCHEMA_VERSION,
        "summary": {
            "total_held_out_targets": total,
            "evaluable_targets": evaluable,
            "protocol_capped_targets": protocol_capped,
            "evaluable_fraction": round(evaluable / float(total), 4),
            "baseline_evaluable_targets": 1,
            "meets_50pct_gate": evaluable * 2 >= total,
            "miswired_czi_operators": miswired_czi,
        },
        "converters": {
            "units": [
                "convert_biopsy_mass",
                "convert_16s_operon_copies",
                "convert_whole_microbiome_relative_abundance",
                "convert_mucus_strata",
                "convert_depth_resolved_mucus_16s",
            ],
            "microscopy": [
                "growth_coupled_rrna_fluorescence",
                "build_crypt_lattice_fov",
                "export_radial_z_slices",
            ],
            "lean_snapshot": [
                "read_layer2_lean_snapshot",
                "score_lean_snapshot_spat08_spat09_spat03",
            ],
            "detection": [
                "apply_sequencing_relative_abundance_lod",
                "observe_amplicon_sequencing",
                "observe_selective_cfu_plating",
                "observe_qpcr_copies",
                "score_detection_by_scope",
            ],
            "hierarchy": [
                "export_hierarchical_samples",
                "export_layer3_luminal_lineages",
                "read_layer3_stool_compartment",
                "export_layer3_stool_lineages",
                "apply_amplicon_sequencing_to_hierarchy",
                "hierarchical_detection_summary",
                "split_hierarchical_scoring",
                "score_long07_dual_taylor_law",
            ],
            "layer3_ecology_ops": [
                "score_tr12_turnover_gradient",
                "score_host_eco01_porcine_amova",
                "score_kin_col09_sos_induction_fraction",
                "score_kin_col10_csr_dynamics",
                "score_kin_col11_luminal_toxin_persistence",
                "score_col04_paired_advantage",
            ],
        },
        "supported_target_scopes": [
            "focal_e_coli",
            "whole_microbiome",
            "strain_within_e_coli",
            "multi_species_gut",
            "enterobacteriaceae",
            "lineage_within_enterobacteriaceae",
        ],
        "targets": targets,
    }


def export_forward_ops_capability_summary(output_path: str | Path) -> Path:
    """Write the capability summary JSON to ``output_path`` via validated path helpers."""
    dest = prepare_output_file(Path(output_path))
    payload = build_forward_ops_capability_summary()
    dest.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return dest
