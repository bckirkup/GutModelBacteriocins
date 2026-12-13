"""Machine-readable forward_ops capability summary for held-out empirical scoring.

Maps all 32 held-out empirical targets (Pillar 2 MUC-QPCR-01..04,
MUC-16S-01..05, SPAT-01..08, LONG-01..08, COL-01..07) to their forward
operators, target scopes, and evaluability status so Workbench can re-score
targets cleanly without silent denominator pooling.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from ..path_utils import prepare_output_file

SCHEMA_VERSION = "1.0.0"

_UNITS_MOD = "gut_ibm_tools.forward_ops.units"
_MICROSCOPY_MOD = "gut_ibm_tools.forward_ops.microscopy"
_DETECTION_MOD = "gut_ibm_tools.forward_ops.detection"
_HIERARCHY_MOD = "gut_ibm_tools.forward_ops.hierarchy"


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
        for idx in range(1, 5)
    ]


def _pillar2_16s_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in range(1, 6):
        is_eval = idx in (1, 3, 5)
        targets.append(
            _target_entry(
                f"MUC-16S-{idx:02d}",
                "pillar2_mucosal_16s",
                evaluable=is_eval,
                operator_module=_UNITS_MOD if is_eval else None,
                operator_function="convert_whole_microbiome_relative_abundance" if is_eval else None,
                target_scope="whole_microbiome",
                required_unit="relative_abundance_percent",
                required_matrix="mucus",
                notes=(
                    "Whole-microbiome compositional 16S converter + mucus strata partition."
                    if is_eval
                    else "Requires multi-taxon anaerobic species dynamics beyond VBF continuum."
                ),
            )
        )
    return targets


def _pillar2_spatial_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in range(1, 9):
        if idx == 8:
            targets.append(
                _target_entry(
                    "SPAT-08",
                    "pillar2_spatial_fish",
                    evaluable=True,
                    operator_module=_MICROSCOPY_MOD,
                    operator_function="build_crypt_lattice_fov",
                    target_scope="focal_e_coli",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes="75 um 2D open-FOV crypt lattice (<12.2% E. coli), growth-coupled rRNA + 17% unprobed flora, radial z-slice export.",
                )
            )
        elif idx in (1, 2):
            targets.append(
                _target_entry(
                    f"SPAT-{idx:02d}",
                    "pillar2_spatial_fish",
                    evaluable=True,
                    operator_module=_MICROSCOPY_MOD,
                    operator_function="export_radial_z_slices",
                    target_scope="focal_e_coli",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes="Optical z-sectioning + radial mucus depth profile.",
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
                    notes="Requires explicit multi-species taxon-specific FISH co-localization beyond single-continuum VBF.",
                )
            )
    return targets


def _pillar3_longitudinal_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in range(1, 9):
        scope = "strain_within_e_coli" if idx <= 5 else "multi_species_gut"
        unit = "strain_fraction" if idx <= 5 else "relative_abundance_percent"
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
                notes=f"Explicit {scope} hierarchical detection/censoring scoring.",
            )
        )
    return targets


def _pillar4_colicin_targets() -> list[dict[str, Any]]:
    col_evaluable = {
        4: (_DETECTION_MOD, "observe_selective_cfu_plating", "strain_within_e_coli", "cfu_per_g_feces", "feces", "Selective CFU plating assay for ColE2 competition."),
        6: (_MICROSCOPY_MOD, "optical_transform_summary", "strain_within_e_coli", "strain_fraction", "simulation_snapshot", "Spatial C-S-R coexistence observation."),
        7: (_HIERARCHY_MOD, "split_hierarchical_scoring", "strain_within_e_coli", "strain_fraction", "feces", "Cage/mouse/pellet 1% LOD dominant-strain replacement (Kirkup & Riley 2004)."),
    }
    targets: list[dict[str, Any]] = []
    for idx in range(1, 8):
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
                    notes="Mechanistic in vitro/theory benchmark outside forward_ops observation scope.",
                )
            )
    return targets


def _build_target_catalog() -> list[dict[str, Any]]:
    return (
        _pillar2_qpcr_targets()
        + _pillar2_16s_targets()
        + _pillar2_spatial_targets()
        + _pillar3_longitudinal_targets()
        + _pillar4_colicin_targets()
    )


def build_forward_ops_capability_summary() -> dict[str, Any]:
    """Return machine-readable forward_ops capability summary across 32 held-out targets."""
    targets = _build_target_catalog()
    total = len(targets)
    evaluable = sum(1 for item in targets if item["evaluable"])
    return {
        "schema_version": SCHEMA_VERSION,
        "summary": {
            "total_held_out_targets": total,
            "evaluable_targets": evaluable,
            "evaluable_fraction": round(evaluable / float(total), 4),
            "baseline_evaluable_targets": 1,
            "meets_50pct_gate": evaluable * 2 >= total,
        },
        "converters": {
            "units": [
                "convert_biopsy_mass",
                "convert_16s_operon_copies",
                "convert_whole_microbiome_relative_abundance",
                "convert_mucus_strata",
            ],
            "microscopy": [
                "growth_coupled_rrna_fluorescence",
                "build_crypt_lattice_fov",
                "export_radial_z_slices",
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
                "apply_amplicon_sequencing_to_hierarchy",
                "hierarchical_detection_summary",
                "split_hierarchical_scoring",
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
