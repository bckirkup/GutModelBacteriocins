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
        for idx in range(1, 4)
    ]


def _pillar2_16s_targets() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    for idx in (1, 3, 5):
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
                    operator_module=_MICROSCOPY_MOD,
                    operator_function="build_crypt_lattice_fov",
                    target_scope="focal_e_coli",
                    required_unit="cells_per_ml",
                    required_matrix="mucus",
                    notes="75 um 2D open-FOV crypt lattice (<12.2% E. coli), growth-coupled rRNA + 17% unprobed flora, radial z-slice export.",
                )
            )
        elif idx == 2:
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
    for idx in (1, 2, 4, 5, 6, 7, 8):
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
        7: (_HIERARCHY_MOD, "split_hierarchical_scoring", "strain_within_e_coli", "strain_fraction", "feces", "Cage/mouse/pellet 1% LOD dominant-strain replacement (Kirkup & Riley 2004)."),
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
                    notes="Benchmark measure (relative fitness / coexistence / in vitro theory) is outside forward_ops observation-operator scope.",
                )
            )
    return targets


def _authoritative_missing_targets() -> list[dict[str, Any]]:
    """Held-out falsification rows omitted by PR #537's sequential-ID registry."""
    mucus_strata_note = (
        "Whole-microbiome z-resolved densities can be partitioned with the existing "
        "deep/superficial mucus-strata converter; no taxon-resolved multi-species claim is made."
    )
    entries = [
        _target_entry(
            "SPAT-09",
            "pillar1_spatial_organization",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="whole_microbiome",
            required_unit="sterile_inner_mucus_depth",
            required_matrix="mucus",
            notes=(
                "Not yet evaluable: repository evidence defines SPAT-09 as inner-mucus "
                "penetration/a bacteria-impenetrable sterile mucus barrier, while the existing "
                "mucus-strata converter only reports deep/superficial density ratios in the "
                "simulated viable niche. Unblocking requires a z-resolved inner-mucus penetration "
                "or sterile-depth observation operator with an explicit estimand."
            ),
        ),
        _target_entry(
            "SPAT-DS-01",
            "pillar1_spatial_organization",
            evaluable=True,
            operator_module=_UNITS_MOD,
            operator_function="convert_mucus_strata",
            target_scope="whole_microbiome",
            required_unit="superficial_to_deep_ratio",
            required_matrix="mucus",
            notes="Deep/superficial whole-community mucus stratification row. " + mucus_strata_note,
        ),
        _target_entry(
            "SPAT-DS-02",
            "pillar1_spatial_organization",
            evaluable=True,
            operator_module=_UNITS_MOD,
            operator_function="convert_mucus_strata",
            target_scope="whole_microbiome",
            required_unit="superficial_to_deep_ratio",
            required_matrix="mucus",
            notes="Second deep/superficial whole-community mucus stratification row. " + mucus_strata_note,
        ),
        _target_entry(
            "TR-12",
            "pillar3_transit_turnover",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="producer_frequency",
            required_matrix="feces",
            notes=(
                "Not yet evaluable: forward_ops has no cross-host transit-turnover operator "
                "mapping regional transit time to colicin-producer frequency; unblocking requires "
                "a host-transit campaign exporter plus producer-phenotype scoring."
            ),
        ),
        _target_entry(
            "HOST-ECO-01",
            "pillar3_host_ecology",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="unspecified",
            required_matrix="host_sample",
            notes=(
                "Not yet evaluable: the repository has no authoritative forward operator for this "
                "host-ecology focal-E.-coli measurement; unblocking requires the target assay "
                "definition and a Layer-3 host-sample exporter with explicit units/matrix."
            ),
        ),
        _target_entry(
            "HOST-ECO-02",
            "pillar3_host_ecology",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="unspecified",
            required_matrix="host_sample",
            notes=(
                "Not yet evaluable: the repository has no authoritative forward operator for this "
                "host-ecology focal-E.-coli measurement; unblocking requires the target assay "
                "definition and a Layer-3 host-sample exporter with explicit units/matrix."
            ),
        ),
        _target_entry(
            "KIN-COL-09",
            "pillar4_colicin_kinetics",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="colicin_e2_operon",
            required_unit="operon_induction_kinetic",
            required_matrix="in_vitro_culture",
            notes=(
                "Not yet evaluable: forward_ops has no ColE2 operon reporter/induction-state "
                "operator or SOS-to-lysis timing exporter; unblocking requires a single-cell "
                "operon-kinetics observation model."
            ),
        ),
        _target_entry(
            "KIN-COL-10",
            "pillar4_colicin_kinetics",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="kinetic_rate",
            required_matrix="in_vitro_culture",
            notes=(
                "Not yet evaluable: CFU/qPCR observation operators do not by themselves estimate "
                "the target colicin kinetic rate; unblocking requires a time-series kinetic-fit "
                "operator with an explicit mass-action or lysis-release estimand."
            ),
        ),
        _target_entry(
            "KIN-COL-11",
            "pillar4_colicin_kinetics",
            evaluable=False,
            operator_module=None,
            operator_function=None,
            target_scope="focal_e_coli",
            required_unit="kinetic_rate",
            required_matrix="in_vitro_culture",
            notes=(
                "Not yet evaluable: CFU/qPCR observation operators do not by themselves estimate "
                "the target colicin kinetic rate; unblocking requires a time-series kinetic-fit "
                "operator with an explicit mass-action or lysis-release estimand."
            ),
        ),
    ]
    return entries


def _build_target_catalog() -> list[dict[str, Any]]:
    return (
        _pillar2_qpcr_targets()
        + _pillar2_16s_targets()
        + _pillar2_spatial_targets()
        + _pillar3_longitudinal_targets()
        + _pillar4_colicin_targets()
        + _authoritative_missing_targets()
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
            "colicin_e2_operon",
        ],
        "targets": targets,
    }


def export_forward_ops_capability_summary(output_path: str | Path) -> Path:
    """Write the capability summary JSON to ``output_path`` via validated path helpers."""
    dest = prepare_output_file(Path(output_path))
    payload = build_forward_ops_capability_summary()
    dest.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return dest
