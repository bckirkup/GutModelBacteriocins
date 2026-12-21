"""Typed assay quantities and denominator-compatibility guards.

Forward operators may transform counts into many superficially similar numbers
(CFU/g stool, qPCR copies/mg, biopsy-normalized CFU, cells/mL, or 16S relative
abundance).  This module makes the denominator, biological target, and sample
matrix explicit so analysis code cannot silently pool unlike measurements.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from enum import Enum

import numpy as np


class IncompatibleDenominatorError(ValueError):
    """Raised when measurements with unlike assay denominators are combined."""


class AssayUnit(str, Enum):
    """Canonical observation units used by wet-lab/clinical comparisons."""

    CFU_PER_G_FECES = "cfu_per_g_feces"
    CFU_PER_BIOPSY = "cfu_per_biopsy"
    CFU_PER_MG_BIOPSY = "cfu_per_mg_biopsy"
    QPCR_COPIES_PER_MG = "qpcr_copies_per_mg"
    QPCR_COPIES_PER_G = "qpcr_copies_per_g"
    CELLS_PER_ML = "cells_per_ml"
    RELATIVE_ABUNDANCE_PERCENT = "relative_abundance_percent"
    STRAIN_FRACTION = "strain_fraction"
    LINEAGE_FRACTION = "lineage_fraction"
    SUPERFICIAL_TO_DEEP_RATIO = "superficial_to_deep_ratio"


class SampleMatrix(str, Enum):
    """Physical or virtual matrix carrying the measurement."""

    FECES = "feces"
    BIOPSY = "biopsy"
    MUCUS = "mucus"
    SUPERFICIAL_MUCUS = "superficial_mucus"
    DEEP_MUCUS = "deep_mucus"
    LUMEN = "lumen"
    SIMULATION_SNAPSHOT = "simulation_snapshot"


class TargetScope(str, Enum):
    """Biological population named by the numerator."""

    FOCAL_E_COLI = "focal_e_coli"
    WHOLE_MICROBIOME = "whole_microbiome"
    STRAIN_WITHIN_E_COLI = "strain_within_e_coli"
    MULTI_SPECIES_GUT = "multi_species_gut"
    ENTEROBACTERIACEAE = "enterobacteriaceae"
    LINEAGE_WITHIN_ENTEROBACTERIACEAE = "lineage_within_enterobacteriaceae"


_UNIT_DIMENSIONS = {
    AssayUnit.CFU_PER_G_FECES: "culturable_count_per_mass",
    AssayUnit.CFU_PER_BIOPSY: "culturable_count_per_biopsy",
    AssayUnit.CFU_PER_MG_BIOPSY: "culturable_count_per_mass",
    AssayUnit.QPCR_COPIES_PER_MG: "molecular_copies_per_mass",
    AssayUnit.QPCR_COPIES_PER_G: "molecular_copies_per_mass",
    AssayUnit.CELLS_PER_ML: "cell_count_per_volume",
    AssayUnit.RELATIVE_ABUNDANCE_PERCENT: "community_relative_abundance",
    AssayUnit.STRAIN_FRACTION: "focal_strain_fraction",
    AssayUnit.LINEAGE_FRACTION: "focal_lineage_fraction",
    AssayUnit.SUPERFICIAL_TO_DEEP_RATIO: "mucus_strata_ratio",
}


@dataclass(frozen=True)
class ConversionProvenance:
    """Immutable provenance record attached to every converted AssayQuantity."""

    converter: str
    source_unit: str
    target_unit: str
    parameters: dict[str, float | str]
    assumptions: tuple[str, ...]
    target_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class AssayQuantity:
    """Scalar or vector assay value carrying denominator metadata.

    ``unit``, ``matrix``, and ``target_scope`` are part of the estimand, not
    formatting metadata.  Values are normalized according to the stated unit;
    conversion between dimensions is deliberately not implicit.
    """

    value: float | np.ndarray
    unit: AssayUnit
    matrix: SampleMatrix
    target_scope: TargetScope
    label: str = ""
    provenance: ConversionProvenance | None = None

    def __post_init__(self) -> None:
        array = np.asarray(self.value, dtype=np.float64)
        if array.size == 0 or not np.all(np.isfinite(array)):
            raise ValueError("assay values must be non-empty and finite")
        if np.any(array < 0.0):
            raise ValueError("assay values must be non-negative")
        object.__setattr__(self, "value", array)

    @property
    def dimension(self) -> str:
        """Physical/observational dimension, excluding matrix and target."""
        return _UNIT_DIMENSIONS[self.unit]

    def is_compatible_with(self, other: AssayQuantity) -> bool:
        """Return True only when both quantities name the same estimand."""
        return (
            self.unit == other.unit
            and self.matrix == other.matrix
            and self.target_scope == other.target_scope
        )

    def require_compatible(self, other: AssayQuantity) -> None:
        """Raise a descriptive error unless both quantities may be pooled."""
        if self.is_compatible_with(other):
            return
        left = self.describe()
        right = other.describe()
        raise IncompatibleDenominatorError(
            "cannot pool assay quantities with different denominators/scopes: "
            f"{left} vs {right}"
        )

    def describe(self) -> str:
        """Human-readable denominator tuple used in validation errors."""
        label = f"{self.label} " if self.label else ""
        return (
            f"{label}[unit={self.unit.value}, matrix={self.matrix.value}, "
            f"target={self.target_scope.value}]"
        )


def assert_pool_compatible(quantities: Iterable[AssayQuantity]) -> None:
    """Validate that every quantity names the same assay estimand."""
    items = list(quantities)
    if not items:
        raise ValueError("at least one quantity is required")
    first = items[0]
    for other in items[1:]:
        first.require_compatible(other)


def pool_quantities(
    quantities: Iterable[AssayQuantity],
    *,
    weights: Iterable[float] | None = None,
    label: str = "pooled",
) -> AssayQuantity:
    """Pool repeated measurements of exactly the same assay estimand.

    This is a denominator-preserving weighted mean, not a unit conversion.
    For example, CFU/g measurements may be averaged with stool-mass weights,
    and CFU/biopsy means may be averaged with biopsy-count weights.  Values in
    different units or target scopes fail closed.
    """
    items = list(quantities)
    assert_pool_compatible(items)
    first = items[0]

    if weights is None:
        weight_array = np.ones(len(items), dtype=np.float64)
    else:
        weight_array = np.asarray(list(weights), dtype=np.float64)
        if weight_array.shape != (len(items),):
            raise ValueError("weights must match the number of quantities")
    if np.any(weight_array < 0.0) or np.sum(weight_array) <= 0.0:
        raise ValueError("pooling weights must be non-negative with positive sum")

    values = np.asarray([np.asarray(item.value) for item in items], dtype=np.float64)
    pooled = np.average(values, axis=0, weights=weight_array)
    return AssayQuantity(
        pooled,
        unit=first.unit,
        matrix=first.matrix,
        target_scope=first.target_scope,
        label=label,
    )


def relative_abundance_fraction(quantity: AssayQuantity) -> np.ndarray:
    """Return a 0-1 fraction from a relative-abundance percentage quantity."""
    if quantity.unit != AssayUnit.RELATIVE_ABUNDANCE_PERCENT:
        raise IncompatibleDenominatorError(
            "relative_abundance_fraction requires relative_abundance_percent, "
            f"got {quantity.unit.value}"
        )
    values = np.asarray(quantity.value, dtype=np.float64)
    if np.any(values > 100.0):
        raise ValueError("relative abundance percentages must be <= 100")
    return values / 100.0


def _require_positive_param(value: float, name: str) -> float:
    val = float(value)
    if not np.isfinite(val) or val <= 0.0:
        raise ValueError(f"{name} must be finite and positive, got {value!r}")
    return val


def convert_biopsy_mass(
    quantity: AssayQuantity,
    *,
    biopsy_mass_mg: float = 5.0,
    mucus_density_g_per_ml: float = 1.0,
    target_unit: AssayUnit = AssayUnit.CFU_PER_MG_BIOPSY,
    label: str = "",
) -> AssayQuantity:
    """Provenance-stamped biopsy-mass converter (CFU/biopsy, cells/mL <-> CFU/mg)."""
    mass_mg = _require_positive_param(biopsy_mass_mg, "biopsy_mass_mg")
    rho = _require_positive_param(mucus_density_g_per_ml, "mucus_density_g_per_ml")
    values = np.asarray(quantity.value, dtype=np.float64)

    if quantity.unit == AssayUnit.CFU_PER_BIOPSY and target_unit == AssayUnit.CFU_PER_MG_BIOPSY:
        converted = values / mass_mg
        out_matrix = SampleMatrix.BIOPSY
        assumptions = ("uniform_biopsy_wet_mass_normalization",)
    elif quantity.unit == AssayUnit.CFU_PER_MG_BIOPSY and target_unit == AssayUnit.CFU_PER_BIOPSY:
        converted = values * mass_mg
        out_matrix = SampleMatrix.BIOPSY
        assumptions = ("uniform_biopsy_wet_mass_scaling",)
    elif quantity.unit == AssayUnit.CELLS_PER_ML and target_unit == AssayUnit.CFU_PER_MG_BIOPSY:
        # 1 mL = 1000 mg * rho (g/mL); 1 CFU assumed per viable cell
        converted = values / (1000.0 * rho)
        out_matrix = SampleMatrix.BIOPSY
        assumptions = (
            "1_cfu_per_viable_cell",
            "mucus_wet_density_conversion",
        )
    else:
        raise IncompatibleDenominatorError(
            f"convert_biopsy_mass does not support {quantity.unit.value} -> {target_unit.value}"
        )

    provenance = ConversionProvenance(
        converter="convert_biopsy_mass",
        source_unit=quantity.unit.value,
        target_unit=target_unit.value,
        parameters={
            "biopsy_mass_mg": mass_mg,
            "mucus_density_g_per_ml": rho,
        },
        assumptions=assumptions,
        target_ids=("MUC-QPCR-01", "MUC-QPCR-02", "MUC-QPCR-03", "MUC-QPCR-04"),
    )
    return AssayQuantity(
        converted,
        unit=target_unit,
        matrix=out_matrix,
        target_scope=quantity.target_scope,
        label=label or quantity.label,
        provenance=provenance,
    )


def convert_16s_operon_copies(
    quantity: AssayQuantity,
    *,
    copies_per_genome: float = 7.0,
    target_unit: AssayUnit = AssayUnit.QPCR_COPIES_PER_MG,
    extraction_efficiency: float = 1.0,
    mucus_density_g_per_ml: float = 1.0,
    label: str = "",
) -> AssayQuantity:
    """Provenance-stamped 16S rRNA operon copy-number converter (MUC-QPCR-01..04)."""
    operons = _require_positive_param(copies_per_genome, "copies_per_genome")
    eff = _require_positive_param(extraction_efficiency, "extraction_efficiency")
    if eff > 1.0:
        raise ValueError("extraction_efficiency must be in (0, 1]")
    rho = _require_positive_param(mucus_density_g_per_ml, "mucus_density_g_per_ml")
    values = np.asarray(quantity.value, dtype=np.float64)

    if quantity.unit == AssayUnit.CELLS_PER_ML and target_unit == AssayUnit.QPCR_COPIES_PER_MG:
        converted = (values / (1000.0 * rho)) * operons * eff
        out_matrix = quantity.matrix
    elif quantity.unit == AssayUnit.CFU_PER_MG_BIOPSY and target_unit == AssayUnit.QPCR_COPIES_PER_MG:
        converted = values * operons * eff
        out_matrix = SampleMatrix.BIOPSY
    elif quantity.unit == AssayUnit.CFU_PER_G_FECES and target_unit == AssayUnit.QPCR_COPIES_PER_G:
        converted = values * operons * eff
        out_matrix = SampleMatrix.FECES
    elif quantity.unit == AssayUnit.QPCR_COPIES_PER_MG and target_unit == AssayUnit.CELLS_PER_ML:
        converted = (values / (operons * eff)) * (1000.0 * rho)
        out_matrix = quantity.matrix
    else:
        raise IncompatibleDenominatorError(
            f"convert_16s_operon_copies does not support {quantity.unit.value} -> {target_unit.value}"
        )

    provenance = ConversionProvenance(
        converter="convert_16s_operon_copies",
        source_unit=quantity.unit.value,
        target_unit=target_unit.value,
        parameters={
            "copies_per_genome": operons,
            "extraction_efficiency": eff,
            "mucus_density_g_per_ml": rho,
        },
        assumptions=(
            "fixed_16s_operon_copy_number_per_genome",
            "linear_dna_extraction_recovery",
        ),
        target_ids=("MUC-QPCR-01", "MUC-QPCR-02", "MUC-QPCR-03", "MUC-QPCR-04"),
    )
    return AssayQuantity(
        converted,
        unit=target_unit,
        matrix=out_matrix,
        target_scope=quantity.target_scope,
        label=label or quantity.label,
        provenance=provenance,
    )


def convert_whole_microbiome_relative_abundance(
    focal_quantity: AssayQuantity,
    background_quantity: AssayQuantity,
    *,
    focal_16s_copies: float = 7.0,
    background_16s_copies: float = 4.2,
    label: str = "",
) -> AssayQuantity:
    """Compute provenance-stamped whole-microbiome 16S relative abundance (%).

    Combines focal E. coli / Enterobacteriaceae abundance with background
    microbiota abundance in the same unit and matrix, applying explicit 16S
    operon copy-number weighting for Pillar 2 MUC-16S-01/03/05 scoring.
    """
    if focal_quantity.unit != background_quantity.unit or focal_quantity.matrix != background_quantity.matrix:
        raise IncompatibleDenominatorError(
            "focal and background quantities must share unit and matrix: "
            f"{focal_quantity.describe()} vs {background_quantity.describe()}"
        )
    focal_cp = _require_positive_param(focal_16s_copies, "focal_16s_copies")
    bg_cp = _require_positive_param(background_16s_copies, "background_16s_copies")

    focal_reads = np.asarray(focal_quantity.value, dtype=np.float64) * focal_cp
    bg_reads = np.asarray(background_quantity.value, dtype=np.float64) * bg_cp
    total_reads = focal_reads + bg_reads
    if np.any(total_reads <= 0.0):
        raise ValueError("total weighted microbiome abundance must be positive")
    rel_pct = 100.0 * (focal_reads / total_reads)

    provenance = ConversionProvenance(
        converter="convert_whole_microbiome_relative_abundance",
        source_unit=focal_quantity.unit.value,
        target_unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT.value,
        parameters={
            "focal_16s_copies": focal_cp,
            "background_16s_copies": bg_cp,
            "background_target_scope": background_quantity.target_scope.value,
        },
        assumptions=(
            "compositional_16s_amplicon_closure",
            "equal_primer_amplification_efficiency",
        ),
        target_ids=("MUC-16S-01", "MUC-16S-03", "MUC-16S-05"),
    )
    return AssayQuantity(
        rel_pct,
        unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
        matrix=focal_quantity.matrix,
        target_scope=TargetScope.WHOLE_MICROBIOME,
        label=label or focal_quantity.label,
        provenance=provenance,
    )


def _aggregate_mucus_strata(
    vals: np.ndarray,
    deep_mask: np.ndarray,
    sup_mask: np.ndarray,
    unit: AssayUnit,
) -> tuple[float, float, str]:
    if unit == AssayUnit.CFU_PER_BIOPSY:
        deep_val = float(np.sum(vals[deep_mask])) if np.any(deep_mask) else 0.0
        sup_val = float(np.sum(vals[sup_mask])) if np.any(sup_mask) else 0.0
        return deep_val, sup_val, "sum"
    deep_val = float(np.mean(vals[deep_mask])) if np.any(deep_mask) else 0.0
    sup_val = float(np.mean(vals[sup_mask])) if np.any(sup_mask) else 0.0
    return deep_val, sup_val, "mean"


def convert_mucus_strata(
    z_positions_m: np.ndarray | list[float],
    values: np.ndarray | list[float],
    *,
    mucus_thickness_m: float = 100.0e-6,
    deep_boundary_m: float = 50.0e-6,
    unit: AssayUnit = AssayUnit.CELLS_PER_ML,
    target_scope: TargetScope = TargetScope.FOCAL_E_COLI,
    label: str = "",
) -> dict[str, AssayQuantity]:
    """Partition 3D mucosal observables into deep vs superficial mucus strata.

    Deep mucus spans ``[0, deep_boundary_m)`` (epithelial/crypt-adjacent) and
    superficial mucus spans ``[deep_boundary_m, mucus_thickness_m]`` (lumen-facing).
    """
    thickness = _require_positive_param(mucus_thickness_m, "mucus_thickness_m")
    boundary = _require_positive_param(deep_boundary_m, "deep_boundary_m")
    if boundary >= thickness:
        raise ValueError("deep_boundary_m must be strictly less than mucus_thickness_m")
    z = np.asarray(z_positions_m, dtype=np.float64)
    vals = np.asarray(values, dtype=np.float64)
    if z.ndim != 1 or vals.shape != z.shape or z.size == 0:
        raise ValueError("z_positions_m and values must be non-empty 1D arrays of equal length")
    if not np.all(np.isfinite(z)) or not np.all(np.isfinite(vals)) or np.any(vals < 0.0):
        raise ValueError("z_positions_m must be finite and values must be finite non-negative")

    deep_mask = (z >= 0.0) & (z < boundary)
    sup_mask = (z >= boundary) & (z <= thickness)
    deep_val, sup_val, agg_mode = _aggregate_mucus_strata(vals, deep_mask, sup_mask, unit)
    ratio_val = float(sup_val / deep_val) if deep_val > 0.0 else 0.0

    params: dict[str, float | str] = {
        "mucus_thickness_m": thickness,
        "deep_boundary_m": boundary,
        "n_deep_points": float(np.sum(deep_mask)),
        "n_superficial_points": float(np.sum(sup_mask)),
        "aggregation": agg_mode,
    }
    assumptions = (
        "epithelial_origin_at_z_zero",
        "two_stratum_deep_vs_superficial_mucus_partition",
    )
    targets = ("MUC-QPCR-01", "MUC-QPCR-02", "MUC-QPCR-03", "MUC-QPCR-04", "MUC-16S-01", "MUC-16S-03", "MUC-16S-05")
    prefix = f"{label}_" if label else ""

    return {
        "deep": AssayQuantity(
            deep_val,
            unit=unit,
            matrix=SampleMatrix.DEEP_MUCUS,
            target_scope=target_scope,
            label=f"{prefix}deep_mucus",
            provenance=ConversionProvenance(
                converter="convert_mucus_strata",
                source_unit=unit.value,
                target_unit=unit.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
        "superficial": AssayQuantity(
            sup_val,
            unit=unit,
            matrix=SampleMatrix.SUPERFICIAL_MUCUS,
            target_scope=target_scope,
            label=f"{prefix}superficial_mucus",
            provenance=ConversionProvenance(
                converter="convert_mucus_strata",
                source_unit=unit.value,
                target_unit=unit.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
        "superficial_to_deep_ratio": AssayQuantity(
            ratio_val,
            unit=AssayUnit.SUPERFICIAL_TO_DEEP_RATIO,
            matrix=SampleMatrix.MUCUS,
            target_scope=target_scope,
            label=f"{prefix}superficial_to_deep_ratio",
            provenance=ConversionProvenance(
                converter="convert_mucus_strata",
                source_unit=unit.value,
                target_unit=AssayUnit.SUPERFICIAL_TO_DEEP_RATIO.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
    }


def _coerce_nonnegative_array(value: float | np.ndarray, name: str) -> np.ndarray:
    arr = np.asarray(value, dtype=np.float64)
    if arr.size == 0 or not np.all(np.isfinite(arr)) or np.any(arr < 0.0):
        raise ValueError(f"{name} must be non-empty, finite, and non-negative")
    return arr


def convert_depth_resolved_mucus_16s(
    inner_cells: float | np.ndarray,
    outer_cells: float | np.ndarray,
    flora_inner: float | np.ndarray,
    flora_outer: float | np.ndarray,
    operon_copy_number: float = 7.0,
    *,
    flora_operon_copy_number: float = 4.2,
    label: str = "",
) -> dict[str, AssayQuantity]:
    """Compute depth-resolved superficial/deep mucus 16S ratio for MUC-16S-05.

    Consumes separate inner (deep) and outer (superficial) focal cell counts
    (e.g., Layer-3 ``mucosa_inner_cells`` / ``mucosa_outer_cells`` or lean-snapshot
    z-profiles) paired with stratum-specific background flora counts, weighted by
    16S rRNA operon copy numbers (Yilmaz et al. 2026,
    DOI:10.1080/19490976.2026.2635866). Fails closed on zero denominators.
    """
    focal_cp = _require_positive_param(operon_copy_number, "operon_copy_number")
    flora_cp = _require_positive_param(flora_operon_copy_number, "flora_operon_copy_number")

    inner_f = _coerce_nonnegative_array(inner_cells, "inner_cells")
    outer_f = _coerce_nonnegative_array(outer_cells, "outer_cells")
    inner_bg = _coerce_nonnegative_array(flora_inner, "flora_inner")
    outer_bg = _coerce_nonnegative_array(flora_outer, "flora_outer")
    inner_f, outer_f, inner_bg, outer_bg = np.broadcast_arrays(
        inner_f, outer_f, inner_bg, outer_bg
    )

    inner_focal_reads = inner_f * focal_cp
    outer_focal_reads = outer_f * focal_cp
    inner_total_reads = inner_focal_reads + inner_bg * flora_cp
    outer_total_reads = outer_focal_reads + outer_bg * flora_cp

    if np.any(inner_total_reads <= 0.0):
        raise ValueError("deep/inner mucus total 16S weighted reads must be strictly positive")
    if np.any(outer_total_reads <= 0.0):
        raise ValueError("superficial/outer mucus total 16S weighted reads must be strictly positive")

    deep_rel_pct = 100.0 * (inner_focal_reads / inner_total_reads)
    sup_rel_pct = 100.0 * (outer_focal_reads / outer_total_reads)
    if np.any(deep_rel_pct <= 0.0):
        raise ValueError(
            "deep/inner mucus focal relative abundance must be strictly positive to compute "
            "superficial_to_deep_ratio"
        )
    ratio = sup_rel_pct / deep_rel_pct

    params: dict[str, float | str] = {
        "operon_copy_number": focal_cp,
        "flora_operon_copy_number": flora_cp,
        "depth_partition": "inner_deep_vs_outer_superficial",
    }
    assumptions = (
        "depth_resolved_inner_outer_mucus_compartments",
        "compositional_16s_amplicon_closure_per_stratum",
        "equal_primer_amplification_efficiency",
    )
    targets = ("MUC-16S-05",)
    prefix = f"{label}_" if label else ""

    return {
        "deep_relative_abundance_percent": AssayQuantity(
            deep_rel_pct,
            unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
            matrix=SampleMatrix.DEEP_MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
            label=f"{prefix}deep_mucus_16s_pct",
            provenance=ConversionProvenance(
                converter="convert_depth_resolved_mucus_16s",
                source_unit="cells_per_stratum",
                target_unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
        "superficial_relative_abundance_percent": AssayQuantity(
            sup_rel_pct,
            unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
            matrix=SampleMatrix.SUPERFICIAL_MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
            label=f"{prefix}superficial_mucus_16s_pct",
            provenance=ConversionProvenance(
                converter="convert_depth_resolved_mucus_16s",
                source_unit="cells_per_stratum",
                target_unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
        "superficial_to_deep_ratio": AssayQuantity(
            ratio,
            unit=AssayUnit.SUPERFICIAL_TO_DEEP_RATIO,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
            label=f"{prefix}superficial_to_deep_16s_ratio",
            provenance=ConversionProvenance(
                converter="convert_depth_resolved_mucus_16s",
                source_unit="cells_per_stratum",
                target_unit=AssayUnit.SUPERFICIAL_TO_DEEP_RATIO.value,
                parameters=params,
                assumptions=assumptions,
                target_ids=targets,
            ),
        ),
    }
