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
    QPCR_COPIES_PER_MG = "qpcr_copies_per_mg"
    CELLS_PER_ML = "cells_per_ml"
    RELATIVE_ABUNDANCE_PERCENT = "relative_abundance_percent"
    STRAIN_FRACTION = "strain_fraction"
    LINEAGE_FRACTION = "lineage_fraction"


class SampleMatrix(str, Enum):
    """Physical or virtual matrix carrying the measurement."""

    FECES = "feces"
    BIOPSY = "biopsy"
    MUCUS = "mucus"
    LUMEN = "lumen"
    SIMULATION_SNAPSHOT = "simulation_snapshot"


class TargetScope(str, Enum):
    """Biological population named by the numerator."""

    FOCAL_E_COLI = "focal_e_coli"
    WHOLE_MICROBIOME = "whole_microbiome"
    STRAIN_WITHIN_E_COLI = "strain_within_e_coli"
    ENTEROBACTERIACEAE = "enterobacteriaceae"
    LINEAGE_WITHIN_ENTEROBACTERIACEAE = "lineage_within_enterobacteriaceae"


_UNIT_DIMENSIONS = {
    AssayUnit.CFU_PER_G_FECES: "culturable_count_per_mass",
    AssayUnit.CFU_PER_BIOPSY: "culturable_count_per_biopsy",
    AssayUnit.QPCR_COPIES_PER_MG: "molecular_copies_per_mass",
    AssayUnit.CELLS_PER_ML: "cell_count_per_volume",
    AssayUnit.RELATIVE_ABUNDANCE_PERCENT: "community_relative_abundance",
    AssayUnit.STRAIN_FRACTION: "focal_strain_fraction",
    AssayUnit.LINEAGE_FRACTION: "focal_lineage_fraction",
}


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
