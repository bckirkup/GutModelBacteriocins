"""Assay-specific detection-limit and censoring operators.

Sequencing relative-abundance limits, selective CFU plating limits, and qPCR
copy-number limits are distinct censoring mechanisms.  They must not be
collapsed into one dimensionless "LOD" because they respond differently to
absolute abundance, sampling mass, and community composition.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any

import numpy as np

from .units import IncompatibleDenominatorError, TargetScope

DEFAULT_RNG_SEED = 914
SUPPORTED_SCORING_SCOPES = frozenset(
    {TargetScope.STRAIN_WITHIN_E_COLI, TargetScope.MULTI_SPECIES_GUT}
)


class DetectionKind(str, Enum):
    """Experimentally distinct detection-limit mechanisms."""

    SEQUENCING_RELATIVE_ABUNDANCE = "sequencing_relative_abundance"
    SELECTIVE_CFU_PLATING = "selective_cfu_plating"
    QPCR_COPY_NUMBER = "qpcr_copy_number"


@dataclass(frozen=True)
class DetectionOutcome:
    """Censored assay values plus explicit detection/censoring masks."""

    kind: DetectionKind
    observed_values: np.ndarray
    detected_mask: np.ndarray
    censored_mask: np.ndarray
    detection_limit: float
    metadata: dict[str, Any]


@dataclass(frozen=True)
class SelectivePlatingAssay:
    """Effective plated mass model for selective CFU plating.

    ``plated_fraction_of_homogenate`` is the fraction of the total homogenate
    represented on the plate after the chosen dilution is accounted for.  The
    Poisson mean is therefore::

        CFU/g × sample_mass_g × plated_fraction × recovery_fraction

    Dilution series still matter in practice because they keep plates countable;
    this operator models the detectable low end rather than upper-end crowding.
    """

    sample_mass_g: float = 0.1
    plated_fraction_of_homogenate: float = 0.1
    recovery_fraction: float = 1.0

    def __post_init__(self) -> None:
        if self.sample_mass_g <= 0.0:
            raise ValueError("sample_mass_g must be positive")
        if not 0.0 < self.plated_fraction_of_homogenate <= 1.0:
            raise ValueError("plated_fraction_of_homogenate must be in (0, 1]")
        if not 0.0 < self.recovery_fraction <= 1.0:
            raise ValueError("recovery_fraction must be in (0, 1]")

    @property
    def effective_cfus_sampled_per_cfu_g(self) -> float:
        """Expected colonies contributed by one CFU/g in the sampled matrix."""
        return (
            self.sample_mass_g
            * self.plated_fraction_of_homogenate
            * self.recovery_fraction
        )

    @property
    def detection_limit_cfu_g(self) -> float:
        """Nominal one-colony lower detection limit in CFU/g."""
        return 1.0 / self.effective_cfus_sampled_per_cfu_g


@dataclass(frozen=True)
class QpcrAssay:
    """Aliquot/recovery model for copy-number qPCR measurements."""

    extraction_mass_mg: float = 20.0
    aliquot_fraction: float = 0.05
    recovery_fraction: float = 0.5
    lod_copies: float = 3.0

    def __post_init__(self) -> None:
        if self.extraction_mass_mg <= 0.0:
            raise ValueError("extraction_mass_mg must be positive")
        if not 0.0 < self.aliquot_fraction <= 1.0:
            raise ValueError("aliquot_fraction must be in (0, 1]")
        if not 0.0 < self.recovery_fraction <= 1.0:
            raise ValueError("recovery_fraction must be in (0, 1]")
        if self.lod_copies <= 0.0:
            raise ValueError("lod_copies must be positive")

    @property
    def detection_limit_copies_mg(self) -> float:
        """Nominal copy-number LOD after mass, aliquot, and recovery scaling."""
        return self.lod_copies / (
            self.extraction_mass_mg * self.aliquot_fraction * self.recovery_fraction
        )


def _nonnegative_array(values: np.ndarray | list[float], name: str) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.size == 0 or not np.all(np.isfinite(array)) or np.any(array < 0.0):
        raise ValueError(f"{name} must be non-empty, finite, and non-negative")
    return array


def apply_sequencing_relative_abundance_lod(
    true_fractions: np.ndarray | list[float],
    *,
    lod_fraction: float = 0.01,
    renormalize: bool = False,
) -> DetectionOutcome:
    """Apply a composition-only sequencing LOD to true fractions.

    This censoring rule depends only on community-relative abundance.  It does
    not know whether the focal organism is at 10^2 or 10^9 cells/g, and values
    below ``lod_fraction`` are censored regardless of absolute abundance.
    Renormalization is opt-in because it discards the missing compositional
    mass and can overstate the community fraction of detected taxa.
    """
    if not 0.0 <= lod_fraction < 1.0:
        raise ValueError("lod_fraction must be in [0, 1)")
    fractions = _nonnegative_array(true_fractions, "true_fractions")
    if np.any(fractions > 1.0):
        raise ValueError("true_fractions entries must lie in [0, 1]")

    detected = (fractions >= lod_fraction) & (fractions > 0.0)
    observed = np.where(detected, fractions, 0.0)
    if renormalize:
        total = float(np.sum(observed))
        if total > 0.0:
            observed = observed / total

    return DetectionOutcome(
        kind=DetectionKind.SEQUENCING_RELATIVE_ABUNDANCE,
        observed_values=observed,
        detected_mask=detected,
        censored_mask=(fractions > 0.0) & ~detected,
        detection_limit=lod_fraction,
        metadata={
            "renormalized": renormalize,
            "unobserved_fractional_mass": float(np.sum(fractions) - np.sum(np.where(detected, fractions, 0.0))),
        },
    )


def observe_amplicon_sequencing(
    true_counts: np.ndarray | list[int] | list[float],
    *,
    n_reads: int,
    lod_fraction: float = 0.01,
    renormalize: bool = False,
    rng: np.random.Generator | None = None,
) -> DetectionOutcome:
    """Multinomial read sampling followed by relative-abundance censoring."""
    if n_reads < 1:
        raise ValueError("n_reads must be >= 1")
    counts = _nonnegative_array(true_counts, "true_counts")
    total = float(np.sum(counts))
    if total <= 0.0:
        fractions = np.zeros_like(counts)
        sampled = np.zeros_like(counts, dtype=np.int64)
    else:
        fractions = counts / total
        generator = rng or np.random.default_rng(DEFAULT_RNG_SEED)
        sampled = generator.multinomial(n_reads, fractions)
        fractions = sampled.astype(np.float64) / float(n_reads)
    outcome = apply_sequencing_relative_abundance_lod(
        fractions,
        lod_fraction=lod_fraction,
        renormalize=renormalize,
    )
    metadata = dict(outcome.metadata)
    metadata.update({"n_reads": n_reads, "sampled_counts": sampled})
    censored = outcome.censored_mask | ((counts > 0.0) & ~outcome.detected_mask)
    return DetectionOutcome(
        kind=outcome.kind,
        observed_values=outcome.observed_values,
        detected_mask=outcome.detected_mask,
        censored_mask=censored,
        detection_limit=outcome.detection_limit,
        metadata=metadata,
    )


def observe_selective_cfu_plating(
    true_cfu_per_g: np.ndarray | list[float] | float,
    assay: SelectivePlatingAssay | None = None,
    *,
    rng: np.random.Generator | None = None,
) -> DetectionOutcome:
    """Poisson plate-count observation of absolute CFU/g abundance.

    Unlike sequencing censoring, detection responds directly to absolute
    concentration: a 0.5% community member can be easily detectable at high
    absolute abundance and undetectable at low absolute abundance.
    """
    plating = assay or SelectivePlatingAssay()
    values = _nonnegative_array(true_cfu_per_g, "true_cfu_per_g")
    generator = rng or np.random.default_rng(DEFAULT_RNG_SEED)
    expected_colonies = values * plating.effective_cfus_sampled_per_cfu_g
    colonies = np.asarray(generator.poisson(expected_colonies))
    detected = colonies >= 1
    denominator = plating.effective_cfus_sampled_per_cfu_g
    observed = colonies.astype(np.float64) / denominator

    return DetectionOutcome(
        kind=DetectionKind.SELECTIVE_CFU_PLATING,
        observed_values=observed,
        detected_mask=detected,
        censored_mask=(values > 0.0) & ~detected,
        detection_limit=plating.detection_limit_cfu_g,
        metadata={
            "expected_colonies": expected_colonies,
            "observed_colonies": colonies,
            "sample_mass_g": plating.sample_mass_g,
            "plated_fraction_of_homogenate": plating.plated_fraction_of_homogenate,
            "recovery_fraction": plating.recovery_fraction,
        },
    )


def observe_qpcr_copies(
    true_copies_per_mg: np.ndarray | list[float] | float,
    assay: QpcrAssay | None = None,
    *,
    rng: np.random.Generator | None = None,
) -> DetectionOutcome:
    """Poisson copy-count observation with an explicit qPCR copy LOD."""
    qpcr = assay or QpcrAssay()
    values = _nonnegative_array(true_copies_per_mg, "true_copies_per_mg")
    generator = rng or np.random.default_rng(DEFAULT_RNG_SEED)
    scale = qpcr.extraction_mass_mg * qpcr.aliquot_fraction * qpcr.recovery_fraction
    expected_copies = values * scale
    observed_copies = np.asarray(generator.poisson(expected_copies))
    detected = observed_copies >= qpcr.lod_copies
    reported_raw = observed_copies.astype(np.float64) / scale
    reported = np.where(detected, reported_raw, 0.0)

    return DetectionOutcome(
        kind=DetectionKind.QPCR_COPY_NUMBER,
        observed_values=reported,
        detected_mask=detected,
        censored_mask=(values > 0.0) & ~detected,
        detection_limit=qpcr.detection_limit_copies_mg,
        metadata={
            "expected_copies_in_aliquot": expected_copies,
            "observed_copies_in_aliquot": observed_copies,
            "extraction_mass_mg": qpcr.extraction_mass_mg,
            "aliquot_fraction": qpcr.aliquot_fraction,
            "recovery_fraction": qpcr.recovery_fraction,
        },
    )


def _score_strain_within_ecoli(
    outcome: DetectionOutcome,
    observed: np.ndarray,
    detected: np.ndarray,
    censored: np.ndarray,
    target_scope: TargetScope,
) -> dict[str, Any]:
    total = float(np.sum(observed))
    shares = observed / total if total > 0.0 else np.zeros_like(observed)
    n_detected = int(np.sum(detected))
    dominant_idx = int(np.argmax(observed)) if total > 0.0 else -1
    dominant_share = float(shares[dominant_idx]) if dominant_idx >= 0 else 0.0
    return {
        "target_scope": target_scope.value,
        "detection_kind": outcome.kind.value,
        "n_detected_strains": n_detected,
        "n_censored_strains": int(np.sum(censored)),
        "single_strain_dominant": n_detected == 1,
        "dominant_strain_index": dominant_idx,
        "dominant_strain_share": dominant_share,
        "within_ecoli_shares": shares,
        "target_ids": ["COL-07", "LONG-01", "LONG-02", "LONG-03", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08"],
    }


def _community_total(outcome: DetectionOutcome, detected_total: float) -> float:
    if outcome.kind != DetectionKind.SEQUENCING_RELATIVE_ABUNDANCE:
        return detected_total
    # Sequencing observed_values are already relative abundances of the whole
    # community (censored taxa are set to 0 rather than removed from the pool).
    if detected_total > 0.0:
        return max(1.0, detected_total)
    return 0.0


def _censored_community_fraction(outcome: DetectionOutcome, detected_total: float) -> float:
    if outcome.kind == DetectionKind.SEQUENCING_RELATIVE_ABUNDANCE and detected_total > 0.0:
        return max(0.0, 1.0 - detected_total)
    return 0.0


def _score_multi_species_gut(
    outcome: DetectionOutcome,
    observed: np.ndarray,
    detected: np.ndarray,
    censored: np.ndarray,
    target_scope: TargetScope,
    focal_indices: tuple[int, ...],
) -> dict[str, Any]:
    n_items = len(observed)
    focal_mask = np.zeros(n_items, dtype=bool)
    focal_mask[list(focal_indices)] = True
    detected_total = float(np.sum(observed))
    focal_total = float(np.sum(observed[focal_mask]))
    total_comm = _community_total(outcome, detected_total)
    focal_community_fraction = focal_total / total_comm if total_comm > 0.0 else 0.0
    background_detected = float(np.sum(observed[~focal_mask]))
    background_community_fraction = (
        background_detected / total_comm if total_comm > 0.0 else 0.0
    )
    return {
        "target_scope": target_scope.value,
        "detection_kind": outcome.kind.value,
        "focal_indices": list(focal_indices),
        "focal_detected_any": bool(np.any(detected[focal_mask])),
        "focal_censored_all": bool(np.all(censored[focal_mask])),
        "focal_community_fraction": focal_community_fraction,
        "background_community_fraction": background_community_fraction,
        "censored_community_fraction": _censored_community_fraction(outcome, detected_total),
        "n_detected_taxa": int(np.sum(detected)),
        "target_ids": ["LONG-01", "LONG-02", "LONG-03", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08"],
    }


def score_detection_by_scope(
    outcome: DetectionOutcome,
    *,
    target_scope: TargetScope,
    focal_indices: tuple[int, ...] = (0,),
) -> dict[str, Any]:
    """Explicitly split strain_within_e_coli vs multi_species_gut detection scoring.

    Prevents conflating within-E. coli strain dominance/replacement (e.g., COL-07
    1% pellet CFU LOD and LONG-01..08 longitudinal strain turnover) with
    multi-species gut community relative-abundance scoring.
    """
    if target_scope not in SUPPORTED_SCORING_SCOPES:
        raise IncompatibleDenominatorError(
            "score_detection_by_scope requires target_scope in "
            "{strain_within_e_coli, multi_species_gut}, "
            f"got {target_scope.value}"
        )
    observed = np.asarray(outcome.observed_values, dtype=np.float64).ravel()
    detected = np.asarray(outcome.detected_mask, dtype=bool).ravel()
    censored = np.asarray(outcome.censored_mask, dtype=bool).ravel()
    n_items = len(observed)
    if n_items == 0:
        raise ValueError("outcome must contain at least one element")
    if any(idx < 0 or idx >= n_items for idx in focal_indices):
        raise ValueError("focal_indices out of bounds for observed_values")

    if target_scope == TargetScope.STRAIN_WITHIN_E_COLI:
        return _score_strain_within_ecoli(outcome, observed, detected, censored, target_scope)
    return _score_multi_species_gut(
        outcome, observed, detected, censored, target_scope, focal_indices
    )
