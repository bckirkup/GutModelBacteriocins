"""Hierarchical cage/mouse/replicate observation export.

The export keeps random-effect structure explicit instead of flattening all
counts into one campaign mean.  Counts are indexed as::

    cage -> mouse -> fecal-pellet-or-biopsy replicate -> taxon/strain

so downstream analysis can choose mouse-level persistence, cage-level
replacement, or replicate-level sampling without changing the forward model.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..path_utils import validate_input_path
from .detection import (
    DEFAULT_RNG_SEED,
    DetectionOutcome,
    observe_amplicon_sequencing,
    score_detection_by_scope,
)
from .units import AssayUnit, IncompatibleDenominatorError, SampleMatrix, TargetScope


@dataclass(frozen=True)
class HierarchySpec:
    """Nested sampling design shared by fecal-pellet and biopsy exports."""

    n_cages: int
    mice_per_cage: int
    replicates_per_mouse: int
    matrix: SampleMatrix = SampleMatrix.FECES
    sample_kind: str = "fecal_pellet"
    unit: AssayUnit = AssayUnit.STRAIN_FRACTION
    target_scope: TargetScope = TargetScope.STRAIN_WITHIN_E_COLI

    def __post_init__(self) -> None:
        if self.n_cages < 1 or self.mice_per_cage < 1 or self.replicates_per_mouse < 1:
            raise ValueError("cage, mouse, and replicate dimensions must be >= 1")
        if not self.sample_kind:
            raise ValueError("sample_kind must be non-empty")
        if self.unit not in {
            AssayUnit.STRAIN_FRACTION, AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
            AssayUnit.LINEAGE_FRACTION,
        }:
            raise ValueError("hierarchical composition rows require fraction or relative abundance units")
        if self.target_scope == TargetScope.MULTI_SPECIES_GUT and self.unit == AssayUnit.STRAIN_FRACTION:
            raise ValueError(
                "multi_species_gut scoring requires relative_abundance_percent, not strain_fraction"
            )


@dataclass(frozen=True)
class HierarchicalSample:
    """Ground-truth composition at one nested sampling leaf."""

    cage_id: int
    mouse_id: int
    replicate_id: int
    sample_kind: str
    true_counts: np.ndarray
    true_fractions: np.ndarray
    unit: AssayUnit
    matrix: SampleMatrix
    target_scope: TargetScope

    @property
    def ids(self) -> tuple[int, int, int]:
        """Nested identifiers in cage/mouse/replicate order."""
        return self.cage_id, self.mouse_id, self.replicate_id


@dataclass(frozen=True)
class HierarchicalObservation:
    """One nested ground-truth sample transformed by one assay operator."""

    sample: HierarchicalSample
    outcome: DetectionOutcome

    def row(self) -> dict[str, Any]:
        """Tidy scalar/array row suitable for tabular export."""
        fraction_scale = (
            100.0 if self.sample.unit == AssayUnit.RELATIVE_ABUNDANCE_PERCENT else 1.0
        )
        return {
            "cage_id": self.sample.cage_id,
            "mouse_id": self.sample.mouse_id,
            "replicate_id": self.sample.replicate_id,
            "sample_kind": self.sample.sample_kind,
            "matrix": self.sample.matrix.value,
            "unit": self.sample.unit.value,
            "target_scope": self.sample.target_scope.value,
            "detection_kind": self.outcome.kind.value,
            "detection_limit": self.outcome.detection_limit * fraction_scale,
            "true_counts": self.sample.true_counts.copy(),
            "true_fractions": self.sample.true_fractions.copy() * fraction_scale,
            "observed_values": self.outcome.observed_values.copy() * fraction_scale,
            "detected_mask": self.outcome.detected_mask.copy(),
            "censored_mask": self.outcome.censored_mask.copy(),
        }


def export_hierarchical_samples(
    strain_counts: np.ndarray,
    spec: HierarchySpec,
) -> list[HierarchicalSample]:
    """Convert a 4-D count tensor into typed nested sampling leaves.

    ``strain_counts`` must have shape ``(n_cages, mice_per_cage,
    replicates_per_mouse, n_strains)``.  Fractions are computed within each
    leaf only; no mouse or cage pooling happens implicitly.
    """
    counts = np.asarray(strain_counts, dtype=np.float64)
    expected = (spec.n_cages, spec.mice_per_cage, spec.replicates_per_mouse)
    if counts.ndim != 4 or counts.shape[:3] != expected:
        raise ValueError(
            "strain_counts must have shape (n_cages, mice_per_cage, replicates_per_mouse, n_strains) "
            f"matching {expected}"
        )
    if counts.shape[3] < 1 or np.any(counts < 0.0) or not np.all(np.isfinite(counts)):
        raise ValueError("strain_counts must be finite, non-negative, and include at least one strain")

    samples: list[HierarchicalSample] = []
    for cage in range(spec.n_cages):
        for mouse in range(spec.mice_per_cage):
            for replicate in range(spec.replicates_per_mouse):
                leaf_counts = counts[cage, mouse, replicate].copy()
                total = float(np.sum(leaf_counts))
                fractions = leaf_counts / total if total > 0.0 else np.zeros_like(leaf_counts)
                samples.append(
                    HierarchicalSample(
                        cage_id=cage,
                        mouse_id=mouse,
                        replicate_id=replicate,
                        sample_kind=spec.sample_kind,
                        true_counts=leaf_counts,
                        true_fractions=fractions,
                        unit=spec.unit,
                        matrix=spec.matrix,
                        target_scope=spec.target_scope,
                    )
                )
    return samples


def _require_layer3_lineage_spec(spec: HierarchySpec, region: int) -> None:
    if (
        spec.matrix != SampleMatrix.LUMEN
        or spec.unit != AssayUnit.LINEAGE_FRACTION
        or spec.target_scope != TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE
    ):
        raise ValueError("Layer-3 lineage samples require lumen lineage-fraction metadata")
    if region not in (0, 1, 2):
        raise ValueError("Layer-3 region must be 0 (cecum), 1 (transverse), or 2 (descending)")


def _read_layer3_lineage_leaf(path: Path, region: int) -> dict[int, float]:
    import h5py

    with h5py.File(path, "r") as checkpoint:
        if checkpoint["format_version"][()] != 3:
            raise ValueError(f"{path} is not a version-3 Layer-3 checkpoint")
        lumen = checkpoint[f"regions/{region}/lumen"]
        ids = lumen["lineage_ids"][...]
        counts = lumen["counts"][...]
        n = int(lumen["n_lineages"][()])
    if ids.shape != (n,) or counts.shape != (n,) or ids.dtype.kind != "i":
        raise ValueError(f"{path} has invalid Layer-3 lineage arrays")
    leaves = dict(zip(map(int, ids), map(float, counts), strict=True))
    if len(leaves) != n:
        raise ValueError(f"{path} has duplicate Layer-3 lineage IDs")
    return leaves


def export_layer3_luminal_lineages(
    checkpoint_paths: np.ndarray,
    spec: HierarchySpec,
    *,
    region: int,
) -> tuple[tuple[int, ...], list[HierarchicalSample]]:
    """Export one region's checkpoint lineage stocks as nested lumen samples.

    Supply paths in cage/mouse/replicate order. Returned count vectors share
    the returned sorted lineage-ID axis; absent lineages have zero count.
    Input checkpoints must use a common lineage-ID namespace. Raw IDs from
    independent chains do not establish a shared biological identity.
    These are stocks, not exported stool or counts of taxonomic strains.
    """
    _require_layer3_lineage_spec(spec, region)
    paths = np.asarray(checkpoint_paths, dtype=object)
    expected = (spec.n_cages, spec.mice_per_cage, spec.replicates_per_mouse)
    if paths.shape != expected:
        raise ValueError(f"checkpoint_paths must have cage/mouse/replicate shape {expected}")

    counts_by_leaf: dict[tuple[int, ...], dict[int, float]] = {}
    all_ids: set[int] = set()
    for index in np.ndindex(expected):
        path = validate_input_path(Path(paths[index]))
        leaves = _read_layer3_lineage_leaf(path, region)
        counts_by_leaf[index] = leaves
        all_ids.update(leaves)

    lineage_ids = tuple(sorted(all_ids))
    if not lineage_ids:
        raise ValueError("Layer-3 checkpoints contain no lineages in the selected region")
    columns = {lineage_id: column for column, lineage_id in enumerate(lineage_ids)}
    tensor = np.zeros((*expected, len(lineage_ids)))
    for index, leaves in counts_by_leaf.items():
        for lineage_id, count in leaves.items():
            tensor[(*index, columns[lineage_id])] = count
    return lineage_ids, export_hierarchical_samples(tensor, spec)


def apply_amplicon_sequencing_to_hierarchy(
    samples: list[HierarchicalSample],
    *,
    n_reads: int,
    lod_fraction: float = 0.01,
    rng: np.random.Generator | None = None,
) -> list[HierarchicalObservation]:
    """Apply multinomial read sampling plus sequencing LOD at every leaf."""
    if not samples:
        raise ValueError("samples must be non-empty")
    observations: list[HierarchicalObservation] = []
    for sample in samples:
        leaf_rng = rng
        if leaf_rng is None:
            leaf_rng = np.random.default_rng((
                DEFAULT_RNG_SEED,
                sample.cage_id,
                sample.mouse_id,
                sample.replicate_id,
            ))
        observations.append(
            HierarchicalObservation(
                sample=sample,
                outcome=observe_amplicon_sequencing(
                    sample.true_counts,
                    n_reads=n_reads,
                    lod_fraction=lod_fraction,
                    rng=leaf_rng,
                ),
            )
        )
    return observations


def hierarchical_detection_summary(
    observations: list[HierarchicalObservation],
) -> dict[str, np.ndarray]:
    """Detection fractions at replicate, mouse, and cage levels.

    Mouse-level detection means at least one replicate from that mouse detects
    the strain; cage-level detection means at least one mouse in the cage does.
    This preserves the hierarchy rather than treating all replicate rows as
    independent measurements.
    """
    if not observations:
        raise ValueError("observations must be non-empty")
    n_strains = len(observations[0].outcome.detected_mask)
    replicate_hits: list[np.ndarray] = []
    mouse_groups: dict[tuple[int, int], list[np.ndarray]] = {}
    cage_groups: dict[int, list[np.ndarray]] = {}

    for obs in observations:
        detected = np.asarray(obs.outcome.detected_mask, dtype=bool)
        if len(detected) != n_strains:
            raise ValueError("all observations must have the same number of strains")
        replicate_hits.append(detected)
        key = (obs.sample.cage_id, obs.sample.mouse_id)
        mouse_groups.setdefault(key, []).append(detected)
        cage_groups.setdefault(obs.sample.cage_id, []).append(detected)

    replicate_fraction = np.mean(np.asarray(replicate_hits, dtype=np.float64), axis=0)
    mouse_fraction = np.mean(
        [np.any(np.vstack(hits), axis=0) for hits in mouse_groups.values()],
        axis=0,
    )
    cage_fraction = np.mean(
        [np.any(np.vstack(hits), axis=0) for hits in cage_groups.values()],
        axis=0,
    )
    return {
        "replicate_detection_fraction": replicate_fraction,
        "mouse_detection_fraction": np.asarray(mouse_fraction, dtype=np.float64),
        "cage_detection_fraction": np.asarray(cage_fraction, dtype=np.float64),
    }


def split_hierarchical_scoring(
    observations: list[HierarchicalObservation],
    *,
    focal_indices: tuple[int, ...] = (0,),
) -> dict[str, dict[str, Any]]:
    """Explicitly partition hierarchical observations into strain_within_e_coli vs multi_species_gut.

    Refuses to silently pool observations across incompatible target scopes, and
    returns independent scope-specific rollups for LONG-01..08 and COL-07.
    """
    if not observations:
        raise ValueError("observations must be non-empty")

    grouped: dict[TargetScope, list[HierarchicalObservation]] = {
        TargetScope.STRAIN_WITHIN_E_COLI: [],
        TargetScope.MULTI_SPECIES_GUT: [],
    }
    for obs in observations:
        scope = obs.sample.target_scope
        if scope not in grouped:
            raise IncompatibleDenominatorError(
                "split_hierarchical_scoring supports only strain_within_e_coli "
                f"and multi_species_gut, got {scope.value}"
            )
        grouped[scope].append(obs)

    results: dict[str, dict[str, Any]] = {}
    for scope, bucket in grouped.items():
        if not bucket:
            results[scope.value] = {"n_observations": 0}
            continue
        rollup = hierarchical_detection_summary(bucket)
        leaf_scores = [
            score_detection_by_scope(
                obs.outcome,
                target_scope=scope,
                focal_indices=focal_indices,
            )
            for obs in bucket
        ]
        summary: dict[str, Any] = {
            "n_observations": len(bucket),
            "replicate_detection_fraction": rollup["replicate_detection_fraction"],
            "mouse_detection_fraction": rollup["mouse_detection_fraction"],
            "cage_detection_fraction": rollup["cage_detection_fraction"],
            "leaf_scores": leaf_scores,
        }
        if scope == TargetScope.STRAIN_WITHIN_E_COLI:
            summary["single_strain_dominant_fraction"] = float(
                np.mean([float(item["single_strain_dominant"]) for item in leaf_scores])
            )
        else:
            summary["mean_focal_community_fraction"] = float(
                np.mean([float(item["focal_community_fraction"]) for item in leaf_scores])
            )
            summary["focal_detected_replicate_fraction"] = float(
                np.mean([float(item["focal_detected_any"]) for item in leaf_scores])
            )
        results[scope.value] = summary

    return results
