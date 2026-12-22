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
        fmt_version = int(checkpoint["format_version"][()])
        if fmt_version not in (3, 4):
            raise ValueError(
                f"{path} is not a version-3 or version-4 Layer-3 checkpoint "
                f"(got format_version={fmt_version})"
            )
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


def _require_layer3_stool_spec(spec: HierarchySpec, *, aggregate_by: str) -> None:
    if spec.matrix != SampleMatrix.FECES:
        raise ValueError("Layer-3 stool-flux samples require SampleMatrix.FECES metadata")
    if aggregate_by == "lineage":
        if spec.unit != AssayUnit.LINEAGE_FRACTION:
            raise ValueError(
                "aggregate_by='lineage' requires AssayUnit.LINEAGE_FRACTION metadata "
                f"(got {spec.unit.value!r}); pass aggregate_by='strain' for strain fractions"
            )
        if spec.target_scope != TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE:
            raise ValueError(
                "aggregate_by='lineage' requires "
                "TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE metadata "
                f"(got {spec.target_scope.value!r})"
            )
    elif aggregate_by == "strain":
        if spec.unit != AssayUnit.STRAIN_FRACTION:
            raise ValueError(
                "aggregate_by='strain' requires AssayUnit.STRAIN_FRACTION metadata "
                f"(got {spec.unit.value!r}); pass aggregate_by='lineage' for lineage fractions"
            )
        if spec.target_scope != TargetScope.STRAIN_WITHIN_E_COLI:
            raise ValueError(
                "aggregate_by='strain' requires TargetScope.STRAIN_WITHIN_E_COLI "
                f"metadata (got {spec.target_scope.value!r})"
            )
    else:
        raise ValueError(f"aggregate_by must be 'lineage' or 'strain', got {aggregate_by!r}")


def read_layer3_stool_compartment(path: str | Path) -> dict[str, Any]:
    """Read the explicit ``/stool/`` compartment from a format_version=4 checkpoint.

    Fails closed if the checkpoint is not version 4, lacks ``/stool/``, or has
    malformed arrays or non-finite/negative counts.
    """
    import h5py

    validated = validate_input_path(Path(path))
    with h5py.File(validated, "r") as checkpoint:
        if "format_version" not in checkpoint:
            raise ValueError(f"{validated} is missing /format_version")
        fmt_version = int(checkpoint["format_version"][()])
        if fmt_version != 4:
            raise ValueError(
                f"{validated} has format_version={fmt_version}; explicit /stool/ export "
                "requires format_version=4"
            )
        if "stool" not in checkpoint:
            raise ValueError(f"{validated} is missing the /stool/ group")
        stool = checkpoint["stool"]
        required = (
            "n_lineages",
            "lineage_ids",
            "lineage_strain_ids",
            "window_counts",
            "cum_counts",
            "window_start_s",
            "window_end_s",
        )
        missing = [key for key in required if key not in stool]
        if missing:
            raise ValueError(f"{validated} /stool/ group is missing datasets: {missing}")

        n = int(stool["n_lineages"][()])
        lineage_ids = np.asarray(stool["lineage_ids"][...], dtype=np.int64)
        strain_ids = np.asarray(stool["lineage_strain_ids"][...], dtype=np.int64)
        window_counts = np.asarray(stool["window_counts"][...], dtype=np.float64)
        cum_counts = np.asarray(stool["cum_counts"][...], dtype=np.float64)
        window_start_s = float(stool["window_start_s"][()])
        window_end_s = float(stool["window_end_s"][()])
        total_stool_exports = (
            float(stool["total_stool_exports"][()])
            if "total_stool_exports" in stool
            else float(np.sum(cum_counts))
        )
        pre_v4_unallocated = (
            float(stool["pre_v4_unallocated_exports"][()])
            if "pre_v4_unallocated_exports" in stool
            else 0.0
        )

    if n < 0:
        raise ValueError(f"{validated} has negative /stool/n_lineages={n}")
    for arr_name, arr in (
        ("lineage_ids", lineage_ids),
        ("lineage_strain_ids", strain_ids),
        ("window_counts", window_counts),
        ("cum_counts", cum_counts),
    ):
        if arr.shape != (n,):
            raise ValueError(
                f"{validated} /stool/{arr_name} has shape {arr.shape}, expected ({n},)"
            )
    if len(set(map(int, lineage_ids))) != n:
        raise ValueError(f"{validated} /stool/lineage_ids contains duplicates")
    if (
        not np.all(np.isfinite(window_counts))
        or np.any(window_counts < 0.0)
        or not np.all(np.isfinite(cum_counts))
        or np.any(cum_counts < 0.0)
    ):
        raise ValueError(f"{validated} /stool/ counts must be finite and non-negative")
    if not np.isfinite(window_start_s) or not np.isfinite(window_end_s) or window_end_s < window_start_s:
        raise ValueError(
            f"{validated} has invalid stool window bounds [{window_start_s}, {window_end_s}]"
        )

    return {
        "format_version": fmt_version,
        "n_lineages": n,
        "lineage_ids": tuple(int(v) for v in lineage_ids),
        "lineage_strain_ids": tuple(int(v) for v in strain_ids),
        "window_counts": window_counts,
        "cum_counts": cum_counts,
        "window_start_s": window_start_s,
        "window_end_s": window_end_s,
        "window_duration_s": window_end_s - window_start_s,
        "total_stool_exports": total_stool_exports,
        "pre_v4_unallocated_exports": pre_v4_unallocated,
    }


def export_layer3_stool_lineages(
    checkpoint_paths: np.ndarray,
    spec: HierarchySpec,
    *,
    mode: str = "window",
    aggregate_by: str = "lineage",
    allow_partial_v3_history: bool = False,
) -> dict[str, Any]:
    """Export explicit Region-2 ``/stool/`` flux from format_version=4 checkpoints.

    Replaces the legacy descending-lumen proxy by reading ``/stool/window_counts``
    (or ``/stool/cum_counts``) directly from ``format_version = 4`` HDF5
    checkpoints and aligning counts onto a shared sorted lineage or strain ID axis.
    """
    if mode not in {"window", "cumulative"}:
        raise ValueError(f"mode must be 'window' or 'cumulative', got {mode!r}")
    if aggregate_by not in {"lineage", "strain"}:
        raise ValueError(f"aggregate_by must be 'lineage' or 'strain', got {aggregate_by!r}")
    _require_layer3_stool_spec(spec, aggregate_by=aggregate_by)

    paths = np.asarray(checkpoint_paths, dtype=object)
    expected = (spec.n_cages, spec.mice_per_cage, spec.replicates_per_mouse)
    if paths.shape != expected:
        raise ValueError(f"checkpoint_paths must have cage/mouse/replicate shape {expected}")

    count_key = "window_counts" if mode == "window" else "cum_counts"
    counts_by_leaf: dict[tuple[int, ...], dict[int, float]] = {}
    lineage_to_strain: dict[int, int] = {}
    window_starts: list[float] = []
    window_ends: list[float] = []
    total_exports: list[float] = []
    all_ids: set[int] = set()

    for index in np.ndindex(expected):
        rec = read_layer3_stool_compartment(paths[index])
        if (
            mode == "cumulative"
            and rec["pre_v4_unallocated_exports"] > 0.0
            and not allow_partial_v3_history
        ):
            raise ValueError(
                f"{paths[index]} contains pre-v4 unallocated stool exports "
                f"({rec['pre_v4_unallocated_exports']:.6g}); pass "
                "allow_partial_v3_history=True or use mode='window'"
            )
        window_starts.append(rec["window_start_s"])
        window_ends.append(rec["window_end_s"])
        total_exports.append(rec["total_stool_exports"])

        leaf_map: dict[int, float] = {}
        for lid, sid, cnt in zip(
            rec["lineage_ids"],
            rec["lineage_strain_ids"],
            rec[count_key],
            strict=True,
        ):
            prev_sid = lineage_to_strain.get(lid)
            if prev_sid is not None and prev_sid != sid:
                raise ValueError(
                    f"inconsistent strain_id mapping for lineage_id={lid}: {prev_sid} vs {sid}"
                )
            lineage_to_strain[lid] = sid
            entity_id = lid if aggregate_by == "lineage" else sid
            leaf_map[entity_id] = leaf_map.get(entity_id, 0.0) + float(cnt)
            all_ids.add(entity_id)
        counts_by_leaf[index] = leaf_map

    entity_ids = tuple(sorted(all_ids))
    if not entity_ids:
        raise ValueError("Layer-3 v4 checkpoints contain no stool lineages")

    columns = {entity_id: col for col, entity_id in enumerate(entity_ids)}
    tensor = np.zeros((*expected, len(entity_ids)), dtype=np.float64)
    for index, leaf_map in counts_by_leaf.items():
        for entity_id, cnt in leaf_map.items():
            tensor[(*index, columns[entity_id])] = cnt

    samples = export_hierarchical_samples(tensor, spec)
    strain_axis = (
        tuple(lineage_to_strain[lid] for lid in entity_ids)
        if aggregate_by == "lineage"
        else entity_ids
    )
    return {
        "mode": mode,
        "aggregate_by": aggregate_by,
        "lineage_ids": entity_ids,
        "lineage_strain_ids": strain_axis,
        "samples": samples,
        "window_start_s": window_starts,
        "window_end_s": window_ends,
        "window_duration_s": [end - start for start, end in zip(window_starts, window_ends, strict=True)],
        "total_stool_exports": total_exports,
    }


def _fit_taylor_power_law(matrix: np.ndarray, *, min_positive_timepoints: int) -> dict[str, Any]:
    means: list[float] = []
    variances: list[float] = []
    kept_indices: list[int] = []
    for col in range(matrix.shape[1]):
        series = matrix[:, col]
        if int(np.sum(series > 0.0)) < min_positive_timepoints:
            continue
        mean_val = float(np.mean(series))
        var_val = float(np.var(series, ddof=1))
        if mean_val > 0.0 and var_val > 0.0 and np.isfinite(mean_val) and np.isfinite(var_val):
            means.append(mean_val)
            variances.append(var_val)
            kept_indices.append(col)

    if len(means) < 2:
        raise ValueError(
            "Taylor-law regression requires at least 2 taxa with positive temporal mean and variance"
        )

    log_m = np.log10(np.asarray(means, dtype=np.float64))
    log_v = np.log10(np.asarray(variances, dtype=np.float64))
    if float(np.ptp(log_m)) <= 1.0e-12:
        raise ValueError("Taylor-law regression requires non-degenerate spread in log10(mean)")

    slope, intercept = np.polyfit(log_m, log_v, 1)
    pred = slope * log_m + intercept
    ss_res = float(np.sum((log_v - pred) ** 2))
    ss_tot = float(np.sum((log_v - float(np.mean(log_v))) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 1.0
    return {
        "slope_beta": float(slope),
        "intercept_log10_a": float(intercept),
        "r_squared": float(r_squared),
        "n_taxa_fitted": len(means),
        "fitted_indices": tuple(kept_indices),
        "means": np.asarray(means, dtype=np.float64),
        "variances": np.asarray(variances, dtype=np.float64),
    }


def score_long07_dual_taylor_law(
    abundance_matrix: np.ndarray | list[list[float]],
    *,
    min_positive_timepoints: int = 5,
) -> dict[str, Any]:
    """Compute dual absolute-count and simplex relative-abundance Taylor's law (LONG-07).

    Evaluates ``log10(var) = a + beta * log10(mean)`` across taxa/lineages in
    both absolute abundance space and per-timepoint simplex relative-abundance
    space (Wolff, Shoemaker & Garud 2023, DOI:10.1128/mbio.02502-22).
    """
    if min_positive_timepoints < 2:
        raise ValueError("min_positive_timepoints must be >= 2")
    mat = np.asarray(abundance_matrix, dtype=np.float64)
    if mat.ndim != 2 or mat.shape[0] < min_positive_timepoints or mat.shape[1] < 2:
        raise ValueError(
            "abundance_matrix must be 2D (n_timepoints, n_taxa) with "
            f"n_timepoints >= {min_positive_timepoints} and n_taxa >= 2"
        )
    if not np.all(np.isfinite(mat)) or np.any(mat < 0.0):
        raise ValueError("abundance_matrix must contain finite non-negative values")

    row_sums = np.sum(mat, axis=1, keepdims=True)
    if np.any(row_sums <= 0.0):
        raise ValueError("every timepoint row must have positive total abundance for simplex normalization")

    simplex_mat = mat / row_sums
    abs_fit = _fit_taylor_power_law(mat, min_positive_timepoints=min_positive_timepoints)
    simplex_fit = _fit_taylor_power_law(simplex_mat, min_positive_timepoints=min_positive_timepoints)

    return {
        "absolute": abs_fit,
        "simplex": simplex_fit,
        "delta_slope_simplex_minus_absolute": float(
            simplex_fit["slope_beta"] - abs_fit["slope_beta"]
        ),
        "n_timepoints": int(mat.shape[0]),
        "n_taxa_total": int(mat.shape[1]),
        "target_ids": ["LONG-07"],
    }
