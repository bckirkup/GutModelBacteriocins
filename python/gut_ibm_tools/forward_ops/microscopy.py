"""Optical-sectioning microscopy forward operators.

These functions sit downstream of HDF5 snapshots.  They turn exact 3-D agent
positions into noisy optical z-slices and then into segmented objects, keeping
three distinct stages explicit: physics ground truth, optical acquisition, and
image-analysis observables.
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import ndimage

DEFAULT_MICROSCOPY_RNG_SEED = 1010


@dataclass(frozen=True)
class OpticalSectioningConfig:
    """Fixed field-of-view and PSF parameters for synthetic optical z-stacks.

    Pixel sizes are derived from the physical field of view and image shape.
    The axial PSF is a continuous sensitivity envelope, not a hard logical
    slab: out-of-focus cells contribute with Gaussian attenuation rather than
    disappearing exactly at an arbitrary boundary.
    """

    xy_bounds_m: tuple[tuple[float, float], tuple[float, float]] = (
        (0.0, 200e-6),
        (0.0, 200e-6),
    )
    z_centers_m: tuple[float, ...] = (0.0,)
    image_size_px: tuple[int, int] = (128, 128)
    psf_sigma_xy_m: float = 100e-9
    psf_sigma_z_m: float = 500e-9
    autofluorescence: float = 0.15
    read_noise_std: float = 0.05
    add_noise: bool = True

    def __post_init__(self) -> None:
        if len(self.xy_bounds_m) != 2:
            raise ValueError("xy_bounds_m must contain x and y bounds")
        for bounds in self.xy_bounds_m:
            if len(bounds) != 2 or bounds[0] >= bounds[1]:
                raise ValueError("each xy_bounds_m entry must be an increasing (lo, hi) pair")
        if not self.z_centers_m or not np.all(np.isfinite(self.z_centers_m)):
            raise ValueError("z_centers_m must contain finite slice centers")
        if min(self.image_size_px) < 8:
            raise ValueError("image_size_px entries must be at least 8 pixels")
        if self.psf_sigma_xy_m <= 0.0 or self.psf_sigma_z_m <= 0.0:
            raise ValueError("PSF sigmas must be positive")
        if self.autofluorescence < 0.0 or self.read_noise_std < 0.0:
            raise ValueError("noise amplitudes must be non-negative")

    @property
    def pixel_size_x_m(self) -> float:
        """Physical x pixel pitch."""
        xlo, xhi = self.xy_bounds_m[0]
        return (xhi - xlo) / float(self.image_size_px[1])

    @property
    def pixel_size_y_m(self) -> float:
        """Physical y pixel pitch."""
        ylo, yhi = self.xy_bounds_m[1]
        return (yhi - ylo) / float(self.image_size_px[0])


@dataclass(frozen=True)
class OpticalStack:
    """Rendered z-slices and acquisition metadata."""

    slices: np.ndarray
    z_centers_m: tuple[float, ...]
    xy_bounds_m: tuple[tuple[float, float], tuple[float, float]]
    config: OpticalSectioningConfig

    @property
    def max_projection(self) -> np.ndarray:
        """Maximum-intensity projection across optical sections."""
        return np.max(self.slices, axis=0)


@dataclass(frozen=True)
class SegmentationConfig:
    """Marker-based watershed segmentation parameters."""

    threshold_std: float = 3.0
    min_dynamic_fraction: float = 0.2
    min_distance_px: int = 3
    min_size_px: int = 2

    def __post_init__(self) -> None:
        if self.threshold_std < 0.0:
            raise ValueError("threshold_std must be non-negative")
        if not 0.0 <= self.min_dynamic_fraction <= 1.0:
            raise ValueError("min_dynamic_fraction must be in [0, 1]")
        if self.min_distance_px < 1:
            raise ValueError("min_distance_px must be >= 1")
        if self.min_size_px < 1:
            raise ValueError("min_size_px must be >= 1")


@dataclass(frozen=True)
class SegmentedObjects:
    """Segmentation labels and object-level statistics for one image."""

    labels: np.ndarray
    count: int
    centroids_px: np.ndarray
    areas_px: np.ndarray
    threshold: float


def _validate_points(
    positions: np.ndarray,
    intensities: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    points = np.asarray(positions, dtype=np.float64)
    values = np.asarray(intensities, dtype=np.float64)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("positions must have shape (N, 3)")
    if values.shape != (len(points),):
        raise ValueError("intensities must have shape (N,)")
    if np.any(values < 0.0) or not np.all(np.isfinite(values)):
        raise ValueError("intensities must be finite and non-negative")
    return points, values


def render_optical_z_stack(
    positions: np.ndarray,
    intensities: np.ndarray,
    config: OpticalSectioningConfig | None = None,
    *,
    detected: np.ndarray | None = None,
    rng: np.random.Generator | None = None,
) -> OpticalStack:
    """Render exact point emitters as noisy, PSF-blurred optical z-slices.

    Points outside the fixed x/y field of view are excluded.  Axial inclusion
    is continuous: contribution scales as ``exp(-dz²/(2 σz²))`` in each slice.
    """
    cfg = config or OpticalSectioningConfig()
    points, values = _validate_points(positions, intensities)
    generator = rng or np.random.default_rng(DEFAULT_MICROSCOPY_RNG_SEED)

    if detected is None:
        detect_mask = np.ones(len(points), dtype=bool)
    else:
        detect_mask = np.asarray(detected, dtype=bool)
        if detect_mask.shape != (len(points),):
            raise ValueError("detected must have shape (N,)")

    (xlo, xhi), (ylo, yhi) = cfg.xy_bounds_m
    in_fov = (
        detect_mask
        & (points[:, 0] >= xlo)
        & (points[:, 0] <= xhi)
        & (points[:, 1] >= ylo)
        & (points[:, 1] <= yhi)
    )
    fov_points = points[in_fov]
    fov_values = values[in_fov]

    height, width = cfg.image_size_px
    slices = np.zeros((len(cfg.z_centers_m), height, width), dtype=np.float64)
    if len(fov_points):
        px = np.rint((fov_points[:, 0] - xlo) / (xhi - xlo) * (width - 1)).astype(int)
        py = np.rint((fov_points[:, 1] - ylo) / (yhi - ylo) * (height - 1)).astype(int)
        px = np.clip(px, 0, width - 1)
        py = np.clip(py, 0, height - 1)

        sigma_y = cfg.psf_sigma_xy_m / cfg.pixel_size_y_m
        sigma_x = cfg.psf_sigma_xy_m / cfg.pixel_size_x_m
        for zi, z_center in enumerate(cfg.z_centers_m):
            dz = (fov_points[:, 2] - z_center) / cfg.psf_sigma_z_m
            axial_weights = np.exp(-0.5 * dz * dz)
            plane = np.zeros((height, width), dtype=np.float64)
            np.add.at(plane, (py, px), fov_values * axial_weights)
            blurred = ndimage.gaussian_filter(plane, sigma=(sigma_y, sigma_x), mode="nearest")
            if cfg.add_noise:
                photon_noise = generator.poisson(np.maximum(blurred, 0.0) + 1e-12)
                read_noise = generator.normal(0.0, cfg.read_noise_std, size=blurred.shape)
                plane_out = cfg.autofluorescence + photon_noise + read_noise
            else:
                plane_out = cfg.autofluorescence + blurred
            slices[zi] = np.maximum(plane_out, 0.0)

    return OpticalStack(
        slices=slices,
        z_centers_m=cfg.z_centers_m,
        xy_bounds_m=cfg.xy_bounds_m,
        config=cfg,
    )


def _robust_noise(image: np.ndarray) -> tuple[float, float]:
    background = float(np.median(image))
    mad = float(np.median(np.abs(image - background)))
    noise = 1.4826 * mad
    if noise <= 1e-12:
        noise = float(np.std(image))
    return background, max(noise, 1e-12)


def _peak_markers(
    plane: np.ndarray,
    foreground: np.ndarray,
    min_distance_px: int,
) -> np.ndarray:
    neighborhood = 2 * min_distance_px + 1
    maxima = ndimage.maximum_filter(plane, size=neighborhood, mode="nearest")
    peak_mask = foreground & (plane == maxima)
    if not np.any(peak_mask):
        distance = ndimage.distance_transform_edt(foreground)
        distance_maxima = ndimage.maximum_filter(distance, size=neighborhood, mode="nearest")
        peak_mask = foreground & (distance == distance_maxima) & (distance > 0.0)
    if not np.any(peak_mask):
        peak_mask[np.unravel_index(np.argmax(plane), plane.shape)] = True
    markers, _ = ndimage.label(
        peak_mask,
        structure=np.ones((3, 3), dtype=np.int8),
    )
    return markers.astype(np.int32)


def _ensure_component_markers(
    plane: np.ndarray,
    foreground: np.ndarray,
    markers: np.ndarray,
) -> np.ndarray:
    component_labels, n_components = ndimage.label(
        foreground,
        structure=np.ones((3, 3), dtype=np.int8),
    )
    augmented = markers.copy()
    next_marker = int(np.max(markers))
    for component_id in range(1, n_components + 1):
        component_mask = component_labels == component_id
        if np.any(markers[component_mask]):
            continue
        next_marker += 1
        isolated_index = np.argmax(np.where(component_mask, plane, -np.inf))
        augmented[np.unravel_index(isolated_index, plane.shape)] = next_marker
    return augmented


def _priority_flood_watershed(
    foreground: np.ndarray,
    inverted: np.ndarray,
    markers: np.ndarray,
) -> np.ndarray:
    labels = np.zeros(foreground.shape, dtype=np.int32)
    best_cost = np.full(foreground.shape, np.inf)
    heap: list[tuple[float, int, int, int]] = []
    serial = 0
    for y, x in np.argwhere(markers > 0):
        cost = float(inverted[y, x])
        best_cost[y, x] = cost
        labels[y, x] = markers[y, x]
        heapq.heappush(heap, (cost, serial, int(y), int(x)))
        serial += 1

    neighbors = (
        (-1, -1), (-1, 0), (-1, 1),
        (0, -1), (0, 1),
        (1, -1), (1, 0), (1, 1),
    )
    while heap:
        cost, _, y, x = heapq.heappop(heap)
        if cost != best_cost[y, x]:
            continue
        label = labels[y, x]
        for dy, dx in neighbors:
            yy = y + dy
            xx = x + dx
            if (
                yy < 0
                or yy >= foreground.shape[0]
                or xx < 0
                or xx >= foreground.shape[1]
                or not foreground[yy, xx]
            ):
                continue
            neighbor_cost = max(cost, float(inverted[yy, xx]))
            if neighbor_cost < best_cost[yy, xx]:
                best_cost[yy, xx] = neighbor_cost
                labels[yy, xx] = label
                heapq.heappush(heap, (neighbor_cost, serial, yy, xx))
                serial += 1
    return labels


def _watershed_foreground_components(
    plane: np.ndarray,
    foreground: np.ndarray,
    inverted: np.ndarray,
    markers: np.ndarray,
    min_size_px: int,
) -> tuple[np.ndarray, list[tuple[float, float]], list[int]]:
    seeded_markers = _ensure_component_markers(plane, foreground, markers)
    watershed = _priority_flood_watershed(foreground, inverted, seeded_markers)
    relabeled = np.zeros(plane.shape, dtype=np.int32)
    centroids: list[tuple[float, float]] = []
    areas: list[int] = []
    next_label = 1
    for old_label in np.unique(watershed[watershed > 0]):
        mask = watershed == old_label
        area = int(np.sum(mask))
        if area < min_size_px:
            continue
        relabeled[mask] = next_label
        centroid_y, centroid_x = ndimage.center_of_mass(mask)
        centroids.append((centroid_y, centroid_x))
        areas.append(area)
        next_label += 1
    return relabeled, centroids, areas


def segment_optical_slice(
    image: np.ndarray,
    config: SegmentationConfig | None = None,
) -> SegmentedObjects:
    """Threshold and marker-watershed segment one fluorescence image.

    Local maxima in the foreground distance transform seed the watershed.
    This reproduces the key image-analysis failure mode needed for validation:
    sub-resolution point pairs merge into one object even when the ground-truth
    simulation contains two cells.
    """
    cfg = config or SegmentationConfig()
    plane = np.asarray(image, dtype=np.float64)
    if plane.ndim != 2 or min(plane.shape) < 2:
        raise ValueError("image must be a 2D array with both dimensions >= 2")
    if not np.all(np.isfinite(plane)):
        raise ValueError("image must be finite")

    background, noise = _robust_noise(plane)
    dynamic_threshold = background + cfg.min_dynamic_fraction * max(
        float(np.max(plane)) - background,
        0.0,
    )
    threshold = max(background + cfg.threshold_std * noise, dynamic_threshold)
    foreground = plane > threshold
    labels = np.zeros(plane.shape, dtype=np.int32)
    if not np.any(foreground):
        return SegmentedObjects(labels, 0, np.empty((0, 2)), np.empty(0), threshold)

    markers = _peak_markers(plane, foreground, cfg.min_distance_px)

    dynamic = float(np.max(plane) - np.min(plane))
    if dynamic <= 1e-12:
        scaled = np.zeros(plane.shape, dtype=np.uint16)
    else:
        normalized = (plane - np.min(plane)) / dynamic
        scaled = np.rint(normalized * np.iinfo(np.uint16).max).astype(np.uint16)
    inverted = np.iinfo(np.uint16).max - scaled

    relabeled, centroids, areas = _watershed_foreground_components(
        plane,
        foreground,
        inverted,
        markers,
        cfg.min_size_px,
    )

    return SegmentedObjects(
        labels=relabeled,
        count=len(areas),
        centroids_px=np.asarray(centroids, dtype=np.float64).reshape((-1, 2)),
        areas_px=np.asarray(areas, dtype=np.int64),
        threshold=threshold,
    )


def segment_optical_stack(
    stack: OpticalStack,
    config: SegmentationConfig | None = None,
) -> list[SegmentedObjects]:
    """Segment each optical section independently."""
    return [segment_optical_slice(plane, config) for plane in stack.slices]


def object_centroids_m(
    segmented: SegmentedObjects,
    acquisition: OpticalSectioningConfig,
) -> np.ndarray:
    """Convert pixel centroids in an x/y image to physical meter coordinates."""
    if segmented.count == 0:
        return np.empty((0, 2))
    (xlo, _), (ylo, _) = acquisition.xy_bounds_m
    centroids = np.asarray(segmented.centroids_px, dtype=np.float64)
    x = xlo + centroids[:, 1] * acquisition.pixel_size_x_m
    y = ylo + centroids[:, 0] * acquisition.pixel_size_y_m
    return np.column_stack([x, y])


def optical_transform_summary(
    positions: np.ndarray,
    intensities: np.ndarray,
    acquisition: OpticalSectioningConfig,
    segmentation: SegmentationConfig | None = None,
    *,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Compact synthetic-validation summary of ground truth → optics → objects."""
    stack = render_optical_z_stack(positions, intensities, acquisition, rng=rng)
    per_slice = segment_optical_stack(stack, segmentation)
    return {
        "n_truth_points": len(positions),
        "n_slices": len(stack.z_centers_m),
        "objects_per_slice": [item.count for item in per_slice],
        "total_detected_objects": int(sum(item.count for item in per_slice)),
        "centroids_m_by_slice": [object_centroids_m(item, acquisition) for item in per_slice],
        "stack": stack,
        "segmented": per_slice,
    }
