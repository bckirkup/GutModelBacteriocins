"""Optical-sectioning microscopy forward operators.

These functions sit downstream of HDF5 snapshots.  They turn exact 3-D agent
positions into noisy optical z-slices and then into segmented objects, keeping
three distinct stages explicit: physics ground truth, optical acquisition, and
image-analysis observables.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import ndimage

from .lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    LEAN_SNAPSHOT_SCHEMA_VERSION,
    PATCH_TYPE_CRYPT,
    PATCH_TYPE_EXPOSED_DISTAL,
    PATCH_TYPE_EXPOSED_PROXIMAL,
    STATE_FLAG_FERMENTING,
    STATE_FLAG_MUCIN_BOUND,
    STATE_FLAG_RESPIRING,
    STATE_FLAG_SOS_INDUCED,
    STRATUM_INNER,
    STRATUM_OUTER,
    list_layer2_lean_snapshot_steps,
    read_layer2_lean_snapshot,
    score_lean_snapshot_spat08_spat09_spat03,
    write_layer2_lean_snapshot,
)

DEFAULT_MICROSCOPY_RNG_SEED = 1010
DEFAULT_OPEN_FOV_WIDTH_M = 75.0e-6
DEFAULT_MAX_FOCAL_ECOLI_FRACTION = 0.122
DEFAULT_UNPROBED_FLORA_FRACTION = 0.17
DEFAULT_OPTICAL_PSF_SIGMA_XY_M = 100e-9
DEFAULT_RADIAL_PSF_SIGMA_Z_M = 5.0e-6
DEFAULT_AUTOFLUORESCENCE = 0.15
DEFAULT_READ_NOISE_STD = 0.05
MAX_FINITE_INTENSITY_RATIO = 1.0e6
_MOORE_NEIGHBOR_SHIFTS = (
    (-1, -1),
    (-1, 0),
    (-1, 1),
    (0, -1),
    (0, 1),
    (1, -1),
    (1, 0),
    (1, 1),
)


@dataclass(frozen=True)
class CryptLatticeConfig:
    """2D open-FOV crypt lattice and growth-coupled rRNA FISH configuration.

    Models a 75 um x 75 um open field of view spanning multiple colonic crypts
    (avoiding isolated single-crypt N<=1 washout artifacts), a focal E. coli
    fraction strictly below 12.2%, growth-coupled rRNA probe fluorescence, and
    17% unprobed background flora.
    """

    fov_width_m: float = DEFAULT_OPEN_FOV_WIDTH_M
    fov_height_m: float = DEFAULT_OPEN_FOV_WIDTH_M
    crypt_pitch_m: float = 25.0e-6
    crypt_radius_m: float = 7.5e-6
    mucus_thickness_m: float = 100.0e-6
    deep_mucus_boundary_m: float = 50.0e-6
    max_focal_ecoli_fraction: float = DEFAULT_MAX_FOCAL_ECOLI_FRACTION
    unprobed_flora_fraction: float = DEFAULT_UNPROBED_FLORA_FRACTION
    rrna_basal_fluorescence: float = 0.25
    rrna_growth_gain: float = 1.75
    unprobed_background_intensity: float = 0.35
    z_slice_centers_m: tuple[float, ...] = (10e-6, 30e-6, 50e-6, 70e-6, 90e-6)
    psf_sigma_xy_m: float = DEFAULT_OPTICAL_PSF_SIGMA_XY_M
    psf_sigma_z_m: float = DEFAULT_RADIAL_PSF_SIGMA_Z_M
    autofluorescence: float = DEFAULT_AUTOFLUORESCENCE
    read_noise_std: float = DEFAULT_READ_NOISE_STD
    image_size_px: tuple[int, int] = (64, 64)

    def _validate_geometry(self) -> None:
        if self.fov_width_m <= 0.0 or self.fov_height_m <= 0.0:
            raise ValueError("fov_width_m and fov_height_m must be positive")
        if self.crypt_pitch_m <= 0.0 or self.crypt_radius_m <= 0.0:
            raise ValueError("crypt_pitch_m and crypt_radius_m must be positive")
        if self.crypt_radius_m >= 0.5 * self.crypt_pitch_m:
            raise ValueError("crypt_radius_m must be less than half of crypt_pitch_m")
        if self.mucus_thickness_m <= 0.0 or not 0.0 < self.deep_mucus_boundary_m < self.mucus_thickness_m:
            raise ValueError("deep_mucus_boundary_m must lie strictly inside (0, mucus_thickness_m)")

    def _validate_optics(self) -> None:
        if not 0.0 < self.max_focal_ecoli_fraction < 1.0:
            raise ValueError("max_focal_ecoli_fraction must lie in (0, 1)")
        if not 0.0 <= self.unprobed_flora_fraction < 1.0:
            raise ValueError("unprobed_flora_fraction must lie in [0, 1)")
        if self.rrna_basal_fluorescence < 0.0 or self.rrna_growth_gain < 0.0:
            raise ValueError("rRNA fluorescence parameters must be non-negative")
        if not self.z_slice_centers_m or not np.all(np.isfinite(self.z_slice_centers_m)):
            raise ValueError("z_slice_centers_m must be non-empty and finite")
        if self.psf_sigma_xy_m <= 0.0 or self.psf_sigma_z_m <= 0.0:
            raise ValueError("PSF sigmas must be positive")
        if self.autofluorescence < 0.0 or self.read_noise_std < 0.0:
            raise ValueError("noise amplitudes must be non-negative")
        if min(self.image_size_px) < 8:
            raise ValueError("image_size_px entries must be at least 8 pixels")

    def __post_init__(self) -> None:
        self._validate_geometry()
        self._validate_optics()

    @property
    def grid_nx(self) -> int:
        """Number of crypt lattice columns spanning the open FOV."""
        return max(1, int(np.floor(self.fov_width_m / self.crypt_pitch_m + 1e-9)))

    @property
    def grid_ny(self) -> int:
        """Number of crypt lattice rows spanning the open FOV."""
        return max(1, int(np.floor(self.fov_height_m / self.crypt_pitch_m + 1e-9)))

    @property
    def crypt_centers_m(self) -> np.ndarray:
        """2D (x, y) centers of all crypt openings inside the open FOV."""
        nx = self.grid_nx
        ny = self.grid_ny
        xs = (np.arange(nx, dtype=np.float64) + 0.5) * (self.fov_width_m / nx)
        ys = (np.arange(ny, dtype=np.float64) + 0.5) * (self.fov_height_m / ny)
        grid_x, grid_y = np.meshgrid(xs, ys, indexing="xy")
        return np.column_stack([grid_x.ravel(), grid_y.ravel()])


# Duncan 2021 distal-colon 150 um dual-zone mucus preset (100 um inner dense
# Muc2 barrier + 50 um outer loose mucus) tiled over 12 live 60 um x 60 um
# audit patches (4x3 open FOV = 240 um x 180 um) with matching optical PSF defaults.
DUNCAN_2021_150UM_CONFIG = CryptLatticeConfig(
    fov_width_m=240.0e-6,
    fov_height_m=180.0e-6,
    crypt_pitch_m=60.0e-6,
    crypt_radius_m=12.0e-6,
    mucus_thickness_m=150.0e-6,
    deep_mucus_boundary_m=100.0e-6,
    z_slice_centers_m=(15e-6, 40e-6, 65e-6, 90e-6, 115e-6, 140e-6),
    psf_sigma_xy_m=DEFAULT_OPTICAL_PSF_SIGMA_XY_M,
    psf_sigma_z_m=DEFAULT_RADIAL_PSF_SIGMA_Z_M,
    autofluorescence=DEFAULT_AUTOFLUORESCENCE,
    read_noise_std=DEFAULT_READ_NOISE_STD,
    image_size_px=(64, 64),
)

# Mondragon-Palomino 2022 colonic crypt lattice preset (75 um inter-crypt pitch,
# 20 um crypt radius, 10x10 crypt FOV = 750 um x 750 um) on 150 um dual-zone mucus.
MONDRAGON_2022_75UM_CONFIG = CryptLatticeConfig(
    fov_width_m=750.0e-6,
    fov_height_m=750.0e-6,
    crypt_pitch_m=75.0e-6,
    crypt_radius_m=20.0e-6,
    mucus_thickness_m=150.0e-6,
    deep_mucus_boundary_m=100.0e-6,
    z_slice_centers_m=(15e-6, 40e-6, 65e-6, 90e-6, 115e-6, 140e-6),
    psf_sigma_xy_m=DEFAULT_OPTICAL_PSF_SIGMA_XY_M,
    psf_sigma_z_m=DEFAULT_RADIAL_PSF_SIGMA_Z_M,
    autofluorescence=DEFAULT_AUTOFLUORESCENCE,
    read_noise_std=DEFAULT_READ_NOISE_STD,
    image_size_px=(64, 64),
)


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


def growth_coupled_rrna_fluorescence(
    mu_realized: np.ndarray | list[float],
    mu_max: np.ndarray | list[float] | float,
    *,
    basal_fluorescence: float = 0.25,
    growth_gain: float = 1.75,
) -> np.ndarray:
    """Compute growth-coupled rRNA FISH probe fluorescence per focal cell."""
    if basal_fluorescence < 0.0 or growth_gain < 0.0:
        raise ValueError("basal_fluorescence and growth_gain must be non-negative")
    mu = np.asarray(mu_realized, dtype=np.float64)
    mu_cap = np.asarray(mu_max, dtype=np.float64)
    if mu.ndim != 1 or not np.all(np.isfinite(mu)) or np.any(mu < 0.0):
        raise ValueError("mu_realized must be a 1D finite non-negative array")
    if not np.all(np.isfinite(mu_cap)) or np.any(mu_cap <= 0.0):
        raise ValueError("mu_max must be finite and positive")
    growth_fraction = np.clip(mu / mu_cap, 0.0, 1.0)
    return basal_fluorescence + growth_gain * growth_fraction


def _sample_unprobed_background(
    cfg: CryptLatticeConfig,
    n_unprobed: int,
    wrapped: np.ndarray,
    focal_intensities: np.ndarray,
    generator: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if n_unprobed <= 0:
        return np.empty((0, 3), dtype=np.float64), wrapped, focal_intensities
    bg_positions = np.column_stack([
        generator.uniform(0.0, cfg.fov_width_m, size=n_unprobed),
        generator.uniform(0.0, cfg.fov_height_m, size=n_unprobed),
        generator.uniform(0.0, cfg.mucus_thickness_m, size=n_unprobed),
    ])
    bg_intensities = np.full(
        n_unprobed, cfg.unprobed_background_intensity, dtype=np.float64
    )
    if len(wrapped) == 0:
        return bg_positions, bg_positions, bg_intensities
    return (
        bg_positions,
        np.vstack([wrapped, bg_positions]),
        np.concatenate([focal_intensities, bg_intensities]),
    )


def _compute_crypt_enrichment(
    wrapped: np.ndarray,
    cfg: CryptLatticeConfig,
) -> tuple[np.ndarray, int, int, float]:
    centers = cfg.crypt_centers_m
    if len(wrapped) > 0:
        dx = wrapped[:, 0:1] - centers[:, 0][None, :]
        dy = wrapped[:, 1:2] - centers[:, 1][None, :]
        in_crypt = np.any(np.hypot(dx, dy) <= cfg.crypt_radius_m, axis=1)
    else:
        in_crypt = np.zeros(0, dtype=bool)

    crypt_area = float(len(centers) * np.pi * cfg.crypt_radius_m * cfg.crypt_radius_m)
    fov_area = float(cfg.fov_width_m * cfg.fov_height_m)
    exposed_area = max(fov_area - crypt_area, 1e-18)
    n_crypt = int(np.sum(in_crypt))
    n_exposed = len(wrapped) - n_crypt
    crypt_density = float(n_crypt) / crypt_area
    exposed_density = float(n_exposed) / exposed_area
    if exposed_density > 0.0:
        ratio = float(crypt_density / exposed_density)
    elif n_crypt > 0:
        ratio = float("inf")
    else:
        ratio = 0.0
    return centers, n_crypt, n_exposed, ratio


def build_crypt_lattice_fov(
    positions: np.ndarray,
    mu_realized: np.ndarray | list[float],
    mu_max: np.ndarray | list[float] | float,
    *,
    config: CryptLatticeConfig | None = None,
    total_flora_cells: int | None = None,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Build a 75 um 2D open-FOV crypt lattice with growth-coupled rRNA + 17% unprobed flora.

    Keeps the focal E. coli fraction strictly below ``max_focal_ecoli_fraction``
    (default 12.2%), models 17% unprobed background flora, and computes
    crypt-vs-exposed enrichment across the multi-crypt open FOV so SPAT-08
    (29.2x) can be evaluated without isolated single-crypt N<=1 washout.
    """
    cfg = config or CryptLatticeConfig()
    pts = np.asarray(positions, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError("positions must have shape (N, 3)")
    generator = rng or np.random.default_rng(DEFAULT_MICROSCOPY_RNG_SEED)

    wrapped = pts.copy()
    wrapped[:, 0] = np.mod(wrapped[:, 0], cfg.fov_width_m)
    wrapped[:, 1] = np.mod(wrapped[:, 1], cfg.fov_height_m)
    wrapped[:, 2] = np.clip(wrapped[:, 2], 0.0, cfg.mucus_thickness_m)

    focal_intensities = growth_coupled_rrna_fluorescence(
        mu_realized,
        mu_max,
        basal_fluorescence=cfg.rrna_basal_fluorescence,
        growth_gain=cfg.rrna_growth_gain,
    )
    if focal_intensities.shape != (len(wrapped),):
        raise ValueError("mu_realized must match number of positions")

    n_focal = len(wrapped)
    min_total_flora = int(np.ceil(n_focal / (cfg.max_focal_ecoli_fraction * 0.99))) if n_focal > 0 else 1
    total_flora = max(total_flora_cells or min_total_flora, min_total_flora)
    focal_fraction = float(n_focal) / float(total_flora)
    if focal_fraction >= cfg.max_focal_ecoli_fraction:
        raise ValueError(
            f"focal E. coli fraction ({focal_fraction:.4f}) must be < {cfg.max_focal_ecoli_fraction:.4f}"
        )

    n_unprobed = round(total_flora * cfg.unprobed_flora_fraction)
    bg_positions, combined_positions, combined_intensities = _sample_unprobed_background(
        cfg, n_unprobed, wrapped, focal_intensities, generator
    )
    centers, n_crypt, n_exposed, crypt_to_exposed_ratio = _compute_crypt_enrichment(
        wrapped, cfg
    )

    return {
        "fov_width_m": cfg.fov_width_m,
        "fov_height_m": cfg.fov_height_m,
        "n_crypts": len(centers),
        "crypt_centers_m": centers,
        "focal_positions_m": wrapped,
        "focal_intensities": focal_intensities,
        "unprobed_positions_m": bg_positions,
        "combined_positions_m": combined_positions,
        "combined_intensities": combined_intensities,
        "n_focal_cells": n_focal,
        "total_flora_cells": total_flora,
        "focal_ecoli_fraction": focal_fraction,
        "n_unprobed_flora": n_unprobed,
        "unprobed_flora_fraction": float(n_unprobed) / float(total_flora),
        "n_in_crypt": n_crypt,
        "n_exposed": n_exposed,
        "crypt_to_exposed_density_ratio": crypt_to_exposed_ratio,
        "exposed_washout_artifact": n_exposed <= 1,
    }


def _compute_stratum_ratios(
    mean_deep: float,
    mean_sup: float,
) -> tuple[float, float, float]:
    """Return ``(deep_to_sup, sup_to_deep, outer_vs_inner_log2fc)`` with finite bounds."""
    deep_to_sup = float(mean_deep / mean_sup) if mean_sup > 0.0 else 0.0
    if mean_deep > 0.0 and mean_sup > 0.0:
        sup_to_deep = float(mean_sup / mean_deep)
        outer_vs_inner_log2fc = float(math.log2(sup_to_deep))
    elif mean_sup > 0.0:
        sup_to_deep = MAX_FINITE_INTENSITY_RATIO
        outer_vs_inner_log2fc = float(math.log2(MAX_FINITE_INTENSITY_RATIO))
    elif mean_deep > 0.0:
        sup_to_deep = 0.0
        outer_vs_inner_log2fc = float(-math.log2(MAX_FINITE_INTENSITY_RATIO))
    else:
        sup_to_deep = 0.0
        outer_vs_inner_log2fc = 0.0
    return deep_to_sup, sup_to_deep, outer_vs_inner_log2fc


def export_radial_z_slices(
    positions: np.ndarray,
    intensities: np.ndarray,
    *,
    config: CryptLatticeConfig | None = None,
    acquisition: OpticalSectioningConfig | None = None,
    segmentation: SegmentationConfig | None = None,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Export radial (epithelium-to-lumen) optical z-slices across the open FOV."""
    cfg = config or CryptLatticeConfig()
    acq = acquisition or OpticalSectioningConfig(
        xy_bounds_m=((0.0, cfg.fov_width_m), (0.0, cfg.fov_height_m)),
        z_centers_m=cfg.z_slice_centers_m,
        image_size_px=cfg.image_size_px,
        psf_sigma_xy_m=cfg.psf_sigma_xy_m,
        psf_sigma_z_m=cfg.psf_sigma_z_m,
        autofluorescence=cfg.autofluorescence,
        read_noise_std=cfg.read_noise_std,
        add_noise=False,
    )
    summary = optical_transform_summary(positions, intensities, acq, segmentation, rng=rng)
    stack: OpticalStack = summary["stack"]

    radial_slices: list[dict[str, Any]] = []
    deep_signals: list[float] = []
    superficial_signals: list[float] = []
    for idx, z_center in enumerate(stack.z_centers_m):
        plane = stack.slices[idx]
        stratum = "deep_mucus" if z_center < cfg.deep_mucus_boundary_m else "superficial_mucus"
        mean_val = float(np.mean(plane))
        signal_val = max(0.0, mean_val - acq.autofluorescence)
        max_val = float(np.max(plane))
        if stratum == "deep_mucus":
            deep_signals.append(signal_val)
        else:
            superficial_signals.append(signal_val)
        radial_slices.append(
            {
                "z_center_m": float(z_center),
                "z_center_um": float(z_center * 1.0e6),
                "stratum": stratum,
                "mean_intensity": mean_val,
                "signal_intensity": signal_val,
                "max_intensity": max_val,
                "detected_objects": int(summary["objects_per_slice"][idx]),
            }
        )

    mean_deep = float(np.mean(deep_signals)) if deep_signals else 0.0
    mean_sup = float(np.mean(superficial_signals)) if superficial_signals else 0.0
    deep_to_superficial_ratio, superficial_to_deep_ratio, outer_vs_inner_log2fc = (
        _compute_stratum_ratios(mean_deep, mean_sup)
    )
    return {
        "fov_width_um": float(cfg.fov_width_m * 1.0e6),
        "fov_height_um": float(cfg.fov_height_m * 1.0e6),
        "n_slices": len(radial_slices),
        "slices": radial_slices,
        "mean_deep_signal_intensity": mean_deep,
        "mean_superficial_signal_intensity": mean_sup,
        "deep_to_superficial_intensity_ratio": deep_to_superficial_ratio,
        "superficial_to_deep_intensity_ratio": superficial_to_deep_ratio,
        "outer_vs_inner_log2fc": outer_vs_inner_log2fc,
        "total_detected_objects": int(summary["total_detected_objects"]),
        "target_ids": ["SPAT-08"],
    }


def compute_morans_i_2d(grid_vals: np.ndarray) -> float:
    """Compute 2D 8-neighbor periodic Moore-neighborhood Moran's I for SPAT-03."""
    values = np.asarray(grid_vals, dtype=np.float64)
    if values.ndim != 2 or values.shape[0] < 2 or values.shape[1] < 2:
        raise ValueError("grid_vals must be a 2D array with shape at least (2, 2)")
    if not np.all(np.isfinite(values)):
        raise ValueError("grid_vals must contain finite values")

    n_cells = values.size
    centered = values - float(np.mean(values))
    denom = float(np.sum(centered * centered))
    if denom <= 1e-18:
        return 0.0

    numerator = 0.0
    for dr, dc in _MOORE_NEIGHBOR_SHIFTS:
        shifted = np.roll(np.roll(centered, dr, axis=0), dc, axis=1)
        numerator += float(np.sum(centered * shifted))
    weight_sum = float(len(_MOORE_NEIGHBOR_SHIFTS) * n_cells)
    return float((float(n_cells) / weight_sum) * (numerator / denom))


__all__ = [
    "AGENT_RECORD_DTYPE",
    "DEFAULT_AUTOFLUORESCENCE",
    "DEFAULT_MAX_FOCAL_ECOLI_FRACTION",
    "DEFAULT_MICROSCOPY_RNG_SEED",
    "DEFAULT_OPEN_FOV_WIDTH_M",
    "DEFAULT_OPTICAL_PSF_SIGMA_XY_M",
    "DEFAULT_RADIAL_PSF_SIGMA_Z_M",
    "DEFAULT_READ_NOISE_STD",
    "DEFAULT_UNPROBED_FLORA_FRACTION",
    "DUNCAN_2021_150UM_CONFIG",
    "LATTICE_PATCH_DTYPE",
    "LEAN_SNAPSHOT_SCHEMA_VERSION",
    "MAX_FINITE_INTENSITY_RATIO",
    "MONDRAGON_2022_75UM_CONFIG",
    "PATCH_TYPE_CRYPT",
    "PATCH_TYPE_EXPOSED_DISTAL",
    "PATCH_TYPE_EXPOSED_PROXIMAL",
    "STATE_FLAG_FERMENTING",
    "STATE_FLAG_MUCIN_BOUND",
    "STATE_FLAG_RESPIRING",
    "STATE_FLAG_SOS_INDUCED",
    "STRATUM_INNER",
    "STRATUM_OUTER",
    "CryptLatticeConfig",
    "OpticalSectioningConfig",
    "OpticalStack",
    "SegmentationConfig",
    "SegmentedObjects",
    "build_crypt_lattice_fov",
    "compute_morans_i_2d",
    "export_radial_z_slices",
    "growth_coupled_rrna_fluorescence",
    "list_layer2_lean_snapshot_steps",
    "object_centroids_m",
    "optical_transform_summary",
    "read_layer2_lean_snapshot",
    "render_optical_z_stack",
    "score_lean_snapshot_spat08_spat09_spat03",
    "segment_optical_slice",
    "segment_optical_stack",
    "write_layer2_lean_snapshot",
]
