"""Unit tests for PR-A4a dual-zone microscopy presets and lean snapshot reader."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from gut_ibm_tools.forward_ops import lean_snapshot, microscopy
from gut_ibm_tools.forward_ops.lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    PATCH_TYPE_CRYPT,
    PATCH_TYPE_EXPOSED_DISTAL,
    STRATUM_INNER,
    STRATUM_OUTER,
    list_layer2_lean_snapshot_steps,
    read_layer2_lean_snapshot,
    score_lean_snapshot_spat08_spat09_spat03,
    write_layer2_lean_snapshot,
)
from gut_ibm_tools.forward_ops.microscopy import (
    DEFAULT_AUTOFLUORESCENCE,
    DEFAULT_OPTICAL_PSF_SIGMA_XY_M,
    DEFAULT_RADIAL_PSF_SIGMA_Z_M,
    DEFAULT_READ_NOISE_STD,
    DUNCAN_2021_150UM_CONFIG,
    MAX_FINITE_INTENSITY_RATIO,
    MONDRAGON_2022_75UM_CONFIG,
    CryptLatticeConfig,
    OpticalSectioningConfig,
    compute_morans_i_2d,
    export_radial_z_slices,
)
from gut_ibm_tools.path_utils import PathValidationError

BYTES_PER_MIB = 1024.0 * 1024.0
WT_ALPHA_INNER = 0.05
DEFECTIVE_ALPHA_INNER = 0.80

KEY_AGENTS = "agents"
KEY_LATTICE_SUMMARY = "lattice_summary"
KEY_Z_BINS_UM = "z_bins_um"
KEY_Z_PROFILES = "z_profiles"
KEY_OCCUPANCY_GRID = "occupancy_grid"
KEY_PATCH_ID = "patch_id"
KEY_PATCH_TYPE = "patch_type"
KEY_SUP_TO_DEEP = "superficial_to_deep_intensity_ratio"
KEY_DEEP_TO_SUP = "deep_to_superficial_intensity_ratio"
KEY_OUTER_LOG2FC = "outer_vs_inner_log2fc"
KEY_SPAT08_OPT_RATIO = "spat08_optical_superficial_to_deep_ratio"
KEY_SPAT08_OPT_LOG2FC = "spat08_optical_outer_vs_inner_log2fc"


def _build_synthetic_agents(
    ids: tuple[int, ...],
    n_inner_per_patch: int,
    n_outer_per_patch: int,
    rng: np.random.Generator,
) -> np.ndarray:
    records: list[np.ndarray] = []
    for pid in ids:
        z_in = 100.0 * rng.beta(4.0, 1.2, size=n_inner_per_patch)
        z_out = rng.uniform(100.0, 150.0, size=n_outer_per_patch)
        for stratum_id, zs in ((STRATUM_INNER, z_in), (STRATUM_OUTER, z_out)):
            n_s = len(zs)
            arr = np.zeros(n_s, dtype=AGENT_RECORD_DTYPE)
            arr[KEY_PATCH_ID] = pid
            arr[KEY_PATCH_TYPE] = PATCH_TYPE_EXPOSED_DISTAL
            arr["stratum_id"] = stratum_id
            arr["strain_id"] = rng.integers(0, 2, size=n_s, dtype=np.uint8)
            arr["state_flags"] = 0
            arr["lineage_id"] = rng.integers(1, 20, size=n_s, dtype=np.uint32)
            arr["x_um"] = rng.uniform(0.0, 60.0, size=n_s).astype(np.float32)
            arr["y_um"] = rng.uniform(0.0, 60.0, size=n_s).astype(np.float32)
            arr["z_um"] = zs.astype(np.float32)
            arr["mu_realized_per_s"] = rng.uniform(1.0e-4, 2.2e-4, size=n_s).astype(np.float32)
            arr["mass_fg"] = rng.uniform(576.0, 1152.0, size=n_s).astype(np.float32)
            records.append(arr)
    return np.concatenate(records)


def _build_synthetic_z_profiles(n_slots: int) -> tuple[np.ndarray, np.ndarray]:
    nz = 38
    z_bins = np.linspace(2.0, 148.0, nz, dtype=np.float32)
    z_profiles = np.zeros((n_slots, nz, 4), dtype=np.float32)
    z_profiles[:, :, 0] = 14.61 * np.exp(-z_bins / 320.0)
    z_profiles[:, :, 1] = 0.005 * (0.4 + 0.6 * (z_bins / 150.0))
    z_profiles[:, :, 2] = 0.0
    z_profiles[:, :, 3] = 0.10
    return z_bins, z_profiles


def _build_synthetic_lattice(rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    occ_grid = np.zeros((10, 10), dtype=np.int32)
    offsets = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if abs(dx) + abs(dy) <= 2]
    for cx, cy in ((2, 2), (7, 6)):
        for dx, dy in offsets:
            if rng.random() < 0.85:
                occ_grid[(cx + dx) % 10, (cy + dy) % 10] = 1

    lattice = np.zeros(100, dtype=LATTICE_PATCH_DTYPE)
    for idx in range(100):
        ix, iy = divmod(idx, 10)
        lattice[idx][KEY_PATCH_ID] = idx
        lattice[idx]["ix"] = ix
        lattice[idx]["iy"] = iy
        lattice[idx][KEY_PATCH_TYPE] = PATCH_TYPE_CRYPT
        lattice[idx]["n_outer_c"] = 180 if occ_grid[ix, iy] else 0
    return lattice, occ_grid


def _synthesize_dualzone_snapshot(
    *,
    n_live_patches: int = 12,
    alpha_inner: float = WT_ALPHA_INNER,
    n_outer_per_patch: int = 475,
    seed: int = 20261221,
    patch_ids: tuple[int, ...] | None = None,
) -> dict[str, np.ndarray]:
    """Create a synthetic 12-live-patch 150 um dual-zone snapshot + 10x10 lattice."""
    rng = np.random.default_rng(seed)
    n_inner_per_patch = max(1, int(round(2.0 * n_outer_per_patch * (alpha_inner / 1.46))))
    ids = patch_ids if patch_ids is not None else tuple(range(n_live_patches))
    agents = _build_synthetic_agents(ids, n_inner_per_patch, n_outer_per_patch, rng)
    z_bins, z_profiles = _build_synthetic_z_profiles(len(ids))
    lattice, occ_grid = _build_synthetic_lattice(rng)
    return {
        KEY_AGENTS: agents,
        KEY_Z_BINS_UM: z_bins,
        KEY_Z_PROFILES: z_profiles,
        KEY_LATTICE_SUMMARY: lattice,
        KEY_OCCUPANCY_GRID: occ_grid,
    }


class TestPackedBinaryDtypes:
    """Verify exact C++ PR-A4 #pragma pack(push, 1) structured layouts."""

    def test_agent_and_lattice_dtypes_have_exact_byte_sizes(self) -> None:
        assert AGENT_RECORD_DTYPE.itemsize == 30
        assert LATTICE_PATCH_DTYPE.itemsize == 18
        assert microscopy.AGENT_RECORD_DTYPE == lean_snapshot.AGENT_RECORD_DTYPE
        assert microscopy.LATTICE_PATCH_DTYPE == lean_snapshot.LATTICE_PATCH_DTYPE

    def test_agent_record_field_offsets_match_packed_cpp_layout(self) -> None:
        expected_offsets = {
            KEY_PATCH_ID: 0,
            KEY_PATCH_TYPE: 2,
            "stratum_id": 3,
            "strain_id": 4,
            "state_flags": 5,
            "lineage_id": 6,
            "x_um": 10,
            "y_um": 14,
            "z_um": 18,
            "mu_realized_per_s": 22,
            "mass_fg": 26,
        }
        assert AGENT_RECORD_DTYPE.fields is not None
        actual_offsets = {
            name: AGENT_RECORD_DTYPE.fields[name][1] for name in expected_offsets
        }
        assert actual_offsets == expected_offsets


class TestDualZonePresetsAndRadialMetrics:
    """Verify Duncan 2021 / Mondragon 2022 presets and finite outer/inner ratios."""

    def test_duncan_2021_150um_preset_matches_specification(self) -> None:
        cfg = DUNCAN_2021_150UM_CONFIG
        assert isinstance(cfg, CryptLatticeConfig)
        assert cfg.mucus_thickness_m == pytest.approx(150.0e-6)
        assert cfg.deep_mucus_boundary_m == pytest.approx(100.0e-6)
        np.testing.assert_allclose(
            cfg.z_slice_centers_m,
            (15e-6, 40e-6, 65e-6, 90e-6, 115e-6, 140e-6),
        )
        assert cfg.psf_sigma_xy_m == pytest.approx(DEFAULT_OPTICAL_PSF_SIGMA_XY_M)
        assert cfg.psf_sigma_z_m == pytest.approx(DEFAULT_RADIAL_PSF_SIGMA_Z_M)
        assert cfg.autofluorescence == pytest.approx(DEFAULT_AUTOFLUORESCENCE)
        assert cfg.read_noise_std == pytest.approx(DEFAULT_READ_NOISE_STD)
        assert cfg.grid_nx == 4
        assert cfg.grid_ny == 3

    def test_mondragon_2022_75um_preset_matches_specification(self) -> None:
        cfg = MONDRAGON_2022_75UM_CONFIG
        assert isinstance(cfg, CryptLatticeConfig)
        assert cfg.crypt_pitch_m == pytest.approx(75.0e-6)
        assert cfg.crypt_radius_m == pytest.approx(20.0e-6)
        assert cfg.grid_nx == 10
        assert cfg.grid_ny == 10
        assert len(cfg.crypt_centers_m) == 100

    def test_radial_z_slices_safe_finite_ratio_when_inner_or_outer_zero(self) -> None:
        tight_acq = OpticalSectioningConfig(
            xy_bounds_m=(
                (0.0, DUNCAN_2021_150UM_CONFIG.fov_width_m),
                (0.0, DUNCAN_2021_150UM_CONFIG.fov_height_m),
            ),
            z_centers_m=DUNCAN_2021_150UM_CONFIG.z_slice_centers_m,
            image_size_px=(32, 32),
            psf_sigma_xy_m=100e-9,
            psf_sigma_z_m=1.0e-6,
            autofluorescence=0.15,
            add_noise=False,
        )

        # Outer-only emitters -> I_inner == 0, I_outer > 0 -> finite positive ratio/log2fc
        outer_pos = np.array([[50e-6, 50e-6, 140e-6], [100e-6, 100e-6, 115e-6]])
        outer_res = export_radial_z_slices(
            outer_pos,
            np.ones(2),
            config=DUNCAN_2021_150UM_CONFIG,
            acquisition=tight_acq,
        )
        assert math.isfinite(outer_res[KEY_SUP_TO_DEEP])
        assert math.isfinite(outer_res[KEY_OUTER_LOG2FC])
        assert outer_res[KEY_SUP_TO_DEEP] == pytest.approx(MAX_FINITE_INTENSITY_RATIO)
        assert outer_res[KEY_OUTER_LOG2FC] > 10.0
        assert outer_res[KEY_DEEP_TO_SUP] == pytest.approx(0.0)

        # Inner-only emitters -> I_outer == 0, I_inner > 0 -> ratio 0, finite negative log2fc
        inner_pos = np.array([[50e-6, 50e-6, 15e-6], [100e-6, 100e-6, 40e-6]])
        inner_res = export_radial_z_slices(
            inner_pos,
            np.ones(2),
            config=DUNCAN_2021_150UM_CONFIG,
            acquisition=tight_acq,
        )
        assert math.isfinite(inner_res[KEY_SUP_TO_DEEP])
        assert math.isfinite(inner_res[KEY_OUTER_LOG2FC])
        assert inner_res[KEY_SUP_TO_DEEP] == pytest.approx(0.0)
        assert inner_res[KEY_OUTER_LOG2FC] < -10.0

        # Empty input -> both 0 and finite
        empty_res = export_radial_z_slices(
            np.empty((0, 3)),
            np.empty(0),
            config=DUNCAN_2021_150UM_CONFIG,
            acquisition=tight_acq,
        )
        assert empty_res[KEY_SUP_TO_DEEP] == pytest.approx(0.0)
        assert empty_res[KEY_OUTER_LOG2FC] == pytest.approx(0.0)

    def test_radial_z_slices_reciprocal_consistency_with_legacy_metric(self) -> None:
        pos = np.array(
            [
                [30e-6, 30e-6, 40e-6],
                [60e-6, 60e-6, 115e-6],
                [90e-6, 90e-6, 140e-6],
            ]
        )
        res = export_radial_z_slices(pos, np.ones(3), config=DUNCAN_2021_150UM_CONFIG)
        sup_to_deep = res[KEY_SUP_TO_DEEP]
        deep_to_sup = res[KEY_DEEP_TO_SUP]
        assert sup_to_deep > 0.0
        assert deep_to_sup > 0.0
        assert sup_to_deep * deep_to_sup == pytest.approx(1.0, rel=1e-9)
        assert res[KEY_OUTER_LOG2FC] == pytest.approx(math.log2(sup_to_deep), rel=1e-9)


class TestMoransISpat03:
    """Verify 8-neighbor periodic Moore-neighborhood Moran's I for SPAT-03."""

    def test_morans_i_distinguishes_clustered_from_uniform_and_checkerboard(self) -> None:
        clustered = np.zeros((10, 10), dtype=np.float64)
        clustered[1:4, 1:4] = 1.0
        clustered[6:9, 5:8] = 1.0
        assert compute_morans_i_2d(clustered) > 0.35

        uniform = np.full((10, 10), 42.0, dtype=np.float64)
        assert compute_morans_i_2d(uniform) == pytest.approx(0.0, abs=1e-12)

        rows, cols = np.indices((10, 10))
        checkerboard = ((rows + cols) % 2).astype(np.float64)
        assert compute_morans_i_2d(checkerboard) == pytest.approx(0.0, abs=1e-12)

        stripes = (cols % 2).astype(np.float64)
        assert compute_morans_i_2d(stripes) == pytest.approx(-0.5, abs=1e-12)

    def test_morans_i_rejects_invalid_inputs(self) -> None:
        with pytest.raises(ValueError, match="2D array"):
            compute_morans_i_2d(np.ones(10))
        with pytest.raises(ValueError, match="finite"):
            compute_morans_i_2d(np.array([[1.0, np.nan], [0.0, 1.0]]))


class TestLeanSnapshotRoundTripAndSpatTargets:
    """Verify HDF5/NPZ round-trip, <2 MB 7-snap budget, and SPAT-08/09/03 scoring."""

    @pytest.mark.parametrize("suffix", [".h5", ".npz"])
    def test_roundtrip_single_and_multi_step_snapshots(
        self,
        tmp_path: Path,
        suffix: str,
    ) -> None:
        snap0 = _synthesize_dualzone_snapshot(alpha_inner=WT_ALPHA_INNER, seed=20261221)
        snap1 = _synthesize_dualzone_snapshot(alpha_inner=DEFECTIVE_ALPHA_INNER, seed=20261222)
        archive_path = tmp_path / f"lean_roundtrip{suffix}"

        write_layer2_lean_snapshot(
            archive_path,
            snap0[KEY_AGENTS],
            snap0[KEY_LATTICE_SUMMARY],
            z_profiles=snap0[KEY_Z_PROFILES],
            z_bins_um=snap0[KEY_Z_BINS_UM],
            step_idx=10,
            time_s=3600.0,
        )
        write_layer2_lean_snapshot(
            archive_path,
            snap1[KEY_AGENTS],
            snap1[KEY_LATTICE_SUMMARY],
            z_profiles=snap1[KEY_Z_PROFILES],
            z_bins_um=snap1[KEY_Z_BINS_UM],
            step_idx=20,
            time_s=7200.0,
        )

        assert list_layer2_lean_snapshot_steps(archive_path) == [10, 20]

        loaded0 = read_layer2_lean_snapshot(archive_path, step_idx=10)
        assert loaded0["step_idx"] == 10
        assert loaded0["time_s"] == pytest.approx(3600.0)
        assert np.array_equal(loaded0[KEY_AGENTS], snap0[KEY_AGENTS])
        assert np.array_equal(loaded0[KEY_LATTICE_SUMMARY], snap0[KEY_LATTICE_SUMMARY])
        np.testing.assert_allclose(loaded0[KEY_Z_PROFILES], snap0[KEY_Z_PROFILES])
        np.testing.assert_allclose(loaded0[KEY_Z_BINS_UM], snap0[KEY_Z_BINS_UM])
        assert np.array_equal(loaded0[KEY_OCCUPANCY_GRID], snap0[KEY_OCCUPANCY_GRID])

        # Default step_idx=None reads latest step
        loaded_latest = read_layer2_lean_snapshot(archive_path)
        assert loaded_latest["step_idx"] == 20
        assert np.array_equal(loaded_latest[KEY_AGENTS], snap1[KEY_AGENTS])

    @pytest.mark.parametrize(
        ("label", "alpha_inner", "base_seed"),
        [
            ("wt_distal", WT_ALPHA_INNER, 20261221),
            ("barrier_defective", DEFECTIVE_ALPHA_INNER, 20261231),
        ],
    )
    def test_seven_terminal_snapshots_under_2mb_compressed_hdf5(
        self,
        tmp_path: Path,
        label: str,
        alpha_inner: float,
        base_seed: int,
    ) -> None:
        h5_path = tmp_path / f"{label}_7snap.h5"
        for step in range(7):
            snap = _synthesize_dualzone_snapshot(
                n_live_patches=12,
                alpha_inner=alpha_inner,
                seed=base_seed + step,
            )
            write_layer2_lean_snapshot(
                h5_path,
                snap[KEY_AGENTS],
                snap[KEY_LATTICE_SUMMARY],
                z_profiles=snap[KEY_Z_PROFILES],
                z_bins_um=snap[KEY_Z_BINS_UM],
                step_idx=step,
                time_s=float((42 + step) * 3600),
            )

        assert list_layer2_lean_snapshot_steps(h5_path) == list(range(7))
        size_mb = h5_path.stat().st_size / BYTES_PER_MIB
        assert size_mb < 2.0, f"{label} 7-snap HDF5 size {size_mb:.4f} MiB exceeds 2.0 MiB budget"

    def test_spat08_spat09_spat03_optical_separation_wt_vs_defective(
        self,
        tmp_path: Path,
    ) -> None:
        wt_snap = _synthesize_dualzone_snapshot(alpha_inner=WT_ALPHA_INNER, seed=20261221)
        ko_snap = _synthesize_dualzone_snapshot(alpha_inner=DEFECTIVE_ALPHA_INNER, seed=20261222)

        wt_h5 = tmp_path / "wt_distal.h5"
        ko_h5 = tmp_path / "barrier_defective.h5"
        write_layer2_lean_snapshot(
            wt_h5,
            wt_snap[KEY_AGENTS],
            wt_snap[KEY_LATTICE_SUMMARY],
            z_profiles=wt_snap[KEY_Z_PROFILES],
            z_bins_um=wt_snap[KEY_Z_BINS_UM],
            step_idx=48,
            time_s=48.0 * 3600.0,
        )
        write_layer2_lean_snapshot(
            ko_h5,
            ko_snap[KEY_AGENTS],
            ko_snap[KEY_LATTICE_SUMMARY],
            z_profiles=ko_snap[KEY_Z_PROFILES],
            z_bins_um=ko_snap[KEY_Z_BINS_UM],
            step_idx=48,
            time_s=48.0 * 3600.0,
        )

        wt_metrics = score_lean_snapshot_spat08_spat09_spat03(
            wt_h5,
            step_idx=48,
            rng=np.random.default_rng(1010),
        )
        ko_metrics = score_lean_snapshot_spat08_spat09_spat03(
            ko_h5,
            step_idx=48,
            rng=np.random.default_rng(1010),
        )

        # SPAT-08 WT distal optical separation
        assert wt_metrics[KEY_SPAT08_OPT_RATIO] > 10.0
        assert wt_metrics[KEY_SPAT08_OPT_LOG2FC] > 3.0

        # SPAT-08 barrier-defective control collapse
        assert ko_metrics[KEY_SPAT08_OPT_RATIO] < 2.5
        assert ko_metrics[KEY_SPAT08_OPT_LOG2FC] < 1.3
        assert wt_metrics[KEY_SPAT08_OPT_RATIO] > 5.0 * ko_metrics[KEY_SPAT08_OPT_RATIO]

        # SPAT-09 inner 50 um barrier exclusion
        assert wt_metrics["spat09_frac_outside_inner_50um"] > 0.95

        # SPAT-03 positive Moran's I on clustered 10x10 patch lattice
        assert wt_metrics["spat03_morans_i"] > 0.25
        assert 0.0 < wt_metrics["spat03_lattice_occupancy_frac"] < 0.50
        assert wt_metrics["target_ids"] == ["SPAT-08", "SPAT-09", "SPAT-03"]

    def test_sparse_noncontiguous_live_patch_ids_tile_cleanly(self) -> None:
        sparse_ids = (3, 11, 19, 27, 35, 43, 51, 59, 67, 75, 83, 91)
        snap = _synthesize_dualzone_snapshot(
            alpha_inner=WT_ALPHA_INNER,
            seed=20261225,
            patch_ids=sparse_ids,
        )
        metrics = score_lean_snapshot_spat08_spat09_spat03(
            snap,
            rng=np.random.default_rng(1010),
        )
        assert metrics[KEY_SPAT08_OPT_RATIO] > 10.0
        assert metrics[KEY_SPAT08_OPT_LOG2FC] > 3.0
        assert metrics["spat09_frac_outside_inner_50um"] > 0.95

    def test_path_validation_rejects_parent_traversal(self, tmp_path: Path) -> None:
        snap = _synthesize_dualzone_snapshot(n_live_patches=2, n_outer_per_patch=10, seed=7)
        bad_path = tmp_path / ".." / "escape.h5"
        with pytest.raises(PathValidationError):
            write_layer2_lean_snapshot(bad_path, snap[KEY_AGENTS], snap[KEY_LATTICE_SUMMARY])
        with pytest.raises(PathValidationError):
            read_layer2_lean_snapshot(bad_path)
