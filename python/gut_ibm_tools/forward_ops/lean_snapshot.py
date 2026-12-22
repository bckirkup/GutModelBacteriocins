"""Lean live-patch microscopy snapshot schema, HDF5/NPZ I/O, and scoring bridge.

Implements the Option B (PR-A4) packed binary snapshot format bridging C++
Layer-2 live-patch outputs directly into :mod:`gut_ibm_tools.forward_ops.microscopy`
for ``SPAT-08`` (Duncan 2021 150 um dual-zone stratification), ``SPAT-09``
(Sharba 2019 inner-barrier clearance), and ``SPAT-03`` (Mondragon-Palomino 2022
2D patch-lattice clustering).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from gut_ibm_tools.path_utils import prepare_output_file, validate_input_path

if TYPE_CHECKING:
    from .microscopy import (
        CryptLatticeConfig,
        OpticalSectioningConfig,
        SegmentationConfig,
    )

try:
    import h5py
except ImportError:  # pragma: no cover - optional fallback when h5py is absent
    h5py = None

LEAN_SNAPSHOT_SCHEMA_VERSION = "1.0.0"

# Patch type codes matching C++ PR-A4 enum gutibm::layer2::PatchType
PATCH_TYPE_CRYPT = 0
PATCH_TYPE_EXPOSED_PROXIMAL = 1
PATCH_TYPE_EXPOSED_DISTAL = 2

# Stratum codes matching C++ PR-A4 dual-zone geometry
STRATUM_INNER = 0
STRATUM_OUTER = 1

# Agent state bitmask flags matching C++ PR-A4 AgentRecord::state_flags
STATE_FLAG_SOS_INDUCED = 1 << 0
STATE_FLAG_RESPIRING = 1 << 1
STATE_FLAG_FERMENTING = 1 << 2
STATE_FLAG_MUCIN_BOUND = 1 << 3

_PATCH_ID_FIELD = "patch_id"
_PATCH_TYPE_FIELD = "patch_type"

# Packed 30-byte C-contiguous structured dtype matching C++ #pragma pack(push, 1):
#   patch_id(u2) + patch_type(u1) + stratum_id(u1) + strain_id(u1) + state_flags(u1)
#   + lineage_id(u4) + x_um(f4) + y_um(f4) + z_um(f4) + mu_realized_per_s(f4) + mass_fg(f4)
#   = 2 + 1 + 1 + 1 + 1 + 4 + 4 + 4 + 4 + 4 + 4 = 30 bytes exact.
AGENT_RECORD_DTYPE = np.dtype(
    [
        (_PATCH_ID_FIELD, "<u2"),
        (_PATCH_TYPE_FIELD, "<u1"),
        ("stratum_id", "<u1"),
        ("strain_id", "<u1"),
        ("state_flags", "<u1"),
        ("lineage_id", "<u4"),
        ("x_um", "<f4"),
        ("y_um", "<f4"),
        ("z_um", "<f4"),
        ("mu_realized_per_s", "<f4"),
        ("mass_fg", "<f4"),
    ],
    align=False,
)

# Packed 18-byte C-contiguous structured dtype matching C++ PR-A4 lattice_summary:
#   patch_id(u2) + ix(u1) + iy(u1) + patch_type(u1) + pad(u1)
#   + 6 * uint16_t strain/stratum counts = 6 + 12 = 18 bytes exact.
LATTICE_PATCH_DTYPE = np.dtype(
    [
        (_PATCH_ID_FIELD, "<u2"),
        ("ix", "<u1"),
        ("iy", "<u1"),
        (_PATCH_TYPE_FIELD, "<u1"),
        ("pad", "<u1"),
        ("n_inner_c", "<u2"),
        ("n_inner_s", "<u2"),
        ("n_inner_r", "<u2"),
        ("n_outer_c", "<u2"),
        ("n_outer_s", "<u2"),
        ("n_outer_r", "<u2"),
    ],
    align=False,
)

_SNAPSHOTS_GROUP = "snapshots"
_STEP_PREFIX = "step_"
_AGENTS_KEY = "agents"
_Z_PROFILES_KEY = "z_profiles"
_Z_BINS_KEY = "z_bins_um"
_LATTICE_KEY = "lattice_summary"
_METADATA_FIELD = "metadata"
_METADATA_JSON_KEY = "metadata_json"
_GRID_NX_KEY = "grid_nx"
_GRID_NY_KEY = "grid_ny"
_TIME_S_KEY = "time_s"
_NPZ_SEP = "__"
_DEFAULT_PATCH_EXTENT_UM = 60.0
_DEFAULT_INNER_THICKNESS_UM = 100.0
_DEFAULT_OUTER_THICKNESS_UM = 50.0
_DEFAULT_MU_MAX_PER_S = 5.0e-4
_DEFAULT_SPAT09_DEPTH_UM = 50.0
_MAX_FINITE_GT_RATIO = 1.0e6

_LATTICE_COUNT_FIELDS = (
    "n_inner_c",
    "n_inner_s",
    "n_inner_r",
    "n_outer_c",
    "n_outer_s",
    "n_outer_r",
)


def _step_name(step_idx: int) -> str:
    if step_idx < 0:
        raise ValueError(f"step_idx must be non-negative, got {step_idx}")
    return f"{_STEP_PREFIX}{step_idx:06d}"


def _parse_step_idx(name: str) -> int | None:
    if not name.startswith(_STEP_PREFIX):
        return None
    suffix = name[len(_STEP_PREFIX):]
    if not suffix.isdigit():
        return None
    return int(suffix)


def _is_npz_path(path: Path) -> bool:
    return path.suffix.lower() == ".npz"


def _coerce_structured_array(
    arr: np.ndarray,
    expected_dtype: np.dtype,
    label: str,
) -> np.ndarray:
    coerced = np.ascontiguousarray(arr, dtype=expected_dtype)
    if coerced.ndim != 1:
        raise ValueError(f"{label} must be a 1D structured array, got shape {coerced.shape}")
    return coerced


def _coerce_z_profiles(z_profiles: np.ndarray | None) -> np.ndarray | None:
    if z_profiles is None:
        return None
    arr = np.ascontiguousarray(z_profiles, dtype=np.float32)
    if arr.ndim != 3:
        raise ValueError(f"z_profiles must be a 3D float32 array, got shape {arr.shape}")
    return arr


def _coerce_z_bins(z_bins_um: np.ndarray | None) -> np.ndarray | None:
    if z_bins_um is None:
        return None
    arr = np.ascontiguousarray(z_bins_um, dtype=np.float32)
    if arr.ndim != 1:
        raise ValueError(f"z_bins_um must be a 1D float32 array, got shape {arr.shape}")
    return arr


def _infer_grid_shape(
    lattice: np.ndarray,
    metadata: dict[str, Any],
) -> tuple[int, int]:
    if _GRID_NX_KEY in metadata and _GRID_NY_KEY in metadata:
        return int(metadata[_GRID_NX_KEY]), int(metadata[_GRID_NY_KEY])
    if len(lattice) == 0:
        return 0, 0
    nx = int(np.max(lattice["ix"])) + 1
    ny = int(np.max(lattice["iy"])) + 1
    return nx, ny


def _build_lattice_grids(
    lattice: np.ndarray,
    metadata: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray]:
    nx, ny = _infer_grid_shape(lattice, metadata)
    if nx <= 0 or ny <= 0:
        empty = np.zeros((0, 0), dtype=np.int64)
        return empty, empty.astype(np.int32)
    counts = np.zeros((nx, ny), dtype=np.int64)
    if len(lattice) > 0:
        totals = np.zeros(len(lattice), dtype=np.int64)
        for field in _LATTICE_COUNT_FIELDS:
            totals += lattice[field].astype(np.int64)
        ix = lattice["ix"].astype(np.int64)
        iy = lattice["iy"].astype(np.int64)
        counts[ix, iy] = totals
    occupancy = (counts > 0).astype(np.int32)
    return counts, occupancy


def _normalize_step_metadata(
    step_idx: int,
    time_s: float,
    lattice: np.ndarray,
    metadata: dict[str, Any] | None,
) -> dict[str, Any]:
    meta: dict[str, Any] = {
        "schema_version": LEAN_SNAPSHOT_SCHEMA_VERSION,
        "step_idx": int(step_idx),
        _TIME_S_KEY: float(time_s),
        "patch_width_um": _DEFAULT_PATCH_EXTENT_UM,
        "patch_height_um": _DEFAULT_PATCH_EXTENT_UM,
        "inner_thickness_um": _DEFAULT_INNER_THICKNESS_UM,
        "outer_thickness_um": _DEFAULT_OUTER_THICKNESS_UM,
    }
    if metadata:
        meta.update(metadata)
    if _GRID_NX_KEY not in meta or _GRID_NY_KEY not in meta:
        nx, ny = _infer_grid_shape(lattice, meta)
        meta[_GRID_NX_KEY] = nx
        meta[_GRID_NY_KEY] = ny
    return meta


def _write_h5_dataset(
    group: Any,
    name: str,
    data: np.ndarray,
    compression_level: int,
) -> None:
    if name in group:
        del group[name]
    if data.size == 0 or compression_level <= 0:
        group.create_dataset(name, data=data)
        return
    group.create_dataset(
        name,
        data=data,
        compression="gzip",
        compression_opts=compression_level,
        shuffle=True,
    )


def _write_h5_attrs(step_grp: Any, meta: dict[str, Any]) -> None:
    for key, value in meta.items():
        if isinstance(value, (str, int, float, bool, np.number)):
            step_grp.attrs[key] = value
        else:
            step_grp.attrs[key] = json.dumps(value)


def _write_h5_step(
    validated_path: Path,
    step_key: str,
    agents: np.ndarray,
    lattice: np.ndarray,
    z_profiles: np.ndarray | None,
    z_bins: np.ndarray | None,
    meta: dict[str, Any],
    compression_level: int,
) -> None:
    if h5py is None:  # pragma: no cover
        raise ImportError("h5py is required to write HDF5 lean snapshots; use a .npz path instead")
    with h5py.File(validated_path, "a") as handle:
        handle.attrs["schema_version"] = LEAN_SNAPSHOT_SCHEMA_VERSION
        snapshots = handle.require_group(_SNAPSHOTS_GROUP)
        if step_key in snapshots:
            del snapshots[step_key]
        step_grp = snapshots.create_group(step_key)
        _write_h5_attrs(step_grp, meta)
        _write_h5_dataset(step_grp, _AGENTS_KEY, agents, compression_level)
        _write_h5_dataset(step_grp, _LATTICE_KEY, lattice, compression_level)
        if z_profiles is not None:
            _write_h5_dataset(step_grp, _Z_PROFILES_KEY, z_profiles, compression_level)
        if z_bins is not None:
            _write_h5_dataset(step_grp, _Z_BINS_KEY, z_bins, compression_level)


def _write_npz_step(
    validated_path: Path,
    step_key: str,
    agents: np.ndarray,
    lattice: np.ndarray,
    z_profiles: np.ndarray | None,
    z_bins: np.ndarray | None,
    meta: dict[str, Any],
) -> None:
    payload: dict[str, Any] = {}
    if validated_path.exists():
        with np.load(validated_path, allow_pickle=False) as existing:
            for key in existing.files:
                payload[key] = existing[key]
    payload[f"{step_key}{_NPZ_SEP}{_AGENTS_KEY}"] = agents
    payload[f"{step_key}{_NPZ_SEP}{_LATTICE_KEY}"] = lattice
    if z_profiles is not None:
        payload[f"{step_key}{_NPZ_SEP}{_Z_PROFILES_KEY}"] = z_profiles
    if z_bins is not None:
        payload[f"{step_key}{_NPZ_SEP}{_Z_BINS_KEY}"] = z_bins
    payload[f"{step_key}{_NPZ_SEP}{_METADATA_JSON_KEY}"] = np.asarray(json.dumps(meta))
    with validated_path.open("wb") as handle:
        np.savez_compressed(handle, **payload)


def write_layer2_lean_snapshot(
    path: str | Path,
    agents: np.ndarray,
    lattice_summary: np.ndarray,
    *,
    z_profiles: np.ndarray | None = None,
    z_bins_um: np.ndarray | None = None,
    step_idx: int = 0,
    time_s: float = 0.0,
    metadata: dict[str, Any] | None = None,
    compression_level: int = 6,
) -> Path:
    """Write one Layer-2 lean microscopy snapshot step to HDF5 or compressed NPZ.

    Multiple steps can be appended into the same file under
    ``/snapshots/step_<NNNNNN>/``. Writing the same ``step_idx`` again replaces
    that step group cleanly.
    """
    validated_path = prepare_output_file(path)
    step_key = _step_name(step_idx)
    agents_arr = _coerce_structured_array(agents, AGENT_RECORD_DTYPE, _AGENTS_KEY)
    lattice_arr = _coerce_structured_array(
        lattice_summary, LATTICE_PATCH_DTYPE, _LATTICE_KEY
    )
    z_prof_arr = _coerce_z_profiles(z_profiles)
    z_bins_arr = _coerce_z_bins(z_bins_um)
    meta = _normalize_step_metadata(step_idx, time_s, lattice_arr, metadata)

    if _is_npz_path(validated_path) or h5py is None:
        _write_npz_step(
            validated_path, step_key, agents_arr, lattice_arr, z_prof_arr, z_bins_arr, meta
        )
    else:
        _write_h5_step(
            validated_path,
            step_key,
            agents_arr,
            lattice_arr,
            z_prof_arr,
            z_bins_arr,
            meta,
            compression_level,
        )
    return validated_path


def _list_npz_steps(validated_path: Path) -> list[int]:
    steps: set[int] = set()
    with np.load(validated_path, allow_pickle=False) as archive:
        for key in archive.files:
            step_part = key.split(_NPZ_SEP, 1)[0]
            parsed = _parse_step_idx(step_part)
            if parsed is not None:
                steps.add(parsed)
    return sorted(steps)


def _list_h5_steps(validated_path: Path) -> list[int]:
    with h5py.File(validated_path, "r") as handle:
        if _SNAPSHOTS_GROUP not in handle:
            return []
        return sorted(
            parsed
            for name in handle[_SNAPSHOTS_GROUP]
            if (parsed := _parse_step_idx(name)) is not None
        )


def list_layer2_lean_snapshot_steps(path: str | Path) -> list[int]:
    """Return sorted integer step indices stored in a lean snapshot file."""
    validated_path = validate_input_path(path)
    if _is_npz_path(validated_path) or h5py is None:
        return _list_npz_steps(validated_path)
    return _list_h5_steps(validated_path)


def _resolve_target_step(
    available_steps: list[int],
    step_idx: int | str | None,
) -> tuple[int, str]:
    if not available_steps:
        raise KeyError("no lean snapshot steps found in archive")
    if step_idx is None:
        chosen = available_steps[-1]
        return chosen, _step_name(chosen)
    if isinstance(step_idx, str):
        parsed = _parse_step_idx(step_idx)
        if parsed is None:
            raise KeyError(f"invalid snapshot step key: {step_idx!r}")
        chosen = parsed
    else:
        chosen = int(step_idx)
    if chosen not in available_steps:
        raise KeyError(f"step {chosen} not found; available steps: {available_steps}")
    return chosen, _step_name(chosen)


def _decode_attr_value(value: Any) -> Any:
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _read_h5_step(validated_path: Path, step_key: str) -> dict[str, Any]:
    if h5py is None:  # pragma: no cover
        raise ImportError("h5py is required to read HDF5 lean snapshots")
    with h5py.File(validated_path, "r") as handle:
        step_grp = handle[_SNAPSHOTS_GROUP][step_key]
        agents = np.ascontiguousarray(step_grp[_AGENTS_KEY][()], dtype=AGENT_RECORD_DTYPE)
        lattice = np.ascontiguousarray(step_grp[_LATTICE_KEY][()], dtype=LATTICE_PATCH_DTYPE)
        z_profiles = (
            np.ascontiguousarray(step_grp[_Z_PROFILES_KEY][()], dtype=np.float32)
            if _Z_PROFILES_KEY in step_grp
            else None
        )
        z_bins = (
            np.ascontiguousarray(step_grp[_Z_BINS_KEY][()], dtype=np.float32)
            if _Z_BINS_KEY in step_grp
            else None
        )
        meta = {key: _decode_attr_value(val) for key, val in step_grp.attrs.items()}
    return {
        _AGENTS_KEY: agents,
        _LATTICE_KEY: lattice,
        _Z_PROFILES_KEY: z_profiles,
        _Z_BINS_KEY: z_bins,
        _METADATA_FIELD: meta,
    }


def _read_npz_step(validated_path: Path, step_key: str) -> dict[str, Any]:
    with np.load(validated_path, allow_pickle=False) as archive:
        agents = np.ascontiguousarray(
            archive[f"{step_key}{_NPZ_SEP}{_AGENTS_KEY}"], dtype=AGENT_RECORD_DTYPE
        )
        lattice = np.ascontiguousarray(
            archive[f"{step_key}{_NPZ_SEP}{_LATTICE_KEY}"], dtype=LATTICE_PATCH_DTYPE
        )
        z_prof_key = f"{step_key}{_NPZ_SEP}{_Z_PROFILES_KEY}"
        z_bins_key = f"{step_key}{_NPZ_SEP}{_Z_BINS_KEY}"
        meta_key = f"{step_key}{_NPZ_SEP}{_METADATA_JSON_KEY}"
        z_profiles = (
            np.ascontiguousarray(archive[z_prof_key], dtype=np.float32)
            if z_prof_key in archive.files
            else None
        )
        z_bins = (
            np.ascontiguousarray(archive[z_bins_key], dtype=np.float32)
            if z_bins_key in archive.files
            else None
        )
        meta = json.loads(str(archive[meta_key].item())) if meta_key in archive.files else {}
    return {
        _AGENTS_KEY: agents,
        _LATTICE_KEY: lattice,
        _Z_PROFILES_KEY: z_profiles,
        _Z_BINS_KEY: z_bins,
        _METADATA_FIELD: meta,
    }


def read_layer2_lean_snapshot(
    path: str | Path,
    *,
    step_idx: int | str | None = None,
) -> dict[str, Any]:
    """Read one Layer-2 lean microscopy snapshot step from HDF5 or NPZ.

    When ``step_idx`` is ``None``, loads the latest step stored in the archive.
    """
    validated_path = validate_input_path(path)
    available = list_layer2_lean_snapshot_steps(validated_path)
    chosen_idx, step_key = _resolve_target_step(available, step_idx)

    if _is_npz_path(validated_path) or h5py is None:
        raw = _read_npz_step(validated_path, step_key)
    else:
        raw = _read_h5_step(validated_path, step_key)

    meta = raw[_METADATA_FIELD]
    counts_grid, occ_grid = _build_lattice_grids(raw[_LATTICE_KEY], meta)
    return {
        "step_idx": chosen_idx,
        _TIME_S_KEY: float(meta.get(_TIME_S_KEY, 0.0)),
        _AGENTS_KEY: raw[_AGENTS_KEY],
        _Z_PROFILES_KEY: raw[_Z_PROFILES_KEY],
        _Z_BINS_KEY: raw[_Z_BINS_KEY],
        _LATTICE_KEY: raw[_LATTICE_KEY],
        "lattice_counts_grid": counts_grid,
        "occupancy_grid": occ_grid,
        _METADATA_FIELD: meta,
    }


def _tile_agents_to_fov_m(
    agents: np.ndarray,
    patch_width_um: float,
    patch_height_um: float,
    n_tile_cols: int,
) -> np.ndarray:
    if len(agents) == 0:
        return np.empty((0, 3), dtype=np.float64)
    raw_pids = agents[_PATCH_ID_FIELD].astype(np.int64)
    unique_pids = np.unique(raw_pids)
    if len(unique_pids) > 0 and int(unique_pids[-1]) >= len(unique_pids):
        slot_ids = np.searchsorted(unique_pids, raw_pids)
    else:
        slot_ids = raw_pids
    cols = max(1, int(n_tile_cols))
    gx_um = (slot_ids % cols).astype(np.float64) * patch_width_um
    gy_um = (slot_ids // cols).astype(np.float64) * patch_height_um
    return np.column_stack(
        [
            (agents["x_um"].astype(np.float64) + gx_um) * 1.0e-6,
            (agents["y_um"].astype(np.float64) + gy_um) * 1.0e-6,
            agents["z_um"].astype(np.float64) * 1.0e-6,
        ]
    )


def _compute_gt_outer_inner_metrics(
    z_um: np.ndarray,
    inner_thickness_um: float,
    outer_thickness_um: float,
) -> tuple[int, int, float, float]:
    n_inner = int(np.sum(z_um < inner_thickness_um))
    n_outer = int(np.sum(z_um >= inner_thickness_um))
    inner_density = float(n_inner) / inner_thickness_um
    outer_density = float(n_outer) / outer_thickness_um
    if inner_density > 0.0 and outer_density > 0.0:
        ratio = float(outer_density / inner_density)
        return n_inner, n_outer, ratio, float(math.log2(ratio))
    if outer_density > 0.0:
        return n_inner, n_outer, _MAX_FINITE_GT_RATIO, float(math.log2(_MAX_FINITE_GT_RATIO))
    if inner_density > 0.0:
        return n_inner, n_outer, 0.0, float(-math.log2(_MAX_FINITE_GT_RATIO))
    return n_inner, n_outer, 0.0, 0.0


def _compute_lattice_spat03_metrics(
    snap: dict[str, Any],
    meta: dict[str, Any],
    morans_fn: Any,
) -> tuple[float, float]:
    occ_grid = snap.get("occupancy_grid")
    if occ_grid is None and _LATTICE_KEY in snap:
        _, occ_grid = _build_lattice_grids(snap[_LATTICE_KEY], meta)
    if occ_grid is None or occ_grid.size == 0:
        return 0.0, 0.0
    occ_frac = float(np.mean(occ_grid > 0))
    if occ_grid.ndim == 2 and occ_grid.shape[0] >= 2 and occ_grid.shape[1] >= 2:
        return occ_frac, float(morans_fn(occ_grid))
    return occ_frac, 0.0


def score_lean_snapshot_spat08_spat09_spat03(
    snapshot: dict[str, Any] | str | Path,
    *,
    step_idx: int | str | None = None,
    config: CryptLatticeConfig | None = None,
    acquisition: OpticalSectioningConfig | None = None,
    segmentation: SegmentationConfig | None = None,
    mu_max: float = _DEFAULT_MU_MAX_PER_S,
    inner_exclusion_depth_um: float = _DEFAULT_SPAT09_DEPTH_UM,
    patch_width_um: float | None = None,
    patch_height_um: float | None = None,
    n_tile_cols: int | None = None,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Score a Layer-2 lean snapshot against SPAT-08, SPAT-09, and SPAT-03.

    Bridges the packed ``30 B/agent`` + ``18 B/patch`` lean snapshot directly
    into :func:`build_crypt_lattice_fov`, :func:`export_radial_z_slices`
    (defaulting to ``DUNCAN_2021_150UM_CONFIG``), and :func:`compute_morans_i_2d`.
    """
    from .microscopy import (
        DEFAULT_MICROSCOPY_RNG_SEED,
        DUNCAN_2021_150UM_CONFIG,
        build_crypt_lattice_fov,
        compute_morans_i_2d,
        export_radial_z_slices,
    )

    snap = (
        read_layer2_lean_snapshot(snapshot, step_idx=step_idx)
        if isinstance(snapshot, (str, Path))
        else snapshot
    )
    cfg = config or DUNCAN_2021_150UM_CONFIG
    meta = snap.get(_METADATA_FIELD, {})
    agents = _coerce_structured_array(snap[_AGENTS_KEY], AGENT_RECORD_DTYPE, _AGENTS_KEY)

    default_pitch_um = cfg.crypt_pitch_m * 1.0e6
    width_um = float(
        patch_width_um
        if patch_width_um is not None
        else meta.get("patch_width_um", default_pitch_um)
    )
    height_um = float(
        patch_height_um
        if patch_height_um is not None
        else meta.get("patch_height_um", default_pitch_um)
    )
    tile_cols = n_tile_cols if n_tile_cols is not None else cfg.grid_nx

    pos_m = _tile_agents_to_fov_m(agents, width_um, height_um, tile_cols)
    mu_real = np.maximum(agents["mu_realized_per_s"].astype(np.float64), 0.0)
    generator = rng or np.random.default_rng(DEFAULT_MICROSCOPY_RNG_SEED)

    fov = build_crypt_lattice_fov(
        pos_m,
        mu_real,
        mu_max=mu_max,
        config=cfg,
        rng=generator,
    )
    radial = export_radial_z_slices(
        fov["focal_positions_m"],
        fov["focal_intensities"],
        config=cfg,
        acquisition=acquisition,
        segmentation=segmentation,
        rng=generator,
    )

    z_um = agents["z_um"].astype(np.float64)
    inner_um = float(cfg.deep_mucus_boundary_m * 1.0e6)
    outer_um = float((cfg.mucus_thickness_m - cfg.deep_mucus_boundary_m) * 1.0e6)
    n_inner, n_outer, gt_ratio, gt_log2fc = _compute_gt_outer_inner_metrics(
        z_um, inner_um, outer_um
    )
    mucus_thickness_um = float(cfg.mucus_thickness_m * 1.0e6)
    sterile_inner_mucus_depth_um = (
        float(np.clip(np.min(z_um), 0.0, mucus_thickness_um))
        if len(z_um) > 0
        else mucus_thickness_um
    )
    frac_outside_50um = (
        float(np.mean(z_um >= inner_exclusion_depth_um)) if len(z_um) > 0 else 0.0
    )
    occ_frac, morans_i = _compute_lattice_spat03_metrics(snap, meta, compute_morans_i_2d)

    return {
        "n_agents": len(agents),
        "spat08_gt_inner_agents": n_inner,
        "spat08_gt_outer_agents": n_outer,
        "spat08_gt_outer_inner_ratio": gt_ratio,
        "spat08_gt_log2fc": gt_log2fc,
        "spat08_optical_superficial_to_deep_ratio": float(
            radial["superficial_to_deep_intensity_ratio"]
        ),
        "spat08_optical_deep_to_superficial_ratio": float(
            radial["deep_to_superficial_intensity_ratio"]
        ),
        "spat08_optical_outer_vs_inner_log2fc": float(radial["outer_vs_inner_log2fc"]),
        "spat08_optical_detected_objects": int(radial["total_detected_objects"]),
        "spat09_sterile_inner_mucus_depth_um": sterile_inner_mucus_depth_um,
        "spat09_frac_outside_inner_50um": frac_outside_50um,
        "spat03_lattice_occupancy_frac": occ_frac,
        "spat03_morans_i": morans_i,
        "radial_slices": radial,
        "fov": fov,
        "target_ids": ["SPAT-08", "SPAT-09", "SPAT-03"],
    }


__all__ = [
    "AGENT_RECORD_DTYPE",
    "LATTICE_PATCH_DTYPE",
    "LEAN_SNAPSHOT_SCHEMA_VERSION",
    "PATCH_TYPE_CRYPT",
    "PATCH_TYPE_EXPOSED_DISTAL",
    "PATCH_TYPE_EXPOSED_PROXIMAL",
    "STATE_FLAG_FERMENTING",
    "STATE_FLAG_MUCIN_BOUND",
    "STATE_FLAG_RESPIRING",
    "STATE_FLAG_SOS_INDUCED",
    "STRATUM_INNER",
    "STRATUM_OUTER",
    "list_layer2_lean_snapshot_steps",
    "read_layer2_lean_snapshot",
    "score_lean_snapshot_spat08_spat09_spat03",
    "write_layer2_lean_snapshot",
]
