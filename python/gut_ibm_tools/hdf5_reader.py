"""
HDF5 reader for GutIBM output (Spec 4 layered schema).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Self

import h5py
import numpy as np

from .path_utils import validate_input_path


def normalize_scalar_array(raw: Any, *, label: str = "HDF5 scalar") -> Any:
    """Return the single value from either a scalar or a scalar-array dataset.

    GutIBM HDF5 revisions have emitted scalar values both as rank-0 datasets
    and as shape ``(1,)`` arrays.  Normalize only the single-element shape
    difference; multi-value arrays remain malformed input rather than being
    silently truncated.
    """
    arr = np.asarray(raw)
    if arr.size != 1:
        raise ValueError(f"{label} must contain exactly one value, got shape {arr.shape}")
    return arr.item()


def read_scalar_node(node: Any, *, label: str = "HDF5 scalar") -> Any:
    """Read one scalar node regardless of rank-0 vs single-element array layout."""
    raw = node[()] if hasattr(node, "__getitem__") and hasattr(node, "shape") else node
    return normalize_scalar_array(raw, label=label)


def decode_hdf5_text(value: Any) -> str:
    """Decode a scalar HDF5 string/bytes value to text."""
    scalar = normalize_scalar_array(value, label="HDF5 text scalar")
    if isinstance(scalar, bytes):
        return scalar.decode("utf-8")
    if isinstance(scalar, np.bytes_):
        return bytes(scalar).decode("utf-8")
    return str(scalar)


class GutIBMData:
    """Lazy-loading wrapper around a GutIBM HDF5 output file."""

    def __init__(self, filepath: str | Path) -> None:
        self.path = validate_input_path(filepath)
        self._file: h5py.File | None = None
        self._nx: int = 0
        self._ny: int = 0
        self._nz: int = 0

    def open(self) -> None:
        self._file = h5py.File(self.path, "r")
        self._nx = int(self._file.attrs.get("nx", 0))
        self._ny = int(self._file.attrs.get("ny", 0))
        self._nz = int(self._file.attrs.get("nz", 0))

    def close(self) -> None:
        if self._file is not None:
            self._file.close()
            self._file = None

    def __enter__(self) -> Self:
        self.open()
        return self

    def __exit__(self, *args: object) -> None:
        self.close()

    @property
    def steps(self) -> list[str]:
        """Return sorted list of step group names from summary or agents layers."""
        assert self._file is not None
        layer = "summary" if "summary" in self._file else "agents"
        return self.steps_for(layer)

    def steps_for(self, layer: str) -> list[str]:
        """Return sorted step group names present in one output layer."""
        assert self._file is not None
        if layer not in self._file:
            return []
        return sorted(
            [k for k in self._file[layer] if k.startswith("step_")],
            key=lambda s: int(s.split("_")[1]),
        )

    @property
    def domain_diagonal(self) -> float:
        """Return the physical domain diagonal from HDF5 metadata."""
        assert self._file is not None
        legacy_dx = float(self._file.attrs.get("grid_dx", 0.0))
        grid_dx = tuple(
            float(self._file.attrs.get(name, legacy_dx))
            for name in ("grid_dx_x", "grid_dx_y", "grid_dx_z")
        )
        lengths = []
        for axis, cells in enumerate(
            (("x", self._nx), ("y", self._ny), ("z", self._nz))
        ):
            axis_name, cell_count = cells
            lo = self._file.attrs.get(f"domain_lo_{axis_name}")
            hi = self._file.attrs.get(f"domain_hi_{axis_name}")
            if lo is not None and hi is not None:
                lengths.append(float(hi) - float(lo))
            else:
                lengths.append(float(cell_count) * grid_dx[axis])
        return float(np.linalg.norm(lengths))

    def get_summary(self, step: str) -> dict[str, Any]:
        """Return summary scalars and nested groups for a step."""
        assert self._file is not None
        grp = self._file[f"summary/{step}"]

        def read_scalar(name: str) -> Any:
            return normalize_scalar_array(np.array(grp[name]), label=f"summary/{step}/{name}")

        out: dict[str, Any] = {
            "time": read_scalar("time"),
            "step": read_scalar("step"),
            "n_total": read_scalar("n_total") if "n_total" in grp else read_scalar("num_agents"),
            "num_agents": read_scalar("num_agents") if "num_agents" in grp else read_scalar("n_total"),
        }
        self._collect_summary_details(grp, out)
        return out

    @staticmethod
    def _collect_summary_details(grp: h5py.Group, out: dict[str, Any]) -> None:
        """Populate optional summary members (groups, scalars, arrays)."""

        def read_scalar_or_list(ds: Any) -> Any:
            arr = np.array(ds)
            return normalize_scalar_array(arr) if arr.size == 1 else arr.tolist()

        if "events" in grp:
            out["events"] = {name: read_scalar_or_list(ds) for name, ds in grp["events"].items()}
        for group_key in ("chem", "spatial", "stocks", "mechanics"):
            if group_key in grp:
                out[group_key] = {
                    name: normalize_scalar_array(np.array(ds)) for name, ds in grp[group_key].items()
                }
        for name in (
            "num_lineages",
            "dt",
            "halt_reason_code",
            "halt_density_cells_per_mL",
        ):
            if name in grp:
                out[name] = normalize_scalar_array(np.array(grp[name]))
        for array_key in (
            "n_by_type",
            "n_in_crypt",
            "n_by_state",
            "mean_z_by_type",
            "mean_mu_by_type",
            "mean_receptor_expr",
        ):
            if array_key in grp:
                out[array_key] = np.array(grp[array_key])

    def get_run_provenance(self) -> dict[str, Any]:
        """Return run-level provenance and termination metadata."""
        assert self._file is not None
        if "run_provenance" not in self._file:
            return {}
        group = self._file["run_provenance"]
        result: dict[str, Any] = {}
        for name, dataset in group.items():
            value = np.array(dataset)
            value = normalize_scalar_array(value) if value.size == 1 else value
            if isinstance(value, bytes):
                value = value.decode("utf-8")
            result[name] = value
        return result

    def get_termination_audit(self) -> dict[str, Any]:
        """Return the authoritative horizon and termination assessment."""
        provenance = self.get_run_provenance()
        code = int(provenance.get("termination_cause_code", 5))
        cause = provenance.get("termination_cause", "incomplete_unknown")
        detail = provenance.get("termination_detail", "")
        if isinstance(cause, bytes):
            cause = cause.decode("utf-8")
        if isinstance(detail, bytes):
            detail = detail.decode("utf-8")
        return {
            "reached_horizon": code == 0,
            "cause_code": code,
            "cause": cause,
            "detail": detail,
            "step": provenance.get("termination_step"),
            "time": provenance.get("termination_time"),
        }

    def get_nutrient_flux(self, step: str) -> dict[str, np.ndarray]:
        """Return per-species nutrient flux diagnostics for a summary step."""
        assert self._file is not None
        path = f"summary/{step}/nutrient_flux"
        if path not in self._file:
            return {}
        return {name: np.array(dataset) for name, dataset in self._file[path].items()}

    def get_agents(self, step: str) -> dict[str, np.ndarray]:
        """Return agent arrays for a given step."""
        assert self._file is not None
        grp = self._file[f"agents/{step}"]
        out = {name: np.array(ds) for name, ds in grp.items()}
        if "mu_realized" in out and "mu" not in out:
            out["mu"] = out["mu_realized"]
        if "lineage_id" in out and "lineage" not in out:
            out["lineage"] = out["lineage_id"]
        return out

    def get_grid(self, step: str) -> dict[str, np.ndarray]:
        """Return chemical grid arrays for a step (3D datasets flattened to 1D)."""
        return {name: arr.ravel() for name, arr in self.get_grid_volumes(step).items()}

    def get_grid_volumes(self, step: str) -> dict[str, np.ndarray]:
        """Return chemical grid arrays preserving native dataset shapes."""
        assert self._file is not None
        path = f"grid/{step}"
        if path not in self._file:
            return {}
        grp = self._file[path]
        return {name: np.array(ds) for name, ds in grp.items()}

    def has_layer(self, layer: str) -> bool:
        """Return True if a top-level Spec-4 group exists (e.g. ``summary``)."""
        assert self._file is not None
        return layer in self._file

    def grid_shape(self) -> tuple[int, int, int]:
        """Return the grid shape as ``(nx, ny, nz)``."""
        assert self._file is not None
        return self._nx, self._ny, self._nz

    @property
    def grid_dx(self) -> float:
        """Return a representative grid spacing (m).

        Legacy ``grid_dx`` attribute when present; otherwise the mean of the
        per-axis spacings derived by :meth:`_grid_origins_and_spacings`.
        """
        assert self._file is not None
        legacy_dx = float(self._file.attrs.get("grid_dx", 0.0))
        if legacy_dx > 0:
            return legacy_dx
        _, spacings = self._grid_origins_and_spacings()
        nonzero = spacings[spacings > 0]
        return float(np.mean(nonzero)) if nonzero.size else 0.0

    def _grid_origins_and_spacings(self) -> tuple[np.ndarray, np.ndarray]:
        """Return physical grid origins and cell spacings for each axis."""
        assert self._file is not None
        legacy_dx = float(self._file.attrs.get("grid_dx", 0.0))
        fallback_spacings = np.array([
            float(self._file.attrs.get(name, legacy_dx))
            for name in ("grid_dx_x", "grid_dx_y", "grid_dx_z")
        ])
        origins: list[float] = []
        spacings: list[float] = []
        for axis, (axis_name, cell_count) in enumerate(
            zip(("x", "y", "z"), (self._nx, self._ny, self._nz))
        ):
            lo = self._file.attrs.get(f"domain_lo_{axis_name}")
            hi = self._file.attrs.get(f"domain_hi_{axis_name}")
            origin = 0.0 if lo is None else float(lo)
            spacing = fallback_spacings[axis]
            if lo is not None and hi is not None and cell_count > 0:
                spacing = (float(hi) - float(lo)) / cell_count
            origins.append(origin)
            spacings.append(spacing)
        return np.asarray(origins, dtype=float), np.asarray(spacings, dtype=float)

    def grid_periods(self) -> np.ndarray:
        """Return physical periods for the x, y, and z grid axes.

        Real GutIBM files provide ``domain_lo_*`` and ``domain_hi_*``
        attributes.  For older files without those attributes, the period is
        derived from the cell count and per-axis ``grid_dx_*`` spacing, with
        ``grid_dx`` as the common-spacing fallback.
        """
        _, spacings = self._grid_origins_and_spacings()
        return np.asarray(self.grid_shape(), dtype=float) * spacings

    def grid_cell_centers(self) -> np.ndarray:
        """Return flattened ``(N, 3)`` voxel-center coordinates.

        The row order is identical to :meth:`get_grid`: ``iz*ny*nx +
        iy*nx + ix``.  When domain bounds are present, spacing is derived
        from each bound pair and its cell count.  Older files without domain
        bounds use zero as each axis origin and the corresponding
        ``grid_dx_*`` (or common ``grid_dx``) spacing.
        """
        origins, spacings = self._grid_origins_and_spacings()
        x = origins[0] + (np.arange(self._nx) + 0.5) * spacings[0]
        y = origins[1] + (np.arange(self._ny) + 0.5) * spacings[1]
        z = origins[2] + (np.arange(self._nz) + 0.5) * spacings[2]
        zz, yy, xx = np.meshgrid(z, y, x, indexing="ij")
        return np.column_stack((xx.ravel(), yy.ravel(), zz.ravel()))

    def get_metadata(self, step: str) -> dict[str, Any]:
        """Compatibility alias for summary scalars."""
        summary = self.get_summary(step)
        metadata = {
            "time": summary["time"],
            "step": summary["step"],
            "num_agents": summary["num_agents"],
            "num_lineages": summary.get("num_lineages", 0),
        }
        for name in ("halt_reason_code", "halt_density_cells_per_mL"):
            if name in summary:
                metadata[name] = summary[name]
        return metadata

    def get_lineage(self, step: str) -> dict[str, np.ndarray]:
        """Return lineage-tracking arrays for a given step."""
        assert self._file is not None
        grp = self._file[f"lineage/{step}"]
        return {name: np.array(ds) for name, ds in grp.items()}

    def get_genome(self, step: str) -> dict[str, np.ndarray]:
        """Return per-agent genome arrays for a given step (if present)."""
        assert self._file is not None
        path = f"genome/{step}"
        if path not in self._file:
            return {}
        grp = self._file[path]
        return {name: np.array(ds) for name, ds in grp.items()}

    def get_genome_loci(
        self,
        step: str,
    ) -> dict[int, tuple[tuple[int, int], ...]]:
        """Return BI-locus identities grouped by agent ID when offsets exist.

        Older genome layers lack the per-agent ID and offset datasets.  Those
        layers return an empty mapping so callers can use count-based fallback
        genotypes.
        """
        genome = self.get_genome(step)
        required = {"id", "bi_offset", "bi_count", "bi_toxin_id", "bi_immunity_id"}
        if not required.issubset(genome):
            return {}
        ids = genome["id"]
        offsets = genome["bi_offset"]
        counts = genome["bi_count"]
        toxin_ids = genome["bi_toxin_id"]
        immunity_ids = genome["bi_immunity_id"]
        if len(ids) != len(offsets) or len(ids) != len(counts):
            return {}
        if len(set(ids.tolist())) != len(ids):
            return {}
        if len(toxin_ids) != len(immunity_ids):
            return {}
        loci: dict[int, tuple[tuple[int, int], ...]] = {}
        previous_end = 0
        for agent_id, offset, count in zip(ids, offsets, counts):
            start = int(offset)
            stop = start + int(count)
            if (
                start < previous_end
                or count < 0
                or stop > len(toxin_ids)
                or stop > len(immunity_ids)
            ):
                return {}
            loci[int(agent_id)] = tuple(
                sorted(
                    (int(toxin), int(immunity))
                    for toxin, immunity in zip(
                        toxin_ids[start:stop], immunity_ids[start:stop]
                    )
                )
            )
            previous_end = stop
        if previous_end != len(toxin_ids):
            return {}
        return loci

    def time_series(self, field: str = "num_agents") -> tuple[np.ndarray, np.ndarray]:
        """Extract a scalar time series from summary layers."""
        times, vals = [], []
        for step in self.steps:
            meta = self.get_metadata(step)
            times.append(meta["time"])
            vals.append(meta.get(field, 0))
        return np.array(times), np.array(vals)
