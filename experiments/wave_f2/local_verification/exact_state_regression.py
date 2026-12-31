#!/usr/bin/env python3
"""PR #636 Section 5 local exact-state regression harness.

Runs matched baseline/candidate binaries on the RFC CPU fixtures, emits a
canonical semantic HDF5 state digest, and records strict equalities.  The
 digest deliberately excludes run_provenance metadata (git SHA, output paths,
wall-clock fields) while retaining serialized state, counters, grids, and RNG
checkpoint groups.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from gut_ibm_tools.path_utils import (
    prepare_output_file,
    validate_input_path,
    write_json_file,
    write_text_file,
)

# Absolute-path argument allowlist for subprocess command construction
# (pythonsecurity:S8705): the leading slash requirement means no value can be
# reinterpreted as an option flag, and the charset matches what
# validate_input_path can produce.
_SAFE_COMMAND_ARG_RE = re.compile(r"^/[\w .@+=,()\[\]/-]+$", re.ASCII)
_SAFE_POSITIVE_INT_RE = re.compile(r"^[1-9]\d*$", re.ASCII)


def _validate_mpi_np(value: int) -> int:
    """Validate and coerce an MPI rank count to a strictly positive integer."""
    if isinstance(value, bool):
        msg = f"MPI rank count must be a positive integer, got {value!r}"
        raise TypeError(msg)
    rank_count = int(value)
    if rank_count < 1:
        msg = f"MPI rank count must be >= 1, got {rank_count}"
        raise ValueError(msg)
    return rank_count


REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "experiments"))

from wave_f1.configs import build_f1a_core_configs, build_f1b_configs
from wave_f2.configs import (
    TUnitPatchInjection,
    _normalize_ptv2_job_config,
    build_f2b_spat_microscopy_configs,
    build_f2c_b4_v2_paired_configs,
)

EXCLUDED_HDF5_PREFIXES = ("run_provenance",)
# This observability counter is new in the implementation branch and therefore
# cannot exist in the 5cef4d36 oracle.  It is verification output, not simulated
# state, so it is excluded from the parity digest and evaluated separately by L1-L4.
EXCLUDED_HDF5_DATASET_BASENAMES = {"negative_o2_excursions_cumulative"}
# These cumulative observability counters are intentionally not checkpointed by
# the pre-existing engine.  They restart at zero even though the underlying
# trajectory is bit-identical, so restart parity checks exclude their absolute
# values and separately verify exact additive continuity across the split.
RESTART_COUNTER_PATHS = {
    "events/cumulative_outflow_dilution": "cumulative_outflow_dilution",
    "mechanics/cumulative_displacement_clamps": "cumulative_displacement_clamps",
}
RESTART_EXCLUDED_DATASET_BASENAMES = set(RESTART_COUNTER_PATHS.values())
MECHANISM_FALSE_KEYS = {
    "mucosal_retention.enabled": False,
    "mucosal_retention.inward_velocity_m_per_s": 0.0,
    "mucosal_retention.depth_m": 0.0,
    "mucosal_adhesion.enabled": False,
    "mucosal_adhesion.site_density_per_m3": 0.0,
    "mucosal_adhesion.k_on_per_s": 0.0,
    "mucosal_adhesion.k_off_per_s": 0.0,
    "mucosal_adhesion.binding_zone_mode": "inner_mucus",
    "mucosal_adhesion.binding_zone_depth_m": 0.0,
    "space_limited_growth.enabled": False,
    "space_limited_growth.mode": "projected_2d",
    "space_limited_growth.probe_radius_m": 0.0,
    "space_limited_growth.arrest_volume_fraction": 0.0,
    "space_limited_growth.arrest_areal_fraction": 0.0,
    "space_limited_growth.slab_height_m": 0.0,
}


def load_ptv2_module() -> Any:
    import importlib.util

    path = REPO_ROOT / "scripts" / "generate_patch_table_v2_campaign.py"
    spec = importlib.util.spec_from_file_location("generate_patch_table_v2_campaign", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def truncate_layer1(cfg: dict[str, Any], *, steps: int) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    dt = float(out.get("bio_dt", 60.0))
    out["total_time"] = steps * dt
    out["hdf5.enabled"] = True
    out["hdf5_file"] = "state.h5"
    out["hdf5.schedule.summary"] = max(1, steps // 2)
    out["hdf5.schedule.agents"] = 0
    out["hdf5.schedule.grid"] = 0
    out["hdf5.schedule.lineage"] = 0
    out["hdf5.schedule.genome"] = 0
    out["hdf5.schedule.provenance"] = 0
    out["restart.enabled"] = True
    out["restart.directory"] = "restart"
    out["restart.interval_steps"] = steps + 1
    return out


def fixture_f1a() -> dict[str, Any]:
    arms = build_f1a_core_configs(bio_dt_s=15.0)
    arm = next(
        a for a in arms
        if a.benchmark_id == "COL-01"
        and a.seed == 20270101
        and a.treatment == "cole2_producer"
        and a.metadata.get("b12_label") == "1pM"
    )
    return truncate_layer1(arm.config, steps=300)


def fixture_f1b() -> dict[str, Any]:
    arms = build_f1b_configs(bio_dt_s=60.0)
    arm = next(
        a for a in arms
        if a.benchmark_id == "COL-04"
        and a.seed == 20270501
        and a.treatment == "cole2_producer"
        and a.metadata.get("founder_label") == "0p5pct"
    )
    return truncate_layer1(arm.config, steps=300)


def fixture_f4a_cpu() -> dict[str, Any]:
    path = (
        REPO_ROOT
        / "experiments/wave_f4/prelaunch_cycle8/f4a/f4a/f4a_cole1_pI6p5_burst1e5_1pM_s20280401.json"
    )
    cfg = json.loads(path.read_text())
    cfg["gpu_enabled"] = False
    cfg.pop("_comment", None)
    return truncate_layer1(cfg, steps=60)


def fixture_f2a() -> dict[str, Any]:
    mod = load_ptv2_module()
    raw = mod._build_demographic_job(
        "Crypt",
        mod.GEOMETRY_STRATA["Crypt"],
        "tissue_robin_healthy_dtn",
        mod.OXYGEN_REGIMES["tissue_robin_healthy_dtn"],
        1.0,
        20262001,
    )
    cfg = _normalize_ptv2_job_config(raw, bio_dt_s=60.0)
    # The exact-state oracle fixture must remain the plain pre-successor F2a
    # configuration.  Amended campaign jobs now carry enabled successor
    # mechanisms and the hard reaction-clip gate; L0 enabled-restart overlays
    # its selected coefficient set explicitly after starting from this plain fixture.
    for key in MECHANISM_FALSE_KEYS:
        cfg.pop(key, None)
    for key in list(cfg):
        if key.startswith("motility."):
            cfg.pop(key, None)
    cfg.pop("closure.enforce_reaction_clip", None)
    return truncate_layer1(cfg, steps=100)


def fixture_f2b(reference_table: Path) -> dict[str, Any]:
    del reference_table  # F2b live patches execute full Layer-1 physics, not PatchTableV2.
    arms = build_f2b_spat_microscopy_configs()
    arm = next(
        a for a in arms
        if a.seed == 20262501 and a.arm_id.startswith("f2b_spat08_09_healthy_proximal")
    )
    cfg = copy.deepcopy(arm.config)
    # Exact-state parity covers legacy shared behavior only: the live-patch
    # immigration keys are a candidate-only divergence surface (the baseline
    # binary rejects unknown keys fail-closed, and inoculation intentionally
    # changes the trajectory).  The new path is verified by the calibration
    # evidence in experiments/wave_f2/F2B_LIVE_PATCH_COLLAPSE_DIAGNOSIS.md and
    # the production F2b readout, not by legacy bitwise parity.
    cfg["layer2"].pop("live_immigration_rate_per_s", None)
    cfg["layer2"].pop("live_immigration_z_slab_fraction", None)
    # Same legacy-parity stripping as fixture_f2a: the production F2b builder
    # now carries the enabled successor mechanisms, which the pre-successor
    # baseline binary rejects fail-closed and whose explicit-false form is a
    # real physics divergence rather than a no-op.  Exact-state parity covers
    # only the plain pre-successor shape; the successor surface is verified by
    # the campaign evidence, not bitwise parity.
    for key in MECHANISM_FALSE_KEYS:
        cfg.pop(key, None)
    for key in list(cfg):
        if key.startswith("motility."):
            cfg.pop(key, None)
    cfg.pop("closure.enforce_reaction_clip", None)
    cfg["total_time"] = 100.0 * float(cfg.get("bio_dt", 60.0))
    cfg["hdf5.enabled"] = False
    cfg["layer2.checkpoint_file"] = "layer2_checkpoint.h5"
    cfg["layer2.checkpoint_final"] = True
    return cfg


def reference_t_unit_injection(reference_table: Path) -> TUnitPatchInjection:
    return TUnitPatchInjection(
        value_mol_m3=3.0e-8,
        source_status="PENDING_POST_TRACK_D_RECALIBRATION",
        schema_v2_status="PENDING_POST_TRACK_D_RECALIBRATION",
        source_path=str(reference_table),
        source_sha256=hashlib.sha256(reference_table.read_bytes()).hexdigest(),
    )


def fixture_f2c(reference_table: Path, treatment: str) -> dict[str, Any]:
    arms = build_f2c_b4_v2_paired_configs(
        patch_table_v2_path=str(reference_table),
        t_unit_injection=reference_t_unit_injection(reference_table),
    )
    arm = next(a for a in arms if a.seed == 20263001 and a.treatment == treatment)
    cfg = copy.deepcopy(arm.config)
    cfg["total_time"] = 600.0
    cfg["hdf5.enabled"] = False
    cfg["layer2.checkpoint_file"] = "layer2_checkpoint.h5"
    cfg["layer2.checkpoint_final"] = True
    return cfg


def prepare_external_directory(path: Path) -> Path:
    """Validate and create an external output directory via path_utils."""
    prepare_output_file(path / ".directory-probe")
    return path


def write_json(path: Path, obj: dict[str, Any]) -> None:
    write_json_file(path, obj, indent=2, allow_external=True)


def cpp_hdf5_digest(
    artifact: Path,
    digest_tool: Path | None,
    *,
    exclude_summary_groups: bool = False,
    excluded_basenames: set[str] | frozenset[str] | tuple[str, ...] = (),
) -> str | None:
    """Run the test-only compiled exact-state digest harness fail-closed."""
    if digest_tool is None:
        return None
    artifact_path = validate_input_path(artifact)
    tool_path = validate_input_path(digest_tool)
    cmd = [str(tool_path)]
    if exclude_summary_groups:
        cmd.append("--exclude-summary-groups")
    for basename in sorted(excluded_basenames):
        cmd.append(f"--exclude-basename={basename}")
    cmd.append(str(artifact_path))
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=120, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"compiled exact-state digest harness failed for {artifact_path}: {proc.stderr.strip()}"
        )
    return proc.stdout.strip().splitlines()[0]


def run_binary(
    binary: Path,
    config: dict[str, Any],
    run_dir: Path,
    *,
    np: int,
    digest_tool: Path | None = None,
) -> dict[str, Any]:
    binary = validate_input_path(binary)
    prepare_external_directory(run_dir)
    for sub in ("restart", "out"):
        prepare_external_directory(run_dir / sub)
    input_path = run_dir / "input.json"
    write_json(input_path, config)
    # Regex-validate the exact argument strings at the subprocess sink
    # (pythonsecurity:S8705 compliant pattern): each value must be an absolute
    # path of safe characters, so no argument can begin with '-' or otherwise
    # be reinterpreted as an option flag by the mpiexec launcher, and no branch
    # (CLI arg, env override, or default) reaches the invocation unvalidated.
    input_arg = validate_input_path(input_path)
    # Bare launcher names (e.g. GUTIBM_MPIEXEC=mpiexec) must resolve through
    # PATH exactly as subprocess would have before validation existed;
    # shutil.which performs that lookup and fail-closed validation then
    # constrains the resolved absolute path.
    mpiexec_raw = os.environ.get("GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra")
    if "/" not in mpiexec_raw:
        resolved_launcher = shutil.which(mpiexec_raw)
        if resolved_launcher is None:
            msg = f"mpiexec launcher not found on PATH: {mpiexec_raw!r}"
            raise ValueError(msg)
        mpiexec_raw = resolved_launcher
    mpiexec = str(validate_input_path(mpiexec_raw))

    def command_arg(value: str, label: str) -> str:
        if not _SAFE_COMMAND_ARG_RE.fullmatch(value):
            msg = f"{label} is not a safe absolute-path command argument: {value!r}"
            raise ValueError(msg)
        return value

    np_arg = f"{_validate_mpi_np(np):d}"
    if not _SAFE_POSITIVE_INT_RE.fullmatch(np_arg):
        msg = f"MPI rank count is not a safe positive integer: {np_arg!r}"
        raise ValueError(msg)

    cmd = [
        command_arg(mpiexec, "mpiexec launcher"),
        "-n",
        np_arg,
        command_arg(str(binary), "binary path"),
        command_arg(str(input_arg), "input config path"),
    ]
    env = os.environ.copy()
    hwloc_xml = os.environ.get("HWLOC_XMLFILE", str(Path.home() / ".config/gutibm/minimal_hwloc.xml"))
    if Path(hwloc_xml).exists():
        env["HWLOC_XMLFILE"] = hwloc_xml
    started = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd=run_dir,
        env=env,
        text=True,
        capture_output=True,
        timeout=3600,
        check=False,
    )
    write_text_file(run_dir / "stdout.txt", proc.stdout, allow_external=True)
    write_text_file(run_dir / "stderr.txt", proc.stderr, allow_external=True)
    artifact = find_state_artifact(run_dir)
    result = {
        "returncode": proc.returncode,
        "wall_s": round(time.monotonic() - started, 3),
        "artifact": str(artifact) if artifact is not None else None,
        "stderr_path": str(run_dir / "stderr.txt"),
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "command": cmd,
        "runner": "host_mpiexec",
        "environment": {
            key: env.get(key)
            for key in (
                "GUTIBM_MPIEXEC",
                "HWLOC_XMLFILE",
                "HWLOC_COMPONENTS",
                "HWLOC_SYNTHETIC",
            )
            if env.get(key) is not None
        },
    }
    if artifact is not None:
        result["digest"] = canonical_hdf5_digest(artifact)
        result["cpp_digest"] = cpp_hdf5_digest(artifact, digest_tool)
    result["cpp_digest_tool"] = str(digest_tool) if digest_tool is not None else None
    return result


def archival_reference_mounts(config: dict[str, Any]) -> list[str]:
    paths: list[Path] = []
    layer2 = config.get("layer2")
    if isinstance(layer2, dict):
        value = layer2.get("patch_table_v2_path")
        if isinstance(value, str) and value:
            paths.append(Path(value))
    for key, value in config.items():
        if key.endswith("patch_table_v2_path") and isinstance(value, str) and value:
            paths.append(Path(value))
    mounts: list[str] = []
    seen: set[str] = set()
    for path in paths:
        if not path.is_absolute() or not path.exists():
            continue
        parent = str(path.parent)
        if parent not in seen:
            seen.add(parent)
            mounts.extend(["-v", f"{parent}:{parent}:ro"])
    return mounts


def run_archival_binary(
    image: str,
    config: dict[str, Any],
    run_dir: Path,
    *,
    np: int,
    digest_tool: Path | None = None,
) -> dict[str, Any]:
    prepare_external_directory(run_dir)
    for sub in ("restart", "out"):
        prepare_external_directory(run_dir / sub)
    input_path = run_dir / "input.json"
    write_json(input_path, config)
    np_arg = f"{_validate_mpi_np(np):d}"
    if not _SAFE_POSITIVE_INT_RE.fullmatch(np_arg):
        msg = f"MPI rank count is not a safe positive integer: {np_arg!r}"
        raise ValueError(msg)
    cmd = [
        "docker",
        "run",
        "--rm",
        "-v",
        f"{run_dir}:/work",
        *archival_reference_mounts(config),
        "-w",
        "/work",
        "-e",
        "HWLOC_COMPONENTS=synthetic",
        "-e",
        "HWLOC_SYNTHETIC=package:1 core:2 pu:1",
        "--entrypoint",
        "/usr/bin/mpiexec",
        image,
        "--oversubscribe",
        "-n",
        np_arg,
        "/opt/gutibm/gut_ibm",
        "input.json",
    ]
    started = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd=run_dir,
        text=True,
        capture_output=True,
        timeout=3600,
        check=False,
    )
    write_text_file(run_dir / "stdout.txt", proc.stdout, allow_external=True)
    write_text_file(run_dir / "stderr.txt", proc.stderr, allow_external=True)
    artifact = find_state_artifact(run_dir)
    result = {
        "returncode": proc.returncode,
        "wall_s": round(time.monotonic() - started, 3),
        "artifact": str(artifact) if artifact is not None else None,
        "stderr_path": str(run_dir / "stderr.txt"),
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "command": cmd,
        "runner": "archival_docker",
    }
    if artifact is not None:
        result["digest"] = canonical_hdf5_digest(artifact)
        result["cpp_digest"] = cpp_hdf5_digest(artifact, digest_tool)
    result["cpp_digest_tool"] = str(digest_tool) if digest_tool is not None else None
    return result


def find_state_artifact(run_dir: Path) -> Path | None:
    layer2 = run_dir / "layer2_checkpoint.h5"
    if layer2.exists():
        return layer2
    restart = run_dir / "restart"
    if restart.is_dir():
        files = sorted(restart.glob("step_*.h5"))
        if files:
            return files[-1]
    return None


def encode_scalar_or_array(arr: np.ndarray) -> bytes:
    contiguous = np.ascontiguousarray(arr)
    if contiguous.dtype.kind == "O":
        hasher = hashlib.sha256()
        for value in contiguous.reshape(-1):
            if isinstance(value, bytes):
                data = value
            elif isinstance(value, str):
                data = value.encode()
            elif value is None:
                data = b""
            else:
                data = repr(value).encode()
            hasher.update(len(data).to_bytes(8, "little"))
            hasher.update(data)
        return b"object-vlen-sha256:" + hasher.hexdigest().encode()
    return contiguous.dtype.str.encode() + str(contiguous.shape).encode() + contiguous.tobytes(order="C")


def reorder_fixed_width_rows(arr: np.ndarray, order: np.ndarray, n: int) -> np.ndarray:
    if n <= 0 or arr.ndim < 1 or arr.shape[0] % n != 0:
        return arr
    width = arr.shape[0] // n
    return arr.reshape(n, width, *arr.shape[1:])[order].reshape(arr.shape)


def canonical_genome_dataset(
    group: h5py.Group,
    name: str,
    arr: np.ndarray,
    order: np.ndarray,
    n: int,
) -> np.ndarray:
    if "bi_count" not in group or "bi_offset" not in group:
        return reorder_fixed_width_rows(arr, order, n)
    counts = np.asarray(group["bi_count"][...], dtype=np.int64)
    offsets = np.asarray(group["bi_offset"][...], dtype=np.int64)
    sorted_counts = counts[order]
    if name == "bi_offset":
        canonical_offsets = np.zeros_like(sorted_counts)
        if n > 1:
            canonical_offsets[1:] = np.cumsum(sorted_counts)[:-1]
        return canonical_offsets
    if name == "bi_count":
        return reorder_fixed_width_rows(arr, order, n)
    if name.startswith("bi_") and arr.ndim == 1 and arr.shape[0] == int(np.sum(counts)):
        pieces = []
        for agent_index in order:
            start = int(offsets[agent_index])
            stop = start + int(counts[agent_index])
            pieces.append(arr[start:stop])
        if not pieces:
            return arr[:0]
        return np.concatenate(pieces)
    return reorder_fixed_width_rows(arr, order, n)


def canonical_group_payload(
    group: h5py.Group,
    extra_excluded_basenames: frozenset[str] | set[str] | tuple[str, ...] = (),
    *,
    exclude_summary_groups: bool = False,
) -> dict[str, bytes]:
    payload: dict[str, bytes] = {}
    ids = group.get("id")
    order = None
    if isinstance(ids, h5py.Dataset) and ids.ndim == 1:
        order = np.argsort(ids[...], kind="stable")
        n = int(ids.shape[0])
    else:
        n = -1
    for name in sorted(group.keys()):
        item = group[name]
        if (
            name in EXCLUDED_HDF5_DATASET_BASENAMES
            or name in extra_excluded_basenames
            or not isinstance(item, h5py.Dataset)
        ):
            continue
        arr = item[...]
        if order is not None and arr.ndim >= 1:
            if "bi_count" in group and "bi_offset" in group:
                arr = canonical_genome_dataset(group, name, arr, order, n)
            else:
                arr = reorder_fixed_width_rows(arr, order, n)
        if name == "sim_h5_bytes" and arr.ndim == 1 and arr.dtype.kind in "biu":
            raw = np.ascontiguousarray(arr).tobytes()
            try:
                with h5py.File(io.BytesIO(raw), "r") as nested_h5:
                    nested_digest = canonical_hdf5_handle_digest(
                        nested_h5,
                        extra_excluded_basenames,
                        exclude_summary_groups=exclude_summary_groups,
                    )
                payload[name] = b"nested-hdf5-sha256:" + nested_digest.encode()
                continue
            except (OSError, ValueError):
                pass
        if arr.dtype.kind in "biufcSO":
            payload[name] = encode_scalar_or_array(np.asarray(arr))
        else:
            payload[name] = repr(arr).encode()
    return payload


def hash_attrs(hasher: hashlib._Hash, obj: h5py.Group | h5py.File | h5py.Dataset, path: str) -> None:
    for key in sorted(obj.attrs.keys()):
        if key in {"git_sha", "created_utc", "generated_utc"}:
            continue
        value = np.asarray(obj.attrs[key])
        hasher.update(f"ATTR {path}/{key}".encode())
        hasher.update(encode_scalar_or_array(value))


def canonical_hdf5_handle_digest(
    handle: h5py.File | h5py.Group,
    extra_excluded_basenames: frozenset[str] | set[str] | tuple[str, ...] = (),
    *,
    exclude_summary_groups: bool = False,
) -> str:
    hasher = hashlib.sha256()

    def excluded(full: str) -> bool:
        stripped = full.strip("/")
        return any(
            stripped == prefix or stripped.startswith(prefix + "/")
            for prefix in EXCLUDED_HDF5_PREFIXES
        )

    def hash_group(group: h5py.Group | h5py.File, full: str) -> None:
        if excluded(full):
            return
        if exclude_summary_groups and full.strip("/").endswith("summary"):
            return
        hash_attrs(hasher, group, full)
        payload = canonical_group_payload(
            group,
            extra_excluded_basenames,
            exclude_summary_groups=exclude_summary_groups,
        )
        for dset_name in sorted(payload):
            hasher.update(f"GROUPSTATE {full}/{dset_name}".encode())
            hasher.update(payload[dset_name])
        for child_name in sorted(group.keys()):
            child = group[child_name]
            child_full = (full.rstrip("/") + "/" + child_name) if full != "/" else "/" + child_name
            if isinstance(child, h5py.Group):
                hash_group(child, child_full)
            elif isinstance(child, h5py.Dataset) and not excluded(child_full):
                # Direct datasets were canonically hashed as part of their parent
                # group.  Hash dataset attributes without hashing the payload twice.
                hash_attrs(hasher, child, child_full)

    hash_group(handle, "/")
    return hasher.hexdigest()


def canonical_hdf5_digest(
    path: Path,
    extra_excluded_basenames: frozenset[str] | set[str] | tuple[str, ...] = (),
    *,
    exclude_summary_groups: bool = False,
) -> str:
    with h5py.File(path, "r") as h5:
        return canonical_hdf5_handle_digest(
            h5,
            extra_excluded_basenames,
            exclude_summary_groups=exclude_summary_groups,
        )


def canonical_hdf5_differences(left: Path, right: Path) -> dict[str, Any]:
    """Return canonical state/attribute differences between two HDF5 artifacts."""
    def excluded(full: str) -> bool:
        stripped = full.strip("/")
        return any(
            stripped == prefix or stripped.startswith(prefix + "/")
            for prefix in EXCLUDED_HDF5_PREFIXES
        )

    def collect(path: Path) -> tuple[dict[str, dict[str, bytes]], dict[str, dict[str, bytes]]]:
        groups: dict[str, dict[str, bytes]] = {}
        attrs: dict[str, dict[str, bytes]] = {}
        with h5py.File(path, "r") as handle:
            def visit(name: str, obj: h5py.Group | h5py.Dataset) -> None:
                full = "/" + name
                if excluded(full):
                    return
                attrs[full] = {}
                for key in sorted(obj.attrs.keys()):
                    if key in {"git_sha", "created_utc", "generated_utc"}:
                        continue
                    attrs[full][key] = encode_scalar_or_array(np.asarray(obj.attrs[key]))
                if isinstance(obj, h5py.Group):
                    groups[full] = canonical_group_payload(obj)

            attrs["/"] = {}
            for key in sorted(handle.attrs.keys()):
                if key not in {"git_sha", "created_utc", "generated_utc"}:
                    attrs["/"][key] = encode_scalar_or_array(
                        np.asarray(handle.attrs[key])
                    )
            handle.visititems(visit)
        return groups, attrs

    left_groups, left_attrs = collect(left)
    right_groups, right_attrs = collect(right)
    paths: list[str] = []
    for path in sorted(set(left_groups) | set(right_groups)):
        left_payload = left_groups.get(path, {})
        right_payload = right_groups.get(path, {})
        for name in sorted(set(left_payload) | set(right_payload)):
            if left_payload.get(name) != right_payload.get(name):
                paths.append(f"{path}/{name}")
    for path in sorted(set(left_attrs) | set(right_attrs)):
        left_payload = left_attrs.get(path, {})
        right_payload = right_attrs.get(path, {})
        for name in sorted(set(left_payload) | set(right_payload)):
            if left_payload.get(name) != right_payload.get(name):
                paths.append(f"ATTR {path}/{name}")
    return {
        "different_path_count": len(paths),
        "different_paths": paths[:200],
        "different_paths_truncated": len(paths) > 200,
    }


def wave_f1_f4_zero_key_scan() -> dict[str, Any]:
    scanned = 0
    hits = []
    needles = ("mucosal_retention", "mucosal_adhesion", "space_limited_growth")
    for root_name in ("wave_f1", "wave_f4"):
        root = REPO_ROOT / "experiments" / root_name
        if not root.exists():
            continue
        for path in sorted(root.rglob("*.json")):
            scanned += 1
            text = path.read_text(errors="ignore")
            if any(needle in text for needle in needles):
                hits.append(str(path.relative_to(REPO_ROOT)))
    return {
        "scanned_json_files": scanned,
        "new_key_hit_files": hits,
        "zero_new_keys": not hits,
    }


def false_keys_config(cfg: dict[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    out.update(MECHANISM_FALSE_KEYS)
    return out


def compare_pair(
    *,
    fixture: str,
    label: str,
    baseline: dict[str, Any],
    candidate: dict[str, Any],
    expectation: str,
) -> dict[str, Any]:
    digest_equal = baseline.get("digest") == candidate.get("digest")
    cpp_digest_equal = None
    if baseline.get("cpp_digest") is not None or candidate.get("cpp_digest") is not None:
        cpp_digest_equal = (
            baseline.get("cpp_digest") is not None
            and baseline.get("cpp_digest") == candidate.get("cpp_digest")
        )
    passed = (
        baseline.get("returncode") == 0
        and candidate.get("returncode") == 0
        and digest_equal
        and cpp_digest_equal is True
    )
    return {
        "fixture": fixture,
        "comparison": label,
        "expectation": expectation,
        "pass": bool(passed),
        "baseline_returncode": baseline.get("returncode"),
        "candidate_returncode": candidate.get("returncode"),
        "baseline_digest": baseline.get("digest"),
        "candidate_digest": candidate.get("digest"),
        "digest_equal": bool(digest_equal),
        "baseline_cpp_digest": baseline.get("cpp_digest"),
        "candidate_cpp_digest": candidate.get("cpp_digest"),
        "cpp_digest_equal": cpp_digest_equal,
        "baseline_wall_s": baseline.get("wall_s"),
        "candidate_wall_s": candidate.get("wall_s"),
        "baseline_runner": baseline.get("runner"),
        "candidate_runner": candidate.get("runner"),
        "baseline_input_sha256": baseline.get("input_sha256"),
        "candidate_input_sha256": candidate.get("input_sha256"),
        "baseline_artifact": baseline.get("artifact"),
        "candidate_artifact": candidate.get("artifact"),
        "baseline_command": baseline.get("command"),
        "candidate_command": candidate.get("command"),
        "baseline_environment": baseline.get("environment"),
        "candidate_environment": candidate.get("environment"),
    }


def run_fixture(
    fixture: str,
    cfg: dict[str, Any],
    *,
    baseline_binary: Path,
    candidate_binary: Path,
    workdir: Path,
    np: int,
    restart_split: bool,
    run_workers: int = 1,
    archival_image: str | None = None,
    baseline_digest_tool: Path | None = None,
    candidate_digest_tool: Path | None = None,
    postfix_verification_mode: bool = False,
) -> list[dict[str, Any]]:
    fw = workdir / fixture
    results = []
    independent = {
        "base_plain": (run_binary, baseline_binary, cfg, fw / "baseline_plain"),
        "cand_plain": (run_binary, candidate_binary, cfg, fw / "candidate_plain"),
        "cand_false": (run_binary, candidate_binary, false_keys_config(cfg), fw / "candidate_false"),
        "cand_repeat": (run_binary, candidate_binary, cfg, fw / "candidate_repeat"),
    }
    if archival_image:
        independent["archival_plain"] = (
            run_archival_binary,
            archival_image,
            cfg,
            fw / "archival_plain",
        )
    effective_workers = max(1, run_workers) if np == 1 else 1
    completed: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=effective_workers) as pool:
        futures = {}
        for name, (runner, executable, run_cfg, run_dir) in independent.items():
            if name == "base_plain" or name == "archival_plain":
                digest_tool = baseline_digest_tool
            else:
                digest_tool = candidate_digest_tool
            futures[name] = pool.submit(
                runner,
                executable,
                run_cfg,
                run_dir,
                np=np,
                digest_tool=digest_tool,
            )
        for name, future in futures.items():
            completed[name] = future.result()
    base_plain = completed["base_plain"]
    cand_plain = completed["cand_plain"]
    cand_false = completed["cand_false"]
    cand_repeat = completed["cand_repeat"]

    baseline_row = compare_pair(
        fixture=fixture,
        label="baseline_omitted_vs_candidate_omitted",
        baseline=base_plain,
        candidate=cand_plain,
        expectation="exact state equality",
    )
    if postfix_verification_mode and fixture.startswith(("f2a_", "f2b_", "f4a_", "f2c_pure_tabulated")):
        # Post-fix motility intentionally diverges from the archival 180-degree
        # reversal implementation in fixtures where motility is active.  Execution
        # is still required, but bitwise legacy-parity is explicitly not a gate.
        if fixture.startswith("f2c_pure_tabulated"):
            baseline_row.update({
                "pass": bool(cand_plain.get("returncode") == 0),
                "strict_equality_required": False,
                "expectation": "candidate executes aligned PatchTableV2; archival loader parity is not applicable after schema/format alignment",
            })
        else:
            baseline_row.update({
                "pass": bool(base_plain.get("returncode") == 0 and cand_plain.get("returncode") == 0),
                "strict_equality_required": False,
                "expectation": "both binaries execute; legacy broken-motility bitwise parity intentionally not required",
            })
    elif postfix_verification_mode and str(cfg.get("metabolism.uptake_limit", "")) == "delivery":
        # The PR #655 delivery corrections (c86ed840, 410ae01c) intentionally changed
        # delivery-funded growth/division numerics after the archival image was built.
        # Delivery-active fixtures therefore cannot bitwise-reproduce archival execution
        # by design; execution is still required, and the delivery-isolation supplement
        # (uptake_limit=none exact parity) is the positive non-interference evidence.
        baseline_row.update({
            "pass": bool(base_plain.get("returncode") == 0 and cand_plain.get("returncode") == 0),
            "strict_equality_required": False,
            "expectation": "both binaries execute; archival pre-fix delivery bitwise parity intentionally not required after the PR #655 delivery numerics correction",
        })
    results.append(baseline_row)
    if fixture.startswith("f2c_pure_tabulated"):
        stderr = ""
        stderr_path = cand_false.get("stderr_path")
        if stderr_path and Path(stderr_path).exists():
            stderr = Path(stderr_path).read_text()
        rejected = (
            cand_false.get("returncode") != 0
            and "mucosal_retention" in stderr
            and "mucosal_adhesion" in stderr
            and "space_limited_growth" in stderr
        )
        results.append({
            "fixture": fixture,
            "comparison": "candidate_explicit_false_dead_key_rejection",
            "expectation": "pure-tabulated F2c rejects even explicitly disabled dead mechanism keys; exact-state equality is not applicable",
            "pass": bool(rejected),
            "baseline_returncode": cand_plain.get("returncode"),
            "candidate_returncode": cand_false.get("returncode"),
            "baseline_digest": cand_plain.get("digest"),
            "candidate_digest": cand_false.get("digest"),
            "digest_equal": False,
            "baseline_wall_s": cand_plain.get("wall_s"),
            "candidate_wall_s": cand_false.get("wall_s"),
            "baseline_runner": cand_plain.get("runner"),
            "candidate_runner": cand_false.get("runner"),
            "baseline_input_sha256": cand_plain.get("input_sha256"),
            "candidate_input_sha256": cand_false.get("input_sha256"),
            "baseline_artifact": cand_plain.get("artifact"),
            "candidate_artifact": cand_false.get("artifact"),
            "baseline_command": cand_plain.get("command"),
            "candidate_command": cand_false.get("command"),
        })
    else:
        results.append(compare_pair(
            fixture=fixture,
            label="candidate_omitted_vs_candidate_explicit_false",
            baseline=cand_plain,
            candidate=cand_false,
            expectation="exact state equality",
        ))
    results.append(compare_pair(
        fixture=fixture,
        label="candidate_repeat_determinism",
        baseline=cand_plain,
        candidate=cand_repeat,
        expectation="exact state equality",
    ))
    if "archival_plain" in completed:
        archival = completed["archival_plain"]
        archival_row = compare_pair(
            fixture=fixture,
            label="archival_image_vs_candidate_omitted",
            baseline=archival,
            candidate=cand_plain,
            expectation="supplemental canonical state comparison on the RFC fixture configuration",
        )
        archival_row.update({
            "supplemental": True,
            "strict_equality_required": False,
            "pass": bool(
                archival.get("returncode") == 0
                and cand_plain.get("returncode") == 0
            ),
        })
        if archival.get("artifact") and cand_plain.get("artifact"):
            archival_row["canonical_differences"] = canonical_hdf5_differences(
                Path(str(archival["artifact"])),
                Path(str(cand_plain["artifact"])),
            )
        results.append(archival_row)

    if restart_split:
        split = run_restart_split(
            candidate_binary,
            cfg,
            fw / "candidate_restart_split",
            np=np,
            digest_tool=candidate_digest_tool,
        )
        results.append(compare_restart_split(
            fixture=fixture,
            continuous=cand_plain,
            split=split,
        ))
    return results


def latest_summary_step(handle: h5py.File) -> str:
    summary = handle.get("summary")
    if summary is None or not summary.keys():
        raise KeyError("missing summary steps")
    return max(summary.keys())


def restart_counter_continuity(
    continuous_artifact: Path,
    first_artifact: Path,
    second_artifact: Path,
) -> dict[str, bool] | None:
    """Check additive continuity for Layer-1 counters, or None when absent by design."""
    continuity: dict[str, bool] = {}
    with h5py.File(continuous_artifact, "r") as continuous_h5, \
            h5py.File(first_artifact, "r") as first_h5, \
            h5py.File(second_artifact, "r") as second_h5:
        if "summary" not in continuous_h5 and "summary" not in second_h5:
            return None
        try:
            final_step = latest_summary_step(continuous_h5)
            first_step = latest_summary_step(first_h5)
        except KeyError:
            return {path: False for path in RESTART_COUNTER_PATHS}
        for relative_path in RESTART_COUNTER_PATHS:
            try:
                continuous = np.asarray(
                    continuous_h5[f"summary/{final_step}/{relative_path}"][()]
                )
                first = np.asarray(first_h5[f"summary/{first_step}/{relative_path}"][()])
                second = np.asarray(second_h5[f"summary/{final_step}/{relative_path}"][()])
                continuity[relative_path] = bool(np.array_equal(first + second, continuous))
            except (KeyError, TypeError, ValueError):
                continuity[relative_path] = False
    return continuity



def delivery_isolation_row(
    *,
    baseline_binary: Path,
    candidate_binary: Path,
    baseline_digest_tool: Path | None,
    candidate_digest_tool: Path | None,
    workdir: Path,
    np: int = 1,
) -> dict[str, Any]:
    """Positive non-interference evidence for the post-#655 delivery divergence.

    With uptake_limit=none the archival and candidate images must remain bitwise
    identical, isolating the intentional delivery numerics correction as the sole
    divergence source in delivery-active fixtures.  Mandatory whenever postfix
    verification mode waives archival bitwise parity for a delivery-active fixture.
    """
    cfg = fixture_f1a()
    cfg["metabolism.uptake_limit"] = "none"
    # With uptake disabled the strict-zero reaction-clip closure gate trips on
    # denormal-scale clip noise (4e-20 mol) at step 3 in BOTH images identically.
    # The isolation test measures FP-numerics parity over the full 300 steps, so
    # the orthogonal closure gate is disabled exactly as fixture_f2a already does;
    # both binaries still execute the byte-identical config.
    cfg.pop("closure.enforce_reaction_clip", None)
    baseline = run_binary(
        baseline_binary,
        cfg,
        workdir / "baseline_uptake_none",
        np=np,
        digest_tool=baseline_digest_tool,
    )
    candidate = run_binary(
        candidate_binary,
        copy.deepcopy(cfg),
        workdir / "candidate_uptake_none",
        np=np,
        digest_tool=candidate_digest_tool,
    )
    return compare_pair(
        fixture="f1a_col01_cpu",
        label="f1a_uptake_none_delivery_isolation",
        baseline=baseline,
        candidate=candidate,
        expectation="exact state equality with delivery uptake disabled",
    )


def compare_restart_split(
    *,
    fixture: str,
    continuous: dict[str, Any],
    split: dict[str, Any],
) -> dict[str, Any]:
    continuous_artifact = continuous.get("artifact")
    split_artifact = split.get("artifact")
    first_artifact = split.get("first_artifact")
    digests_equal = False
    layer2_checkpoint_fixture = fixture.startswith(("f2b_", "f2c_"))
    continuity = (
        None
        if layer2_checkpoint_fixture
        else {path: False for path in RESTART_COUNTER_PATHS}
    )
    summary_included_digest_equal = None
    cpp_digests_equal = None
    cpp_summary_included_digest_equal = None
    if continuous_artifact and split_artifact:
        continuous_digest = canonical_hdf5_digest(
            Path(str(continuous_artifact)),
            RESTART_EXCLUDED_DATASET_BASENAMES,
            exclude_summary_groups=layer2_checkpoint_fixture,
        )
        split_digest = canonical_hdf5_digest(
            Path(str(split_artifact)),
            RESTART_EXCLUDED_DATASET_BASENAMES,
            exclude_summary_groups=layer2_checkpoint_fixture,
        )
        digests_equal = continuous_digest == split_digest
        digest_tool_value = continuous.get("cpp_digest_tool") or split.get("cpp_digest_tool")
        digest_tool = Path(str(digest_tool_value)) if digest_tool_value else None
        continuous_cpp_digest = cpp_hdf5_digest(
            Path(str(continuous_artifact)),
            digest_tool,
            exclude_summary_groups=layer2_checkpoint_fixture,
            excluded_basenames=RESTART_EXCLUDED_DATASET_BASENAMES,
        )
        split_cpp_digest = cpp_hdf5_digest(
            Path(str(split_artifact)),
            digest_tool,
            exclude_summary_groups=layer2_checkpoint_fixture,
            excluded_basenames=RESTART_EXCLUDED_DATASET_BASENAMES,
        )
        if continuous_cpp_digest is not None or split_cpp_digest is not None:
            cpp_digests_equal = (
                continuous_cpp_digest is not None
                and continuous_cpp_digest == split_cpp_digest
            )
        if layer2_checkpoint_fixture:
            summary_included_digest_equal = (
                canonical_hdf5_digest(
                    Path(str(continuous_artifact)), RESTART_EXCLUDED_DATASET_BASENAMES
                )
                == canonical_hdf5_digest(
                    Path(str(split_artifact)), RESTART_EXCLUDED_DATASET_BASENAMES
                )
            )
            if digest_tool is not None:
                cpp_summary_included_digest_equal = (
                    cpp_hdf5_digest(
                        Path(str(continuous_artifact)),
                        digest_tool,
                        excluded_basenames=RESTART_EXCLUDED_DATASET_BASENAMES,
                    )
                    == cpp_hdf5_digest(
                        Path(str(split_artifact)),
                        digest_tool,
                        excluded_basenames=RESTART_EXCLUDED_DATASET_BASENAMES,
                    )
                )
        if first_artifact:
            continuity = restart_counter_continuity(
                Path(str(continuous_artifact)),
                Path(str(first_artifact)),
                Path(str(split_artifact)),
            )
    else:
        continuous_digest = None
        split_digest = None
        continuous_cpp_digest = None
        split_cpp_digest = None
    counters_continuous = (
        all(continuity.values())
        if continuity is not None
        else layer2_checkpoint_fixture
    )
    passed = (
        continuous.get("returncode") == 0
        and split.get("returncode") == 0
        and digests_equal
        and cpp_digests_equal is True
        and counters_continuous
    )
    expectation = (
        "exact Layer-2 checkpoint physical state equality; nested live-slot "
        "derived summary groups are excluded because pre-existing interval/flux "
        "accounting is restart-window dependent, and Layer-1 cumulative-counter "
        "continuity is not applicable to this checkpoint schema"
        if layer2_checkpoint_fixture
        else "exact state equality outside documented non-checkpointed cumulative "
        "observability counters, plus exact additive counter continuity"
    )
    return {
        "fixture": fixture,
        "comparison": "candidate_continuous_vs_restart_split",
        "expectation": expectation,
        "pass": bool(passed),
        "baseline_returncode": continuous.get("returncode"),
        "candidate_returncode": split.get("returncode"),
        "baseline_digest": continuous_digest,
        "candidate_digest": split_digest,
        "digest_equal": bool(digests_equal),
        "baseline_cpp_digest": continuous_cpp_digest,
        "candidate_cpp_digest": split_cpp_digest,
        "cpp_digest_equal": cpp_digests_equal,
        "cpp_layer2_summary_included_digest_equal": cpp_summary_included_digest_equal,
        "restart_counter_continuity": continuity,
        "restart_counter_continuity_pass": bool(counters_continuous),
        "layer2_derived_summary_excluded": layer2_checkpoint_fixture,
        "layer2_summary_included_digest_equal": summary_included_digest_equal,
        "layer2_summary_scope_note": (
            "pre-existing restart-window-dependent interval/flux accounting; "
            "byte-identical on clean 5cef4d36 and not an implementation regression"
            if layer2_checkpoint_fixture else None
        ),
        "baseline_wall_s": continuous.get("wall_s"),
        "candidate_wall_s": split.get("wall_s"),
        "baseline_runner": continuous.get("runner"),
        "candidate_runner": split.get("runner"),
        "baseline_input_sha256": continuous.get("input_sha256"),
        "candidate_input_sha256": split.get("input_sha256"),
        "baseline_artifact": continuous.get("artifact"),
        "candidate_artifact": split.get("artifact"),
        "baseline_command": continuous.get("command"),
        "candidate_command": split.get("command"),
    }


def run_restart_split(
    binary: Path,
    cfg: dict[str, Any],
    root: Path,
    *,
    np: int,
    digest_tool: Path | None = None,
) -> dict[str, Any]:
    first = copy.deepcopy(cfg)
    dt = float(first.get("bio_dt", 60.0))
    full_time = float(first["total_time"])
    first["total_time"] = full_time / 2.0
    first_dir = root / "first_half"
    first_result = run_binary(binary, first, first_dir, np=np, digest_tool=digest_tool)
    if first_result["returncode"] != 0 or not first_result.get("artifact"):
        return {
            "returncode": first_result["returncode"],
            "digest": None,
            "wall_s": first_result.get("wall_s"),
            "first_artifact": first_result.get("artifact"),
        }
    second = copy.deepcopy(cfg)
    second["checkpoint_file"] = first_result["artifact"]
    second["checkpoint_step"] = f"step_{round((full_time / 2.0) / dt):06d}"
    second_dir = root / "second_half"
    result = run_binary(binary, second, second_dir, np=np, digest_tool=digest_tool)
    artifact = find_state_artifact(second_dir)
    result["first_artifact"] = first_result.get("artifact")
    if artifact is not None:
        result["artifact"] = str(artifact)
        result["digest"] = canonical_hdf5_digest(artifact)
    return result


def recompute_ledger_digests(
    ledger_path: Path,
    *,
    baseline_digest_tool: Path | None = None,
    candidate_digest_tool: Path | None = None,
) -> dict[str, Any]:
    ledger = json.loads(validate_input_path(ledger_path).read_text())
    for row in ledger.get("results", []):
        comparison = str(row.get("comparison", ""))
        for side in ("baseline", "candidate"):
            artifact = row.get(f"{side}_artifact")
            if artifact and Path(str(artifact)).exists():
                row[f"{side}_digest"] = canonical_hdf5_digest(Path(str(artifact)))
                digest_tool = (
                    candidate_digest_tool
                    if side == "candidate" or comparison.startswith("candidate_")
                    else baseline_digest_tool
                )
                row[f"{side}_cpp_digest"] = cpp_hdf5_digest(
                    Path(str(artifact)), digest_tool
                )
        if row.get("comparison") == "candidate_continuous_vs_restart_split":
            first_artifact = None
            candidate_artifact = row.get("candidate_artifact")
            if candidate_artifact:
                second_artifact = Path(str(candidate_artifact))
                split_root = second_artifact.parent.parent.parent
                first_checkpoint = split_root / "first_half" / "layer2_checkpoint.h5"
                first_files = sorted((split_root / "first_half" / "restart").glob("step_*.h5"))
                if first_checkpoint.exists():
                    first_artifact = str(first_checkpoint)
                elif first_files:
                    first_artifact = str(first_files[-1])
            continuous = {
                key.removeprefix("baseline_"): row.get(key)
                for key in (
                    "baseline_returncode", "baseline_digest", "baseline_wall_s",
                    "baseline_runner", "baseline_input_sha256", "baseline_artifact",
                    "baseline_command",
                )
            }
            split = {
                key.removeprefix("candidate_"): row.get(key)
                for key in (
                    "candidate_returncode", "candidate_digest", "candidate_wall_s",
                    "candidate_runner", "candidate_input_sha256", "candidate_artifact",
                    "candidate_command",
                )
            }
            split["first_artifact"] = first_artifact
            continuous["cpp_digest_tool"] = (
                str(candidate_digest_tool) if candidate_digest_tool is not None else None
            )
            split["cpp_digest_tool"] = continuous["cpp_digest_tool"]
            row.update(compare_restart_split(
                fixture=str(row.get("fixture")),
                continuous=continuous,
                split=split,
            ))
        elif str(row.get("expectation", "")).startswith("exact state equality"):
            row["digest_equal"] = row.get("baseline_digest") == row.get("candidate_digest")
            row["cpp_digest_equal"] = (
                row.get("baseline_cpp_digest") is not None
                and row.get("baseline_cpp_digest") == row.get("candidate_cpp_digest")
                if row.get("baseline_cpp_digest") is not None
                or row.get("candidate_cpp_digest") is not None
                else None
            )
            row["pass"] = bool(
                row.get("baseline_returncode") == 0
                and row.get("candidate_returncode") == 0
                and row["digest_equal"]
                and row["cpp_digest_equal"] is True
            )
        elif row.get("comparison") == "archival_image_vs_candidate_omitted":
            baseline_artifact = row.get("baseline_artifact")
            candidate_artifact = row.get("candidate_artifact")
            if baseline_artifact and candidate_artifact:
                row["canonical_differences"] = canonical_hdf5_differences(
                    Path(str(baseline_artifact)), Path(str(candidate_artifact))
                )
            row["pass"] = bool(
                row.get("baseline_returncode") == 0
                and row.get("candidate_returncode") == 0
            )
    if "execution_provenance" in ledger:
        merge_base_diff = merge_base_diff_metadata()
        provenance = ledger["execution_provenance"]
        for binary_key in ("baseline_binary", "candidate_binary"):
            binary_path_value = provenance.get(binary_key, {}).get("path")
            if binary_path_value and Path(str(binary_path_value)).exists():
                provenance[binary_key]["cmake"] = cmake_cache_summary(
                    Path(str(binary_path_value))
                )
        provenance["toolchain"] = toolchain_metadata()
        provenance["baseline_digest_tool"] = digest_tool_metadata(
            baseline_digest_tool
        )
        provenance["candidate_digest_tool"] = digest_tool_metadata(
            candidate_digest_tool
        )
        provenance["mpiexec"] = os.environ.get(
            "GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra"
        )
        provenance["host_mpi_environment"] = {
            key: os.environ.get(key)
            for key in ("HWLOC_XMLFILE", "HWLOC_COMPONENTS", "HWLOC_SYNTHETIC")
            if os.environ.get(key) is not None
        }
        provenance["merge_base_diff"] = merge_base_diff
        provenance["wave_f1_f4_source_diff"] = wave_f1_f4_source_diff_metadata(
            str(merge_base_diff["merge_base"])
        )
    scan = ledger.get("wave_f1_f4_manifest_scan", {})
    ledger["overall_pass"] = bool(ledger.get("results")) and all(
        row.get("pass") for row in ledger.get("results", [])
    ) and bool(scan.get("zero_new_keys", False))
    write_json(ledger_path, ledger)
    return ledger


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-binary", type=Path)
    parser.add_argument("--candidate-binary", type=Path)
    parser.add_argument("--reference-table", type=Path)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--ledger", type=Path)
    parser.add_argument("--recompute-ledger", type=Path)
    parser.add_argument("--mpi-np", type=int, default=1)
    parser.add_argument("--fixtures", default="all")
    parser.add_argument("--run-workers", type=int, default=1)
    parser.add_argument(
        "--postfix-verification-mode",
        action="store_true",
        help="waive legacy broken-motility/aligned-schema bitwise parity for the bounded post-fix L0 campaign",
    )
    parser.add_argument("--baseline-digest-tool", type=Path)
    parser.add_argument("--candidate-digest-tool", type=Path)
    parser.add_argument(
        "--archival-image",
        default=(
            "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm"
            "@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
        ),
        help="local archival image for supplemental artifact parity; use 'none' to record it unavailable",
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    if args.recompute_ledger is not None:
        ledger = recompute_ledger_digests(
            args.recompute_ledger,
            baseline_digest_tool=args.baseline_digest_tool,
            candidate_digest_tool=args.candidate_digest_tool,
        )
        print(json.dumps({"pass": ledger["overall_pass"], "ledger": str(args.recompute_ledger)}, indent=2))
        return 0 if ledger["overall_pass"] else 1
    missing = [
        name for name in (
            "baseline_binary", "candidate_binary", "reference_table", "workdir", "ledger"
        )
        if getattr(args, name) is None
    ]
    if missing:
        raise SystemExit(f"missing required arguments for execution: {missing}")
    reference_table = validate_input_path(args.reference_table)
    # Validate CLI-supplied executables once at the argument boundary, matching
    # the scan harness contract: downstream call sites receive only trusted,
    # rebuilt absolute paths.
    baseline_binary = validate_input_path(args.baseline_binary)
    candidate_binary = validate_input_path(args.candidate_binary)
    baseline_digest_tool = (
        validate_input_path(args.baseline_digest_tool) if args.baseline_digest_tool else None
    )
    candidate_digest_tool = (
        validate_input_path(args.candidate_digest_tool) if args.candidate_digest_tool else None
    )
    mpi_np = _validate_mpi_np(args.mpi_np)
    workdir = args.workdir.resolve()
    f2a_cfg = fixture_f2a()
    fixtures = {
        "f1a_col01_cpu": (fixture_f1a(), True, 1),
        "f1b_col04_cpu": (fixture_f1b(), True, 1),
        "f4a_cpu_control": (fixture_f4a_cpu(), True, 1),
        "f2a_crypt_healthy_s1_cpu_np1": (f2a_cfg, True, 1),
        "f2a_crypt_healthy_s1_cpu_np4": (copy.deepcopy(f2a_cfg), True, 4),
        "f2b_live_inherit_representative": (fixture_f2b(reference_table), True, 1),
        "f2c_pure_tabulated_producer_smoke": (fixture_f2c(reference_table, "cole2_producer"), True, 1),
        "f2c_pure_tabulated_kill_null_smoke": (fixture_f2c(reference_table, "kill_null"), True, 1),
    }
    selected = set(fixtures) if args.fixtures == "all" else {x.strip() for x in args.fixtures.split(",") if x.strip()}
    unknown = selected - set(fixtures)
    if unknown:
        raise SystemExit(f"unknown fixtures: {sorted(unknown)}")

    provenance = regression_provenance(
        baseline_binary=baseline_binary,
        candidate_binary=candidate_binary,
        archival_image=args.archival_image,
        baseline_digest_tool=baseline_digest_tool,
        candidate_digest_tool=candidate_digest_tool,
    )
    all_results: list[dict[str, Any]] = []
    started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    for name, (cfg, restart_split, fixture_np) in fixtures.items():
        if name not in selected:
            continue
        print(f"[exact-regression] running {name}", flush=True)
        all_results.extend(run_fixture(
            name,
            cfg,
            baseline_binary=baseline_binary,
            candidate_binary=candidate_binary,
            workdir=workdir,
            np=fixture_np if mpi_np == 1 else mpi_np,
            restart_split=restart_split,
            run_workers=args.run_workers,
            archival_image=(
                None if args.archival_image.lower() == "none"
                else args.archival_image
            ),
            baseline_digest_tool=baseline_digest_tool,
            candidate_digest_tool=candidate_digest_tool,
            postfix_verification_mode=args.postfix_verification_mode,
        ))
        write_json(args.ledger, ledger_document(
            all_results,
            started,
            cuda_pending=True,
            provenance=provenance,
        ))
        print(f"[exact-regression] completed {name}", flush=True)

    if args.postfix_verification_mode and "f1a_col01_cpu" in selected:
        # The delivery waiver in run_fixture is only sound with positive
        # non-interference evidence; every postfix-mode run that includes the
        # delivery-active f1a fixture must carry the isolation supplement.
        print("[exact-regression] running f1a delivery-isolation supplement", flush=True)
        all_results.append(delivery_isolation_row(
            baseline_binary=baseline_binary,
            candidate_binary=candidate_binary,
            baseline_digest_tool=baseline_digest_tool,
            candidate_digest_tool=candidate_digest_tool,
            workdir=workdir / "delivery_isolation",
            # f1a is a rank-1 fixture, but --mpi-np overrides every fixture's
            # rank count; the isolation evidence must use the same rank count
            # as the waived run it backs.
            np=1 if mpi_np == 1 else mpi_np,
        ))
        write_json(args.ledger, ledger_document(
            all_results,
            started,
            cuda_pending=True,
            provenance=provenance,
        ))

    ledger = ledger_document(
        all_results,
        started,
        cuda_pending=True,
        provenance=provenance,
    )
    write_json(args.ledger, ledger)
    print(json.dumps({"pass": ledger["overall_pass"], "ledger": str(args.ledger)}, indent=2))
    return 0 if ledger["overall_pass"] else 1


def sha256_file(path: Path) -> str:
    return hashlib.sha256(validate_input_path(path).read_bytes()).hexdigest()


def cmake_cache_summary(binary: Path) -> dict[str, Any]:
    cache = binary.parent / "CMakeCache.txt"
    out: dict[str, Any] = {"cmake_cache": str(cache), "present": cache.exists()}
    if not cache.exists():
        return out
    wanted = (
        "CMAKE_BUILD_TYPE",
        "CMAKE_CXX_COMPILER",
        "CMAKE_CXX_FLAGS",
        "CMAKE_CXX_FLAGS_RELEASE",
        "MPI_CXX_COMPILER",
        "GUTIBM_USE_MPI",
        "GUTIBM_USE_HDF5",
        "GUTIBM_USE_CUDA",
    )
    values: dict[str, str] = {}
    for line in cache.read_text(errors="replace").splitlines():
        for key in wanted:
            if line.startswith(f"{key}:"):
                values[key] = line.split("=", 1)[-1]
    out["values"] = values
    out["sha256"] = sha256_file(cache)
    return out


def toolchain_metadata() -> dict[str, Any]:
    def first_line(cmd: list[str], env: dict[str, str] | None = None) -> str:
        proc = subprocess.run(cmd, text=True, capture_output=True, check=False, env=env)
        if proc.stdout.splitlines():
            return proc.stdout.splitlines()[0]
        return proc.stderr.splitlines()[0] if proc.stderr.splitlines() else ""

    openmpi_env = os.environ.copy()
    openmpi_env["OMPI_CXX"] = "g++-13"
    mpich_env = os.environ.copy()
    mpich_env["MPICH_CXX"] = "g++-13"
    mpiexec = os.environ.get("GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra")
    return {
        "openmpi_cxx": first_line(["/usr/bin/mpicxx.openmpi", "-show"], env=openmpi_env),
        "openmpi_cxx_env": "OMPI_CXX=g++-13",
        "mpich_cxx": first_line(["/usr/bin/mpicxx.mpich", "-show"], env=mpich_env),
        "mpich_cxx_env": "MPICH_CXX=g++-13",
        "gxx_version": first_line(["g++-13", "--version"]),
        "mpiexec": mpiexec,
        "mpiexec_version": first_line([mpiexec, "--version"]),
    }


def merge_base_diff_metadata() -> dict[str, Any]:
    baseline = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
    merge_base = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "merge-base", "HEAD", "origin/main"],
        text=True,
        capture_output=True,
        check=True,
    ).stdout.strip()
    diff = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "diff",
            f"{baseline}..{merge_base}",
            "--",
            "src",
            "tests",
            "CMakeLists.txt",
        ],
        capture_output=True,
        check=True,
    ).stdout
    return {
        "command": (
            f"git diff {baseline}..{merge_base} -- "
            "src tests CMakeLists.txt"
        ),
        "merge_base": merge_base,
        "diff_sha256": hashlib.sha256(diff).hexdigest(),
        "diff_bytes": len(diff),
        "empty": len(diff) == 0,
    }


def wave_f1_f4_source_diff_metadata(merge_base: str) -> dict[str, Any]:
    diff = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "diff",
            merge_base,
            "--",
            "experiments/wave_f1",
            "experiments/wave_f4",
        ],
        capture_output=True,
        check=True,
    ).stdout
    return {
        "command": f"git diff {merge_base} -- experiments/wave_f1 experiments/wave_f4",
        "diff_sha256": hashlib.sha256(diff).hexdigest(),
        "diff_bytes": len(diff),
        "empty": len(diff) == 0,
    }


def digest_tool_metadata(tool: Path | None) -> dict[str, Any]:
    if tool is None:
        return {"present": False}
    harness_source = REPO_ROOT / "tests" / "exact_hdf5_digest.cpp"
    return {
        "present": True,
        "path": str(tool),
        "sha256": sha256_file(tool),
        "source_path": str(harness_source),
        "source_sha256": sha256_file(harness_source),
        "contract": (
            "test-only canonical raw-state HDF5 digest utility; per-agent rows "
            "sorted by serialized id, ragged genome arrays canonicalized, and "
            "embedded live-patch HDF5 images recursively digested"
        ),
    }


def regression_provenance(
    *,
    baseline_binary: Path,
    candidate_binary: Path,
    archival_image: str,
    baseline_digest_tool: Path | None = None,
    candidate_digest_tool: Path | None = None,
) -> dict[str, Any]:
    merge_base_diff = merge_base_diff_metadata()
    return {
        "baseline_binary": {
            "path": str(baseline_binary),
            "sha256": sha256_file(baseline_binary),
            "cmake": cmake_cache_summary(baseline_binary),
        },
        "candidate_binary": {
            "path": str(candidate_binary),
            "sha256": sha256_file(candidate_binary),
            "cmake": cmake_cache_summary(candidate_binary),
        },
        "baseline_digest_tool": digest_tool_metadata(baseline_digest_tool),
        "candidate_digest_tool": digest_tool_metadata(candidate_digest_tool),
        "merge_base_diff": merge_base_diff,
        "wave_f1_f4_source_diff": wave_f1_f4_source_diff_metadata(
            str(merge_base_diff["merge_base"])
        ),
        "archival_image": {
            "reference": archival_image,
            "digest": archival_image.rsplit("@", 1)[-1] if "@" in archival_image else None,
            "local_pull_authorized": True,
            "authorization": (
                "Benjamin explicitly approved a one-time archival-image pull "
                "after the harness reported the image absent locally"
            ),
        },
        "mpiexec": os.environ.get("GUTIBM_MPIEXEC", "/usr/bin/mpiexec.hydra"),
        "host_mpi_environment": {
            key: os.environ.get(key)
            for key in ("HWLOC_XMLFILE", "HWLOC_COMPONENTS", "HWLOC_SYNTHETIC")
            if os.environ.get(key) is not None
        },
        "toolchain": toolchain_metadata(),
        "docker_runner": {
            "entrypoint": "/usr/bin/mpiexec --oversubscribe -n <np> /opt/gutibm/gut_ibm input.json",
            "hwloc": "HWLOC_COMPONENTS=synthetic; HWLOC_SYNTHETIC=package:1 core:2 pu:1",
        },
    }


def ledger_document(
    results: list[dict[str, Any]],
    started_utc: str,
    *,
    cuda_pending: bool,
    provenance: dict[str, Any],
) -> dict[str, Any]:
    manifest_scan = wave_f1_f4_zero_key_scan()
    return {
        "schema": "wave_f2_pr636_exact_state_regression_v2",
        "started_utc": started_utc,
        "baseline_sha": "5cef4d3617f26aee4b050fcdf96b39324a9a55b6",
        "digest_contract": {
            "method": (
                "compiled test-only canonical raw-state HDF5 digest, cross-checked "
                "by the Python semantic diagnostic digest"
            ),
            "excluded_prefixes": list(EXCLUDED_HDF5_PREFIXES),
            "excluded_dataset_basenames": sorted(EXCLUDED_HDF5_DATASET_BASENAMES),
            "agent_ordering": (
                "per-agent fixed-width and ragged genome datasets sorted by serialized id "
                "before hashing; embedded live-patch sim_h5_bytes are recursively parsed "
                "as HDF5 rather than compared as container bytes"
            ),
            "restart_counter_contract": (
                "Layer-1 continuous/restart comparisons exclude the two documented "
                "non-checkpointed cumulative observability counters and require exact "
                "additive continuity; Layer-2 checkpoint fixtures compare canonical "
                "physical checkpoint state while excluding derived nested live-slot "
                "summary groups whose interval/flux accounting is restart-window "
                "dependent by pre-existing design (byte-identical on clean 5cef4d36)"
            ),
            "equality": "strict raw IEEE/integer/string state bytes after canonical ordering",
        },
        "cuda_f4a_fixture": {
            "status": "pending_pre_ecr_verification_no_local_cuda_driver" if cuda_pending else "executed",
            "waived": False,
        },
        "wave_f1_f4_manifest_scan": manifest_scan,
        "execution_provenance": provenance,
        "results": results,
        "overall_pass": bool(results) and all(r["pass"] for r in results) and manifest_scan["zero_new_keys"],
    }


if __name__ == "__main__":
    raise SystemExit(main())
