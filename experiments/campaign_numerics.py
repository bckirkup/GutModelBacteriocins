"""Shared fail-closed checks for Cycle 3 simulation inputs."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
from gut_ibm_tools.hdf5_reader import normalize_scalar_array

DRIFT_ENVELOPE_KEY = "qssa.drift_envelope_policy"
REACTION_CLIP_KEY = "closure.enforce_reaction_clip"
FMM_CUTOFF_KEY = "qssa.fmm_near_cutoff"
LEGACY_NEUMANN_OXYGEN_PRESET = "tissue_robin_healthy_legacy_neumann"
LEGACY_NEUMANN_OXYGEN_PRESETS: frozenset[str] = frozenset(
    {
        LEGACY_NEUMANN_OXYGEN_PRESET,
        "tissue_robin_healthy",
        "tissue_robin_healthy_150um",
        "tissue_robin_inflamed",
    }
)

STRICT_ZERO_CLIP_SPECIES: frozenset[str] = frozenset(
    {
        "oxygen",
        "carbon",
        "carbon2",
        "siderophore",
        "iron",
        "ferric_enterobactin",
    }
)
VIRION_SPECIES = "virion"
SPECIES_SCALE_FLOOR = 1.0e-18
SCALE_CHANNEL_DATASETS: tuple[str, ...] = (
    "boundary_cumulative",
    "gradient_source_cumulative",
    "vbf_source_cumulative",
    "vbf_sink_cumulative",
    "agent_uptake_cumulative",
    "uptake_demand_cumulative",
    "maintenance_cumulative",
)

DEFAULT_PATCH_DOMAIN_M: tuple[float, float, float] = (1.0e-3, 1.0e-3, 100.0e-6)
DEFAULT_CAMPAIGN_NUMERICS: dict[str, object] = {
    DRIFT_ENVELOPE_KEY: "auto",
    REACTION_CLIP_KEY: True,
    FMM_CUTOFF_KEY: 20.0e-6,
}


def _reject_legacy_oxygen_preset(cfg: dict, campaign: str) -> None:
    presets: list[tuple[str, object]] = [
        ("oxygen.preset", cfg.get("oxygen.preset")),
        ("oxygen_preset", cfg.get("oxygen_preset")),
        ("layer2.live_oxygen_preset", cfg.get("layer2.live_oxygen_preset")),
    ]
    oxygen = cfg.get("oxygen")
    if isinstance(oxygen, dict):
        presets.append(("oxygen.preset", oxygen.get("preset")))
    layer2 = cfg.get("layer2")
    if isinstance(layer2, dict):
        presets.append(("layer2.live_oxygen_preset", layer2.get("live_oxygen_preset")))
    for key, val in presets:
        if isinstance(val, str) and val in LEGACY_NEUMANN_OXYGEN_PRESETS:
            raise ValueError(
                f"{campaign} rejects legacy Neumann {key}={val!r} for new campaigns; "
                "use a matched DtN preset such as 'tissue_robin_healthy_dtn'"
            )


def _positive_number(cfg: dict, key: str, campaign: str) -> float:
    value = cfg.get(key)
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{campaign} requires a finite positive {key}, got {value!r}")
    return float(value)


def _is_non_live_layer3(cfg: dict) -> bool:
    l3 = cfg.get("layer3")
    if not isinstance(l3, dict) or not bool(l3.get("enabled", False)):
        return False
    return not bool(l3.get("live_patches", False))


def validate_campaign_numerics(cfg: dict, campaign: str) -> None:
    _reject_legacy_oxygen_preset(cfg, campaign)
    if cfg.get(REACTION_CLIP_KEY) is not True:
        raise ValueError(f"{campaign} requires {REACTION_CLIP_KEY}=true")
    if _is_non_live_layer3(cfg):
        disallowed = [
            k for k in (DRIFT_ENVELOPE_KEY, FMM_CUTOFF_KEY) if k in cfg
        ]
        if disallowed:
            raise ValueError(
                f"{campaign} non-live layer3 chain must not set live QSSA keys {disallowed}"
            )
        return
    policy = cfg.get(DRIFT_ENVELOPE_KEY)
    if policy not in ("auto", "error"):
        raise ValueError(
            f"{campaign} requires {DRIFT_ENVELOPE_KEY} in {{'auto', 'error'}}, got {policy!r}"
        )
    cutoff = _positive_number(cfg, FMM_CUTOFF_KEY, campaign)
    diagonal = math.hypot(*(_positive_number(cfg, k, campaign) for k in
                            ("domain_x", "domain_y", "domain_z")))
    if not math.isfinite(diagonal) or cutoff >= diagonal:
        raise ValueError(
            f"{campaign} {FMM_CUTOFF_KEY} ({cutoff:g}) must be below the "
            f"finite domain diagonal ({diagonal:g})"
        )


def pin_and_validate_campaign_numerics(
    cfg: dict,
    campaign: str,
    *,
    default_domain: tuple[float, float, float] = DEFAULT_PATCH_DOMAIN_M,
) -> dict:
    """Pin Cycle-3 numerics defaults when absent and fail-closed validate."""
    if _is_non_live_layer3(cfg):
        cfg.setdefault(REACTION_CLIP_KEY, True)
    else:
        for key, default_val in DEFAULT_CAMPAIGN_NUMERICS.items():
            cfg.setdefault(key, default_val)
        for key, dim in zip(("domain_x", "domain_y", "domain_z"), default_domain):
            cfg.setdefault(key, float(dim))
    validate_campaign_numerics(cfg, campaign)
    return cfg


def _summary_step_sort_key(name: str) -> tuple[int, str]:
    suffix = name.removeprefix("step_")
    if suffix.isdigit():
        return (int(suffix), name)
    return (-1, name)


def _decode_species_names(raw: Any) -> list[str]:
    names: list[str] = []
    for item in raw:
        if isinstance(item, (bytes, bytearray)):
            names.append(bytes(item).split(b"\x00", 1)[0].decode("utf-8"))
        elif isinstance(item, str):
            names.append(item.split("\x00", 1)[0])
        elif hasattr(item, "ndim") and item.ndim >= 1:
            names.append(
                bytes(int(c) & 0xFF for c in item.ravel())
                .split(b"\x00", 1)[0]
                .decode("utf-8")
            )
        else:
            names.append(str(item).split("\x00", 1)[0])
    return names


def _check_negative_o2_excursions(handle: Any, summary_group: Any, flux_group: Any) -> None:
    containers = [
        ("root", handle),
        ("run_provenance", handle.get("run_provenance")),
        ("summary", summary_group),
        ("summary/chem", summary_group.get("chem")),
        ("summary/nutrient_flux", flux_group),
    ]
    for label, container in containers:
        if container is None or "negative_o2_excursions" not in container:
            continue
        val = float(normalize_scalar_array(np.array(container["negative_o2_excursions"])))
        if not math.isfinite(val) or val > 0.0 or val < 0.0:
            raise ValueError(
                f"{label}/negative_o2_excursions must be 0, got {val!r}"
            )


def _latest_flux_summary_group(handle: Any) -> tuple[str, Any, Any]:
    if "summary" not in handle:
        raise ValueError("HDF5 missing /summary group")
    summary = handle["summary"]
    names = sorted(summary.keys(), key=_summary_step_sort_key)
    for name in reversed(names):
        group = summary[name]
        if "nutrient_flux" in group:
            return name, group, group["nutrient_flux"]
    raise ValueError("HDF5 has no /summary/<step>/nutrient_flux group")


def _extract_virion_released_cumulative(summary_group: Any) -> float:
    if "events" not in summary_group:
        return 0.0
    events = summary_group["events"]
    if "cumulative_virions_released" not in events:
        return 0.0
    val = float(normalize_scalar_array(np.array(events["cumulative_virions_released"])))
    return val if math.isfinite(val) and val > 0.0 else 0.0


def validate_hdf5_species_conservation(
    h5_path: str | Path,
    max_clip_ratio: float = 1.0e-4,
) -> dict[str, Any]:
    """Fail-closed all-species reaction-clip and O2 excursion check on an HDF5 output."""
    if not math.isfinite(max_clip_ratio) or max_clip_ratio < 0.0:
        raise ValueError(
            f"max_clip_ratio must be finite and nonnegative, got {max_clip_ratio!r}"
        )
    import h5py

    path = Path(h5_path)
    with h5py.File(path, "r") as handle:
        step_name, summary_group, flux = _latest_flux_summary_group(handle)
        _check_negative_o2_excursions(handle, summary_group, flux)

        if "reaction_clip_cumulative" not in flux:
            raise ValueError(
                f"{path}: missing nutrient_flux/reaction_clip_cumulative"
            )
        missing_required = [
            key
            for key in ("boundary_cumulative", "gradient_source_cumulative")
            if key not in flux
        ]
        if (
            "agent_uptake_cumulative" not in flux
            and "uptake_demand_cumulative" not in flux
        ):
            missing_required.append(
                "agent_uptake_cumulative|uptake_demand_cumulative"
            )
        if missing_required:
            raise ValueError(
                f"{path}: missing required nutrient_flux datasets {missing_required}"
            )

        clip_cum = [float(x) for x in flux["reaction_clip_cumulative"][()]]
        species_names = (
            _decode_species_names(flux["species_names"][()])
            if "species_names" in flux
            else [f"species_{i}" for i in range(len(clip_cum))]
        )
        channels = {
            name: [float(x) for x in flux[name][()]]
            for name in SCALE_CHANNEL_DATASETS
            if name in flux
        }
        virion_released = _extract_virion_released_cumulative(summary_group)

    violations: list[str] = []
    species_report: dict[str, dict[str, Any]] = {}
    for idx, raw_clip in enumerate(clip_cum):
        name = species_names[idx] if idx < len(species_names) else f"species_{idx}"
        abs_clip = abs(raw_clip)
        if not math.isfinite(abs_clip):
            violations.append(f"{name}: non-finite reaction_clip_cumulative={raw_clip!r}")
            continue
        if name in STRICT_ZERO_CLIP_SPECIES or name == VIRION_SPECIES:
            scale = max(virion_released, 1.0) if name == VIRION_SPECIES else None
            species_report[name] = {
                "rule": "strict_zero",
                "abs_clip": abs_clip,
                "scale": scale,
                "ratio": (abs_clip / scale) if scale is not None else None,
            }
            if abs_clip > 0.0:
                violations.append(
                    f"{name}: strict-zero species has reaction_clip_cumulative={abs_clip:.6e}"
                )
            continue

        channel_vals = [
            abs(vals[idx])
            for vals in channels.values()
            if idx < len(vals) and math.isfinite(vals[idx])
        ]
        scale_s = max(channel_vals + [SPECIES_SCALE_FLOOR])
        ratio = None if scale_s <= SPECIES_SCALE_FLOOR else abs_clip / scale_s
        species_report[name] = {
            "rule": "relative_to_scale",
            "abs_clip": abs_clip,
            "scale": scale_s,
            "ratio": ratio,
        }
        if scale_s <= SPECIES_SCALE_FLOOR:
            if abs_clip > 0.0:
                violations.append(
                    f"{name}: zero-flux species (scale={scale_s:.3e}) has reaction_clip_cumulative={abs_clip:.6e}"
                )
        elif ratio is not None and ratio > max_clip_ratio:
            violations.append(
                f"{name}: clip/scale ratio {ratio:.6e} exceeds max_clip_ratio={max_clip_ratio:.6e} "
                f"(clip={abs_clip:.6e}, scale={scale_s:.6e})"
            )

    if violations:
        raise ValueError(
            f"{path} ({step_name}) failed all-species conservation gate: "
            + "; ".join(violations)
        )
    return {
        "path": str(path),
        "step": step_name,
        "species_count": len(clip_cum),
        "max_clip_ratio": max_clip_ratio,
        "species": species_report,
    }
