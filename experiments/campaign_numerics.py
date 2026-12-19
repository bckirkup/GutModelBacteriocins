"""Shared fail-closed checks for Cycle 3 simulation inputs."""

from __future__ import annotations

import math

DRIFT_ENVELOPE_KEY = "qssa.drift_envelope_policy"
REACTION_CLIP_KEY = "closure.enforce_reaction_clip"
FMM_CUTOFF_KEY = "qssa.fmm_near_cutoff"
LEGACY_NEUMANN_OXYGEN_PRESET = "tissue_robin_healthy_legacy_neumann"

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
        if val == LEGACY_NEUMANN_OXYGEN_PRESET:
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
