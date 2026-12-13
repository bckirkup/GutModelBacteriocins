"""Shared fail-closed checks for Cycle 3 simulation inputs."""

from __future__ import annotations

import math

DEFAULT_PATCH_DOMAIN_M: tuple[float, float, float] = (1.0e-3, 1.0e-3, 100.0e-6)
DEFAULT_CAMPAIGN_NUMERICS: dict[str, object] = {
    "qssa.drift_envelope_policy": "auto",
    "closure.enforce_reaction_clip": True,
    "qssa.fmm_near_cutoff": 20.0e-6,
}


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
    if cfg.get("closure.enforce_reaction_clip") is not True:
        raise ValueError(f"{campaign} requires closure.enforce_reaction_clip=true")
    if _is_non_live_layer3(cfg):
        disallowed = [
            k
            for k in ("qssa.drift_envelope_policy", "qssa.fmm_near_cutoff")
            if k in cfg
        ]
        if disallowed:
            raise ValueError(
                f"{campaign} non-live layer3 chain must not set live QSSA keys {disallowed}"
            )
        return
    policy = cfg.get("qssa.drift_envelope_policy")
    if policy not in ("auto", "error"):
        raise ValueError(
            f"{campaign} requires qssa.drift_envelope_policy in {{'auto', 'error'}}, got {policy!r}"
        )
    cutoff = _positive_number(cfg, "qssa.fmm_near_cutoff", campaign)
    diagonal = math.hypot(*(_positive_number(cfg, k, campaign) for k in
                            ("domain_x", "domain_y", "domain_z")))
    if not math.isfinite(diagonal) or cutoff >= diagonal:
        raise ValueError(
            f"{campaign} qssa.fmm_near_cutoff ({cutoff:g}) must be below the "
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
        cfg.setdefault("closure.enforce_reaction_clip", True)
    else:
        for key, default_val in DEFAULT_CAMPAIGN_NUMERICS.items():
            cfg.setdefault(key, default_val)
        for key, dim in zip(("domain_x", "domain_y", "domain_z"), default_domain):
            cfg.setdefault(key, float(dim))
    validate_campaign_numerics(cfg, campaign)
    return cfg
