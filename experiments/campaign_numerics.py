"""Shared fail-closed checks for Cycle 3 simulation inputs."""

import math


def _positive_number(cfg: dict, key: str, campaign: str) -> float:
    value = cfg.get(key)
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{campaign} requires a finite positive {key}, got {value!r}")
    return float(value)


def validate_campaign_numerics(cfg: dict, campaign: str) -> None:
    policy = cfg.get("qssa.drift_envelope_policy")
    if policy not in ("auto", "error"):
        raise ValueError(
            f"{campaign} requires qssa.drift_envelope_policy in {{'auto', 'error'}}, got {policy!r}"
        )
    if cfg.get("closure.enforce_reaction_clip") is not True:
        raise ValueError(f"{campaign} requires closure.enforce_reaction_clip=true")
    cutoff = _positive_number(cfg, "qssa.fmm_near_cutoff", campaign)
    diagonal = math.hypot(*(_positive_number(cfg, k, campaign) for k in
                            ("domain_x", "domain_y", "domain_z")))
    if not math.isfinite(diagonal) or cutoff >= diagonal:
        raise ValueError(
            f"{campaign} qssa.fmm_near_cutoff ({cutoff:g}) must be below the "
            f"finite domain diagonal ({diagonal:g})"
        )
