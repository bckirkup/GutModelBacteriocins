"""Shared explicit locked-physics pins for generated experiment JSON inputs."""
from __future__ import annotations

import math
from typing import Any

LOCKED_PHYSICS_PINS: dict[str, Any] = {
    "metabolism.yield_carbon": 3.18,
    "metabolism.acid_inhibition_enabled": False,
    "metabolism.acid_inhibition_Ki": 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
}

VIVO_OXYGEN_PRESET = "tissue_robin_healthy_dtn"
VITRO_OXYGEN_PRESET = "o2_off"
OXYGEN_PRESET_KEY = "oxygen.preset"


def apply_locked_physics_pins(cfg: dict[str, Any], *, physical_regime: str) -> None:
    cfg.update(LOCKED_PHYSICS_PINS)
    if physical_regime == "vivo":
        cfg[OXYGEN_PRESET_KEY] = VIVO_OXYGEN_PRESET
        # The mechanistic monoxenic templates zero VBF continuum coefficients.
        # The healthy DtN Robin preset's oxygen sink is not only modeled-VBF uptake:
        # it is the effective epithelial/mucosal scavenging aggregate required
        # for the canonical attenuation envelope, so a zero template override
        # must not silently defeat the named preset.
        inherited_sink = cfg.get("oxygen.vbf_sink")
        if isinstance(inherited_sink, (int, float)) and math.isclose(float(inherited_sink), 0.0, rel_tol=0.0, abs_tol=1e-15):
            del cfg["oxygen.vbf_sink"]
    elif physical_regime in {"vitro", "vitro_chemostat", "stress_probe"}:
        cfg[OXYGEN_PRESET_KEY] = VITRO_OXYGEN_PRESET
    else:
        raise ValueError(f"unknown physical regime for oxygen pinning: {physical_regime}")


def missing_or_mismatched_pins(cfg: dict[str, Any], *, physical_regime: str) -> dict[str, dict[str, Any]]:
    expected = dict(LOCKED_PHYSICS_PINS)
    expected[OXYGEN_PRESET_KEY] = VIVO_OXYGEN_PRESET if physical_regime == "vivo" else VITRO_OXYGEN_PRESET
    problems = {}
    for key, value in expected.items():
        if key not in cfg:
            problems[key] = {"expected": value, "actual": "missing"}
            continue
        actual = cfg[key]
        if type(value) is float or type(actual) is float:
            matches = type(actual) is type(value) and math.isclose(
                float(actual), float(value), rel_tol=0.0, abs_tol=0.0,
            )
        else:
            matches = bool(actual == value)
        if not matches:
            problems[key] = {"expected": value, "actual": actual}
    return problems


def validate_locked_physics_pins(cfg: dict[str, Any], *, physical_regime: str) -> None:
    problems = missing_or_mismatched_pins(cfg, physical_regime=physical_regime)
    if problems:
        raise ValueError(f"generated config does not explicitly match locked physics pins: {problems}")
