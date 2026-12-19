"""Unit tests for shared fail-closed campaign_numerics wiring across Layer-2/3 drivers."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_module(name: str, rel_path: str):
    path = REPO_ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_campaign_numerics_pin_and_fail_closed_validation() -> None:
    cn = _load_module("campaign_numerics_mod", "experiments/campaign_numerics.py")

    cfg: dict[str, object] = {}
    pinned = cn.pin_and_validate_campaign_numerics(cfg, "unit_test")
    assert pinned["qssa.drift_envelope_policy"] == "auto"
    assert pinned["closure.enforce_reaction_clip"] is True
    assert float(pinned["qssa.fmm_near_cutoff"]) == pytest.approx(20.0e-6)

    # Explicit invalid policy must NOT be silently overwritten; must fail closed.
    bad_policy = {"qssa.drift_envelope_policy": "warn"}
    with pytest.raises(ValueError, match="drift_envelope_policy"):
        cn.pin_and_validate_campaign_numerics(bad_policy, "unit_test_bad_policy")

    # Explicit reaction clip False must fail closed.
    bad_clip = {"closure.enforce_reaction_clip": False}
    with pytest.raises(ValueError, match="enforce_reaction_clip"):
        cn.pin_and_validate_campaign_numerics(bad_clip, "unit_test_bad_clip")

    # Cutoff >= domain diagonal must fail closed.
    bad_cutoff = {"qssa.fmm_near_cutoff": 1.0}
    with pytest.raises(ValueError, match="fmm_near_cutoff"):
        cn.pin_and_validate_campaign_numerics(bad_cutoff, "unit_test_bad_cutoff")

    # Legacy Neumann O2 preset must fail closed for new campaigns.
    for bad_legacy in (
        {"oxygen.preset": "tissue_robin_healthy_legacy_neumann"},
        {"oxygen": {"preset": "tissue_robin_healthy_legacy_neumann"}},
        {"layer2.live_oxygen_preset": "tissue_robin_healthy_legacy_neumann"},
        {"layer2": {"live_oxygen_preset": "tissue_robin_healthy_legacy_neumann"}},
    ):
        with pytest.raises(ValueError, match="tissue_robin_healthy_legacy_neumann"):
            cn.pin_and_validate_campaign_numerics(bad_legacy, "unit_test_legacy_o2")


def test_layer23_drivers_emit_valid_campaign_numerics() -> None:
    cn = _load_module("campaign_numerics_check", "experiments/campaign_numerics.py")
    s13 = _load_module("s13_prepare", "experiments/spec13_occupancy_sensitivity/prepare.py")
    vpl = _load_module("vpl_mod", "experiments/advisory_cycle1_phase3/verify_phase3_locked.py")
    rps = _load_module("rps_mod", "experiments/advisory_cycle1_phase3/run_phase3_sweeps.py")
    hts = _load_module(
        "hts_mod",
        "experiments/host_transit_sensitivity/run_host_transit_sensitivity.py",
    )
    a12 = _load_module("a12_mod", "experiments/adv012_checks/run_adv012_checks.py")

    configs = [
        ("s13", s13.build_sensitivity_config("gradient", "p0_1p0x", 1.0, 1001)),
        ("vpl", vpl.build_host_cfg("human_mri", 20261211, "test")),
        ("rps_chain", rps.chain_base(20261201, "test")),
        ("rps_patch", rps.patch_base(20261201, Path("/tmp/test.h5"))),
        (
            "hts",
            hts.cfg_for(
                "human_reference_30h_fixed",
                20261201,
                hts.SCENARIOS["human_reference_30h_fixed"],
            ),
        ),
        ("a12_patch", a12.patch_base(20261201, "/tmp/test2.h5")),
        ("a12_chain", a12.chain_base(20261201, "test")),
    ]
    for label, cfg in configs:
        cn.validate_campaign_numerics(cfg, label)
