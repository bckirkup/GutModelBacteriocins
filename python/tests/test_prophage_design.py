"""Design-contract tests for the Spec 14 prophage harness."""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import pytest


def _load_module(filename: str, alias: str):
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "prophage_biocontainment" / filename
    sys.path.insert(0, str(script_path.parent))
    spec = importlib.util.spec_from_file_location(alias, script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sibling_modules = ("design", "prepare")
    prior_modules = {name: sys.modules.get(name) for name in sibling_modules}
    for name in sibling_modules:
        sys.modules.pop(name, None)
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(script_path.parent))
        for name, prior in prior_modules.items():
            if prior is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = prior
    return module


def _config(design, toxin_arm: str, physical_regime: str = "vitro"):
    return design.build_factorial_config(
        community="murine_monoxenic",
        physical_regime=physical_regime,
        b12_label="1pM",
        producer_state="inducible_lysogen",
        toxin_arm=toxin_arm,
        seed=20261211,
    )


def test_vitro_is_unjammed_chemostat_without_shipped_default_change() -> None:
    design = _load_module("design.py", "prophage_design_test")

    cfg, meta = _config(design, "null")

    assert cfg["culture.dilution_rate"] == pytest.approx(0.4 / 3600.0)
    assert cfg["carbon.boundary_conc"] == pytest.approx(1.0e-2)
    assert cfg["dysbiosis_threshold"] == pytest.approx(1.0e10)
    assert meta["physical_regime_modeling"] == "unjammed_chemostat_culture_dilution"


def test_vivo_uses_finite_carbon_feed_and_sparse_agent_frames() -> None:
    design = _load_module("design.py", "prophage_design_test")

    cfg, _meta = _config(design, "null", physical_regime="vivo")
    local_cfg, _local_meta = design.build_factorial_config(
        community="murine_monoxenic",
        physical_regime="vivo",
        b12_label="1pM",
        producer_state="inducible_lysogen",
        toxin_arm="null",
        seed=20261211,
        local_diagnostic=True,
    )

    assert cfg["carbon_z_gradient"] is False
    assert cfg["carbon.epithelial_boundary"] == "robin"
    assert cfg["carbon.epithelial_transfer_coeff"] == pytest.approx(1.3445e-7)
    assert cfg["hdf5"]["schedule"]["summary"] == 60
    assert cfg["hdf5"]["schedule"]["agents"] == 1440
    assert local_cfg["hdf5"]["schedule"]["agents"] == 10


def test_cole2_kill_null_is_damage_negative_carriage_matched_control() -> None:
    design = _load_module("design.py", "prophage_design_test")

    cfg, meta = _config(design, "cole2_kill_null")

    assert cfg["initial_strains"][0]["plasmids"] == ["ColE2"]
    assert cfg["kill_rate_colicin"] == pytest.approx(0.0)
    assert cfg["kill_rate_microcin"] == pytest.approx(0.0)
    assert cfg["sos_cross_induction_rate_per_occ"] == pytest.approx(0.0)
    assert cfg["prophage"]["nuclease_damage_weight"] == pytest.approx(0.0)
    assert meta["carriage_matched_kill_null"] is True
    assert meta["sublethal_dnase_probe"] is False
    assert meta["prophage_nuclease_damage_enabled"] is False


def test_sublethal_dnase_probe_is_distinct_from_true_kill_null() -> None:
    design = _load_module("design.py", "prophage_design_test")

    cfg, meta = _config(design, "cole2_sublethal_dnase")

    assert cfg["kill_rate_colicin"] == pytest.approx(0.0)
    assert cfg["sos_cross_induction_rate_per_occ"] == pytest.approx(0.0)
    assert cfg["prophage"]["nuclease_damage_weight"] == pytest.approx(1.0)
    assert meta["carriage_matched_kill_null"] is False
    assert meta["sublethal_dnase_probe"] is True
    assert meta["kill_null_scope"] != _config(design, "cole2_kill_null")[1]["kill_null_scope"]


def test_core_factorial_still_excludes_optional_probe_and_sizes_288_cells() -> None:
    design = _load_module("design.py", "prophage_design_test")

    assert "cole2_sublethal_dnase" in design.TOXIN_ARMS
    assert "cole2_sublethal_dnase" not in design.DEFAULT_FACTORIAL_TOXIN_ARMS
    cell_count = (
        len(["human_commensal", "murine_monoxenic"])
        * len(design.PHYSICAL_REGIMES)
        * len(design.B12_LEVELS)
        * len(design.PRODUCER_STATES)
        * len(design.DEFAULT_FACTORIAL_TOXIN_ARMS)
    )
    assert cell_count == 288


@pytest.mark.parametrize("key,value", [
    ("qssa.drift_envelope_policy", "warn"),
    ("closure.enforce_reaction_clip", 1),
    ("qssa.fmm_near_cutoff", 0.01),
])
def test_generators_reject_invalid_numerics(monkeypatch, key, value) -> None:
    design = _load_module("design.py", "prophage_design_test")
    monkeypatch.setitem(design.COMMON, key, value)
    with pytest.raises(ValueError, match=key):
        _config(design, "null")
    stress_name = next(iter(design.STRESS_BOUNDS))
    with pytest.raises(ValueError, match=key):
        design.build_stress_probe_config(stress_name=stress_name, seed=1)


def test_two_cell_canary_plan_has_paired_20_seed_cells() -> None:
    prepare = _load_module("prepare_canary.py", "prophage_prepare_canary_test")
    args = prepare.parse_args([])
    cells = prepare.canary_cells(args)
    planned = prepare.planned_arms(cells, args.seeds)

    assert len(args.seeds) == 20
    assert [cell["physical_regime"] for cell in cells] == ["vitro", "vivo"]
    assert cells[0]["toxin_arms"] == ["null", "cole2", "cole2_kill_null", "cole2_sublethal_dnase"]
    assert cells[1]["toxin_arms"] == ["null", "cole2", "cole2_kill_null"]
    assert len(planned) == 140
    for cell in cells:
        for toxin in cell["toxin_arms"]:
            seeds = {
                cfg["seed"] for _name, cfg, meta in planned
                if meta["physical_regime"] == cell["physical_regime"] and meta["toxin_arm"] == toxin
            }
            assert seeds == set(args.seeds)


def test_small_vivo_verification_is_bounded_and_paired() -> None:
    prepare = _load_module("prepare_canary.py", "prophage_prepare_canary_test")
    args = prepare.parse_args(["--small-vivo-verification"])
    cells = prepare.canary_cells(args)
    planned = prepare.planned_arms(cells, args.seeds)

    assert len(args.seeds) == 5
    assert [cell["physical_regime"] for cell in cells] == ["vivo"]
    assert cells[0]["toxin_arms"] == ["null", "cole2", "cole2_kill_null"]
    assert len(planned) == 15
    assert len({cfg["seed"] for _name, cfg, _meta in planned}) == 5
    prepare.validate_seed_list(args.seeds, small_vivo_verification=True)
    with pytest.raises(ValueError, match="at most 5"):
        prepare.validate_seed_list(list(range(6)), small_vivo_verification=True)


LOCKED_PIN_EXPECTATIONS = {
    "metabolism.yield_carbon": 3.18,
    "metabolism.acid_inhibition_enabled": False,
    "metabolism.acid_inhibition_Ki": 2.0,
    "layer3.reattach_p0": 5.0e-4,
    "layer2.bloom_factor": 100.0,
}
LEGACY_PIN_ALIASES = (
    "yield_carbon",
    "acid_inhibition_enabled",
    "acid_inhibition_Ki",
    "reattach_p0",
    "bloom_factor",
)


def assert_exact_locked_pins(cfg: dict, oxygen_preset: str) -> None:
    for key, expected in LOCKED_PIN_EXPECTATIONS.items():
        assert key in cfg
        if isinstance(expected, float):
            assert cfg[key] == pytest.approx(expected)
        else:
            assert cfg[key] == expected
    assert cfg["oxygen.preset"] == oxygen_preset
    for legacy in LEGACY_PIN_ALIASES:
        assert legacy not in cfg


def test_factorial_configs_pin_locked_physics_explicitly() -> None:
    design = _load_module("design.py", "prophage_design_test")
    vivo_cfg, _ = _config(design, "null", physical_regime="vivo")
    vitro_cfg, _ = _config(design, "null", physical_regime="vitro")
    stress_cfg, _ = design.build_stress_probe_config(
        stress_name=next(iter(design.STRESS_BOUNDS)), seed=20261211,
    )

    assert_exact_locked_pins(vivo_cfg, "tissue_robin_healthy_dtn")
    assert "oxygen.vbf_sink" not in vivo_cfg
    assert_exact_locked_pins(vitro_cfg, "o2_off")
    assert_exact_locked_pins(stress_cfg, "o2_off")


def test_generated_canary_input_json_has_100_percent_explicit_pins(tmp_path, monkeypatch) -> None:
    prepare = _load_module("prepare_canary.py", "prophage_prepare_canary_test")
    monkeypatch.chdir(tmp_path)
    args = prepare.parse_args([
        "--output-dir", "package",
        "--small-vivo-verification",
        "--seeds", "1", "2", "3",
    ])
    prepare.write_package(args)

    inputs = sorted(pathlib.Path("package/jobs").glob("*/input.json"))
    assert len(inputs) == 9
    import json
    for input_path in inputs:
        cfg = json.loads(input_path.read_text())
        assert_exact_locked_pins(cfg, "tissue_robin_healthy_dtn")
