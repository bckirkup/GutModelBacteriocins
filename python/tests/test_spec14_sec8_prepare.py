"""Unit tests for experiments/spec14_sec8/prepare.py (#464)."""
from __future__ import annotations

import importlib.util
import json
import pathlib
import subprocess
import sys

import pytest


@pytest.mark.parametrize("invalid_arg", ["binary", "output"])
def test_drift_canary_rejects_path_traversal(
    tmp_path: pathlib.Path, invalid_arg: str
) -> None:
    script = pathlib.Path(__file__).resolve().parents[2] / "experiments/cycle3_drift_canary.py"
    paths = {"binary": "missing-binary", "output": "canary-output"}
    paths[invalid_arg] = f"../{paths[invalid_arg]}"
    result = subprocess.run(
        [sys.executable, str(script), paths["binary"], paths["output"]],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert result.returncode != 0
    assert "path contains parent-directory traversal" in result.stderr
    assert not list(tmp_path.iterdir())


def test_drift_canary_rejects_output_outside_working_directory(tmp_path: pathlib.Path) -> None:
    script = pathlib.Path(__file__).resolve().parents[2] / "experiments/cycle3_drift_canary.py"
    workdir = tmp_path / "work"
    workdir.mkdir()
    output = tmp_path / "canary-output"
    result = subprocess.run(
        [sys.executable, str(script), sys.executable, str(output)],
        cwd=workdir, capture_output=True, text=True, check=False,
    )
    assert result.returncode != 0
    assert "output path must resolve under the working directory" in result.stderr
    assert not output.exists()


def _load_prepare_module():
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_path = repo_root / "experiments" / "spec14_sec8" / "prepare.py"
    spec = importlib.util.spec_from_file_location("spec14_sec8_prepare", script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _load_workstream2_module():
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    script_dir = repo_root / "experiments" / "spec14_sec8"
    sys.path.insert(0, str(script_dir))
    try:
        script_path = script_dir / "prepare_workstream2.py"
        spec = importlib.util.spec_from_file_location("spec14_sec8_prepare_workstream2", script_path)
        assert spec is not None
        assert spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.pop(0)


def test_prepare_generates_carriage_matched_and_non_btub_controls(
    tmp_path: pathlib.Path,
) -> None:
    prepare = _load_prepare_module()
    expected_treatments = {
        "producer",
        "null",
        "kill_null",
        "immunity_null",
        "colIa_producer",
        "colIa_kill_null",
        "colB_producer",
        "colB_kill_null",
    }
    assert expected_treatments.issubset(set(prepare.TREATMENTS.keys()))

    prepare.main(["--output-dir", str(tmp_path), "--conditions", "vitro"])

    for treatment in expected_treatments:
        arm_file = tmp_path / f"vitro_{treatment}_s{prepare.SEEDS[0]}" / "input.json"
        assert arm_file.is_file()
        cfg = json.loads(arm_file.read_text())
        assert cfg["qssa.drift_envelope_policy"] == "auto"
        assert cfg["closure.enforce_reaction_clip"] is True
        assert cfg["closure.reaction_clip_tolerance_fraction"] == pytest.approx(0.0)
        assert cfg["qssa.use_fmm"] is True
        assert cfg["qssa.fmm_theta"] == pytest.approx(0.3)
        assert cfg["qssa.fmm_expansion_order"] == 2
        assert cfg["qssa.fmm_near_cutoff"] == pytest.approx(20e-6)
        assert "use_fmm" not in cfg
        assert "fmm_theta" not in cfg
        assert "toxin_cutoff" not in cfg
        strains = cfg["initial_strains"]
        assert len(strains) == 2

        if treatment == "producer":
            assert strains[0]["plasmids"] == ["ColE2"]
            assert strains[1]["plasmids"] == []
        elif treatment == "null":
            assert strains[0]["plasmids"] == []
            assert strains[1]["plasmids"] == []
        elif treatment == "kill_null":
            assert strains[0]["plasmids"] == ["ColE2"]
            assert strains[1]["plasmids"] == []
            assert cfg["kill_rate_colicin"] == pytest.approx(0.0)
            assert cfg["kill_rate_microcin"] == pytest.approx(0.0)
            assert cfg["sos_cross_induction_rate_per_occ"] == pytest.approx(0.0)
        elif treatment == "immunity_null":
            assert strains[0]["plasmids"] == ["ColE2"]
            assert strains[1]["plasmids"] == ["ColE2"]
        elif treatment.startswith("colIa"):
            assert strains[0]["plasmids"] == ["ColIa"]
            assert "ColE1" not in strains[0]["plasmids"]
        elif treatment.startswith("colB"):
            assert strains[0]["plasmids"] == ["ColB"]
            assert "ColE1" not in strains[0]["plasmids"]


def test_prepare_decoupling_cli_flags(tmp_path: pathlib.Path) -> None:
    prepare = _load_prepare_module()
    prepare.main([
        "--output-dir", str(tmp_path),
        "--conditions", "vitro",
        "--treatments", "producer", "kill_null",
        "--no-b12-growth-essential",
        "--btub-competitor-conc", "1e-6",
        "--b12-free-fraction", "0.05",
    ])
    arm_file = tmp_path / f"vitro_producer_s{prepare.SEEDS[0]}" / "input.json"
    cfg = json.loads(arm_file.read_text())
    assert cfg["metabolism.b12_growth_essential"] is False
    assert cfg["receptor.btub_competitor_conc"] == pytest.approx(1.0e-6)
    assert cfg["receptor.b12_free_fraction"] == pytest.approx(0.05)


def test_chemostat_and_workstream2_controls(tmp_path: pathlib.Path) -> None:
    prepare = _load_prepare_module()
    assert "vitro_chemostat" in prepare.CONDITIONS
    cfg = prepare.build_arm_config(
        "vitro_chemostat", "colIa_producer", 123,
        b12_growth_essential=False, b12_free_fraction=0.1,
        corrinoid_analog_kd_ratio=4.5, iron_conc=1e-8,
        plasmid_cost_per_locus=0.003, sos_mode="nutrient_hetero60",
    )
    assert cfg["culture.dilution_rate"] == pytest.approx(0.4 / 3600.0)
    assert cfg["carbon.boundary_conc"] == pytest.approx(5.0e-3)
    assert cfg["receptor.corrinoid_analog_kd_ratio"] == pytest.approx(4.5)
    assert cfg["iron.initial_conc"] == pytest.approx(1e-8)
    assert cfg["iron.boundary_conc"] == pytest.approx(1e-8)
    assert cfg["metabolism.plasmid_cost_per_locus"] == pytest.approx(0.003)
    assert cfg["bacteriocin.sos_lysis_delay_mean_s"] == pytest.approx(3600.0)
    assert cfg["bacteriocin.sos_lysis_delay_cv"] == pytest.approx(0.5)
    assert cfg["bacteriocin.sos_growth_gate_exponent"] == pytest.approx(1.0)
    prepare.validate_campaign_config(cfg)


def test_preflight_rejects_legacy_numerics() -> None:
    prepare = _load_prepare_module()
    cfg = prepare.build_arm_config("vitro", "producer", 123)
    for key, value in [
        ("qssa.drift_envelope_policy", "warn"),
        ("closure.enforce_reaction_clip", False),
        ("qssa.use_fmm", False),
        ("qssa.fmm_near_cutoff", 2.0e-4),
        ("qssa.fmm_near_cutoff", float("nan")),
        ("qssa.fmm_near_cutoff", True),
        ("domain_z", float("inf")),
    ]:
        bad = dict(cfg)
        bad[key] = value
        with pytest.raises(ValueError, match="Spec 14 campaign"):
            prepare.validate_campaign_config(bad)


def test_workstream2_carbon_feed_override(tmp_path: pathlib.Path) -> None:
    workstream = _load_workstream2_module()
    workstream.main([
        "--output-dir", str(tmp_path), "--seeds", "123",
        "--treatments", "producer", "--carbon-feed", "0.01",
        "--effective-b12", "3e-6",
    ])
    arms = list(tmp_path.iterdir())
    assert len(arms) == 1
    assert "cfeed0.01" in arms[0].name
    cfg = json.loads((arms[0] / "input.json").read_text())
    assert cfg["carbon.boundary_conc"] == pytest.approx(0.01)
    assert cfg["receptor.corrinoid_analog_kd_ratio"] == pytest.approx(44.3e-6 * 0.1 / 3e-6)
    assert cfg["_workstream2"]["carbon_feed_mol_m3"] == pytest.approx(0.01)


def test_workstream2_low_iron_preset_is_growth_permissive_dose(tmp_path: pathlib.Path) -> None:
    workstream = _load_workstream2_module()
    assert workstream.LOW_IRON == pytest.approx(5.0e-5)
    workstream.main([
        "--output-dir", str(tmp_path), "--seeds", "123",
        "--treatments", "colB_producer", "--iron-mode", "low",
    ])
    arms = list(tmp_path.iterdir())
    assert len(arms) == 1
    assert "lowfe5e-05" in arms[0].name
    cfg = json.loads((arms[0] / "input.json").read_text())
    assert cfg["iron.initial_conc"] == pytest.approx(workstream.LOW_IRON)
    assert cfg["iron.boundary_conc"] == pytest.approx(workstream.LOW_IRON)
    assert cfg["_workstream2"]["iron_mode"] == "low"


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


def test_spec14_generated_json_pins_locked_physics_explicitly(tmp_path: pathlib.Path) -> None:
    prepare = _load_prepare_module()
    prepare.main([
        "--output-dir", str(tmp_path),
        "--conditions", "vitro", "vivo",
        "--treatments", "producer",
    ])
    inputs = sorted(tmp_path.glob("*/input.json"))
    assert len(inputs) == 2 * len(prepare.SEEDS)
    for input_path in inputs:
        cfg = json.loads(input_path.read_text())
        expected_oxygen = "tissue_robin_healthy_dtn" if input_path.parent.name.startswith("vivo_") else "o2_off"
        assert_exact_locked_pins(cfg, expected_oxygen)


def test_workstream2_generated_json_pins_locked_physics_explicitly(tmp_path: pathlib.Path) -> None:
    workstream = _load_workstream2_module()
    workstream.main([
        "--output-dir", str(tmp_path), "--seeds", "123",
        "--treatments", "producer",
    ])
    inputs = sorted(tmp_path.glob("*/input.json"))
    assert len(inputs) == 1
    cfg = json.loads(inputs[0].read_text())
    assert_exact_locked_pins(cfg, "o2_off")
