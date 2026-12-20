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

    # Every legacy Neumann alias exported by src/io/oxygen_presets.h is blocked.
    for legacy_alias in (
        "tissue_robin_healthy_legacy_neumann",
        "tissue_robin_healthy",
        "tissue_robin_healthy_150um",
        "tissue_robin_inflamed",
    ):
        with pytest.raises(ValueError, match=legacy_alias):
            cn.pin_and_validate_campaign_numerics(
                {"oxygen.preset": legacy_alias},
                f"unit_test_legacy_o2_{legacy_alias}",
            )

    # The three matched DtN successors remain admissible campaign presets.
    for dtn_alias in (
        "tissue_robin_healthy_dtn",
        "tissue_robin_antibiotic_dtn",
        "tissue_robin_inflamed_dtn",
    ):
        cn.pin_and_validate_campaign_numerics(
            {"oxygen.preset": dtn_alias},
            f"unit_test_dtn_o2_{dtn_alias}",
        )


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


def _write_conservation_h5(
    path: Path,
    species_names: list[str],
    clips: list[float],
    *,
    boundary: list[float] | None = None,
    gradient: list[float] | None = None,
    agent_uptake: list[float] | None = None,
    maintenance: list[float] | None = None,
    negative_o2_excursions: int | None = None,
    include_required_channels: bool = True,
) -> Path:
    import h5py

    n = len(species_names)
    with h5py.File(path, "w") as handle:
        step = handle.create_group("summary/step_000010")
        flux = step.create_group("nutrient_flux")
        flux.create_dataset("species_names", data=[s.encode("utf-8") for s in species_names])
        flux.create_dataset("reaction_clip_cumulative", data=clips)
        if include_required_channels:
            flux.create_dataset(
                "boundary_cumulative",
                data=boundary if boundary is not None else [0.0] * n,
            )
            flux.create_dataset(
                "gradient_source_cumulative",
                data=gradient if gradient is not None else [0.0] * n,
            )
            flux.create_dataset(
                "agent_uptake_cumulative",
                data=agent_uptake if agent_uptake is not None else [0.0] * n,
            )
            if maintenance is not None:
                flux.create_dataset("maintenance_cumulative", data=maintenance)
        if negative_o2_excursions is not None:
            chem = step.create_group("chem")
            chem.create_dataset("negative_o2_excursions", data=negative_o2_excursions)
    return path


def test_validate_hdf5_species_conservation_passes_and_fails_closed(tmp_path: Path) -> None:
    cn = _load_module("campaign_numerics_h5", "experiments/campaign_numerics.py")
    species = [
        "oxygen",
        "carbon",
        "carbon2",
        "siderophore",
        "iron",
        "ferric_enterobactin",
        "virion",
        "acetate",
        "b12",
    ]
    n = len(species)

    # Clean pass: all strict-zero + virion are 0.0, acetate has clip/scale = 5e-5 <= 1e-4, b12 has 0 clip.
    clean = _write_conservation_h5(
        tmp_path / "clean.h5",
        species,
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0e-7, 0.0],
        boundary=[1.0] * 7 + [0.0, 0.0],
        maintenance=[0.0] * 7 + [1.0e-2, 0.0],
        negative_o2_excursions=0,
    )
    report = cn.validate_hdf5_species_conservation(clean, max_clip_ratio=1.0e-4)
    assert report["species_count"] == n
    assert report["species"]["acetate"]["ratio"] == pytest.approx(5.0e-5)

    # Any nonzero clip on strict-zero species or virion must fail closed.
    for idx, strict_name in enumerate(species[:7]):
        clips = [0.0] * n
        clips[idx] = 1.0e-20
        bad = _write_conservation_h5(
            tmp_path / f"bad_{strict_name}.h5",
            species,
            clips,
            boundary=[1.0] * n,
        )
        with pytest.raises(ValueError, match=strict_name):
            cn.validate_hdf5_species_conservation(bad)

    # Non-strict species above max_clip_ratio must fail closed.
    bad_rel = _write_conservation_h5(
        tmp_path / "bad_rel.h5",
        species,
        [0.0] * 7 + [2.0e-6, 0.0],
        boundary=[1.0] * 7 + [1.0e-2, 0.0],
    )
    with pytest.raises(ValueError, match="acetate"):
        cn.validate_hdf5_species_conservation(bad_rel, max_clip_ratio=1.0e-4)

    # Non-strict zero-flux species (scale_s == 1e-18) must require exact zero clip.
    bad_zero_flux = _write_conservation_h5(
        tmp_path / "bad_zero_flux.h5",
        species,
        [0.0] * 8 + [1.0e-24],
    )
    with pytest.raises(ValueError, match="b12"):
        cn.validate_hdf5_species_conservation(bad_zero_flux)

    # Missing required scale datasets must fail closed.
    missing = _write_conservation_h5(
        tmp_path / "missing_channels.h5",
        species,
        [0.0] * n,
        include_required_channels=False,
    )
    with pytest.raises(ValueError, match="missing required nutrient_flux datasets"):
        cn.validate_hdf5_species_conservation(missing)

    # Nonzero negative_o2_excursions must fail closed.
    bad_o2 = _write_conservation_h5(
        tmp_path / "bad_o2.h5",
        species,
        [0.0] * n,
        negative_o2_excursions=1,
    )
    with pytest.raises(ValueError, match="negative_o2_excursions"):
        cn.validate_hdf5_species_conservation(bad_o2)

    # 2D padded int8 char table (as written by HDF5Writer::write_summary) must decode
    # strict-zero species names accurately and reject tiny nonzero clips.
    import h5py
    import numpy as np

    char_h5 = tmp_path / "char_table_strict.h5"
    max_len = 24
    table = np.zeros((n, max_len), dtype=np.int8)
    for idx, name in enumerate(species):
        raw = name.encode("utf-8")
        table[idx, : len(raw)] = np.frombuffer(raw, dtype=np.int8)
    with h5py.File(char_h5, "w") as h5:
        flux = h5.create_group("summary/step_000010/nutrient_flux")
        flux.create_dataset("species_names", data=table)
        clips = [1.0e-12] + [0.0] * (n - 1)  # oxygen nonzero clip, small vs boundary=1.0
        flux.create_dataset("reaction_clip_cumulative", data=np.asarray(clips, dtype=np.float64))
        flux.create_dataset("boundary_cumulative", data=np.ones(n, dtype=np.float64))
        flux.create_dataset("gradient_source_cumulative", data=np.zeros(n, dtype=np.float64))
        flux.create_dataset("agent_uptake_cumulative", data=np.zeros(n, dtype=np.float64))
    with pytest.raises(ValueError, match="oxygen.*strict-zero"):
        cn.validate_hdf5_species_conservation(char_h5)


def test_prophage_collectors_and_analyzer_wire_species_conservation() -> None:
    for rel in (
        "experiments/prophage_biocontainment/collect_canary.py",
        "experiments/prophage_biocontainment/collect_core_factorial.py",
        "experiments/prophage_biocontainment/analyze_core_v2_partial188.py",
    ):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "validate_hdf5_species_conservation" in text, rel
