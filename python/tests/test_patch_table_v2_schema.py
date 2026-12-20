"""Unit tests for Stage 1 PR-B1 INTERFACES_V2 PatchTableV2 Schema v2 campaign."""

from __future__ import annotations

import copy
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

try:
    import jsonschema

    _VALIDATION_ERRORS: tuple[type[Exception], ...] = (
        ValueError,
        jsonschema.ValidationError,
    )
except ImportError:
    _VALIDATION_ERRORS = (ValueError,)

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "generate_patch_table_v2_campaign.py"
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"


def _load_campaign_module():
    spec = importlib.util.spec_from_file_location(
        "generate_patch_table_v2_campaign", SCRIPT_PATH
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_schema_path_resolves_to_live_schema_v2() -> None:
    mod = _load_campaign_module()
    assert mod.SCHEMA_PATH == SCHEMA_PATH
    assert SCHEMA_PATH.is_file()
    assert mod.oxygen_preset_hash() == "7bfe901346d98657"


def test_cli_self_test_passes_schema_v2() -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT_PATH), "--self-test"],
        check=True,
        capture_output=True,
        text=True,
    )
    report = json.loads(proc.stdout)
    assert report["schema_path"] == "data/patch_table_v2_schema_v2.json"
    assert report["manifest_total_jobs"] == 730
    assert report["demographic_jobs"] == 600
    assert report["heldout_validation_jobs"] == 40
    assert report["colicin_kernel_jobs"] == 90
    assert report["base_seeds_per_knot"] == 10
    assert report["adaptive_escalation_preview_jobs_at_cv25"] == 5
    val = report["schema_validation"]
    assert val["status"] == "PASS"
    assert val["format_version"] == 4
    assert val["contract_id"] == "INTERFACES_V2"
    assert val["n_stratum_regime_blocks"] == 12
    assert val["n_calibration_knots"] == 60
    assert val["n_validation_knots"] == 4
    assert val["oxygen_preset_hash"] == "7bfe901346d98657"
    assert val["area_scaling_ratio_l3_to_b4"] == pytest.approx(25.0, rel=1e-6)


def test_cli_emit_manifest_produces_730_jobs(tmp_path: Path) -> None:
    manifest_path = tmp_path / "ptv2_v2_manifest.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--emit-manifest",
            str(manifest_path),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    jobs = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(jobs) == 730
    assert sum(1 for j in jobs if j["block"] == "demographic_tensor") == 600
    assert sum(1 for j in jobs if j["block"] == "heldout_validation") == 40
    assert sum(1 for j in jobs if j["block"] == "colicin_kernel") == 90
    assert len({j["arm_id"] for j in jobs}) == 730
    o2_regimes = {
        j["oxygen_regime"] for j in jobs if j["block"] == "demographic_tensor"
    }
    assert o2_regimes == {
        "anoxic",
        "tissue_robin_healthy_dtn",
        "tissue_robin_antibiotic_dtn",
        "tissue_robin_inflamed_dtn",
    }
    strata = {j["stratum"] for j in jobs if j["block"] == "demographic_tensor"}
    assert strata == {"Crypt", "ExposedProximal", "ExposedDistal"}


def test_adaptive_escalation_triggers_at_cv_above_021() -> None:
    mod = _load_campaign_module()
    low_cv = mod.build_adaptive_escalation_jobs(
        {("Crypt", "tissue_robin_healthy_dtn", 1.0): 0.18}
    )
    assert low_cv == []
    mid_cv = mod.build_adaptive_escalation_jobs(
        {("ExposedProximal", "tissue_robin_antibiotic_dtn", 1.0): 0.22}
    )
    assert len(mid_cv) == 4  # 10 -> 14 seeds
    high_cv = mod.build_adaptive_escalation_jobs(
        {("ExposedDistal", "tissue_robin_inflamed_dtn", 2.0): 0.25}
    )
    assert len(high_cv) == 5  # 10 -> 15 seeds


def test_cli_rejects_parent_traversal_output(tmp_path: Path) -> None:
    bad_path = tmp_path / ".." / "escape_manifest.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--emit-manifest",
            str(bad_path),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0


def test_cli_reduce_requires_t_unit_patch_json(tmp_path: Path) -> None:
    results_dir = tmp_path / "empty_results"
    results_dir.mkdir()
    out_json = tmp_path / "out.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(results_dir),
            "--out",
            str(out_json),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "--t-unit-patch-json" in proc.stderr


def test_schema_v2_fail_closed_rejections() -> None:
    mod = _load_campaign_module()
    base = mod.build_synthetic_reference_table()

    # Non-zero negative O2 excursions
    bad_o2 = copy.deepcopy(base)
    bad_o2["provenance"]["max_negative_o2_excursions"] = 1
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_o2, schema_path=SCHEMA_PATH)

    # bio_dt_s > 60 s
    bad_dt = copy.deepcopy(base)
    bad_dt["provenance"]["bio_dt_s"] = 300.0
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_dt, schema_path=SCHEMA_PATH)

    # Mutable ECR tag (:latest)
    bad_tag = copy.deepcopy(base)
    bad_tag["provenance"]["ecr_archival_tag"] = "gutibm:latest"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_tag, schema_path=SCHEMA_PATH)

    # Clip-to-flux ratio > 1e-4
    bad_clip = copy.deepcopy(base)
    bad_clip["provenance"]["max_all_species_clip_to_flux_ratio"] = 2.0e-4
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_clip, schema_path=SCHEMA_PATH)

    # n < 10 seeds
    bad_n = copy.deepcopy(base)
    bad_n["strata"][0]["knots"][0]["n_seeds"] = 5
    bad_n["strata"][0]["knots"][0]["k_micro_per_mm2"]["n"] = 5
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_n, schema_path=SCHEMA_PATH)

    # uniform_dilution mode forbidden
    bad_mode = copy.deepcopy(base)
    bad_mode["microcolony_coupling_law"]["mode"] = "uniform_dilution"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_mode, schema_path=SCHEMA_PATH)


def test_reducer_fail_closed_and_succeeds_with_t_unit_json(tmp_path: Path) -> None:
    mod = _load_campaign_module()
    synth = mod.build_synthetic_reference_table()
    clean_dir = tmp_path / "clean_results"
    clean_dir.mkdir()

    # Emit 10 verified seeds per primary calibration knot (600 files)
    idx = 0
    for block in synth["strata"]:
        for knot in block["knots"]:
            k_mean = knot["k_micro_per_mm2"]["mean"]
            mu_mean = knot["mu_gross_per_s"]["mean"]
            shed_mean = knot["shed_rate_per_s"]["mean"]
            for s_idx in range(10):
                jitter = 1.0 + 0.01 * ((s_idx % 5) - 2)
                rec = {
                    "block": "demographic_tensor",
                    "stratum": block["stratum"],
                    "oxygen_regime": block["oxygen_regime"],
                    "supply_mult": knot["supply_mult"],
                    "seed": 20262001 + s_idx,
                    "bio_dt_s": 60.0,
                    "negative_o2_excursions": 0,
                    "max_reaction_clip_ratio": 1.0e-5,
                    "k_micro_per_mm2": k_mean * jitter,
                    "mu_gross_per_s": mu_mean * jitter,
                    "shed_rate_per_s": shed_mean * jitter,
                }
                (clean_dir / f"demo_{idx:03d}_s{s_idx:02d}.json").write_text(
                    json.dumps(rec), encoding="utf-8"
                )
            idx += 1

    # Emit 10 verified seeds per held-out midpoint (40 files)
    for v_idx, vknot in enumerate(synth["validation_knots"]):
        k_mean = vknot["observed_k_micro_per_mm2"]["mean"]
        mu_mean = vknot["observed_mu_gross_per_s"]["mean"]
        for s_idx in range(10):
            jitter = 1.0 + 0.01 * ((s_idx % 5) - 2)
            rec = {
                "block": "heldout_validation",
                "stratum": vknot["stratum"],
                "oxygen_regime": vknot["oxygen_regime"],
                "supply_mult": vknot["supply_mult"],
                "seed": 20262001 + s_idx,
                "bio_dt_s": 60.0,
                "negative_o2_excursions": 0,
                "max_reaction_clip_ratio": 1.0e-5,
                "k_micro_per_mm2": k_mean * jitter,
                "mu_gross_per_s": mu_mean * jitter,
            }
            (clean_dir / f"val_{v_idx:02d}_s{s_idx:02d}.json").write_text(
                json.dumps(rec), encoding="utf-8"
            )

    t_unit_json = tmp_path / "t_unit_fixture.json"
    t_unit_json.write_text(
        json.dumps(
            {
                "t_unit_patch_mol_m3": 3.0e-8,
                "t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION",
            }
        ),
        encoding="utf-8",
    )

    out_json = tmp_path / "reduced_ptv2_v2.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(clean_dir),
            "--t-unit-patch-json",
            str(t_unit_json),
            "--out",
            str(out_json),
            "--git-sha",
            "2abbf8d3",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    reduced = json.loads(out_json.read_text(encoding="utf-8"))
    assert reduced["format_version"] == 4
    assert reduced["contract_id"] == "INTERFACES_V2"
    assert len(reduced["strata"]) == 12
    assert len(reduced["validation_knots"]) == 4
    assert reduced["provenance"]["max_negative_o2_excursions"] == 0
    assert reduced["colicin_and_prophage_binding"]["t_unit_patch_mol_m3"] == pytest.approx(
        3.0e-8
    )

    # Inject a single negative O2 excursion -> reducer must reject fail-closed.
    poison_path = clean_dir / "demo_000_s00.json"
    poison = json.loads(poison_path.read_text(encoding="utf-8"))
    poison["negative_o2_excursions"] = 1
    poison_path.write_text(json.dumps(poison), encoding="utf-8")

    with pytest.raises(ValueError, match="negative_o2_excursions"):
        mod.reduce_calibration_results(
            clean_dir,
            git_sha="2abbf8d3",
            t_unit_patch_json=t_unit_json,
            schema_path=SCHEMA_PATH,
        )
