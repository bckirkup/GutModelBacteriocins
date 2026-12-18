"""Unit tests for PR-A2 PatchTableV2 schema, 180-job manifest, and fail-closed gates."""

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
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema.json"


def _load_campaign_module():
    spec = importlib.util.spec_from_file_location(
        "generate_patch_table_v2_campaign", SCRIPT_PATH
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_schema_path_resolves_within_repo() -> None:
    mod = _load_campaign_module()
    assert mod.SCHEMA_PATH == SCHEMA_PATH
    assert SCHEMA_PATH.is_file()


def test_cli_self_test_passes() -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT_PATH), "--self-test"],
        check=True,
        capture_output=True,
        text=True,
    )
    report = json.loads(proc.stdout)
    assert report["manifest_total_jobs"] == 180
    assert report["demographic_jobs"] == 150
    assert report["colicin_kernel_jobs"] == 30
    assert report["estimated_total_cpu_hours_c6i_large"] < 4.0
    val = report["schema_validation"]
    assert val["status"] == "PASS"
    assert val["n_grid_points"] == 30
    assert val["area_scaling_ratio_l3_to_b4"] == pytest.approx(25.0, rel=1e-6)


def test_cli_emit_manifest_produces_180_jobs(tmp_path: Path) -> None:
    manifest_path = tmp_path / "ptv2_manifest.json"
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
    assert len(jobs) == 180
    n_demo = sum(1 for j in jobs if j["block"] == "demographic_tensor")
    n_col = sum(1 for j in jobs if j["block"] == "colicin_kernel")
    assert n_demo == 150
    assert n_col == 30
    arm_ids = {j["arm_id"] for j in jobs}
    assert len(arm_ids) == 180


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


def test_schema_rejects_nonzero_negative_o2_excursions() -> None:
    mod = _load_campaign_module()
    bad_table = copy.deepcopy(mod.build_synthetic_reference_table())
    bad_table["provenance"]["max_negative_o2_excursions"] = 1

    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_table, schema_path=SCHEMA_PATH)


def test_schema_rejects_wrong_version_and_incomplete_grid() -> None:
    mod = _load_campaign_module()
    bad_ver = copy.deepcopy(mod.build_synthetic_reference_table())
    bad_ver["schema_version"] = "1.0.0"
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(bad_ver, schema_path=SCHEMA_PATH)

    incomplete = copy.deepcopy(mod.build_synthetic_reference_table())
    incomplete["entries"] = incomplete["entries"][:-1]
    with pytest.raises(_VALIDATION_ERRORS):
        mod.validate_against_schema(incomplete, schema_path=SCHEMA_PATH)


def test_reducer_fail_closed_on_negative_o2_and_succeeds_when_clean(
    tmp_path: Path,
) -> None:
    mod = _load_campaign_module()
    synth = mod.build_synthetic_reference_table()
    clean_dir = tmp_path / "clean_results"
    clean_dir.mkdir()

    # Emit 3 verified seeds per grid point (90 files) with 0 O2 excursions.
    for idx, entry in enumerate(synth["entries"]):
        for seed_idx in range(3):
            rec = {
                "block": "demographic_tensor",
                "geometry_stratum": entry["geometry_stratum"],
                "oxygen_regime": entry["oxygen_regime"],
                "supply_mult": entry["supply_mult"],
                "seed": 20262001 + seed_idx,
                "negative_o2_excursions": 0,
                "K_inner_per_mm2": entry["K_inner_per_mm2"],
                "K_outer_per_mm2": entry["K_outer_per_mm2"],
                "mu_eff_inner_per_s": entry["mu_eff_inner_per_s"],
                "mu_eff_outer_per_s": entry["mu_eff_outer_per_s"],
                "f_ferment_mean": entry["f_ferment_mean"],
                "o2_apical_mmHg_mean": entry["o2_apical_mmHg_mean"],
                "o2_top_mmHg_mean": entry["o2_top_mmHg_mean"],
            }
            (clean_dir / f"run_{idx:02d}_s{seed_idx}.json").write_text(
                json.dumps(rec), encoding="utf-8"
            )

    out_json = tmp_path / "reduced_ptv2.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--reduce",
            str(clean_dir),
            "--out",
            str(out_json),
            "--git-sha",
            "4540795",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    reduced = json.loads(out_json.read_text(encoding="utf-8"))
    assert len(reduced["entries"]) == 30
    assert reduced["provenance"]["max_negative_o2_excursions"] == 0

    # Inject a single negative O2 excursion -> reducer must reject fail-closed.
    poison_path = clean_dir / "run_00_s0.json"
    poison = json.loads(poison_path.read_text(encoding="utf-8"))
    poison["negative_o2_excursions"] = 1
    poison_path.write_text(json.dumps(poison), encoding="utf-8")

    with pytest.raises(ValueError, match="negative_o2_excursions"):
        mod.reduce_calibration_results(
            clean_dir, git_sha="4540795", schema_path=SCHEMA_PATH
        )
