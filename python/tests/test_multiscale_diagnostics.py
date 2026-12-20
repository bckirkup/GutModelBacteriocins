"""Schema, provenance, and consistency tests for multiscale diagnostics."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[2]
DIAG_DIR = REPO / "experiments" / "multiscale_diagnostics"
SCRIPT = DIAG_DIR / "run_multiscale_diagnostics.py"
PROBE1_CSV = DIAG_DIR / "probe1_carbon_ladder.csv"
PROBE2_CSV = DIAG_DIR / "probe2_chemostat_phase_map.csv"
PROBE3_CSV = DIAG_DIR / "probe3_layer3_sensitivity.csv"
SUMMARY_JSON = DIAG_DIR / "MULTISCALE_DIAGNOSTICS_SUMMARY.json"
READOUT_MD = DIAG_DIR / "MULTISCALE_DIAGNOSTICS_READOUT.md"


def reject_nonstandard_json_constant(value: str) -> None:
    raise ValueError(f"non-standard JSON constant in multiscale diagnostics: {value}")


def load_module():
    spec = importlib.util.spec_from_file_location("multiscale_diagnostics_runner", SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def load_summary() -> dict[str, Any]:
    assert SUMMARY_JSON.is_file(), "MULTISCALE_DIAGNOSTICS_SUMMARY.json is missing"
    return json.loads(
        SUMMARY_JSON.read_text(encoding="utf-8"),
        parse_constant=reject_nonstandard_json_constant,
    )


def load_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    assert path.is_file(), f"{path.name} is missing"
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def parsed_cell(value: str) -> Any:
    if value == "":
        return None
    try:
        return int(value)
    except ValueError:
        pass
    try:
        return float(value)
    except ValueError:
        return value


def parsed_rows(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    return [
        {key: parsed_cell(value) for key, value in row.items()}
        for row in rows
    ]


def assert_rows_consistent(
    csv_rows: list[dict[str, str]], json_rows: list[dict[str, Any]], columns: list[str]
) -> None:
    parsed = parsed_rows(csv_rows)
    assert len(parsed) == len(json_rows)
    for csv_row, json_row in zip(parsed, json_rows):
        assert set(csv_row) == set(columns)
        assert set(json_row) == set(columns)
        for key in columns:
            observed = csv_row[key]
            expected = json_row[key]
            if isinstance(observed, (int, float)) and isinstance(expected, (int, float)):
                assert math.isclose(
                    float(observed), float(expected), rel_tol=2.0e-11, abs_tol=1.0e-12
                ), f"{key}: CSV {observed!r} != JSON {expected!r}"
            else:
                assert observed == expected, f"{key}: CSV {observed!r} != JSON {expected!r}"


def test_ws2a_import_tolerates_foreign_prepare_module(monkeypatch) -> None:
    foreign_prepare = types.ModuleType("prepare")
    monkeypatch.setitem(sys.modules, "prepare", foreign_prepare)

    module = load_module()

    assert module.build_ws2a_v2_row.__module__ == "prepare_workstream2a_v2"
    assert sys.modules["prepare"] is foreign_prepare


def probe3_record_for_density(descending_mean_cfu: float) -> dict[str, Any]:
    regional = {}
    for region in ("cecum", "transverse", "descending"):
        mean_cfu = descending_mean_cfu if region == "descending" else 1000.0
        regional[region] = {
            "occupancy_frac": 0.1,
            "patch_cells": 1.0,
            "pool_cells": 1.0,
            "mean_cfu_ml": mean_cfu,
            "ledger_closed_terminal_window": True,
        }
    return {
        "regional_terminal_medians": regional,
        "stool_cfu_per_g": 0.0,
        "host_scale_warning": False,
        "ledger_closed_endpoint": True,
    }


def test_probe1_capacity_answer_labels_single_seed_x2() -> None:
    module = load_module()
    group_cache = {
        2.0: ({"n": 1, "peak_ratio": 0.5}, {"n": 1, "peak_ratio": 0.5}),
        4.0: ({"n": 1, "peak_ratio": 0.25}, {"n": 1, "peak_ratio": 0.25}),
    }

    lines = module.format_compiled_capacity_lines(group_cache)

    assert "single-seed x2 supply" in lines[0]
    assert "replicated x2 supply" not in lines[0]
    assert "hypothesis pending replication" in lines[0]


def test_probe3_genome_density_transforms_median_without_dropping_zero_seed() -> None:
    module = load_module()
    records = [
        probe3_record_for_density(value)
        for value in (0.0, 100.0, 200.0, 300.0, 400.0)
    ]

    rows = module.aggregate_probe3_records(records, "synthetic")
    descending = next(row for row in rows if row["region"] == "descending")

    assert descending["mean_cfu_ml"] == 200.0
    assert math.isclose(
        descending["log10_genome_equiv_per_g"],
        math.log10(200.0),
        rel_tol=0.0,
        abs_tol=1.0e-12,
    )


def test_cached_record_requires_matching_binary_fingerprint(tmp_path: Path) -> None:
    module = load_module()
    record_path = tmp_path / "record.json"
    payload = {
        "config_sha256": "config-sha",
        "extraction_version": module.EXTRACTION_VERSION,
        "binary_sha256": "binary-sha",
    }
    record_path.write_text(json.dumps(payload), encoding="utf-8")

    assert module.cached_record(record_path, "config-sha", "binary-sha") == payload
    assert module.cached_record(record_path, "config-sha", "rebuilt-binary-sha") is None


def test_cache_reduction_record_validation_does_not_require_local_binary(
    tmp_path: Path, monkeypatch
) -> None:
    module = load_module()
    monkeypatch.setattr(module, "BINARY", tmp_path / "missing-gut-ibm")
    module.binary_content_sha256.cache_clear()

    assert module.current_extraction_record(
        {"extraction_version": module.EXTRACTION_VERSION, "binary_sha256": "cached-binary"}
    )


def test_evidence_binary_consistency_rejects_mixed_cache() -> None:
    module = load_module()
    probe1 = {
        "rows": [
            {"record": {"binary_sha256": "build-a", "binary_git_sha": module.BASELINE_SHA}}
        ]
    }
    probe2 = {
        "rows": [
            {"record": {"binary_sha256": "build-b", "binary_git_sha": module.BASELINE_SHA}}
        ]
    }
    probe3 = {"seed_records": {"baseline_locked": [{"binary_sha256": "build-b"}]}}

    errors = module.evidence_binary_consistency_errors(probe1, probe2, probe3)

    assert any("2 distinct binary fingerprints" in error for error in errors)


def test_evidence_binary_consistency_accepts_reproduction_revision() -> None:
    module = load_module()
    reproduction_sha = "03eac47b0fabd40d91a8121768768d8c5231ae13"
    record = {"binary_sha256": "build-a", "binary_git_sha": reproduction_sha}
    probe1 = {"rows": [{"record": record}]}
    probe2 = {"rows": [{"record": dict(record)}]}
    probe3 = {"seed_records": {"baseline_locked": [{"binary_sha256": "build-a"}]}}

    assert module.evidence_binary_consistency_errors(probe1, probe2, probe3) == []


def test_evidence_binary_consistency_rejects_unknown_git_placeholder() -> None:
    module = load_module()
    record = {"binary_sha256": "build-a", "binary_git_sha": "unknown-git-unavailable"}
    probe1 = {"rows": [{"record": record}]}
    probe2 = {"rows": [{"record": dict(record)}]}
    probe3 = {"seed_records": {"baseline_locked": [{"binary_sha256": "build-a"}]}}

    errors = module.evidence_binary_consistency_errors(probe1, probe2, probe3)

    assert any("lack binary git provenance" in error for error in errors)


def probe2_completeness_item(
    carbon: float,
    dilution: float,
    *,
    stability: int,
    final_agents: int = 300,
    slope: float | None = 0.01,
) -> dict[str, Any]:
    return {
        "csv_row": {
            "stability_confirmation": stability,
            "termination_cause": "horizon_reached",
            "final_agents": final_agents,
            "dN_dt_last_6h": slope,
        },
        "cell": {"carbon_boundary_conc_mol_m3": carbon, "dilution_per_h": dilution},
    }


def test_incomplete_probe2_stability_cache_is_rejected() -> None:
    module = load_module()
    grid = [
        probe2_completeness_item(carbon, dilution, stability=0)
        for carbon in module.PROBE2_CARBON_BOUNDARIES
        for dilution in module.PROBE2_DILUTIONS_PER_H
    ]
    partial_stability = [
        probe2_completeness_item(0.001, 0.1, stability=1),
        probe2_completeness_item(0.0025, 0.25, stability=1),
    ]

    errors = module.evidence_completeness_errors(
        {"rows": []},
        {"rows": grid + partial_stability},
        {"rows": [], "executed_conditions": []},
    )

    assert any("72 h rows" in error for error in errors)


def test_incomplete_probe3_seed_cache_is_rejected() -> None:
    module = load_module()
    errors = module.evidence_completeness_errors(
        {"rows": []},
        {"rows": []},
        {
            "rows": [{}, {}, {}],
            "executed_conditions": ["baseline_locked"],
            "seed_records": {"baseline_locked": [{"seed": module.PRIMARY_SEED}]},
        },
    )

    assert any("baseline_locked" in error and "seeds" in error for error in errors)


def test_incomplete_cached_evidence_is_rejected_before_overwrite() -> None:
    module = load_module()

    errors = module.evidence_completeness_errors(
        {"rows": []},
        {"rows": []},
        {"rows": [], "executed_conditions": []},
    )

    assert len(errors) == 3
    assert any("probe1" in error for error in errors)
    assert any("probe2" in error for error in errors)
    assert any("probe3" in error for error in errors)


def test_probe_csv_schemas_exact() -> None:
    module = load_module()
    fields1, _ = load_csv(PROBE1_CSV)
    fields2, _ = load_csv(PROBE2_CSV)
    fields3, _ = load_csv(PROBE3_CSV)
    assert fields1 == module.PROBE1_COLUMNS
    assert fields2 == module.PROBE2_COLUMNS
    assert fields3 == module.PROBE3_COLUMNS


def test_csv_rows_match_summary_json_exactly() -> None:
    module = load_module()
    summary = load_summary()
    _, rows1 = load_csv(PROBE1_CSV)
    _, rows2 = load_csv(PROBE2_CSV)
    _, rows3 = load_csv(PROBE3_CSV)
    assert_rows_consistent(rows1, summary["probe1"]["rows"], module.PROBE1_COLUMNS)
    assert_rows_consistent(rows2, summary["probe2"]["rows"], module.PROBE2_COLUMNS)
    assert_rows_consistent(rows3, summary["probe3"]["rows"], module.PROBE3_COLUMNS)


def test_locked_physics_pins_and_local_cpu_provenance() -> None:
    module = load_module()
    summary = load_summary()
    assert summary["locked_physics_pins"] == module.LOCKED_PHYSICS_PINS
    execution = summary["execution"]
    assert execution["aws_batch_submissions"] == 0
    assert math.isclose(execution["gpu_hours"], 0.0, rel_tol=0.0, abs_tol=1.0e-12)
    assert math.isclose(execution["cloud_spend_usd"], 0.0, rel_tol=0.0, abs_tol=1.0e-12)
    assert execution["binary_git_shas_observed"]
    assert set(execution["binary_git_shas_observed"]) == {module.BASELINE_SHA}


def test_archival_legacy_neumann_presets_fail_closed() -> None:
    module = load_module()
    with pytest.raises(ValueError, match="legacy Neumann"):
        module.probe2_config(
            carbon_boundary=5.0e-4,
            dilution_per_h=0.10,
            horizon_h=24.0,
            run_id="schema_test",
        )


def test_generated_config_builders_pin_locked_physics_and_numerics(monkeypatch) -> None:
    module = load_module()
    # The archival builder must retain the historical legacy pin for provenance,
    # but new execution is now correctly fail-closed. Bypass only validation to
    # regression-test the archived schema shape rather than the launch path.
    monkeypatch.setattr(
        sys.modules["campaign_numerics"],
        "validate_campaign_numerics",
        lambda cfg, campaign: None,
    )
    p1_job = module.probe1_ladder_jobs({s: [module.PRIMARY_SEED] for s in module.PATCH_TABLE_SUPPLY})[0]
    configs = {
        "probe1": module.probe1_job_config(p1_job),
        "probe2": module.probe2_config(
            carbon_boundary=5.0e-4,
            dilution_per_h=0.10,
            horizon_h=24.0,
            run_id="schema_test",
        ),
        "probe3": module.layer3_base_config(
            module.PRIMARY_SEED, "baseline_locked", "schema_test"
        ),
    }
    for label, cfg in configs.items():
        module.validate_locked_physics_explicit(cfg, label)
        comments = cfg.get("_comment", [])
        assert any(module.DIAGNOSTIC_LABEL in str(comment) for comment in comments)
    assert "qssa.drift_envelope_policy" in configs["probe1"]
    assert "qssa.drift_envelope_policy" in configs["probe2"]
    assert not any(key.startswith("qssa.") for key in configs["probe3"])

    oxygen_b_job = next(
        job
        for job in module.probe1_ladder_jobs({s: [module.PRIMARY_SEED] for s in module.PATCH_TABLE_SUPPLY})
        if job["ladder_arm"] == "ladder_B"
    )
    oxygen_b_cfg = module.probe1_job_config(oxygen_b_job)
    keys = list(oxygen_b_cfg)
    assert keys.index("oxygen.preset") < keys.index("oxygen.vbf_sink")


def test_probe_row_shape_and_required_measurement_invariants() -> None:
    summary = load_summary()
    probe1_rows = summary["probe1"]["rows"]
    probe2_rows = summary["probe2"]["rows"]
    probe3_rows = summary["probe3"]["rows"]

    ladder_rows = [row for row in probe1_rows if row["ladder_arm"].startswith("ladder_")]
    bonus_rows = [row for row in probe1_rows if row["ladder_arm"].startswith("bonus60")]
    assert len(ladder_rows) in (10, 18)
    assert len(bonus_rows) == 4
    assert {row["supply_mult"] for row in ladder_rows} == {0.25, 0.5, 1.0, 2.0, 4.0}
    assert all(row["peak_agents"] >= row["final_agents"] >= 0 for row in probe1_rows)
    assert all(row["wall_s"] > 0.0 for row in probe1_rows)

    grid_rows = [row for row in probe2_rows if row["stability_confirmation"] == 0]
    stability_rows = [row for row in probe2_rows if row["stability_confirmation"] == 1]
    assert len(grid_rows) == 16
    assert len(stability_rows) <= 3
    assert len({(row["carbon_boundary_conc_mol_m3"], row["dilution_per_h"]) for row in grid_rows}) == 16
    assert all(row["max_agents"] >= row["final_agents"] >= 0 for row in probe2_rows)
    assert all(row["min_agents"] <= row["final_agents"] for row in probe2_rows)

    assert len(probe3_rows) == 3 * len(summary["probe3"]["executed_conditions"])
    assert {row["region"] for row in probe3_rows} == {"cecum", "transverse", "descending"}
    assert all(0.0 <= row["occupancy_frac"] <= 1.0 for row in probe3_rows)
    assert set(summary["probe3"]["blocked_conditions"]) == {
        "desc_access_0p30",
        "desc_access_0p70",
        "desc_access_0p90",
    }


def test_no_hdf5_artifacts_are_present_or_tracked() -> None:
    suffixes = {".h5", ".hdf5"}
    present = [
        path
        for path in DIAG_DIR.rglob("*")
        if path.is_file() and path.suffix.lower() in suffixes
    ]
    assert present == []
    tracked = subprocess.check_output(
        ["git", "ls-files", "experiments/multiscale_diagnostics"],
        cwd=REPO,
        text=True,
    ).splitlines()
    assert not any(Path(path).suffix.lower() in suffixes for path in tracked)


def test_readout_diagnostic_framing_and_currency_style() -> None:
    module = load_module()
    assert READOUT_MD.is_file(), "MULTISCALE_DIAGNOSTICS_READOUT.md is missing"
    text = READOUT_MD.read_text(encoding="utf-8")
    assert module.DIAGNOSTIC_LABEL in text
    assert "NOT held-out scoring or parameter retuning" in text
    assert "0.00 USD" in text
    assert "$" not in text
    assert "Track A / Probe 1" in text
    assert "Track B / Probe 2" in text
    assert "Track D / Probe 3" in text
    assert "mucus_accessibility" in text
