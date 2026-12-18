"""Schema and provenance tests for the committed ADV-015 scoring deliverables."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ADV015 = REPO / "experiments" / "adv015_held_out_scoring"
SCORES_CSV = ADV015 / "HELD_OUT_LOCKED_SCORES.csv"
SCORES_JSON = ADV015 / "HELD_OUT_LOCKED_SCORES.json"
READOUT_MD = ADV015 / "HELD_OUT_LOCKED_READOUT.md"
CAPABILITY_SUMMARY = REPO / "python" / "gut_ibm_tools" / "forward_ops" / "capability_summary.json"

EXPECTED_TARGET_IDS = [
    "COL-04",
    "MUC-QPCR-01",
    "MUC-QPCR-02",
    "MUC-QPCR-03",
    "MUC-16S-01",
    "MUC-16S-03",
    "MUC-16S-05",
    "SPAT-08",
]

EXPECTED_CSV_FIELDS = [
    "target_id",
    "pillar",
    "verdict",
    "empirical_target",
    "empirical_unit",
    "empirical_reference",
    "observed_median",
    "observed_q1",
    "observed_q3",
    "observed_unit",
    "n_replicates",
    "discrepancy",
    "discrepancy_unit",
    "operator_chain",
    "conversion_provenance_json",
    "evidence_provenance_json",
    "scope_protocol_caveat",
    "notes",
]


def reject_nonstandard_json_constant(value: str) -> None:
    raise ValueError(f"non-standard JSON constant in ADV-015 scores: {value}")


def load_adv015_module():
    script = ADV015 / "score_held_out_locked.py"
    spec = importlib.util.spec_from_file_location("adv015_score_held_out_locked", script)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def load_scores_json() -> dict:
    assert SCORES_JSON.is_file(), "HELD_OUT_LOCKED_SCORES.json is missing"
    return json.loads(
        SCORES_JSON.read_text(encoding="utf-8"),
        parse_constant=reject_nonstandard_json_constant,
    )


def load_score_csv_rows() -> tuple[list[str], list[dict[str, str]]]:
    assert SCORES_CSV.is_file(), "HELD_OUT_LOCKED_SCORES.csv is missing"
    with SCORES_CSV.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def test_adv015_csv_schema_exact() -> None:
    fields, rows = load_score_csv_rows()
    assert fields == EXPECTED_CSV_FIELDS
    assert len(rows) == len(EXPECTED_TARGET_IDS)


def test_adv015_record_ids_match_capability_summary() -> None:
    payload = load_scores_json()
    capability = json.loads(CAPABILITY_SUMMARY.read_text(encoding="utf-8"))
    capability_ids = {entry["target_id"] for entry in capability["targets"]}
    record_ids = [record["target_id"] for record in payload["records"]]
    assert record_ids == EXPECTED_TARGET_IDS
    assert set(record_ids).issubset(capability_ids)


def test_adv015_csv_embedded_provenance_is_strict_json() -> None:
    _, rows = load_score_csv_rows()
    for row in rows:
        conversion = json.loads(
            row["conversion_provenance_json"],
            parse_constant=reject_nonstandard_json_constant,
        )
        evidence = json.loads(
            row["evidence_provenance_json"],
            parse_constant=reject_nonstandard_json_constant,
        )
        assert conversion
        assert evidence


def test_adv015_conversion_provenance_non_empty_and_typed() -> None:
    payload = load_scores_json()
    for record in payload["records"]:
        provenance = record["conversion_provenance"]
        assert provenance, f"{record['target_id']} has empty ConversionProvenance"
        for entry in provenance:
            assert entry["converter"]
            assert entry["source_unit"]
            assert entry["target_unit"]
            assert entry["parameters"], f"{record['target_id']} has empty provenance parameters"
            assert entry["assumptions"], f"{record['target_id']} has empty provenance assumptions"
            assert record["target_id"] in entry["target_ids"]


def test_adv015_depth_blind_strata_use_tabulated_patch_geometry() -> None:
    payload = load_scores_json()
    record = next(item for item in payload["records"] if item["target_id"] == "MUC-16S-05")
    strata = next(
        entry
        for entry in record["conversion_provenance"]
        if entry["converter"] == "convert_mucus_strata"
    )
    assert math.isclose(
        float(strata["parameters"]["mucus_thickness_m"]),
        150.0e-6,
        rel_tol=0.0,
        abs_tol=1e-15,
    )
    assert math.isclose(
        float(strata["parameters"]["deep_boundary_m"]),
        75.0e-6,
        rel_tol=0.0,
        abs_tol=1e-15,
    )


def test_adv015_json_schema_and_verdicts() -> None:
    payload = load_scores_json()
    assert payload["schema_version"] == "adv015_held_out_scores_v1"
    assert payload["target_ids"] == EXPECTED_TARGET_IDS
    required = {
        "target_id",
        "pillar",
        "verdict",
        "empirical_target",
        "empirical_unit",
        "empirical_reference",
        "observed_median",
        "observed_q1",
        "observed_q3",
        "observed_unit",
        "n_replicates",
        "discrepancy",
        "discrepancy_unit",
        "operator_chain",
        "conversion_provenance",
        "evidence_provenance",
        "scope_protocol_caveat",
        "notes",
        "details",
    }
    for record in payload["records"]:
        assert required.issubset(record.keys())
        assert record["verdict"] in {"pass", "partial", "fail"}
        assert record["n_replicates"] > 0
        assert record["operator_chain"]
        assert record["scope_protocol_caveat"]
        if record["observed_median"] is not None:
            assert record["observed_q1"] <= record["observed_median"] + 1e-12
            assert record["observed_median"] <= record["observed_q3"] + 1e-12


def test_adv015_markdown_contains_no_dollar_characters() -> None:
    assert READOUT_MD.is_file(), "HELD_OUT_LOCKED_READOUT.md is missing"
    assert "$" not in READOUT_MD.read_text(encoding="utf-8")


def test_adv015_zero_committed_or_present_hdf5_files() -> None:
    present = sorted(
        path
        for path in ADV015.rglob("*")
        if path.is_file() and path.suffix.lower() in {".h5", ".hdf5"}
    )
    assert present == []
    tracked = subprocess.check_output(
        ["git", "ls-files", "experiments/adv015_held_out_scoring"],
        cwd=REPO,
        text=True,
    ).splitlines()
    assert not [
        path for path in tracked if Path(path).suffix.lower() in {".h5", ".hdf5"}
    ]


def test_adv015_committed_seed_ledgers_have_required_replication() -> None:
    layer3_csv = ADV015 / "evidence" / "layer3_seed_metrics.csv"
    spat_csv = ADV015 / "evidence" / "spat08_seed_metrics.csv"
    assert layer3_csv.is_file()
    assert spat_csv.is_file()
    with layer3_csv.open(newline="", encoding="utf-8") as handle:
        layer3_rows = list(csv.DictReader(handle))
    with spat_csv.open(newline="", encoding="utf-8") as handle:
        spat_rows = list(csv.DictReader(handle))
    assert len({row["seed"] for row in layer3_rows}) == 20
    assert len(layer3_rows) == 60
    assert len({row["seed"] for row in spat_rows}) == 5
    assert all(int(row["rc"]) == 0 for row in layer3_rows)
    assert all(int(row["rc"]) == 0 for row in spat_rows)
    assert all(int(row["ledger_closed"]) == 1 for row in layer3_rows)
    assert all(float(row["terminal_median_cfu_ml"]) >= 0.0 for row in layer3_rows)
    assert all(float(row["terminal_median_pool_cells"]) >= 0.0 for row in layer3_rows)
    assert all(float(row["endpoint_external_arrivals_cum"]) >= 0.0 for row in layer3_rows)
    assert any(float(row["endpoint_external_arrivals_cum"]) > 0.0 for row in layer3_rows)
    assert all(float(row["endpoint_pool_reseeds_cum"]) >= 0.0 for row in layer3_rows)
    assert any(float(row["endpoint_pool_reseeds_cum"]) > 0.0 for row in layer3_rows)
    assert all(float(row["reached_time_s"]) > 0.0 for row in spat_rows)
    assert all(float(row["reached_time_s"]) <= float(row["requested_time_s"]) + 1e-6 for row in spat_rows)
    assert all(int(row["horizon_completed"]) in {0, 1} for row in spat_rows)
    assert all(int(row["oxygen_negative_excursion_events"]) >= 0 for row in spat_rows)
    assert all(0.0 <= float(row["terminal_median_acid_growth_multiplier"]) <= 1.0 for row in layer3_rows)
    assert all(0.0 <= float(row["terminal_median_acid_inhibition_block"]) <= 1.0 for row in layer3_rows)
    for row in spat_rows:
        deep_count = int(row["deep_count"])
        superficial_count = int(row["superficial_count"])
        ratio = float(row["focal_sup_to_deep_density_ratio"])
        if deep_count == 0 and superficial_count > 0:
            assert math.isinf(ratio)
        elif deep_count > 0:
            assert math.isclose(ratio, superficial_count / deep_count, rel_tol=1e-12, abs_tol=0.0)


def test_adv015_spatial_zero_denominator_ratio_semantics() -> None:
    module = load_adv015_module()
    assert math.isinf(module.focal_superficial_to_deep_ratio(1, 0, 1))
    assert math.isclose(
        module.focal_superficial_to_deep_ratio(2, 1, 1),
        1.0,
        rel_tol=0.0,
        abs_tol=1e-12,
    )
    assert math.isclose(
        module.focal_superficial_to_deep_ratio(1, 1, 0),
        0.0,
        rel_tol=0.0,
        abs_tol=1e-12,
    )
    assert math.isclose(
        module.focal_superficial_to_deep_ratio(0, 0, 0),
        0.0,
        rel_tol=0.0,
        abs_tol=1e-12,
    )


def test_adv015_manifests_record_exact_locked_physics_pins() -> None:
    layer3_manifest = json.loads(
        (ADV015 / "evidence" / "layer3_run_manifest.json").read_text(encoding="utf-8")
    )
    spat_manifest = json.loads(
        (ADV015 / "evidence" / "spat08_run_manifest.json").read_text(encoding="utf-8")
    )
    for manifest in (layer3_manifest, spat_manifest):
        pins = manifest["locked_physics_pins"]
        assert math.isclose(pins["metabolism.yield_carbon"], 3.18, rel_tol=0.0, abs_tol=1e-12)
        assert pins["metabolism.acid_inhibition_enabled"] is False
        assert math.isclose(pins["metabolism.acid_inhibition_Ki"], 2.0, rel_tol=0.0, abs_tol=1e-12)
        assert math.isclose(pins["layer3.reattach_p0"], 5.0e-4, rel_tol=1e-12, abs_tol=0.0)
        assert math.isclose(pins["layer2.bloom_factor"], 100.0, rel_tol=0.0, abs_tol=1e-12)
        assert pins["layer2.live_oxygen_preset"] == "tissue_robin_healthy"
    defaults = layer3_manifest["explicit_engine_defaults"]
    assert math.isclose(defaults["metabolism.acid_inhibition_max"], 0.8, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(defaults["metabolism.acetate_pKa"], 4.76, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(defaults["oxygen.anaerobic_mu_factor"], 0.55, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(defaults["oxygen.anaerobic_carbon_cost_factor"], 4.1, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(defaults["oxygen.ferm_acid_yield"], 1.0, rel_tol=0.0, abs_tol=1e-12)
    hardcoded = layer3_manifest["hardcoded_agent_constants"]
    assert math.isclose(hardcoded["agent_km_carbon_mol_m3"], 5.0e-3, rel_tol=0.0, abs_tol=1e-15)
    assert "lineage exemplar" in hardcoded["biomass_note"]
    assert math.isclose(hardcoded["initial_agent_wet_mass_kg"], 5.759586531581286e-16, rel_tol=1e-12, abs_tol=0.0)
    ladder = layer3_manifest["patch_table_ladder_provenance"]
    assert ladder["ladder_domain_um"] == [200.0, 200.0, 100.0]
    assert math.isclose(ladder["ladder_volume_ml"], 4.0e-6, rel_tol=0.0, abs_tol=1e-15)
    patch = layer3_manifest["layer2_patch_table_numerics"]
    assert math.isclose(patch["patch_lateral_m"], 300.0e-6, rel_tol=0.0, abs_tol=1e-15)
    assert math.isclose(patch["patch_depth_m"], 150.0e-6, rel_tol=0.0, abs_tol=1e-15)
    assert math.isclose(patch["mucus_thickness_m"], 200.0e-6, rel_tol=0.0, abs_tol=1e-15)
    assert patch["occupancy_min_agents"] == 1
    coverage = layer3_manifest["patch_grid_area_fractions_unclamped"]
    assert set(coverage) == {"cecum", "transverse", "descending"}
    assert all(0.0 < float(value) < 1.0 for value in coverage.values())
    assert math.isclose(coverage["cecum"], 3.6e-5 / 0.087, rel_tol=1e-12, abs_tol=0.0)
    assert math.isclose(coverage["transverse"], 3.6e-5 / 0.098, rel_tol=1e-12, abs_tol=0.0)
    assert math.isclose(coverage["descending"], 3.6e-5 / 0.115, rel_tol=1e-12, abs_tol=0.0)
    runtime = layer3_manifest["layer3_effective_runtime"]
    assert runtime["scale_pool_exit_by_area_fraction"] is False
    assert math.isclose(runtime["lumen_carbon_maintenance_rate"], 2.1e-5, rel_tol=1e-12, abs_tol=0.0)
    assert any(
        "applies undissociated-acetate inhibition unconditionally" in item
        for item in layer3_manifest["engine_scope_limitations"]
    )
    assert any(
        "try_deposit" in item and "local pool packets" in item
        for item in layer3_manifest["engine_scope_limitations"]
    )
    corrinoid = spat_manifest["locked_corrinoid_numerics"]
    assert math.isclose(corrinoid["b12.initial_conc"], 1.0e-9, rel_tol=1e-12, abs_tol=0.0)
    assert math.isclose(corrinoid["receptor.btub_competitor_conc"], 1.0e-9, rel_tol=1e-12, abs_tol=0.0)
    assert corrinoid["metabolism.b12_growth_essential"] is False
