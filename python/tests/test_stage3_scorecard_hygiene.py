"""Unit and regression tests for Cycle 9 Stage 3 scorecard hygiene and v2.0 templates."""

from __future__ import annotations

import copy
import csv
import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from stage3_scorecard import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    CAPABILITY_CAPPED_STATUS,
    OPERATOR_NONE,
    PAYWALLED_ABSTRACT_ONLY_IDS,
    PAYWALLED_SOURCE_DEPTH_TAG,
    PENDING_CYCLE8_LOCKED_RUNS,
    PENDING_POST_CYCLE8_VERDICT,
    STRATIFIED_PROPHAGE_ENDPOINTS,
    UPGRADED_FULLTEXT_IDS,
)
from stage3_scorecard.hygiene_validator import (
    DEFAULT_CAPABILITY_SUMMARY_REL,
    ScorecardHygieneError,
    load_strict_json,
    validate_markdown_tables_no_latex,
    validate_scorecard_v2,
)
from stage3_scorecard.prospective_predictions import (
    STUDY_MODALITY_COMPUTATIONAL,
    TIER1_LABEL,
    TIER2_LABEL,
    build_adv001_v2_prediction,
    build_adv016_v2_prediction,
    generate_all_v2_templates,
    render_prospective_prediction_markdown,
    validate_prospective_prediction_v2,
)
from stage3_scorecard.regenerate_scorecard_v2 import (
    DEFAULT_OUTPUT_CSV_REL,
    DEFAULT_OUTPUT_JSON_REL,
    UNSPECIFIED_READOUT_PROVENANCE,
    build_scorecard_v2,
    ingest_cycle8_readouts,
    load_pr552_locked_scores,
    serialize_scorecard_csv,
    write_scorecard_artifacts,
)
from stage3_scorecard.regenerate_scorecard_v2 import (
    main as regenerate_main,
)

from gut_ibm_tools.path_utils import PathValidationError


def _baseline_payload_and_context():
    payload = build_scorecard_v2(trusted_root=REPO_ROOT)
    cap = load_strict_json(DEFAULT_CAPABILITY_SUMMARY_REL, trusted_root=REPO_ROOT)
    pr552 = {tid: rec["verdict"] for tid, rec in load_pr552_locked_scores().items()}
    return payload, cap, pr552


def _row_by_id(rows: list[dict[str, str]], record_id: str) -> dict[str, str]:
    for row in rows:
        if row["record_id"] == record_id:
            return row
    raise KeyError(record_id)


def test_deterministic_generation_matches_committed_artifacts():
    payload_a = build_scorecard_v2(trusted_root=REPO_ROOT)
    payload_b = build_scorecard_v2(trusted_root=REPO_ROOT)
    csv_a = serialize_scorecard_csv(payload_a["rows"])
    csv_b = serialize_scorecard_csv(payload_b["rows"])
    assert csv_a == csv_b
    assert payload_a == payload_b

    committed_csv = (REPO_ROOT / DEFAULT_OUTPUT_CSV_REL).read_text(encoding="utf-8")
    committed_json = load_strict_json(DEFAULT_OUTPUT_JSON_REL, trusted_root=REPO_ROOT)
    assert committed_csv == csv_a
    assert committed_json == payload_a

    summary = payload_a["portfolio_summary"]
    assert summary["total_targets"] == 32
    assert summary["evaluable_targets"] == 24
    assert summary["protocol_capped_targets"] == 8
    assert summary["pre_redesign_pr552_verdict_counts"] == {
        "fail": 6,
        "not_scored_in_pr552": 24,
        "partial": 2,
    }
    assert summary["post_cycle8_locked_verdict_counts"] == {
        PENDING_POST_CYCLE8_VERDICT: 32
    }


def test_reconciled_target_specific_invariants():
    payload, _, _ = _baseline_payload_and_context()
    rows = payload["rows"]

    # Upgraded Full-Text source_depth on SPAT-05 and TR-12
    spat05 = _row_by_id(rows, "SPAT-05")
    assert "Full-Text" in spat05["source_depth"]
    assert "468 crypts" in spat05["provenance_and_caveats"]
    assert "10.1073/pnas.2118483119" in spat05["doi"]

    tr12 = _row_by_id(rows, "TR-12")
    assert "Full-Text" in tr12["source_depth"]
    assert "N = 497" in tr12["provenance_and_caveats"]
    assert "F = 5.05" in tr12["provenance_and_caveats"]
    assert "10.1099/mic.0.2007/007120-0" in tr12["doi"]

    # Five paywalled targets tagged honestly
    for rid in PAYWALLED_ABSTRACT_ONLY_IDS:
        assert _row_by_id(rows, rid)["source_depth"] == PAYWALLED_SOURCE_DEPTH_TAG

    # Unwired CZI operators on SPAT-DS-01 and SPAT-DS-02 + Zenodo note
    for rid in ("SPAT-DS-01", "SPAT-DS-02"):
        row = _row_by_id(rows, rid)
        assert row["capability_status"] == CAPABILITY_CAPPED_STATUS
        assert row["capability_operator_function"] == OPERATOR_NONE
        assert "convert_mucus_strata" not in json.dumps(row)
    spat_ds02 = _row_by_id(rows, "SPAT-DS-02")
    assert "3458641" in spat_ds02["provenance_and_caveats"]
    assert "3458642" in spat_ds02["provenance_and_caveats"]

    # Companion primary DOI on MUC-QPCR-01 and Barua 2025 caveat on LONG-01
    muc1 = _row_by_id(rows, "MUC-QPCR-01")
    assert muc1["companion_primary_doi"] == "10.1038/s41598-019-51878-3"
    assert muc1["pre_redesign_pr552_verdict"] == "fail"

    long1 = _row_by_id(rows, "LONG-01")
    assert "10.1371/journal.pone.0328147" in long1["provenance_and_caveats"]
    assert "74%" in long1["provenance_and_caveats"]

    # Peer-reviewed Wolff, Shoemaker & Garud (2023) retained cleanly on LONG-07
    long7 = _row_by_id(rows, "LONG-07")
    assert "Wolff, Shoemaker" in long7["study"]
    assert long7["doi"] == "10.1128/mbio.02502-22"


@pytest.mark.parametrize("stale_token", ["PR #529", "PR #530", "PR #543", "pr530"])
def test_rejects_stale_pr_references(stale_token: str):
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "COL-04")["readiness_status"] = f"Merged in {stale_token}"

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(v.rule == "stale_pr_ref" for v in exc_info.value.violations)


def test_rejects_duplicated_substring_corruption():
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "KIN-COL-09")["provenance_and_caveats"] = (
        "Prophage Core v2 validated (PR #526, Prophage Core v2 validated again)"
    )

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(
        v.rule == "duplicate_substring_corruption" for v in exc_info.value.violations
    )


@pytest.mark.parametrize("czi_id", ["SPAT-DS-01", "SPAT-DS-02"])
def test_rejects_convert_mucus_strata_on_czi_targets(czi_id: str):
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, czi_id)["capability_operator_function"] = "convert_mucus_strata"

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(v.rule == "miswired_czi_operator" for v in exc_info.value.violations)


@pytest.mark.parametrize(
    "forbidden_text",
    [
        "Mailhe et al. 2018 retracted cohort",
        "10.1186/s12866-018-1304-7",
        "Pasqualini 2023 preprint",
        "Shoemaker 2023 unreviewed preprint",
        "Helander & Fändriks 2014 surface area",
        "10.3109/00365521.2014.898326",
        "Negative control WS2A-ColB-FepA",
    ],
)
def test_rejects_forbidden_literature_and_controls(forbidden_text: str):
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "MUC-16S-01")["provenance_and_caveats"] += f" | {forbidden_text}"

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(
        v.rule == "forbidden_literature_or_control" for v in exc_info.value.violations
    )


@pytest.mark.parametrize("literal", ["3.139272e-8", "1.9e-7", "1.9e-07"])
def test_rejects_quarantined_calibration_literals(literal: str):
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "COL-04")["provenance_and_caveats"] += f" k={literal}"

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(
        v.rule == "quarantined_calibration_literal" for v in exc_info.value.violations
    )


def test_rejects_capability_mismatch_and_supports_col07_toggle():
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "MUC-QPCR-01")["capability_status"] = CAPABILITY_CAPPED_STATUS

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(
        v.rule == "capability_summary_mismatch" for v in exc_info.value.violations
    )

    # Confirm 23/32 & 9/32 is accepted if COL-07 is consistently flipped to Protocol-Capped
    rows_col07 = copy.deepcopy(payload["rows"])
    cap_col07 = copy.deepcopy(cap)
    cap_col07["summary"]["evaluable_targets"] = 23
    cap_col07["summary"]["protocol_capped_targets"] = 9
    for entry in cap_col07["targets"]:
        if entry["target_id"] == "COL-07":
            entry["evaluable"] = False
            entry["operator_function"] = None
    col07_row = _row_by_id(rows_col07, "COL-07")
    col07_row["capability_status"] = CAPABILITY_CAPPED_STATUS
    col07_row["capability_operator_function"] = OPERATOR_NONE

    audit = validate_scorecard_v2(
        rows_col07, capability_summary=cap_col07, pr552_baseline_verdicts=pr552
    )
    assert audit["passed"] is True


@pytest.mark.parametrize(
    "missing_field",
    ["record_id", "doi", "source_depth", "pre_redesign_pr552_verdict"],
)
def test_rejects_missing_required_provenance_fields(missing_field: str):
    payload, cap, pr552 = _baseline_payload_and_context()
    rows = copy.deepcopy(payload["rows"])
    _row_by_id(rows, "COL-04")[missing_field] = ""

    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_scorecard_v2(rows, capability_summary=cap, pr552_baseline_verdicts=pr552)
    assert any(v.rule == "missing_provenance_field" for v in exc_info.value.violations)


def test_rejects_latex_dollar_in_markdown_tables_and_validates_readme():
    bad_md = "| Metric | Value |\n| :--- | ---: |\n| Rate | $0.5 \\times 10^{-3}$ |\n"
    violations = validate_markdown_tables_no_latex(bad_md, document_label="bad_table")
    assert len(violations) == 1
    assert violations[0].rule == "markdown_table_latex_dollar"

    good_md = "| Metric | Value (USD) |\n| :--- | ---: |\n| Budget | 0 USD |\n"
    assert validate_markdown_tables_no_latex(good_md, document_label="good_table") == []

    readme_text = (
        REPO_ROOT / "experiments/stage3_scorecard/README.md"
    ).read_text(encoding="utf-8")
    payload, cap, pr552 = _baseline_payload_and_context()
    audit = validate_scorecard_v2(
        payload["rows"],
        capability_summary=cap,
        pr552_baseline_verdicts=pr552,
        markdown_documents={"README.md": readme_text},
    )
    assert audit["passed"] is True


def test_ingest_cycle8_readouts_preserves_pr552_and_validates():
    payload, cap, pr552 = _baseline_payload_and_context()
    orig_col04 = copy.deepcopy(_row_by_id(payload["rows"], "COL-04"))
    orig_spat08 = copy.deepcopy(_row_by_id(payload["rows"], "SPAT-08"))

    wave_f2b = {
        "wave": "F2b",
        "execution_git_sha": "abcdef12",
        "n_arms": 20,
        "target_gates": {
            "SPAT-08": {
                "evaluated": True,
                "mean_outer_inner_ratio": 18.4,
                "passed": True,
                "ci95_low": 14.2,
                "ci95_high": 23.1,
            },
            "SPAT-03": {
                "evaluated": True,
                "mean_seeded_morans_i": 0.41,
                "passed": True,
            },
        },
    }
    wave_f2c = {
        "wave": "F2c",
        "execution_git_sha": "abcdef12",
        "passed": True,
        "n_paired_seeds": 20,
        "delta_f_c": {"median": 0.24, "bootstrap_ci95": {"low": 0.14, "high": 0.35}},
    }
    wave_f3 = {
        "schema_version": "wave_f3_evaluation_v1",
        "execution_git_sha": "abcdef12",
        "pillar2_mucus": {
            "MUC-QPCR-01": {
                "verdict": "partial",
                "observed_median": 2.1e7,
                "observed_unit": "qpcr_copies_per_mg",
                "n_replicates": 20,
                "ci95_low": 1.6e7,
                "ci95_high": 2.8e7,
            }
        },
        "pillar3_hosts": {
            "TR-12": {
                "verdict": "pass",
                "observed_value": -0.62,
                "observed_unit": "spearman_rho_turnover",
                "n_replicates": 20,
            }
        },
        "pillar4_longitudinal_and_kin": {
            "LONG-07": {
                "verdict": "pass",
                "observed_value": 0.78,
                "observed_unit": "dual_absolute_simplex_concordance",
                "n_replicates": 20,
                "ci95_low": 0.56,
                "ci95_high": 0.91,
            }
        },
    }
    wave_f4b = {
        "stage": "F4b",
        "statistical_tier": "CONFIRMATORY_TIER2",
        "execution_git_sha": "abcdef12",
        "n_arms_evaluated": 32,
        "target_updates": {
            "KIN-COL-09": {
                "verdict": "pass",
                "observed_value": 0.972,
                "observed_unit": "b12_shielding_attenuation_fraction",
                "n_replicates": 20,
                "ci95_low": 0.955,
                "ci95_high": 0.989,
            }
        },
    }

    updated = ingest_cycle8_readouts(
        payload,
        [wave_f2b, wave_f2c, wave_f3, wave_f4b],
        capability_summary=cap,
        pr552_baseline_verdicts=pr552,
    )
    assert updated["hygiene_validation"]["passed"] is True
    assert set(updated["ingested_target_ids"]) == {
        "COL-04",
        "KIN-COL-09",
        "LONG-07",
        "MUC-QPCR-01",
        "SPAT-03",
        "SPAT-08",
        "TR-12",
    }

    new_col04 = _row_by_id(updated["rows"], "COL-04")
    assert new_col04["post_cycle8_locked_verdict"] == "pass"
    assert new_col04["post_cycle8_locked_wave_source"] == "F2c"
    assert new_col04["pre_redesign_pr552_verdict"] == orig_col04["pre_redesign_pr552_verdict"]
    assert new_col04["pre_redesign_pr552_observed_median"] == orig_col04["pre_redesign_pr552_observed_median"]

    new_spat08 = _row_by_id(updated["rows"], "SPAT-08")
    assert new_spat08["post_cycle8_locked_verdict"] == "pass"
    assert new_spat08["pre_redesign_pr552_verdict"] == orig_spat08["pre_redesign_pr552_verdict"]

    # Refuses scoring Protocol-Capped target with non-capped verdict
    bad_readout = {
        "targets": {
            "SPAT-DS-01": {"verdict": "pass", "observed_value": 1.0, "observed_unit": "x"}
        }
    }
    with pytest.raises(ValueError, match="Protocol-Capped"):
        ingest_cycle8_readouts(
            payload, [bad_readout], capability_summary=cap, pr552_baseline_verdicts=pr552
        )


def test_prospective_v2_adv001_and_adv016_schemas_and_renderers():
    for pred_id, builder in (
        ("adv001", build_adv001_v2_prediction),
        ("adv016", build_adv016_v2_prediction),
    ):
        spec = builder()
        md = render_prospective_prediction_markdown(spec)
        audit = validate_prospective_prediction_v2(
            spec, markdown_text=md, require_pending_placeholders=True
        )
        assert audit["passed"] is True
        assert spec["study_modality"] == STUDY_MODALITY_COMPUTATIONAL
        assert spec["wet_lab_arm_planned"] is False
        assert spec["wet_lab_arm_assumed"] is False
        assert spec["biosafety_scope_boundaries"] == dict(BIOSAFETY_SCOPE_BOUNDARIES)

        t1 = spec["statistical_reporting_standards"]["tier1_exploratory"]
        t2 = spec["statistical_reporting_standards"]["tier2_confirmatory"]
        assert t1["label"] == TIER1_LABEL
        assert t2["label"] == TIER2_LABEL
        assert t2["proportion_ci_domain"] == "[0, 1]"
        assert tuple(t2["prophage_stratified_endpoints"]) == STRATIFIED_PROPHAGE_ENDPOINTS

        for pred in spec["predictions"]:
            assert pred["post_cycle8_result"] == PENDING_CYCLE8_LOCKED_RUNS
            assert pred["post_cycle8_verdict"] == PENDING_CYCLE8_LOCKED_RUNS

        # Committed template files match deterministic renderer verbatim
        committed_md = (
            REPO_ROOT
            / f"experiments/stage3_scorecard/templates/{pred_id}_prospective_prediction_v2_template.md"
        ).read_text(encoding="utf-8")
        committed_json = load_strict_json(
            f"experiments/stage3_scorecard/templates/{pred_id}_prospective_prediction_v2_template.json",
            trusted_root=REPO_ROOT,
        )
        assert committed_md == md
        assert committed_json == spec


def test_prospective_v2_validator_fail_closed_checks():
    spec = build_adv001_v2_prediction()
    spec["wet_lab_arm_planned"] = True
    with pytest.raises(ScorecardHygieneError) as exc_info:
        validate_prospective_prediction_v2(spec)
    assert any(v.rule == "wet_lab_arm_forbidden_in_v2" for v in exc_info.value.violations)

    spec_fab = build_adv016_v2_prediction()
    spec_fab["predictions"][0]["post_cycle8_result"] = "0.184"
    with pytest.raises(ScorecardHygieneError) as exc_info2:
        validate_prospective_prediction_v2(spec_fab, require_pending_placeholders=True)
    assert any(
        v.rule == "non_pending_pre_campaign_placeholder" for v in exc_info2.value.violations
    )

    spec_ok = build_adv016_v2_prediction()
    bad_md = render_prospective_prediction_markdown(spec_ok) + "\n| Col | $x^2$ |\n"
    with pytest.raises(ScorecardHygieneError) as exc_info3:
        validate_prospective_prediction_v2(spec_ok, markdown_text=bad_md)
    assert any(
        v.rule == "markdown_table_latex_dollar" for v in exc_info3.value.violations
    )


def test_cli_and_safe_path_handling(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # Path traversal outside trusted_root must fail closed
    with pytest.raises(PathValidationError):
        load_strict_json("../outside.json", trusted_root=REPO_ROOT)

    # Round-trip external write helper in tmp_path
    payload = build_scorecard_v2(trusted_root=REPO_ROOT)
    out_csv = tmp_path / "scorecard.csv"
    out_json = tmp_path / "scorecard.json"
    write_scorecard_artifacts(
        payload, output_csv=out_csv, output_json=out_json, allow_external=True
    )
    with out_csv.open("r", encoding="utf-8", newline="") as fh:
        written_rows = list(csv.DictReader(fh))
    assert len(written_rows) == 32
    assert len(UPGRADED_FULLTEXT_IDS) == 2

    # Round-trip prospective template generation in tmp_path
    tpl_summary = generate_all_v2_templates(tmp_path / "templates", allow_external=True)
    assert tpl_summary["adv001"]["validation"]["passed"] is True
    assert tpl_summary["adv016"]["validation"]["passed"] is True

    # Validate CLI exits 0 on committed CSV
    monkeypatch.chdir(REPO_ROOT)
    assert regenerate_main(["validate", "--input", str(DEFAULT_OUTPUT_CSV_REL)]) == 0


def test_validator_rejects_legacy_abstract_only_labels_containing_full_text_substring():
    payload, cap, pr552 = _baseline_payload_and_context()
    for target_id, legacy_label in (
        ("SPAT-05", "Abstract-Only (Full-Text Not retrieved)"),
        ("TR-12", "Abstract-Only (Full-Text Not retrieved — Microbiology 2007)"),
    ):
        rows = copy.deepcopy(payload["rows"])
        _row_by_id(rows, target_id)["source_depth"] = legacy_label
        with pytest.raises(ScorecardHygieneError) as exc_info:
            validate_scorecard_v2(
                rows,
                capability_summary=cap,
                pr552_baseline_verdicts=pr552,
                raise_on_error=True,
            )
        rules = {v.rule for v in exc_info.value.violations}
        assert "stale_abstract_only_source_depth" in rules


def test_native_f2b_f2c_f3_ingestion_and_provenance_boundaries():
    payload, cap, pr552 = _baseline_payload_and_context()

    # Native F2b report (without execution_git_sha) with condition-scoped replicates
    native_f2b = {
        "wave": "F2b",
        "passed": True,
        "n_arms": 40,
        "condition_summaries": {
            "spat08_09_healthy_proximal": {
                "n": 8,
                "metrics": {
                    "spat08_gt_outer_inner_ratio": {
                        "mean": 16.0,
                        "ci95_low": 12.0,
                        "ci95_high": 20.0,
                    }
                },
            },
            "spat08_09_healthy_distal": {
                "n": 10,
                "metrics": {
                    "spat09_frac_outside_inner_50um": {
                        "mean": 0.94,
                        "ci95_low": 0.90,
                        "ci95_high": 0.98,
                    }
                },
            },
            "spat03_lattice_local_seeded": {
                "n": 12,
                "metrics": {
                    "spat03_morans_i": {
                        "mean": 0.44,
                        "ci95_low": 0.36,
                        "ci95_high": 0.52,
                    }
                },
            },
        },
        "target_gates": {
            "SPAT-08": {
                "evaluated": True,
                "conditions": ["spat08_09_healthy_proximal", "spat08_09_healthy_distal"],
                "mean_gt_outer_inner_ratio": 17.5,
                "passed": True,
            },
            "SPAT-09": {
                "evaluated": True,
                "condition": "spat08_09_healthy_distal",
                "mean_frac_outside_inner_50um": 0.94,
                "passed": True,
            },
            "SPAT-03": {
                "evaluated": True,
                "mean_seeded_morans_i": 0.44,
                "passed": True,
            },
        },
    }

    # Native F2c report using bootstrap_median layout and no execution SHA
    native_f2c = {
        "wave": "F2c",
        "passed": True,
        "n_paired_seeds": 20,
        "delta_f_c": {
            "median": 0.24,
            "bootstrap_median": {
                "estimate": 0.24,
                "ci95_low": 0.14,
                "ci95_high": 0.35,
            },
        },
    }

    # Native F3 report with scored_valid only + train/diagnostic COL-07 excluded
    native_f3 = {
        "schema_version": "wave_f3_evaluation_v1",
        "run_metadata": {"git_sha": "deadbeef"},
        "pillar2_mucus": {
            "MUC-16S-01": {
                "partition": "held_out_frozen_validation",
                "relative_abundance_percent_mean": 0.01,
                "scored_valid": True,
            }
        },
        "pillar4_longitudinal_and_kin": {
            "COL-07": {
                "partition": "train_calibration_fit",
                "eligible_for_exit_gate": False,
                "scored_valid": False,
            },
            "KIN-COL-09": {
                "partition": "held_out_frozen_validation",
                "verdict": "pass",
                "observed_value": 0.96,
                "observed_unit": "shielding_fraction",
                "n_replicates": 20,
            },
        },
    }

    updated = ingest_cycle8_readouts(
        payload,
        [native_f2b, native_f2c, native_f3],
        capability_summary=cap,
        pr552_baseline_verdicts=pr552,
    )

    spat08 = _row_by_id(updated["rows"], "SPAT-08")
    assert spat08["post_cycle8_locked_observed_value"] == "17.5"
    assert spat08["post_cycle8_locked_observed_unit"] == "gt_outer_inner_ratio"
    assert spat08["post_cycle8_locked_n_replicates"] == "18"
    assert spat08["post_cycle8_locked_provenance_sha"] == UNSPECIFIED_READOUT_PROVENANCE

    spat09 = _row_by_id(updated["rows"], "SPAT-09")
    assert spat09["post_cycle8_locked_observed_value"] == "0.94"
    assert spat09["post_cycle8_locked_observed_unit"] == "frac_outside_inner_50um"
    assert spat09["post_cycle8_locked_n_replicates"] == "10"
    assert spat09["post_cycle8_locked_ci95_low"] == "0.9"
    assert spat09["post_cycle8_locked_ci95_high"] == "0.98"

    spat03 = _row_by_id(updated["rows"], "SPAT-03")
    assert spat03["post_cycle8_locked_observed_value"] == "0.44"
    assert spat03["post_cycle8_locked_n_replicates"] == "12"

    col04 = _row_by_id(updated["rows"], "COL-04")
    assert col04["post_cycle8_locked_observed_value"] == "0.24"
    assert col04["post_cycle8_locked_ci95_low"] == "0.14"
    assert col04["post_cycle8_locked_ci95_high"] == "0.35"
    assert col04["post_cycle8_locked_provenance_sha"] == UNSPECIFIED_READOUT_PROVENANCE

    muc16s = _row_by_id(updated["rows"], "MUC-16S-01")
    assert muc16s["post_cycle8_locked_verdict"] == "inconclusive"
    assert muc16s["post_cycle8_locked_observed_value"] == "0.01"
    assert muc16s["post_cycle8_locked_observed_unit"] == "percent_relative_abundance"
    assert muc16s["post_cycle8_locked_provenance_sha"] == "deadbeef"

    col07 = _row_by_id(updated["rows"], "COL-07")
    assert col07["post_cycle8_locked_verdict"] == PENDING_POST_CYCLE8_VERDICT

    # Native F4a exploratory report is rejected fail-closed and cannot overwrite F3 KIN-COL-09
    native_f4a = {
        "stage": "F4a",
        "statistical_tier": "EXPLORATORY_TIER1",
        "barred_from_manuscript_null_or_interaction_claims": True,
        "b12_shielding_check": {"pair_count": 12, "pooled_attenuation": 0.50, "passed": False},
    }
    with pytest.raises(ValueError, match="exploratory"):
        ingest_cycle8_readouts(
            payload,
            [native_f3, native_f4a],
            capability_summary=cap,
            pr552_baseline_verdicts=pr552,
        )

    # Native F4b factorial summary without explicit target_updates is rejected (no silent loss)
    native_f4b_unmapped = {
        "stage": "F4b",
        "statistical_tier": "CONFIRMATORY_TIER2",
        "passed": True,
        "cell_summaries": {},
        "stratified_endpoints": {},
    }
    with pytest.raises(ValueError, match="target_updates"):
        ingest_cycle8_readouts(
            payload,
            [native_f4b_unmapped],
            capability_summary=cap,
            pr552_baseline_verdicts=pr552,
        )
