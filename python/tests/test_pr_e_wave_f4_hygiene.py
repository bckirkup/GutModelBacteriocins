"""PR-E Wave F4a/F4b offline hygiene regression tests (ADV-030, ADV-035, ADV-053, ADV-054)."""

from __future__ import annotations

import json
import math
import shutil
import sys
import uuid
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
if str(EXPERIMENTS_DIR) not in sys.path:
    sys.path.insert(0, str(EXPERIMENTS_DIR))

from stage3_scorecard.hygiene_validator import (
    validate_markdown_table_column_counts,
    validate_markdown_tables_no_latex,
)
from wave_f4.analyze_f4b_pr645_and_sublethal import (
    DEFAULT_F4A_EVAL_REL,
    DEFAULT_F4B_EVAL_REL,
    DEFAULT_JSON_OUT_REL,
    DEFAULT_MD_OUT_REL,
    TARGET_CELL_ID,
    render_disclosure_markdown,
    run_offline_analysis,
    validate_output_destinations,
)
from wave_f4.analyze_f4b_pr645_and_sublethal import main as f4b_offline_main
from wave_f4.evaluators import (
    PHASE_SHIELDED_BASAL_MAX_H_NUC_PER_S,
    _classify_phase_regime,
)

from gut_ibm_tools.path_utils import PathValidationError


def _assert_json_close(
    actual: object,
    expected: object,
    *,
    rel_tol: float = 1e-11,
    abs_tol: float = 1e-15,
    path: str = "$",
) -> None:
    """Recursively compare JSON payloads with exact non-float checks and float ULP tolerance."""
    if isinstance(expected, dict):
        assert isinstance(actual, dict), f"{path}: expected dict, got {type(actual).__name__}"
        assert set(actual.keys()) == set(expected.keys()), (
            f"{path}: key mismatch actual={sorted(actual.keys())} expected={sorted(expected.keys())}"
        )
        for key in expected:
            _assert_json_close(
                actual[key],
                expected[key],
                rel_tol=rel_tol,
                abs_tol=abs_tol,
                path=f"{path}.{key}",
            )
    elif isinstance(expected, list):
        assert isinstance(actual, list), f"{path}: expected list, got {type(actual).__name__}"
        assert len(actual) == len(expected), (
            f"{path}: length mismatch actual={len(actual)} expected={len(expected)}"
        )
        for idx, (a_item, e_item) in enumerate(zip(actual, expected)):
            _assert_json_close(
                a_item,
                e_item,
                rel_tol=rel_tol,
                abs_tol=abs_tol,
                path=f"{path}[{idx}]",
            )
    elif isinstance(expected, bool) or expected is None or isinstance(expected, str):
        assert type(actual) is type(expected), (
            f"{path}: type mismatch actual={type(actual).__name__} expected={type(expected).__name__}"
        )
        assert actual == expected, f"{path}: {actual!r} != {expected!r}"
    elif isinstance(expected, int):
        assert isinstance(actual, int), f"{path}: expected int, got {type(actual).__name__}"
        assert not isinstance(actual, bool), f"{path}: expected int, got bool"
        assert actual == expected, f"{path}: {actual!r} != {expected!r}"
    elif isinstance(expected, float):
        assert isinstance(actual, float), f"{path}: expected float, got {type(actual).__name__}"
        assert math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol), (
            f"{path}: float mismatch actual={actual!r} expected={expected!r}"
        )
    else:
        assert actual == expected, f"{path}: {actual!r} != {expected!r}"


def _make_group_summary(
    *,
    h_nuc: float,
    h_spont: float,
    ret_med: float = 2.0,
    vir_mean: float = 2500.0,
) -> dict:
    return {
        "lysogen_normalized_hazard": {
            "h_nuclease": {"pooled_per_s": h_nuc},
            "h_spont": {"pooled_per_s": h_spont},
            "h_ros": {"pooled_per_s": 0.0},
        },
        "reservoir_metrics": {"day5_lysogen_retention_median": ret_med},
        "secondary_lytic_kills": {"mean_virions_released": vir_mean},
    }


def test_f4a_phase_classifier_fixes_murine_active_nuclease_misclassification():
    assert PHASE_SHIELDED_BASAL_MAX_H_NUC_PER_S == pytest.approx(1.0e-8)

    # Exact archived phase_screen:murine:cole2:1pM metrics (558.4 inductions, h_nuc=1.662e-7)
    murine_1pM = _make_group_summary(
        h_nuc=1.662164510803099e-7,
        h_spont=2.0e-6,
        ret_med=4.325,
        vir_mean=10726.65,
    )
    label = _classify_phase_regime(murine_1pM, null_reference=None)
    assert label == "HIGH_BASAL_ACTIVE_NUCLEASE"
    assert label != "SHIELDED_BASAL"

    # Shielded murine arm (h_nuc <= 1e-8 AND <= 0.1 * h_spont) IS SHIELDED_BASAL
    murine_shielded = _make_group_summary(
        h_nuc=5.0e-10,
        h_spont=2.0e-6,
        ret_med=4.0,
        vir_mean=9000.0,
    )
    assert _classify_phase_regime(murine_shielded, null_reference=None) == "SHIELDED_BASAL"

    # Human arms retain exact expected regime labels
    human_null = _make_group_summary(h_nuc=0.0, h_spont=1.2e-7, ret_med=1.89, vir_mean=1914.22)
    assert _classify_phase_regime(human_null, human_null) == "SHIELDED_BASAL"

    human_3nM = _make_group_summary(h_nuc=4.47e-9, h_spont=1.2e-7, ret_med=1.57, vir_mean=2193.73)
    assert _classify_phase_regime(human_3nM, human_null) == "SHIELDED_BASAL"

    human_1pM = _make_group_summary(h_nuc=5.626e-8, h_spont=1.2e-7, ret_med=2.15, vir_mean=2767.27)
    assert _classify_phase_regime(human_1pM, human_null) == "MIXED_TRANSITION"

    # Non-shielded distinct mechanistic regimes still classify properly
    depleted = _make_group_summary(h_nuc=6.0e-8, h_spont=1.2e-7, ret_med=0.25, vir_mean=900.0)
    assert _classify_phase_regime(depleted, human_null) == "RESERVOIR_DEPLETION_DOMINATED"

    boomerang = _make_group_summary(h_nuc=3.0e-7, h_spont=1.2e-7, ret_med=1.5, vir_mean=5000.0)
    assert _classify_phase_regime(boomerang, human_null) == "DNASE_BOOMERANG_AMPLIFICATION"

    nan_arm = _make_group_summary(h_nuc=math.nan, h_spont=1.2e-7)
    assert _classify_phase_regime(nan_arm, human_null) == "SHIELDED_BASAL"


def test_offline_f4a_reclassification_on_archived_evaluation_json():
    payload = run_offline_analysis(
        f4b_eval_path=REPO_ROOT / DEFAULT_F4B_EVAL_REL,
        f4a_eval_path=REPO_ROOT / DEFAULT_F4A_EVAL_REL,
    )
    reclass = payload["wave_f4a_phase_boundary_reclassification"]

    murine = reclass["phase_screen:murine:cole2:1pM"]
    assert murine["archived_regime_classification"] == "SHIELDED_BASAL"
    assert murine["reclassified_regime"] == "HIGH_BASAL_ACTIVE_NUCLEASE"
    assert murine["changed"] is True
    assert murine["mean_primary_inductions"] == pytest.approx(558.4, abs=1e-6)
    assert murine["h_nuclease_pooled_per_s"] == pytest.approx(1.662164510803099e-7, rel=1e-6)

    # All 5 human groups keep their exact archived classifications
    for gid in (
        "phase_screen:human:cole2:1pM",
        "phase_screen:human:cole2:3nM",
        "phase_screen:human:cole2:44p3nM",
        "phase_screen:human:cole2:1uM",
        "phase_screen:human:cole2_kill_null:1pM",
    ):
        assert reclass[gid]["changed"] is False


def test_offline_f4b_sublethal_dnase_contrasts_and_pr645_disclosure():
    payload = run_offline_analysis(
        f4b_eval_path=REPO_ROOT / DEFAULT_F4B_EVAL_REL,
        f4a_eval_path=REPO_ROOT / DEFAULT_F4A_EVAL_REL,
    )
    md = render_disclosure_markdown(payload)

    # Committed artifacts match deterministic offline generator verbatim
    committed_json = json.loads((REPO_ROOT / DEFAULT_JSON_OUT_REL).read_text(encoding="utf-8"))
    committed_md = (REPO_ROOT / DEFAULT_MD_OUT_REL).read_text(encoding="utf-8")
    _assert_json_close(committed_json, payload, rel_tol=1e-11, abs_tol=1e-15)
    assert committed_md == md

    # Zero LaTeX $ delimiters in Markdown tables
    assert validate_markdown_tables_no_latex(md, document_label="WAVE_F4B_PR645_DISCLOSURE_SUPPLEMENT") == []

    # Target sublethal DNase metrics match archived Wave F4b evaluation
    prof = payload["sublethal_dnase_profile"]
    assert prof["cell_id"] == TARGET_CELL_ID
    assert prof["n_replicates"] == 20
    assert prof["primary_prophage_induction_mean"] == pytest.approx(12.3, abs=1e-6)
    assert prof["secondary_lytic_kills_mean"] == pytest.approx(239.7, abs=1e-6)
    assert prof["secondary_to_primary_ratio_of_means"] == pytest.approx(19.4878, abs=1e-3)
    assert prof["mean_virions_released"] == pytest.approx(3049.2, abs=1e-2)

    # Sublethal DNase vs lethal ColE2: no statistically significant difference on any channel
    by_ep = payload["sublethal_dnase_contrasts_by_endpoint"]
    for ep in (
        "primary_prophage_induction",
        "lysogen_normalized_hazard",
        "secondary_lytic_kills",
        "lysogenic_conversions",
    ):
        vs_cole2 = by_ep[ep]["susceptible:cole2:1pM"]
        assert vs_cole2["p_value_holm_within_endpoint"] > 0.5
        assert vs_cole2["holm_significant_alpha05_within_endpoint"] is False

    # Sublethal DNase vs DNase-null comparators: significantly elevates primary induction and h_nuclease
    for null_comp in (
        "susceptible:cole2_kill_null:1pM",
        "susceptible:matched_non_dnase_comparator:1pM",
        "susceptible:null:1pM",
    ):
        assert by_ep["primary_prophage_induction"][null_comp]["p_value_holm_within_endpoint"] < 0.01
        assert by_ep["lysogen_normalized_hazard"][null_comp]["p_value_holm_within_endpoint"] < 1e-6
        assert by_ep["secondary_lytic_kills"][null_comp]["p_value_holm_within_endpoint"] < 0.05
        # Total hazard ratio stays inside +/- 2.5x (+/- 0.398 log10) human TOST margin
        log10_r = payload["sublethal_dnase_log10_total_hazard_contrasts"][null_comp]
        assert log10_r["tost_equivalent_alpha05"] is True
        assert log10_r["tost_p_value"] < 0.001
        # Exact conditional binomial rate-ratio cross-check confirms elevation
        exact_r = payload["sublethal_dnase_exact_poisson_rate_ratio_crosscheck"][null_comp]
        assert exact_r["rate_ratio"] > 1.3
        assert exact_r["p_value_holm"] < 0.02

    # PR #645 verbatim diagnostic warnings archived alongside amended Holm FWER = 0.01 pass
    pr645 = payload["pr645_poisson_reconciliation_disclosure"]
    assert pr645["schema_version"] == "wave_f4_poisson_reconciliation_gate.v2"
    assert pr645["passed"] is True
    assert pr645["post_hoc_amendment_status"] == "POST_HOC_AMENDMENT_PR645"
    assert pr645["outlier_detection"]["per_arm"]["n_fwer_rejected"] == 0
    assert pr645["outlier_detection"]["pooled_cells"]["n_fwer_rejected"] == 0
    warnings = pr645["verbatim_unadjusted_diagnostic_warnings"]
    assert len(warnings) == 2

    # Every verbatim warning string appears in the Markdown supplement
    for w in warnings:
        for msg in w["unadjusted_failures"]:
            assert msg in md
    assert "f4b_interaction_indlys_cole2_1uM_s20280515" in md
    assert "inducible_lysogen:matched_non_dnase_comparator:1uM" in md
    assert "post hoc amendment" in md.lower()


def test_offline_f4b_disclosure_markdown_table_columns_match_headers():
    committed_md = (REPO_ROOT / DEFAULT_MD_OUT_REL).read_text(encoding="utf-8")
    assert validate_markdown_table_column_counts(
        committed_md, document_label="WAVE_F4B_PR645_DISCLOSURE_SUPPLEMENT"
    ) == []


@pytest.mark.parametrize(
    ("json_rel", "md_rel", "match"),
    [
        (
            "experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/blocked.json",
            "experiments/wave_f4/safe_unused.md",
            "locked archive directory",
        ),
        (
            "experiments/wave_f4/safe_unused.json",
            "experiments/cycle8_ops/blocked.md",
            "locked archive directory",
        ),
        (
            "experiments/wave_f4/prelaunch_cycle8/blocked.json",
            "experiments/wave_f4/safe_unused.md",
            "locked archive directory",
        ),
        (
            "experiments/wave_f4/same_target.out",
            "experiments/wave_f4/same_target.out",
            "same file",
        ),
    ],
)
def test_validate_output_destinations_blocks_locked_archives_and_collisions(
    json_rel: str,
    md_rel: str,
    match: str,
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.chdir(REPO_ROOT)
    inputs = (REPO_ROOT / DEFAULT_F4B_EVAL_REL, REPO_ROOT / DEFAULT_F4A_EVAL_REL)
    with pytest.raises(PathValidationError, match=match):
        validate_output_destinations(
            json_out=Path(json_rel),
            md_out=Path(md_rel),
            input_paths=inputs,
            require_within_cwd=True,
        )


def test_validate_output_destinations_blocks_input_overwrite_and_writes_neither_on_cli_error(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    # Input-file overwrite check independent of locked archive directories
    fake_f4b = tmp_path / "f4b.json"
    fake_f4a = tmp_path / "f4a.json"
    fake_f4b.write_text("{}", encoding="utf-8")
    fake_f4a.write_text("{}", encoding="utf-8")

    with pytest.raises(PathValidationError, match="read-only input file"):
        validate_output_destinations(
            json_out=fake_f4b,
            md_out=tmp_path / "out.md",
            input_paths=(fake_f4b, fake_f4a),
            locked_dirs=(),
        )
    with pytest.raises(PathValidationError, match="read-only input file"):
        validate_output_destinations(
            json_out=tmp_path / "out.json",
            md_out=fake_f4a,
            input_paths=(fake_f4b, fake_f4a),
            locked_dirs=(),
        )

    # CLI validates both destinations BEFORE writing either file
    monkeypatch.chdir(REPO_ROOT)
    scratch_dir = REPO_ROOT / "experiments" / "wave_f4" / f"tmp_guard_{uuid.uuid4().hex[:8]}"
    valid_json = scratch_dir / "should_not_exist.json"
    try:
        with pytest.raises(PathValidationError, match="locked archive directory"):
            f4b_offline_main(
                [
                    "--f4b-eval",
                    str(DEFAULT_F4B_EVAL_REL),
                    "--f4a-eval",
                    str(DEFAULT_F4A_EVAL_REL),
                    "--json-out",
                    str(valid_json.relative_to(REPO_ROOT)),
                    "--md-out",
                    "experiments/cycle8_ops/must_not_write.md",
                ]
            )
        assert not valid_json.exists()
        assert not scratch_dir.exists()
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)


def test_offline_analysis_and_cli_succeed_with_relative_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
):
    # Direct API call with repo-relative input paths
    payload = run_offline_analysis(
        f4b_eval_path=DEFAULT_F4B_EVAL_REL,
        f4a_eval_path=DEFAULT_F4A_EVAL_REL,
    )
    assert payload["sources_read_only"]["wave_f4b_evaluation"] == str(DEFAULT_F4B_EVAL_REL)
    assert payload["sources_read_only"]["wave_f4a_evaluation"] == str(DEFAULT_F4A_EVAL_REL)

    # CLI from REPO_ROOT with repo-relative inputs and repo-relative outputs
    monkeypatch.chdir(REPO_ROOT)
    scratch_dir = REPO_ROOT / "experiments" / "wave_f4" / f"tmp_rel_{uuid.uuid4().hex[:8]}"
    rel_json = scratch_dir.relative_to(REPO_ROOT) / "contrasts.json"
    rel_md = scratch_dir.relative_to(REPO_ROOT) / "disclosure.md"
    try:
        rc = f4b_offline_main(
            [
                "--f4b-eval",
                str(DEFAULT_F4B_EVAL_REL),
                "--f4a-eval",
                str(DEFAULT_F4A_EVAL_REL),
                "--json-out",
                str(rel_json),
                "--md-out",
                str(rel_md),
            ]
        )
        assert rc == 0
        summary = json.loads(capsys.readouterr().out)
        assert summary["json_out"] == str(rel_json)
        assert summary["md_out"] == str(rel_md)
        written_json = json.loads((REPO_ROOT / rel_json).read_text(encoding="utf-8"))
        _assert_json_close(written_json, payload, rel_tol=1e-11, abs_tol=1e-15)
        assert (REPO_ROOT / rel_md).read_text(encoding="utf-8") == render_disclosure_markdown(
            payload
        )
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)

    # CLI from external cwd with repo-relative inputs and cwd-relative outputs
    monkeypatch.chdir(tmp_path)
    rc_ext = f4b_offline_main(
        [
            "--f4b-eval",
            str(DEFAULT_F4B_EVAL_REL),
            "--f4a-eval",
            str(DEFAULT_F4A_EVAL_REL),
            "--json-out",
            "out/contrasts.json",
            "--md-out",
            "out/disclosure.md",
        ]
    )
    assert rc_ext == 0
    ext_summary = json.loads(capsys.readouterr().out)
    assert Path(ext_summary["json_out"]) == (tmp_path / "out/contrasts.json").resolve()
    assert Path(ext_summary["md_out"]) == (tmp_path / "out/disclosure.md").resolve()
    assert (tmp_path / "out/contrasts.json").is_file()
    assert (tmp_path / "out/disclosure.md").is_file()
