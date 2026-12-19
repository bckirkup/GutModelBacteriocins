"""Geometry and analysis-contract tests for the prioritized prophage core."""
from __future__ import annotations

import importlib.util
import json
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


def test_prioritized_core_scope_counts_and_guards() -> None:
    prepare = _load_module("prepare_core_factorial.py", "prophage_prepare_core_test")
    args = prepare.parse_args([])
    plans = prepare.planned_shards(args)

    assert len(args.seeds) == 20
    assert len(plans["vitro_core"]) == 2880
    assert len(plans["acute_sos_probes"]) == 80
    assert len(plans["vivo_core"]) == 1200
    assert len(plans["vivo_targeted_sublethal"]) == 40
    vitro_meta = [meta for _name, _cfg, meta in plans["vitro_core"]]
    vivo_meta = [meta for _name, _cfg, meta in plans["vivo_core"]]
    assert {row["toxin_arm"] for row in vitro_meta} == set(prepare.DEFAULT_FACTORIAL_TOXIN_ARMS)
    assert {row["producer_state"] for row in vitro_meta} == set(prepare.VITRO_PRODUCER_STATES)
    assert {row["producer_state"] for row in vivo_meta} == set(prepare.VIVO_PRODUCER_STATES)
    assert "cryptic_only" not in {row["producer_state"] for row in vivo_meta}
    assert {row["toxin_arm"] for row in vivo_meta} == set(prepare.VIVO_TOXIN_ARMS)
    targeted_meta = [meta for _name, _cfg, meta in plans["vivo_targeted_sublethal"]]
    assert {row["toxin_arm"] for row in targeted_meta} == {"cole2_sublethal_dnase"}
    assert {row["b12_label"] for row in targeted_meta} == {"1pM"}


def test_core_manifest_validator_accepts_generated_geometry(tmp_path, monkeypatch) -> None:
    prepare = _load_module("prepare_core_factorial.py", "prophage_prepare_core_test")
    validate = _load_module("validate_core_manifest.py", "prophage_validate_core_test")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(prepare, "git_head", lambda: "0" * 40)
    manifest = prepare.write_package(prepare.parse_args(["--output-dir", str(tmp_path / "package")]))

    report = validate.validate(manifest)

    assert report["valid"] is True
    assert report["array_size"] == 4200
    assert report["shards"]["vitro_core"]["paired_seed_count"] == 20
    assert report["shards"]["vivo_core"]["paired_seed_count"] == 20


def _write_series(arm_dir: pathlib.Path, timeseries: list[dict[str, float]]) -> None:
    arm_dir.mkdir(parents=True)
    keys = sorted(timeseries[0])
    lines = [",".join(keys)]
    lines.extend(",".join(str(row[key]) for key in keys) for row in timeseries)
    (arm_dir / "summary.csv").write_text("\n".join(lines) + "\n")


def _series(inductions: float, end_time: float) -> list[dict[str, float]]:
    rows = [
        {
            "time_s": 300.0,
            "prophage_inductions": inductions,
            "prophage_bacterium_seconds": 1000.0,
            "prophage_inducible_bacterium_seconds": 500.0,
        }
    ]
    if end_time > 300.0:
        rows.append({
            "time_s": end_time,
            "prophage_inductions": inductions,
            "prophage_bacterium_seconds": 1000.0,
            "prophage_inducible_bacterium_seconds": 500.0,
        })
    return rows


def test_core_paired_contrasts_use_full_cell_and_common_window(tmp_path, monkeypatch) -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    monkeypatch.chdir(tmp_path)
    rows = []
    for community, offset in (("human_commensal", 0.0), ("murine_monoxenic", 100.0)):
        for toxin, inductions, end in (
            ("cole2", 20.0 + offset, 300.0),
            ("null", 10.0 + offset, 400.0),
            ("cole2_kill_null", 12.0 + offset, 500.0),
        ):
            arm = f"{community}_{toxin}_s1"
            _write_series(tmp_path / arm, _series(inductions, end))
            rows.append({
                "arm": arm,
                "analysis_status": "ok",
                "physical_regime": "vitro",
                "community_context": community,
                "b12_label": "1pM",
                "producer_state": "inducible_lysogen",
                "toxin_arm": toxin,
                "seed": 1,
            })

    paired = collect.compute_paired_common_window_rows(rows, tmp_path)

    human = [row for row in paired if row["community_context"] == "human_commensal" and row["contrast"] == "cole2_minus_null"]
    murine = [row for row in paired if row["community_context"] == "murine_monoxenic" and row["contrast"] == "cole2_minus_null"]
    assert len(human) == 1
    assert len(murine) == 1
    assert human[0]["induction_delta"] == pytest.approx(10.0)
    assert murine[0]["induction_delta"] == pytest.approx(10.0)
    assert human[0]["common_window_time_s"] == pytest.approx(300.0)
    kill_null = [row for row in paired if row["contrast"] == "cole2_minus_kill_null"]
    assert len(kill_null) == 2


def test_core_integrity_requires_exact_clean_execution_sha() -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    sha = "a" * 40
    rows = [
        {"arm": "good", "analysis_status": "ok", "git_sha_full": sha},
        {"arm": "dirty", "analysis_status": "ok", "git_sha_full": sha + "-dirty"},
    ]

    report = collect.integrity_summary(rows, {"execution_source_sha": sha})

    assert report["execution_sha_exact_match"] is False
    assert report["execution_sha_mismatch_count"] == 1
    assert report["dirty_suffix_count"] == 1
    assert report["dirty_suffix_arms"] == ["dirty"]


def test_core_identity_binds_manifest_hash_and_allows_submitted_subset(tmp_path) -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    package_dir = tmp_path / "package"
    package_dir.mkdir()
    sha = "a" * 40
    manifest = {
        "package": collect.PACKAGE,
        "execution_source_sha": sha,
        "array_size": 2,
        "shards": {
            "vitro_core": {"array_size": 1, "arms": [{"arm": "vitro", "array_index": 0}]},
            "vivo_core": {"array_size": 1, "arms": [{"arm": "vivo", "array_index": 0}]},
        },
    }
    (package_dir / "manifest.json").write_text(json.dumps(manifest))
    record = {
        "package": collect.PACKAGE,
        "execution_source_sha": sha,
        "manifest_sha256": collect.manifest_file_sha256(package_dir),
        "shards": {"vitro_core": {"array_job_id": "job"}},
    }

    collect.validate_identity(manifest, record, package_dir)
    narrowed = collect.submitted_manifest(manifest, record)

    assert narrowed["array_size"] == 1
    assert list(narrowed["shards"]) == ["vitro_core"]

    manifest["paired_seeds"] = [2, 1]
    (package_dir / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="manifest hash"):
        collect.validate_identity(manifest, record, package_dir)


def test_core_cached_download_rows_must_match_current_submission_prefix() -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    manifest = {
        "shards": {
            "vitro_core": {"array_size": 1, "arms": [{"arm": "vitro", "array_index": 0}]},
        }
    }
    record = {
        "shards": {
            "vitro_core": {"output_s3_prefix": "s3://bucket/run-b/outputs/vitro_core"},
        }
    }
    correct = [{"arm": "vitro", "uri": "s3://bucket/run-b/outputs/vitro_core/0/output.h5.gz"}]
    wrong_run = [{"arm": "vitro", "uri": "s3://bucket/run-a/outputs/vitro_core/0/output.h5.gz"}]

    collect.validate_cached_download_rows(correct, manifest, record)
    with pytest.raises(ValueError, match="different submission prefix"):
        collect.validate_cached_download_rows(wrong_run, manifest, record)
    with pytest.raises(ValueError, match="exactly this submission"):
        collect.validate_cached_download_rows([], manifest, record)


def test_core_campaign_region_ignores_unrelated_default_region(monkeypatch) -> None:
    submit = _load_module("submit_core_factorial.py", "prophage_submit_core_region_test")
    monkeypatch.delenv("AWS_REGION", raising=False)
    monkeypatch.setenv("AWS_DEFAULT_REGION", "us-west-2")
    assert submit.campaign_region() == "us-east-1"
    monkeypatch.setenv("AWS_REGION", "eu-west-1")
    assert submit.campaign_region() == "eu-west-1"


def test_core_dry_run_record_path_cannot_replace_live_record() -> None:
    submit = _load_module("submit_core_factorial.py", "prophage_submit_core_test")

    assert submit.default_record_path(False).name == "CORE_FACTORIAL_AWS_RECORD.json"
    assert submit.default_record_path(True).name == "CORE_FACTORIAL_AWS_RECORD.dryrun.json"
    assert submit.default_record_path(True).parent.name == "core_factorial_run"


def test_core_missing_outputs_are_incomplete_and_fail_integrity() -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    manifest = {
        "shards": {
            "vitro_core": {
                "array_size": 2,
                "arms": [
                    {"arm": "present", "array_index": 0, "seed": 1},
                    {"arm": "missing", "array_index": 1, "seed": 1},
                ],
            },
        }
    }
    rows = collect.ensure_expected_analysis_rows(
        [{"arm": "present", "analysis_status": "ok", "git_sha_full": "a" * 40}],
        manifest,
    )

    assert len(rows) == 2
    assert rows[1]["arm"] == "missing"
    assert rows[1]["analysis_status"] == "missing_output"
    integrity = collect.integrity_summary(rows, {"execution_source_sha": "a" * 40})
    assert integrity["incomplete_analysis_count"] == 1
    assert collect.integrity_failure_count(integrity) >= 1


def test_core_resumed_submission_uses_record_sha_and_ignores_record_dirty_bit(monkeypatch) -> None:
    submit = _load_module("submit_core_factorial.py", "prophage_submit_core_test")
    sha = "a" * 40
    record_path = submit.default_record_path(False)
    record_relative = record_path.relative_to(submit.CANARY_REPO)

    def fake_git_output(args):
        if args[:2] == ["rev-parse", "HEAD"]:
            return "b" * 40
        return f"M {record_relative}"

    monkeypatch.setattr(submit, "git_output", fake_git_output)
    assert submit.verify_core_execution_sha({"execution_source_sha": sha}, record_path, True) == sha
    with pytest.raises(ValueError, match="clean HEAD"):
        submit.verify_core_execution_sha({"execution_source_sha": sha}, record_path, False)


def test_core_resumed_submission_rejects_changed_execution_settings() -> None:
    submit = _load_module("submit_core_factorial.py", "prophage_submit_core_test")
    existing = {"image": "image-a", "job_queue": "queue-a", "job_definition": "def-a"}

    submit.validate_existing_execution_settings(existing, "image-a", "queue-a", "def-a")
    with pytest.raises(ValueError, match="image"):
        submit.validate_existing_execution_settings(existing, "image-b", "queue-a", "def-a")


def test_core_working_record_path_is_scoped_to_output_record(tmp_path) -> None:
    submit = _load_module("submit_core_factorial.py", "prophage_submit_core_test")
    first = submit.working_record_path(tmp_path / "first.json")
    second = submit.working_record_path(tmp_path / "second.json")

    assert first != second
    assert first.parent.name == "core_factorial_run"
    assert first.name.startswith("first.")
    assert second.name.startswith("second.")


def _write_minimal_h5(arm_dir: pathlib.Path, steps: list[int]) -> None:
    h5py = pytest.importorskip("h5py")
    arm_dir.mkdir(parents=True)
    with h5py.File(arm_dir / "output.h5", "w") as handle:
        provenance = handle.create_group("run_provenance")
        provenance.create_dataset("git_sha", data=b"a" * 40)
        provenance.create_dataset("termination_cause", data=b"horizon_reached")
        provenance.create_dataset("termination_step", data=[max(steps, default=14400)])
        provenance.create_dataset("termination_time", data=[max(steps, default=14400) * 60.0])
        provenance.create_dataset("termination_wall_seconds", data=[123.0])
        summary = handle.create_group("summary")
        for step in steps:
            step_group = summary.create_group(f"step_{step:06d}")
            step_group.create_dataset("step", data=[step])
            step_group.create_dataset("time", data=[step * 60.0])
            step_group.create_dataset("n_total", data=[1.0])
            step_group.create_group("events")


def test_core_restart_suffix_hdf5_is_flagged(tmp_path) -> None:
    analyze = _load_module("analyze.py", "prophage_analyze_core_test")
    arm_dir = tmp_path / "restart_suffix"
    _write_minimal_h5(arm_dir, [6480, 6540])

    row, timeseries = analyze.analyze_arm(arm_dir)

    assert len(timeseries) == 2
    assert row["analysis_status"] == "ok"
    assert row["output_series_status"] == "truncated_restart_output"
    assert row["summary_first_step"] == pytest.approx(6480.0)
    assert row["summary_final_step"] == pytest.approx(6540.0)
    assert row["summary_row_count"] == 2


def test_core_empty_hdf5_provenance_is_strict_json(tmp_path) -> None:
    analyze = _load_module("analyze.py", "prophage_analyze_core_test")
    arm_dir = tmp_path / "empty_series"
    _write_minimal_h5(arm_dir, [])

    row, timeseries = analyze.analyze_arm(arm_dir)

    assert timeseries == []
    assert row["analysis_status"] == "no_summary_rows"
    provenance_text = (arm_dir / "provenance.json").read_text()
    provenance = json.loads(
        provenance_text,
        parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)),
    )
    assert provenance["summary_first_step"] is None
    assert provenance["summary_final_step"] is None
    assert provenance["output_series_status"] == "no_summary_rows"


def test_core_zero_start_hdf5_is_not_truncated(tmp_path) -> None:
    analyze = _load_module("analyze.py", "prophage_analyze_core_test")
    arm_dir = tmp_path / "full_series"
    _write_minimal_h5(arm_dir, [0, 60])

    row, _timeseries = analyze.analyze_arm(arm_dir)

    assert row["analysis_status"] == "ok"
    assert row["output_series_status"] == "ok"
    assert row["summary_first_step"] == pytest.approx(0.0)


def test_core_cached_empty_series_preserves_completion_diagnostics(tmp_path) -> None:
    analyze = _load_module("analyze.py", "prophage_analyze_core_test")
    arm_dir = tmp_path / "cached_empty_series"
    _write_minimal_h5(arm_dir, [])

    fresh_row, _ = analyze.analyze_arm(arm_dir)
    (arm_dir / "output.h5").unlink()
    cached_row, cached_timeseries = analyze.analyze_arm(arm_dir, allow_extracted=True)

    assert fresh_row["analysis_status"] == "no_summary_rows"
    assert cached_timeseries == []
    assert cached_row["analysis_status"] == "no_summary_rows"
    assert cached_row["output_series_status"] == "no_summary_rows"
    assert cached_row["termination_step"] == pytest.approx(14400.0)
    assert cached_row["termination_time_s"] == pytest.approx(864000.0)
    assert cached_row["termination_wall_seconds"] == pytest.approx(123.0)
    assert cached_row["summary_row_count"] == 0


def test_core_integrity_counts_restart_truncation_and_retries() -> None:
    collect = _load_module("collect_core_factorial.py", "prophage_collect_core_test")
    rows = [
        {"arm": "clean", "analysis_status": "ok", "git_sha_full": "a" * 40, "batch_attempt_count": 1},
        {"arm": "truncated", "analysis_status": "ok", "output_series_status": "truncated_restart_output", "git_sha_full": "a" * 40, "batch_attempt_count": 2},
    ]

    integrity = collect.integrity_summary(rows, {"execution_source_sha": "a" * 40})

    assert integrity["truncated_restart_output_count"] == 1
    assert integrity["truncated_restart_output_arms"] == ["truncated"]
    assert integrity["batch_retried_count"] == 1
    assert integrity["batch_retried_arms"] == ["truncated"]
    assert integrity["incomplete_analysis_count"] == 0
    assert collect.integrity_failure_count(integrity) >= 1
