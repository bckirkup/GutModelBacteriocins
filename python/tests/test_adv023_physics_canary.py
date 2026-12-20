"""Regression tests for the ADV-023 live oxygen-preset audit."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
AUDIT = REPO / "experiments/adv023_physics_canary/audit_oxygen_preset.py"


def load_audit():
    spec = importlib.util.spec_from_file_location("adv023_oxygen_audit", AUDIT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_oxygen_audit_passes_live_tissue_robin_healthy_preset(tmp_path: Path) -> None:
    audit = load_audit()
    result = audit.evaluate()
    output_json = tmp_path / "audit.json"
    output_md = tmp_path / "audit.md"
    audit.write_outputs(result, output_json, output_md)

    assert result["pass"] is True
    assert result["criteria"]["lt_1mmHg_at_200um"] is True
    assert result["criteria"]["lt_1mmHg_at_500um"] is True
    assert result["criteria"]["crypt_adjacent_patch_mean_microaerophilic"] is True
    assert result["constants"]["oxygen_vbf_sink_per_s"] == pytest.approx(0.1)
    assert result["constants"]["oxygen_epithelial_transfer_m_s"] == pytest.approx(1.2e-6)
    profile = result["steady_planar_profiles"][-1]["profile"]
    assert profile["z_200um"]["mmHg"] < 1.0
    assert profile["z_500um"]["mmHg"] < 1.0
    assert 1.0 < result["patch_mean_100um"]["mmHg"] < 15.0

    written = json.loads(output_json.read_text())
    assert written["pass"] is True
    assert "PASS" in output_md.read_text()


def test_locked_canary_package_shape_and_operating_points(tmp_path: Path, monkeypatch) -> None:
    spec = importlib.util.spec_from_file_location(
        "adv023_prepare_locked_canary",
        REPO / "experiments/adv023_physics_canary/prepare_locked_canary.py",
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    monkeypatch.chdir(tmp_path)
    manifest = module.write_package(Path("package"))
    assert manifest["array_size"] == 150
    assert manifest["bounded_canary_only"] is True
    assert manifest["full_campaign_authorized"] is False
    assert manifest["shape"]["vivo_seeds"] == 5
    assert manifest["shape"]["vitro_seeds"] == 10
    assert manifest["shape"]["ws2a_seeds"] == 10

    by_family = {}
    for row in manifest["arms"]:
        by_family.setdefault(row["locked_canary_family"], set()).add(row["operating_point"])
    assert by_family == {
        "prophage_vivo": {"unadjusted", "reanchored_y6p36x"},
        "prophage_vitro": {"unadjusted", "reanchored_y6p36x"},
        "workstream2a": {"unadjusted", "reanchored_y6p36x"},
    }

    inputs = sorted(Path("package/jobs").glob("*/input.json"), key=lambda p: int(p.parent.name))
    assert len(inputs) == 150
    for input_path in inputs:
        cfg = json.loads(input_path.read_text())
        assert cfg["metabolism.yield_carbon"] == pytest.approx(3.18)
        assert cfg["metabolism.acid_inhibition_enabled"] is False
        assert cfg["metabolism.acid_inhibition_Ki"] == pytest.approx(2.0)
        assert cfg["layer3.reattach_p0"] == pytest.approx(5.0e-4)
        assert cfg["layer2.bloom_factor"] == pytest.approx(100.0)
        assert cfg["oxygen.preset"] in {"tissue_robin_healthy_dtn", "o2_off"}
        if cfg["oxygen.preset"] == "tissue_robin_healthy_dtn":
            assert cfg.get("oxygen.vbf_sink") != 0.0
        assert cfg["total_time"] == pytest.approx(86400.0)

    vivo_unadjusted = json.loads(inputs[0].read_text())
    vivo_reanchored = json.loads(inputs[15].read_text())
    assert vivo_unadjusted["carbon.epithelial_transfer_coeff"] == pytest.approx(1.3445e-7)
    assert vivo_reanchored["carbon.epithelial_transfer_coeff"] == pytest.approx(1.3445e-7 * 6.36)
    ws_rows = [row for row in manifest["arms"] if row["locked_canary_family"] == "workstream2a"]
    ws_first = json.loads((Path("package/jobs") / str(ws_rows[0]["array_index"]) / "input.json").read_text())
    assert ws_first["oxygen.preset"] == "o2_off"
    assert (ws_first["carbon.boundary_conc"] == pytest.approx(5.0e-3)
            or ws_first["carbon.boundary_conc"] == pytest.approx(3.18e-2))


def load_adv023_module(filename: str, module_name: str):
    spec = importlib.util.spec_from_file_location(
        module_name,
        REPO / "experiments/adv023_physics_canary" / filename,
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_locked_canary_manifest_validation_rejects_campaign_expansion() -> None:
    submit = load_adv023_module("submit_locked_canary.py", "adv023_submit_locked_canary_test")

    assert submit.validate_manifest({
        "package": submit.PACKAGE,
        "bounded_canary_only": True,
        "full_campaign_authorized": False,
        "stop_after_canary": True,
        "array_size": 1,
        "arms": [{}],
    }) == 1
    with pytest.raises(ValueError, match="bounded"):
        submit.validate_manifest({
            "package": submit.PACKAGE,
            "bounded_canary_only": True,
            "full_campaign_authorized": False,
            "stop_after_canary": True,
            "array_size": 151,
            "arms": [{}] * 151,
        })


def test_locked_canary_aggregate_reports_operating_point_ratio() -> None:
    analyze = load_adv023_module("analyze_locked_canary.py", "adv023_analyze_locked_canary_test")
    rows = []
    for point, divisions in (("unadjusted", 100.0), ("reanchored_y6p36x", 500.0)):
        rows.append({
            "locked_canary_family": "prophage_vivo",
            "toxin_arm": "cole2",
            "operating_point": point,
            "analysis_status": "ok",
            "matched_horizon_s": 86400.0,
            "termination_time_s": 86400.0,
            "divisions": divisions,
            "prophage_inductions": divisions / 10.0,
        })

    result = analyze.aggregate(rows)
    comparison = result["unadjusted_to_reanchored_comparisons"][0]

    assert result["analysis_status_counts"] == {"ok": 2}
    assert comparison["divisions_reanchored_over_unadjusted"] == pytest.approx(5.0)
    assert comparison["prophage_inductions_reanchored_over_unadjusted"] == pytest.approx(5.0)


def test_locked_canary_aggregate_retains_zero_and_censors_early_stop() -> None:
    analyze = load_adv023_module("analyze_locked_canary.py", "adv023_analyze_locked_canary_zero_test")
    rows = [
        {
            "locked_canary_family": "workstream2a",
            "treatment": "producer",
            "operating_point": "unadjusted",
            "analysis_status": "ok",
            "matched_horizon_s": 86400.0,
            "termination_time_s": 86400.0,
            "final_producers": 100.0,
        },
        {
            "locked_canary_family": "workstream2a",
            "treatment": "producer",
            "operating_point": "reanchored_y6p36x",
            "analysis_status": "ok",
            "matched_horizon_s": 86400.0,
            "termination_time_s": 86400.0,
            "final_producers": 0.0,
        },
        {
            "locked_canary_family": "workstream2a",
            "treatment": "producer",
            "operating_point": "reanchored_y6p36x",
            "analysis_status": "ok",
            "matched_horizon_s": 86400.0,
            "termination_time_s": 43200.0,
            "final_producers": 1000.0,
        },
    ]

    result = analyze.aggregate(rows)
    comparison = result["unadjusted_to_reanchored_comparisons"][0]
    reanchored = next(
        cell for cell in result["cells"]
        if cell["operating_point"] == "reanchored_y6p36x"
    )

    assert comparison["final_producers_reanchored_over_unadjusted"] == pytest.approx(0.0)
    assert comparison["final_producers_delta"] == pytest.approx(-100.0)
    assert reanchored["matched_horizon_n"] == 1
    assert reanchored["censored_before_matched_horizon_n"] == 1
    assert reanchored["median_final_producers"] == pytest.approx(0.0)


def test_array_children_includes_terminal_and_running_statuses() -> None:
    submit = load_adv023_module("submit_locked_canary.py", "adv023_submit_array_status_test")

    class FakeBatch:
        def list_jobs(self, **kwargs):
            status = kwargs["jobStatus"]
            summaries = []
            if status == "RUNNING":
                summaries.append({"jobId": "job-running"})
            if status == "SUCCEEDED":
                summaries.append({"jobId": "job-succeeded"})
            return {"jobSummaryList": summaries}

        def describe_jobs(self, jobs):
            return {"jobs": [
                {
                    "jobId": job_id,
                    "status": "RUNNING" if job_id == "job-running" else "SUCCEEDED",
                    "arrayProperties": {"index": 0 if job_id == "job-running" else 1},
                }
                for job_id in jobs
            ]}

    children = submit.submit_canary.list_array_children(FakeBatch(), "array-parent")

    assert [child["jobId"] for child in children] == ["job-running", "job-succeeded"]


def test_packing_smoke_requires_instance_type_for_both_children() -> None:
    smoke = load_adv023_module("run_batch_packing_smoke.py", "adv023_packing_smoke_test")

    class FakeBatch:
        def list_jobs(self, **kwargs):
            if kwargs["jobStatus"] != "SUCCEEDED":
                return {"jobSummaryList": []}
            return {"jobSummaryList": [{"jobId": "job-0"}, {"jobId": "job-1"}]}

        def describe_jobs(self, jobs):
            rows = []
            for index, job_id in enumerate(jobs):
                container = {}
                if index == 0:
                    container["containerInstanceArn"] = "arn:aws:ecs:us-east-1:1:container-instance/cluster/ci-0"
                rows.append({
                    "jobId": job_id,
                    "status": "SUCCEEDED",
                    "arrayProperties": {"index": index},
                    "startedAt": 1000,
                    "stoppedAt": 601000,
                    "container": container,
                })
            return {"jobs": rows}

    class FakeEcs:
        def describe_container_instances(self, **kwargs):
            return {"containerInstances": [{"ec2InstanceId": "i-0"}]}

    class FakeEc2:
        def describe_instances(self, **kwargs):
            return {"Reservations": [{"Instances": [{"InstanceType": "g5.2xlarge"}]}]}

    collection = smoke.collect(FakeBatch(), FakeEcs(), FakeEc2(), "array-parent")

    assert len(collection["child_jobs"]) == 2
    assert collection["observed_instance_types"] == ["g5.2xlarge"]
    assert collection["packing_pass"] is False
    assert collection["child_jobs"][1]["instance_type"] is None
