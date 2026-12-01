"""Tests for the GPU cost/benefit benchmark harness."""

from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path

import h5py
import pytest

import gut_ibm_tools.gpu_cost_benefit as benchmark
from gut_ibm_tools.gpu_cost_benefit import (
    ARM_MATRIX,
    UPTAKE_LIMIT_KEY,
    generate_configs,
    merge_results,
    render_report,
    run_one_arm,
)
from gut_ibm_tools.path_utils import PathValidationError


def _write_config(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


def _make_binary(path: Path) -> Path:
    path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


def _base_configs(tmp_path: Path) -> tuple[Path, dict[str, Path]]:
    base = tmp_path / "base.json"
    _write_config(
        base,
        {
            "total_time": 60,
            "bio_dt": 60,
            "initial_strains": [],
            "domain_x": 0.0006,
            "domain_y": 0.0006,
            "domain_z": 0.0001,
            "grid_dx": 2e-6,
        },
    )
    scales = {}
    for scale in ("s0", "s1", "s2"):
        path = tmp_path / f"{scale}.json"
        _write_config(path, {"total_time": 600, "initial_strains": []})
        scales[scale] = path
    return base, scales


def test_matrix_matches_reconciled_scopes() -> None:
    assert benchmark.SCALES == ("s0", "s1", "s2", "p1")
    for arm in ("A1", "A2"):
        assert ARM_MATRIX[arm]["accepted_placements"] == {"host"}
    assert ARM_MATRIX["A3"]["accepted_placements"] == {"host"}
    for arm in ("A4", "A5"):
        assert ARM_MATRIX[arm]["accepted_placements"] == {"device"}
    assert ARM_MATRIX["A6"]["accepted_placements"] == {"device_delivery"}
    assert "blocked_reason" not in ARM_MATRIX["A6"]
    assert ARM_MATRIX["D3"]["status"] == "blocked"
    assert ARM_MATRIX["D3"]["accepted_placements"] == {"host"}
    assert ARM_MATRIX["D3"]["blocked_reason"] == (
        "corrected sealed kernel routes to host fallback by design (#394)"
    )
    assert all("mixed" not in item["accepted_placements"] for item in ARM_MATRIX.values())
    assert all(ARM_MATRIX[arm]["scales"] == ("s1", "s2") for arm in ("A1", "A6"))
    assert all(ARM_MATRIX[arm]["scales"] == ("s0",) for arm in ("B1", "C1", "D1"))


def test_precision_matrix_uses_five_outcome_arms() -> None:
    assert {"E1", "E2", "E3", "E4", "E2r"} <= set(ARM_MATRIX)
    expected = {
        "E1": ("none", False, "host"),
        "E2": ("none", True, "device"),
        "E3": ("delivery", False, "host"),
        "E4": ("delivery", True, "device_delivery"),
        "E2r": ("none", True, "device"),
    }
    for arm, (uptake, gpu_enabled, placement) in expected.items():
        definition = ARM_MATRIX[arm]
        assert definition["axis"] == "E"
        assert definition[UPTAKE_LIMIT_KEY] == uptake
        assert definition["gpu_enabled"] is gpu_enabled
        assert definition["accepted_placements"] == {placement}
        assert definition["scales"] == ("p1",)
        assert definition["outcome_only"] is True
        expected_seeds = (55, 56) if arm == "E2r" else (55, 56, 57, 58, 59)
        assert definition["seeds"] == expected_seeds


@pytest.mark.parametrize("placement", ["device", "mixed"])
def test_a3_accepts_host_and_rejects_other_placements(placement: str) -> None:
    accepted = {
        "provenance": {"chemistry_placement": "host", "gpu_compiled": 0}
    }
    assert benchmark._placement_validation(
        accepted, ARM_MATRIX["A3"], gpu_requested=False
    )["valid"]
    rejected = {
        "provenance": {"chemistry_placement": placement, "gpu_compiled": 0}
    }
    assert not benchmark._placement_validation(
        rejected, ARM_MATRIX["A3"], gpu_requested=False
    )["valid"]


def test_generated_configs_have_parser_compatible_shape(tmp_path: Path) -> None:
    base, scales = _base_configs(tmp_path)
    generated = tmp_path / "generated"
    manifest = generate_configs(base, generated, scales)
    assert set(manifest["scales"]) == set(scales)
    expected_hdf5 = {
        "enabled": True,
        "schedule": {"summary": 1, "provenance": 1, "grid_species": []},
    }
    for arm, info in manifest["arms"].items():
        for scale, declared in info["configs"].items():
            config = json.loads(Path(declared).read_text(encoding="utf-8"))
            assert config["hdf5"] == expected_hdf5
            assert "grid_species" not in config["hdf5"]
            assert "metabolism" not in config
            for key, value in info["overrides"].items():
                assert config[key] == value
            assert scale in info["scales"]
            assert set(info["accepted_placements"]) == ARM_MATRIX[arm][
                "accepted_placements"
            ]


def test_precision_configs_match_single_colony_with_only_spec_deviations(
    tmp_path: Path,
) -> None:
    repo_root = Path(__file__).parents[2]
    base_path = repo_root / "examples/single_colony/input.json"
    generated = tmp_path / "precision"
    manifest = generate_configs(
        base_path, generated, {"p1": base_path}
    )
    assert manifest["seeds"] == [55, 56, 57, 58, 59]
    assert set(manifest["arms"]) == {"E1", "E2", "E3", "E4", "E2r"}
    assert manifest["arms"]["E2r"]["seeds"] == [55, 56]
    expected_schedule = {
        "summary": 1,
        "provenance": 1,
        "agents": 0,
        "grid": 0,
        "lineage": 0,
        "genome": 0,
    }
    allowed = {
        "total_time", "profile_steps", "hdf5_file", "hdf5",
        "gpu_enabled", UPTAKE_LIMIT_KEY,
    }
    base = json.loads(base_path.read_text(encoding="utf-8"))
    base.pop("_comment", None)
    for arm, info in manifest["arms"].items():
        config = json.loads(
            Path(info["configs"]["p1"]).read_text(encoding="utf-8")
        )
        for key, value in base.items():
            if key not in allowed:
                assert config[key] == value
        assert config["total_time"] == 21600
        assert config["profile_steps"] is False
        assert config["hdf5"] == {
            "enabled": True, "schedule": expected_schedule
        }
        assert config["hdf5_file"] == "gpu-precision-p1.h5"
        assert config[UPTAKE_LIMIT_KEY] == ARM_MATRIX[arm][UPTAKE_LIMIT_KEY]
        assert config["gpu_enabled"] is ARM_MATRIX[arm]["gpu_enabled"]
        assert set(info["accepted_placements"]) == (
            ARM_MATRIX[arm]["accepted_placements"]
        )


def test_precision_runner_uses_one_unique_outcome_hdf5_per_seed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repo_root = Path(__file__).parents[2]
    base_path = repo_root / "examples/single_colony/input.json"
    generated = tmp_path / "precision"
    generate_configs(base_path, generated, {"p1": base_path})
    binary = _make_binary(tmp_path / "gut_ibm")
    hdf5_paths: list[Path] = []

    def fake_run_pass(
        pass_name, profile_steps, config, config_path, hdf5_path, binary, **kwargs
    ):
        hdf5_paths.append(hdf5_path)
        gpu_enabled = bool(config.get("gpu_enabled"))
        placement = (
            "device_delivery"
            if gpu_enabled and config.get(UPTAKE_LIMIT_KEY) == "delivery"
            else "device" if gpu_enabled else "host"
        )
        return {
            "name": pass_name,
            "status": "completed",
            "completion_status": "completed",
            "profile_steps": profile_steps,
            "wall_seconds": 1.0,
            "provenance": {
                "chemistry_placement": placement,
                "gpu_compiled": int(gpu_enabled),
            },
        }

    monkeypatch.setattr(benchmark, "_run_pass", fake_run_pass)
    for arm in ("E1", "E2", "E3", "E4", "E2r"):
        seeds = range(55, 57) if arm == "E2r" else range(55, 60)
        for seed in seeds:
            result = run_one_arm(
                generated / "manifest.json", arm, "p1", seed,
                binary, tmp_path / "results",
            )
            payload = json.loads(result.read_text(encoding="utf-8"))
            assert payload["status"] == "completed"
            assert set(payload["passes"]) == {"outcome"}
            assert payload["passes"]["outcome"]["profile_steps"] is False
    assert len(hdf5_paths) == 22
    assert len(set(hdf5_paths)) == len(hdf5_paths)
    assert all(path.name.endswith(".outcome.h5") for path in hdf5_paths)


def test_precision_runner_rejects_invalid_device_placement(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repo_root = Path(__file__).parents[2]
    base_path = repo_root / "examples/single_colony/input.json"
    generated = tmp_path / "precision"
    generate_configs(base_path, generated, {"p1": base_path})
    binary = _make_binary(tmp_path / "gut_ibm")

    def fake_run_pass(
        pass_name, profile_steps, config, config_path, hdf5_path, binary, **kwargs
    ):
        return {
            "name": pass_name,
            "status": "completed",
            "completion_status": "completed",
            "profile_steps": profile_steps,
            "wall_seconds": 1.0,
            "provenance": {
                "chemistry_placement": "host",
                "gpu_compiled": 0,
            },
        }

    monkeypatch.setattr(benchmark, "_run_pass", fake_run_pass)
    result = run_one_arm(
        generated / "manifest.json", "E2", "p1", 55, binary,
        tmp_path / "results",
    )
    payload = json.loads(result.read_text(encoding="utf-8"))
    assert payload["status"] == "invalid_placement"
    assert payload["invalid_placement_passes"] == ["outcome"]


def test_runner_accepts_expected_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    base, scales = _base_configs(tmp_path)
    generated = tmp_path / "generated"
    generate_configs(base, generated, scales)
    monkeypatch.setattr(
        benchmark, "_host_identity", lambda: {"host_fingerprint": "host-a"}
    )
    binary = _make_binary(tmp_path / "gut_ibm")

    def fake_run_pass(
        pass_name, profile_steps, config, config_path, hdf5_path, binary, **kwargs
    ):
        with h5py.File(hdf5_path, "w") as handle:
            provenance = handle.create_group("run_provenance")
            provenance.create_dataset("chemistry_placement", data="host")
            provenance.create_dataset("gpu_compiled", data=0)
        return {
            "name": pass_name,
            "status": "completed",
            "completion_status": "completed",
            "profile_steps": profile_steps,
            "wall_seconds": 1.0,
            "provenance": benchmark._read_provenance(hdf5_path),
        }

    monkeypatch.setattr(benchmark, "_run_pass", fake_run_pass)
    result = run_one_arm(
        generated / "manifest.json", "D1", "s0", 55, binary, tmp_path / "results"
    )
    payload = json.loads(result.read_text(encoding="utf-8"))
    assert payload["status"] == "completed"
    assert all(
        item["placement_status"] == "accepted"
        for item in payload["passes"].values()
    )


@pytest.mark.parametrize(
    ("placement", "gpu_compiled", "expected_reason"),
    [
        ("device", 0, "gpu_compiled must be 1"),
        ("mixed", 0, "chemistry placement"),
    ],
)
def test_runner_rejects_invalid_provenance(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    placement: str,
    gpu_compiled: int,
    expected_reason: str,
) -> None:
    base, scales = _base_configs(tmp_path)
    generated = tmp_path / "generated"
    generate_configs(base, generated, scales)
    monkeypatch.setattr(
        benchmark, "_host_identity", lambda: {"host_fingerprint": "host-a"}
    )
    binary = _make_binary(tmp_path / "gut_ibm")

    def fake_run_pass(
        pass_name, profile_steps, config, config_path, hdf5_path, binary, **kwargs
    ):
        with h5py.File(hdf5_path, "w") as handle:
            provenance = handle.create_group("run_provenance")
            provenance.create_dataset("chemistry_placement", data=placement)
            provenance.create_dataset("gpu_compiled", data=gpu_compiled)
        return {
            "name": pass_name,
            "status": "completed",
            "completion_status": "completed",
            "profile_steps": profile_steps,
            "wall_seconds": 1.0,
            "provenance": benchmark._read_provenance(hdf5_path),
        }

    monkeypatch.setattr(benchmark, "_run_pass", fake_run_pass)
    arm = "A4" if placement == "device" else "A1"
    result = run_one_arm(
        generated / "manifest.json", arm, "s1", 55, binary, tmp_path / "results"
    )
    payload = json.loads(result.read_text(encoding="utf-8"))
    assert payload["status"] == "invalid_placement"
    assert payload["invalid_placement_passes"] == ["cost", "profile"]
    assert expected_reason in payload["invalid_placement_reason"] or any(
        expected_reason in item["placement_validation"].get("reason", "")
        for item in payload["passes"].values()
    )
    assert all(
        item["placement_validation"]["accepted_placements"]
        for item in payload["passes"].values()
    )


def test_merge_excludes_invalid_records_and_groups_hosts(tmp_path: Path) -> None:
    manifest = {
        "scales": ["s1"],
        "seeds": [55, 56],
        "baselines": {"A": "A3"},
        "arms": {
            arm: {
                "axis": "A",
                "status": "runnable",
                "scales": ["s1"],
                "accepted_placements": ["host"],
                "configs": {"s1": str(tmp_path / f"{arm}.json")},
            }
            for arm in ("A1", "A3")
        },
    }
    manifest_path = tmp_path / "manifest.json"
    _write_config(manifest_path, manifest)

    def record(
        arm: str,
        seed: int,
        status: str,
        wall: float,
        placement: str = "host",
    ) -> Path:
        path = tmp_path / f"{arm}_{seed}.json"
        _write_config(
            path,
            {
                "arm": arm,
                "scale": "s1",
                "seed": seed,
                "status": status,
                "host": {"host_fingerprint": "same-host"},
                "passes": {
                    "cost": {
                        "status": "completed",
                        "wall_seconds": wall,
                        "provenance": {
                            "termination_step": 2,
                            "chemistry_placement": placement,
                            "gpu_compiled": 0,
                        },
                    },
                    "profile": {
                        "status": "completed",
                        "wall_seconds": wall,
                        "provenance": {
                            "chemistry_placement": placement,
                            "gpu_compiled": 0,
                            "step_profile": {"chemistry_s": wall / 2},
                        },
                    },
                },
            },
        )
        return path

    valid = record("A1", 55, "completed", 10.0)
    invalid = record("A1", 56, "invalid_placement", 1.0, "device")
    baseline = record("A3", 55, "completed", 20.0)
    merged = merge_results(manifest_path, [valid, invalid, baseline])
    scale_data = merged["arms"]["A1"]["scales"]["s1"]
    assert scale_data["available_count"] == 1
    assert scale_data["invalid_placement_count"] == 1
    assert scale_data["cost_summary"]["wall_seconds_median"] == 10.0
    assert merged["invalid_placement_count"] == 1
    assert merged["comparable_arm_groups"][0]["host_fingerprint"] == "same-host"
    assert {item["arm"] for item in merged["comparable_arm_groups"][0]["records"]} == {
        "A1",
        "A3",
    }


def _placement_manifest(tmp_path: Path) -> Path:
    manifest_path = tmp_path / "manifest.json"
    _write_config(
        manifest_path,
        {
            "scales": ["s1"],
            "seeds": [55],
            "baselines": {"A": "A3"},
            "arms": {
                arm: {
                    "axis": "A",
                    "status": "runnable",
                    "scales": ["s1"],
                    "accepted_placements": ["host"],
                    "configs": {},
                }
                for arm in ("A1", "A3")
            },
        },
    )
    return manifest_path


def _placement_record(
    tmp_path: Path,
    arm: str,
    record_status: str,
    placement_status: str,
    placement: str,
) -> Path:
    path = tmp_path / f"{arm}_{record_status}_{placement}.json"
    passes = {}
    for pass_name in ("cost", "profile"):
        passes[pass_name] = {
            "status": "completed",
            "completion_status": "completed",
            "placement_status": placement_status,
            "wall_seconds": 10.0,
            "provenance": {
                "chemistry_placement": placement,
                "gpu_compiled": 0,
                "step_profile": {"chemistry_s": 1.0},
            },
        }
    _write_config(
        path,
        {
            "arm": arm,
            "scale": "s1",
            "seed": 55,
            "status": record_status,
            "completion_status": record_status,
            "host": {"host_fingerprint": "same-host"},
            "passes": passes,
        },
    )
    return path


def test_merge_revalidates_stored_invalid_placement_as_accepted(
    tmp_path: Path,
) -> None:
    manifest_path = _placement_manifest(tmp_path)
    raw = _placement_record(
        tmp_path, "A3", "invalid_placement", "invalid_placement", "host"
    )
    merged = merge_results(manifest_path, [raw])
    record = merged["arms"]["A3"]["scales"]["s1"]["records"][0]
    assert record["status"] == "completed"
    assert record["completion_status"] == "completed"
    assert all(
        item["placement_status"] == "accepted"
        for item in record["passes"].values()
    )
    assert record["placement_revalidated"] == {
        "stored": "invalid_placement",
        "rederived": "completed",
    }
    assert "placement revalidated: stored=invalid_placement" in render_report(
        merged
    )


def test_merge_revalidates_stored_accepted_placement_as_invalid(
    tmp_path: Path,
) -> None:
    manifest_path = _placement_manifest(tmp_path)
    raw = _placement_record(tmp_path, "A3", "completed", "accepted", "device")
    merged = merge_results(manifest_path, [raw])
    record = merged["arms"]["A3"]["scales"]["s1"]["records"][0]
    assert record["status"] == "invalid_placement"
    assert record["completion_status"] == "invalid_placement"
    assert all(
        item["placement_status"] == "invalid_placement"
        for item in record["passes"].values()
    )
    assert record["placement_revalidated"] == {
        "stored": "completed",
        "rederived": "invalid_placement",
    }


def test_report_has_status_rows_cost_precision_and_same_host_ratio() -> None:
    record = {
        "arm": "A1",
        "scale": "s1",
        "seed": 55,
        "status": "completed",
        "host": {"host_fingerprint": "same"},
        "raw_result_file": "/results/A1.json",
        "passes": {
            "cost": {"status": "completed", "wall_seconds": 10.0},
            "profile": {
                "status": "completed",
                "provenance": {"step_profile": {"chemistry_s": 2.0}},
            },
        },
    }
    baseline = {
        **record,
        "arm": "A3",
        "raw_result_file": "/results/A3.json",
        "passes": {
            "cost": {"status": "completed", "wall_seconds": 20.0},
            "profile": {
                "status": "completed",
                "provenance": {"step_profile": {"chemistry_s": 4.0}},
            },
        },
    }
    merged = {
        "baselines": {"A": "A3"},
        "arms": {
            arm: {
                "axis": "A",
                "scales": {"s1": {"records": [item]}},
            }
            for arm, item in (("A1", record), ("A3", baseline))
        },
        "comparable_arm_groups": [
            {
                "host_fingerprint": "same",
                "arms": [{"arm": "A1"}, {"arm": "A3"}],
                "records": [
                    {"arm": "A1", "scale": "s1", "seed": 55},
                    {"arm": "A3", "scale": "s1", "seed": 55},
                ],
            }
        ],
    }
    report = render_report(merged)
    assert "Cost: chemistry_s" in report
    assert "Precision / observations" in report
    assert "/results/A1.json" in report
    assert "scale=s1" in report
    assert "seeds=1" in report
    assert "A1/A3" in report


def _aggregate_record(
    arm: str,
    seed: int,
    host: str | None,
    chemistry: float,
    total: float,
) -> dict:
    return {
        "arm": arm,
        "scale": "s1",
        "seed": seed,
        "status": "completed",
        "host": {"host_fingerprint": host},
        "passes": {
            "cost": {"status": "completed", "wall_seconds": total},
            "profile": {
                "status": "completed",
                "provenance": {"step_profile": {"chemistry_s": chemistry}},
            },
        },
    }


def _aggregate_merged(
    current_records: list[dict], baseline_records: list[dict]
) -> dict:
    all_records = [
        {
            "arm": record["arm"],
            "scale": record["scale"],
            "seed": record["seed"],
            "raw_result_file": None,
        }
        for record in (*current_records, *baseline_records)
    ]
    hosts = {
        record["host"]["host_fingerprint"]
        for record in (*current_records, *baseline_records)
    }
    return {
        "baselines": {"A": "A3"},
        "arms": {
            "A1": {
                "axis": "A",
                "scales": {"s1": {"records": current_records}},
            },
            "A3": {
                "axis": "A",
                "scales": {"s1": {"records": baseline_records}},
            },
        },
        "comparable_arm_groups": [
            {
                "host_fingerprint": next(iter(hosts))
                if len(hosts) == 1 else "mixed",
                "records": all_records,
            }
        ],
    }


def test_report_aggregate_ratio_uses_matching_hosts_and_seed_counts() -> None:
    merged = _aggregate_merged(
        [
            _aggregate_record("A1", 55, "same", 2.0, 10.0),
            _aggregate_record("A1", 56, "same", 4.0, 12.0),
        ],
        [
            _aggregate_record("A3", 55, "same", 4.0, 20.0),
            _aggregate_record("A3", 56, "same", 6.0, 24.0),
        ],
    )
    report = render_report(merged)
    assert "Aggregate ratios" in report
    assert "seeds=2/2" in report
    assert "A1/A3 (scale=s1, seeds=2/2, arms=A1/A3)=0.6" in report
    assert "A1/A3 (scale=s1, seeds=2/2, arms=A1/A3)=0.5" in report


def test_report_aggregate_ratio_rejects_mismatched_hosts() -> None:
    merged = _aggregate_merged(
        [_aggregate_record("A1", 55, "host-a", 2.0, 10.0)],
        [_aggregate_record("A3", 55, "host-b", 4.0, 20.0)],
    )
    report = render_report(merged)
    assert "unavailable: completed records do not share one host fingerprint" in report
    assert "host-a" in report
    assert "host-b" in report


def test_report_aggregate_ratio_rejects_unequal_seed_sets() -> None:
    merged = _aggregate_merged(
        [
            _aggregate_record("A1", 55, "same", 2.0, 10.0),
            _aggregate_record("A1", 56, "same", 2.0, 10.0),
        ],
        [_aggregate_record("A3", 55, "same", 4.0, 20.0)],
    )
    report = render_report(merged)
    assert "completed seed sets differ" in report
    assert "| 2/1 |" in report


@pytest.mark.parametrize(
    ("baseline_records", "reason"),
    [
        (
            [_aggregate_record("A3", 55, "same", 0.0, 20.0)],
            "baseline chemistry_s median is zero",
        ),
        ([], "completed records unavailable"),
    ],
)
def test_report_aggregate_ratio_rejects_zero_or_absent_baseline(
    baseline_records: list[dict], reason: str
) -> None:
    merged = _aggregate_merged(
        [_aggregate_record("A1", 55, "same", 2.0, 10.0)],
        baseline_records,
    )
    report = render_report(merged)
    assert f"unavailable: {reason}" in report


def test_runner_rejects_config_outside_manifest_directory(tmp_path: Path) -> None:
    manifest_dir = tmp_path / "manifest"
    manifest_dir.mkdir()
    outside_config = tmp_path / "outside.json"
    _write_config(outside_config, {"total_time": 60})
    manifest_path = manifest_dir / "manifest.json"
    _write_config(
        manifest_path,
        {
            "arms": {
                "D1": {
                    "axis": "D",
                    "status": "runnable",
                    "scales": ["s0"],
                    "accepted_placements": ["host"],
                    "configs": {"s0": str(outside_config)},
                }
            }
        },
    )
    with pytest.raises(PathValidationError, match="outside trusted root"):
        run_one_arm(
            manifest_path, "D1", "s0", 55, tmp_path / "gut_ibm", tmp_path / "results"
        )


@pytest.mark.integration
def test_generated_config_runs_when_binary_is_available(tmp_path: Path) -> None:
    binary_value = os.environ.get("GUTIBM_TEST_BINARY")
    if not binary_value or not Path(binary_value).is_file():
        pytest.skip("GUTIBM_TEST_BINARY is not available")
    base, scales = _base_configs(tmp_path)
    generated = tmp_path / "generated"
    generate_configs(base, generated, {"s0": scales["s0"]})
    result = run_one_arm(
        generated / "manifest.json",
        "D1",
        "s0",
        55,
        Path(binary_value),
        tmp_path / "results",
    )
    assert json.loads(result.read_text(encoding="utf-8"))["status"] == "completed"


def test_cli_report_write_preserves_existing_mode_outside_cwd(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    work = tmp_path / "cwd"
    work.mkdir()
    merged = tmp_path / "merged.json"
    merged.write_text(json.dumps({"arms": {}, "host_fingerprints": []}), encoding="utf-8")
    output = tmp_path / "report.md"
    output.write_text("old report\n", encoding="utf-8")
    output.chmod(0o664)
    monkeypatch.chdir(work)
    monkeypatch.setattr(
        sys,
        "argv",
        ["prog", "report", "--merged", str(merged), "--output", str(output)],
    )

    assert benchmark.main() == 0

    assert output.read_text(encoding="utf-8") != "old report\n"
    assert stat.S_IMODE(output.stat().st_mode) == 0o664
