#!/usr/bin/env python3
"""Cycle 7 Wave F1 Track D harness orchestration CLI.

Non-destructive by default: never submits AWS Batch jobs or pushes ECR images.
Provides ``dry-run``, ``generate-manifests``, ``validate-prelaunch``,
``refit-t-unit``, and ``evaluate`` subcommands.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file

from wave_f1 import (
    ALLOWED_BIO_DT_S,
    DEFAULT_BIO_DT_S,
    WAVE_F1_SUB_WAVES,
)
from wave_f1.evaluators import evaluate_f1a, evaluate_f1b, validate_f1_prelaunch
from wave_f1.manifests import (
    build_sub_wave_manifest,
    dumps_strict_json,
    write_wave_f1_manifests,
)
from wave_f1.t_unit_patch_refit import (
    MIN_BOOTSTRAP_RESAMPLES,
    fit_t_unit_patch_from_arms,
    load_calibration_arms_from_index,
)


def _add_bio_dt_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--bio-dt-s",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=DEFAULT_BIO_DT_S,
        help="Optional explicit scalar Track D bio_dt override in seconds; omit for the signed PR #613 regime lock.",
    )
    parser.add_argument(
        "--wave-f0-signed-bio-dt",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=None,
        help="Deprecated alias for an explicit scalar bio_dt override retained for compatibility.",
    )


def _add_sub_wave_arg(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--sub-waves",
        nargs="+",
        choices=list(WAVE_F1_SUB_WAVES),
        default=list(WAVE_F1_SUB_WAVES),
        help="Subset of Wave F1 bounded sub-waves.",
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Cycle 7 Wave F1 Track D in vitro harness & T_unit_patch refit CLI"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    dry = sub.add_parser("dry-run", help="Validate sub-wave configs and budgets in memory")
    _add_bio_dt_args(dry)
    _add_sub_wave_arg(dry)
    dry.add_argument("--image", default=None, help="Optional canonical ECR image@sha256 URI")

    gen = sub.add_parser("generate-manifests", help="Write Wave F1 arm configs and Batch manifests")
    gen.add_argument("--output-dir", required=True, help="Output directory for configs & manifests")
    _add_bio_dt_args(gen)
    _add_sub_wave_arg(gen)
    gen.add_argument("--image", default=None, help="Canonical ECR image@sha256 URI")
    gen.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    gen.add_argument("--upstream-git-sha", default=None, help="Optional upstream Git SHA provenance")

    val = sub.add_parser("validate-prelaunch", help="Run fail-closed prelaunch verification on manifests")
    val.add_argument("--manifest", required=True, help="Path to generated Wave F1 sub-wave manifest JSON")
    val.add_argument("--config-root", default=None, help="Root directory containing relative arm JSONs")
    val.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    val.add_argument(
        "--require-signed-bio-dt",
        action="store_true",
        help="Reject pending or explicit-override bio_dt manifests instead of the signed regime lock",
    )

    refit = sub.add_parser("refit-t-unit", help="Run post-F1a T_unit_patch bootstrap calibration")
    refit.add_argument("--arms-index", required=True, help="JSON index of F1a calibration arm HDF5 paths")
    refit.add_argument("--output", required=True, help="Target versioned JSON artifact path")
    refit.add_argument("--n-bootstrap", type=int, default=MIN_BOOTSTRAP_RESAMPLES)
    refit.add_argument("--bootstrap-seed", type=int, default=20270901)
    refit.add_argument("--upstream-git-sha", default=None)
    refit.add_argument("--ecr-image", default=None)
    refit.add_argument("--ecr-tags", nargs="*", default=None)

    ev = sub.add_parser("evaluate", help="Evaluate F1a or F1b HDF5 arm outputs")
    ev.add_argument("--wave", choices=["F1a", "F1b"], required=True)
    ev.add_argument("--arms-index", required=True, help="JSON index of HDF5 arm outputs")
    ev.add_argument("--output", default=None, help="Optional output JSON report path")
    ev.add_argument("--manifest", nargs="*", default=None, help="Optional manifest JSON(s) defining expected arm IDs")
    ev.add_argument("--n-bootstrap", type=int, default=2000)
    return parser


def _live_ecr_client() -> Any:
    import boto3

    return boto3.client("ecr", region_name="us-east-1")


def _cmd_dry_run(args: argparse.Namespace) -> int:
    summary: dict[str, Any] = {"sub_waves": {}, "total_arms": 0}
    for sub_wave in args.sub_waves:
        manifest, _ = build_sub_wave_manifest(
            sub_wave,
            bio_dt_s=args.bio_dt_s,
            wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
            image=args.image,
            skip_aws=True,
        )
        summary["sub_waves"][sub_wave] = {
            "total_arms": manifest["total_arms"],
            "benchmark_arm_counts": manifest["benchmark_arm_counts"],
            "bio_dt_s": manifest["bio_dt_s"],
            "bio_dt_values_s": manifest["bio_dt_values_s"],
            "bio_dt_policy": manifest["bio_dt_policy"],
            "pending_wave_f0_lock": manifest["pending_wave_f0_lock"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
        }
        summary["total_arms"] += manifest["total_arms"]
    print(dumps_strict_json(summary), end="")
    return 0


def _cmd_generate_manifests(args: argparse.Namespace) -> int:
    ecr = None if args.skip_aws else _live_ecr_client()
    summary = write_wave_f1_manifests(
        Path(args.output_dir),
        sub_waves=tuple(args.sub_waves),
        bio_dt_s=args.bio_dt_s,
        wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
        image=args.image,
        ecr=ecr,
        skip_aws=args.skip_aws,
        upstream_git_sha=args.upstream_git_sha,
    )
    print(dumps_strict_json(summary), end="")
    return 0


def _cmd_validate_prelaunch(args: argparse.Namespace) -> int:
    manifest_path = validate_input_path(args.manifest)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    ecr = None if args.skip_aws else _live_ecr_client()
    resolved_root = Path(args.config_root) if args.config_root else manifest_path.parent
    result = validate_f1_prelaunch(
        manifest,
        config_root=resolved_root,
        require_config_root=True,
        ecr=ecr,
        skip_aws=args.skip_aws,
        allow_pending_wave_f0_lock=not args.require_signed_bio_dt,
    )
    print(dumps_strict_json(result), end="")
    return 0


def _cmd_refit_t_unit(args: argparse.Namespace) -> int:
    specs, index_sha = load_calibration_arms_from_index(args.arms_index)
    artifact = fit_t_unit_patch_from_arms(
        specs,
        n_bootstrap=args.n_bootstrap,
        bootstrap_seed=args.bootstrap_seed,
        upstream_git_sha=args.upstream_git_sha,
        ecr_archival_image=args.ecr_image,
        ecr_archival_tags=args.ecr_tags,
        input_manifest_sha256=index_sha,
        output_json_path=args.output,
    )
    print(
        dumps_strict_json(
            {
                "status": artifact["t_unit_recalibration_status"],
                "gate_passed": artifact["gate_passed"],
                "t_unit_patch_mol_m3": artifact["t_unit_patch_mol_m3"],
                "btub_log_rmse": artifact["btub_log_rmse"],
                "gate_failures": artifact["gate_failures"],
            }
        ),
        end="",
    )
    return 0 if artifact["gate_passed"] else 1


def _cmd_evaluate(args: argparse.Namespace) -> int:
    index_path = validate_input_path(args.arms_index)
    payload = json.loads(index_path.read_text(encoding="utf-8"))
    records = payload.get("arms", payload) if isinstance(payload, dict) else payload
    expected_ids: list[str] | None = None
    if args.manifest:
        expected_ids = []
        for m_path in args.manifest:
            m_data = json.loads(validate_input_path(m_path).read_text(encoding="utf-8"))
            expected_ids.extend(str(a["arm_id"]) for a in m_data.get("arms", []))
    if args.wave == "F1a":
        report = evaluate_f1a(records, expected_arm_ids=expected_ids, n_bootstrap=args.n_bootstrap)
    else:
        report = evaluate_f1b(records, expected_arm_ids=expected_ids, n_bootstrap=args.n_bootstrap)
    report_text = dumps_strict_json(report)
    if args.output:
        write_text_file(args.output, report_text, allow_external=True)
    print(report_text, end="")
    return 0 if report["passed"] else 1


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    dispatch = {
        "dry-run": _cmd_dry_run,
        "generate-manifests": _cmd_generate_manifests,
        "validate-prelaunch": _cmd_validate_prelaunch,
        "refit-t-unit": _cmd_refit_t_unit,
        "evaluate": _cmd_evaluate,
    }
    return dispatch[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
