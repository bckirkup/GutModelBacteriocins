#!/usr/bin/env python3
"""Cycle 8 Wave F4 post-fix prophage & non-DNase comparator GPU harness CLI.

Non-destructive by default: never submits AWS Batch jobs or pushes ECR images.
Provides ``generate-f4a``, ``validate-prelaunch``, ``evaluate-f4a``,
``generate-f4b``, and ``evaluate-f4b`` subcommands.
"""

from __future__ import annotations

import argparse
import json
import os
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

from wave_f4 import (
    ALLOWED_BIO_DT_S,
    DEFAULT_BIO_DT_S,
    WAVE_F4B_SUB_WAVES,
)
from wave_f4.configs import make_dry_run_comparator_selection
from wave_f4.evaluators import evaluate_f4a, evaluate_f4b, validate_f4_prelaunch
from wave_f4.manifests import (
    dumps_strict_json,
    write_f4a_manifest,
    write_f4b_manifests,
)

_SKIP_AWS_HELP = "Skip live AWS ECR verification"


def _add_bio_dt_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--bio-dt-s",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=DEFAULT_BIO_DT_S,
        help="Tentative vivo bio_dt in seconds (marks pending_wave_f0_lock=True).",
    )
    parser.add_argument(
        "--wave-f0-signed-bio-dt",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=None,
        help="Wave F0 signed-off bio_dt in seconds (clears pending_wave_f0_lock).",
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Cycle 8 Wave F4 post-fix prophage & non-DNase comparator GPU harness CLI"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    gen_a = sub.add_parser("generate-f4a", help="Write Stage F4a Tier-1 GPU configs and Batch manifest")
    gen_a.add_argument("--output-dir", required=True, help="Output directory for F4a configs & manifest")
    _add_bio_dt_args(gen_a)
    gen_a.add_argument("--image", default=None, help="Canonical ECR image@sha256 URI")
    gen_a.add_argument("--skip-aws", action="store_true", help=_SKIP_AWS_HELP)
    gen_a.add_argument("--upstream-git-sha", default=None, help="Optional upstream Git SHA provenance")

    val = sub.add_parser("validate-prelaunch", help="Fail-closed prelaunch verification on F4a/F4b manifest")
    val.add_argument("--manifest", required=True, help="Path to generated Wave F4 manifest JSON")
    val.add_argument("--config-root", default=None, help="Root directory containing relative arm JSONs")
    val.add_argument("--skip-aws", action="store_true", help=_SKIP_AWS_HELP)
    val.add_argument(
        "--require-signed-bio-dt",
        action="store_true",
        help="Reject manifests still carrying pending_wave_f0_lock=True",
    )
    val.add_argument(
        "--allow-dry-run-comparator",
        action="store_true",
        help="Allow NOT_FOR_PRODUCTION comparator tags during offline testing only",
    )

    ev_a = sub.add_parser("evaluate-f4a", help="Evaluate F4a HDF5 arm outputs and sign comparator selection")
    ev_a.add_argument("--arms-index", required=True, help="JSON index of F4a HDF5 arm outputs")
    ev_a.add_argument("--output", default=None, help="Optional output JSON evaluation report path")
    ev_a.add_argument(
        "--selection-output",
        default=None,
        help="Optional output path for signed f4a_comparator_selection.json",
    )
    ev_a.add_argument("--manifest", default=None, help="Optional F4a manifest JSON defining expected arm IDs")
    ev_a.add_argument("--n-bootstrap", type=int, default=2000)

    gen_b = sub.add_parser("generate-f4b", help="Write Stage F4b Tier-2 GPU configs and Batch manifests")
    gen_b.add_argument("--output-dir", required=True, help="Output directory for F4b configs & manifests")
    gen_b.add_argument(
        "--comparator-selection",
        default=None,
        help="Path to signed f4a_comparator_selection.json passing F4a comparator gate",
    )
    gen_b.add_argument(
        "--dry-run-comparator",
        action="store_true",
        help="Use synthetic NOT_FOR_PRODUCTION comparator for unit testing only (never for launch)",
    )
    gen_b.add_argument(
        "--sub-waves",
        nargs="+",
        choices=list(WAVE_F4B_SUB_WAVES),
        default=list(WAVE_F4B_SUB_WAVES),
        help="Bounded F4b sub-waves (each <= 160 GPU arms and <= 50 GPU-h)",
    )
    _add_bio_dt_args(gen_b)
    gen_b.add_argument("--image", default=None, help="Canonical ECR image@sha256 URI")
    gen_b.add_argument("--skip-aws", action="store_true", help=_SKIP_AWS_HELP)
    gen_b.add_argument("--upstream-git-sha", default=None, help="Optional upstream Git SHA provenance")

    ev_b = sub.add_parser("evaluate-f4b", help="Evaluate F4b Tier-2 HDF5 outputs & emit Layer-3 hazard handoff")
    ev_b.add_argument("--arms-index", required=True, help="JSON index of F4b HDF5 arm outputs")
    ev_b.add_argument("--output", default=None, help="Optional output JSON evaluation report path")
    ev_b.add_argument(
        "--hazard-handoff-output",
        default=None,
        help="Optional output JSON path for calibrated prophage_inducible_hazard_per_s handoff",
    )
    ev_b.add_argument("--manifest", nargs="*", default=None, help="Optional F4b manifest JSON(s) for expected arm IDs")
    ev_b.add_argument("--n-bootstrap", type=int, default=2000)
    ev_b.add_argument("--upstream-git-sha", default=None)
    ev_b.add_argument("--ecr-image", default=None)

    return parser


def _live_ecr_client() -> Any:
    import boto3

    region = os.environ.get("AWS_REGION") or os.environ.get("AWS_DEFAULT_REGION") or "us-east-1"
    return boto3.client("ecr", region_name=region)


def _emit_json(payload: dict[str, Any]) -> None:
    print(dumps_strict_json(payload), end="")


def _cmd_generate_f4a(args: argparse.Namespace) -> int:
    client = None if args.skip_aws else _live_ecr_client()
    out = write_f4a_manifest(
        Path(args.output_dir),
        bio_dt_s=args.bio_dt_s,
        wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
        image=args.image,
        ecr=client,
        skip_aws=args.skip_aws,
        upstream_git_sha=args.upstream_git_sha,
    )
    _emit_json(out)
    return 0


def _cmd_validate_prelaunch(args: argparse.Namespace) -> int:
    m_path = validate_input_path(args.manifest)
    payload = json.loads(m_path.read_text(encoding="utf-8"))
    cfg_dir = Path(args.config_root) if args.config_root else m_path.parent
    verdict = validate_f4_prelaunch(
        payload,
        config_root=cfg_dir,
        require_config_root=True,
        ecr=None if args.skip_aws else _live_ecr_client(),
        skip_aws=args.skip_aws,
        allow_pending_wave_f0_lock=not args.require_signed_bio_dt,
        allow_dry_run_comparator=args.allow_dry_run_comparator,
    )
    _emit_json(verdict)
    return 0


def _cmd_evaluate_f4a(args: argparse.Namespace) -> int:
    index_path = validate_input_path(args.arms_index)
    payload = json.loads(index_path.read_text(encoding="utf-8"))
    records = payload.get("arms", payload) if isinstance(payload, dict) else payload
    expected_ids: list[str] | None = None
    if args.manifest:
        m_data = json.loads(validate_input_path(args.manifest).read_text(encoding="utf-8"))
        expected_ids = [str(a["arm_id"]) for a in m_data.get("arms", [])]
    report = evaluate_f4a(
        records,
        expected_arm_ids=expected_ids,
        output_selection_path=args.selection_output,
        n_bootstrap=args.n_bootstrap,
    )
    report_text = dumps_strict_json(report)
    if args.output:
        write_text_file(args.output, report_text, allow_external=True)
    print(report_text, end="")
    return 0 if report["passed"] else 1


def _cmd_generate_f4b(args: argparse.Namespace) -> int:
    if args.dry_run_comparator:
        if args.comparator_selection is not None:
            raise ValueError("Pass either --comparator-selection or --dry-run-comparator, not both")
        selection = make_dry_run_comparator_selection()
    else:
        if args.comparator_selection is None:
            raise ValueError(
                "generate-f4b requires --comparator-selection <f4a_comparator_selection.json> "
                "(or --dry-run-comparator strictly for unit testing)"
            )
        sel_path = validate_input_path(args.comparator_selection)
        selection = json.loads(sel_path.read_text(encoding="utf-8"))

    ecr = None if args.skip_aws else _live_ecr_client()
    summary = write_f4b_manifests(
        Path(args.output_dir),
        comparator_selection=selection,
        sub_waves=tuple(args.sub_waves),
        allow_dry_run_comparator=args.dry_run_comparator,
        bio_dt_s=args.bio_dt_s,
        wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
        image=args.image,
        ecr=ecr,
        skip_aws=args.skip_aws,
        upstream_git_sha=args.upstream_git_sha,
    )
    print(dumps_strict_json(summary), end="")
    return 0


def _cmd_evaluate_f4b(args: argparse.Namespace) -> int:
    index_path = validate_input_path(args.arms_index)
    payload = json.loads(index_path.read_text(encoding="utf-8"))
    records = payload.get("arms", payload) if isinstance(payload, dict) else payload
    expected_ids: list[str] | None = None
    if args.manifest:
        expected_ids = []
        for m_path in args.manifest:
            m_data = json.loads(validate_input_path(m_path).read_text(encoding="utf-8"))
            expected_ids.extend(str(a["arm_id"]) for a in m_data.get("arms", []))
    report = evaluate_f4b(
        records,
        expected_arm_ids=expected_ids,
        output_hazard_handoff_path=args.hazard_handoff_output,
        n_bootstrap=args.n_bootstrap,
        upstream_git_sha=args.upstream_git_sha,
        ecr_image=args.ecr_image,
    )
    report_text = dumps_strict_json(report)
    if args.output:
        write_text_file(args.output, report_text, allow_external=True)
    print(report_text, end="")
    return 0 if report["passed"] else 1


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    dispatch = {
        "generate-f4a": _cmd_generate_f4a,
        "validate-prelaunch": _cmd_validate_prelaunch,
        "evaluate-f4a": _cmd_evaluate_f4a,
        "generate-f4b": _cmd_generate_f4b,
        "evaluate-f4b": _cmd_evaluate_f4b,
    }
    return dispatch[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
