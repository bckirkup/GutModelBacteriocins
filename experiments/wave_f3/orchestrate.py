#!/usr/bin/env python3
"""Cycle 8 Wave F3 Integrated Layer-3 Suite CLI orchestrator.

Non-destructive by default: never submits AWS Batch jobs or pushes ECR images.
Subcommands:
- ``generate-manifests``: build and write bounded ``<= 150``-arm sub-wave manifests
- ``validate-prelaunch``: fail-closed prelaunch validation (quarantine, ECR, numerics, anti-circularity)
- ``evaluate``: score Pillar 2/3/4/Purge outputs via PR-C2 forward_ops & demographic-null tests
- ``evaluate-f3d``: score the 220-arm host-matched Wave F3d lysogen campaign (ledger, burst routing, Holm-Bonferroni & TOST)
- ``analyze-sensitivity``: run deterministic LHS/PRCC/Sobol/VIF global sensitivity audit
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from wave_f3 import (
    DEFAULT_BIO_DT_S,
    DEFAULT_LHS_DRAWS,
    F3D_PAIRED_SEEDS_PER_CELL,
    F3D_TOST_MARGIN_LOG10,
    WAVE_F3_SUB_WAVES,
)
from wave_f3.evaluators import (
    evaluate_wave_f3_suite,
    evaluate_wave_f3d_lysogen,
    validate_f3_prelaunch,
)
from wave_f3.manifests import (
    build_calibration_provenance,
    dumps_strict_json,
    write_wave_f3_manifests,
)
from wave_f3.sensitivity import run_global_sensitivity_audit


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Cycle 8 Wave F3 Integrated Layer-3 Held-Out Validation & Sensitivity CLI"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser(
        "generate-manifests",
        help="Write Wave F3 arm configs and bounded <=150-arm sub-wave manifests",
    )
    gen.add_argument("--output-dir", required=True, help="Output directory for configs & manifests")
    gen.add_argument(
        "--sub-waves",
        nargs="+",
        choices=list(WAVE_F3_SUB_WAVES),
        default=list(WAVE_F3_SUB_WAVES),
        help="Subset of Wave F3 sub-waves to generate",
    )
    gen.add_argument("--patch-table-v2", default=None, help="Path to Schema v2 PatchTableV2 JSON")
    gen.add_argument(
        "--t-unit-artifact",
        default=None,
        help="Path to post-Wave F1 T_unit_patch JSON (CALIBRATED_POST_WAVE_F1)",
    )
    gen.add_argument(
        "--prophage-artifact",
        default=None,
        help="Path to locked wave_f4b_prophage_hazard_handoff.v1 JSON",
    )
    gen.add_argument(
        "--f4a-artifact",
        default=None,
        help="Optional path to locked Wave F4a murine evaluation JSON (defaults to locked F4a murine readout)",
    )
    gen.add_argument("--t-unit-artifact-sha256", default=None)
    gen.add_argument(
        "--prophage-artifact-sha256",
        "--f4b-artifact-sha256",
        dest="prophage_artifact_sha256",
        default=None,
    )
    gen.add_argument("--f4a-artifact-sha256", default=None)
    gen.add_argument(
        "--dry-run-fixture",
        action="store_true",
        help="Allow NOT_FOR_PRODUCTION dry-run fixture provenance (unit tests / offline check only)",
    )
    gen.add_argument("--bio-dt-s", type=float, default=DEFAULT_BIO_DT_S)
    gen.add_argument("--n-lhs-draws", type=int, default=DEFAULT_LHS_DRAWS)
    gen.add_argument("--image", default=None, help="Canonical archival ECR image@sha256 URI")
    gen.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    gen.add_argument("--upstream-git-sha", default=None)

    val = sub.add_parser(
        "validate-prelaunch",
        help="Fail-closed prelaunch verification of a Wave F3 sub-wave manifest",
    )
    val.add_argument("--manifest", required=True, help="Path to sub-wave manifest JSON")
    val.add_argument("--config-root", default=None, help="Root directory for arm config JSONs")
    val.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    val.add_argument(
        "--allow-dry-run-fixture",
        action="store_true",
        help="Allow NOT_FOR_PRODUCTION dry-run fixture manifests during offline validation",
    )
    val.add_argument(
        "--allow-synthetic-patch-table",
        action="store_true",
        help="Offline-only validation of real locked handoffs with a labeled synthetic PatchTableV2 stand-in",
    )

    ev = sub.add_parser(
        "evaluate",
        help="Evaluate Wave F3 Pillar 2/3/4/Purge outputs & demographic-null baselines",
    )
    ev.add_argument("--suite-inputs", required=True, help="JSON payload of Wave F3 simulation outputs")
    ev.add_argument("--output", default=None, help="Optional output JSON evaluation report path")
    ev.add_argument("--n-bootstrap", type=int, default=2000)
    ev.add_argument("--seed", type=int, default=20280301)

    ev_f3d = sub.add_parser(
        "evaluate-f3d",
        help="Evaluate Wave F3d lysogen campaign (ChainLedger, burst routing, uniqueness, Holm-Bonferroni & TOST)",
    )
    ev_f3d.add_argument("--f3d-inputs", required=True, help="JSON payload of Wave F3d cell outputs")
    ev_f3d.add_argument("--output", default=None, help="Optional output JSON evaluation report path")
    ev_f3d.add_argument("--tost-margin-log10", type=float, default=F3D_TOST_MARGIN_LOG10)
    ev_f3d.add_argument("--alpha", type=float, default=0.05)
    ev_f3d.add_argument("--require-complete-design", action="store_true")
    ev_f3d.add_argument(
        "--expected-seeds-per-cell",
        "--expected-replicates-per-cell",
        dest="expected_seeds_per_cell",
        type=int,
        default=None,
    )

    sens = sub.add_parser(
        "analyze-sensitivity",
        help="Run PRCC, Sobol (Saltelli/Jansen), and VIF global sensitivity audit",
    )
    sens.add_argument("--sensitivity-inputs", required=True, help="JSON payload with X, Y, and parameter names")
    sens.add_argument("--output", default=None, help="Optional output JSON sensitivity report path")
    sens.add_argument("--n-bootstrap", type=int, default=500)
    sens.add_argument("--seed", type=int, default=20280309)

    return parser


_ECR_REGION_RE = re.compile(r"\.dkr\.ecr\.([a-z0-9-]+)\.amazonaws\.com/")


def _region_from_image(image: str | None) -> str:
    if image:
        match = _ECR_REGION_RE.search(image)
        if match:
            return match.group(1)
    return "us-east-1"


def _live_ecr_client(image: str | None = None) -> Any:
    """Construct a boto3 ECR client matching the registry region of ``image``."""
    import boto3

    return boto3.client("ecr", region_name=_region_from_image(image))


def _cmd_generate_manifests(args: argparse.Namespace) -> int:
    if not args.dry_run_fixture and (
        not args.t_unit_artifact_sha256 or not args.prophage_artifact_sha256
    ):
        raise ValueError(
            "production-shaped Wave F3 generation requires explicit "
            "--t-unit-artifact-sha256 and --prophage-artifact-sha256 verification pins"
        )
    provenance = build_calibration_provenance(
        patch_table_v2_path=args.patch_table_v2,
        t_unit_artifact_path=args.t_unit_artifact,
        prophage_artifact_path=args.prophage_artifact,
        f4a_artifact_path=args.f4a_artifact,
        t_unit_artifact_sha256=args.t_unit_artifact_sha256,
        prophage_artifact_sha256=args.prophage_artifact_sha256,
        f4a_artifact_sha256=args.f4a_artifact_sha256,
        dry_run_fixture=bool(args.dry_run_fixture),
    )
    ecr = None if args.skip_aws else _live_ecr_client(args.image)
    index = write_wave_f3_manifests(
        args.output_dir,
        provenance,
        sub_waves=tuple(args.sub_waves),
        bio_dt_s=args.bio_dt_s,
        n_lhs_draws=args.n_lhs_draws,
        image=args.image,
        ecr=ecr,
        skip_aws=bool(args.skip_aws),
        upstream_git_sha=args.upstream_git_sha,
    )
    print(dumps_strict_json(index))
    return 0


def _cmd_validate_prelaunch(args: argparse.Namespace) -> int:
    ecr_client: Any = None
    if not args.skip_aws:
        mpath = validate_input_path(args.manifest)
        manifest_obj = json.loads(mpath.read_text(encoding="utf-8"))
        manifest_image = (manifest_obj.get("ecr_image") or {}).get("image")
        ecr_client = _live_ecr_client(manifest_image)
    report = validate_f3_prelaunch(
        args.manifest,
        config_root=args.config_root,
        require_calibrated=not bool(args.allow_dry_run_fixture),
        allow_synthetic_patch_table=bool(args.allow_synthetic_patch_table),
        skip_aws=bool(args.skip_aws),
        ecr_client=ecr_client,
    )
    print(dumps_strict_json(report))
    return 0


def _cmd_evaluate(args: argparse.Namespace) -> int:
    in_path = validate_input_path(args.suite_inputs)
    suite_inputs = json.loads(in_path.read_text(encoding="utf-8"))
    report = evaluate_wave_f3_suite(
        suite_inputs,
        n_bootstrap=int(args.n_bootstrap),
        seed=int(args.seed),
        require_execution_provenance=True,
    )
    rendered = dumps_strict_json(report)
    if args.output:
        write_text_file(Path(args.output), rendered + "\n", allow_external=True)
    print(rendered)
    return 0 if report["exit_gate"]["passed"] else 2


def _cmd_evaluate_f3d(args: argparse.Namespace) -> int:
    if (
        args.require_complete_design
        and args.expected_seeds_per_cell is not None
        and int(args.expected_seeds_per_cell) != F3D_PAIRED_SEEDS_PER_CELL
    ):
        raise ValueError(
            f"--require-complete-design conflicts with "
            f"--expected-replicates-per-cell={args.expected_seeds_per_cell}; "
            f"complete Wave F3d design requires exactly {F3D_PAIRED_SEEDS_PER_CELL} seeds per cell"
        )
    in_path = validate_input_path(args.f3d_inputs)
    f3d_inputs = json.loads(in_path.read_text(encoding="utf-8"))
    report = evaluate_wave_f3d_lysogen(
        f3d_inputs,
        tost_margin_log10=float(args.tost_margin_log10),
        alpha=float(args.alpha),
        require_complete_design=bool(args.require_complete_design),
        expected_seeds_per_cell=args.expected_seeds_per_cell,
        require_execution_provenance=True,
    )
    rendered = dumps_strict_json(report)
    if args.output:
        write_text_file(Path(args.output), rendered + "\n", allow_external=True)
    print(rendered)
    return 0 if report["passed"] else 2


def _cmd_analyze_sensitivity(args: argparse.Namespace) -> int:
    in_path = validate_input_path(args.sensitivity_inputs)
    payload: dict[str, Any] = json.loads(in_path.read_text(encoding="utf-8"))
    x_lhs = np.asarray(payload["x_lhs"], dtype=float)
    y_lhs = np.asarray(payload["y_lhs"], dtype=float)
    param_names = list(payload["param_names"])

    sobol_outputs = None
    if "sobol_outputs" in payload and payload["sobol_outputs"] is not None:
        so = payload["sobol_outputs"]
        sobol_outputs = {
            "y_a": np.asarray(so["y_a"], dtype=float),
            "y_b": np.asarray(so["y_b"], dtype=float),
            "y_ab": np.asarray(so["y_ab"], dtype=float),
        }

    report = run_global_sensitivity_audit(
        x_lhs=x_lhs,
        y_lhs=y_lhs,
        param_names=param_names,
        sobol_outputs=sobol_outputs,
        n_bootstrap=int(args.n_bootstrap),
        seed=int(args.seed),
    )
    rendered = dumps_strict_json(report)
    if args.output:
        write_text_file(Path(args.output), rendered + "\n", allow_external=True)
    print(rendered)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command == "generate-manifests":
        return _cmd_generate_manifests(args)
    if args.command == "validate-prelaunch":
        return _cmd_validate_prelaunch(args)
    if args.command == "evaluate":
        return _cmd_evaluate(args)
    if args.command == "evaluate-f3d":
        return _cmd_evaluate_f3d(args)
    if args.command == "analyze-sensitivity":
        return _cmd_analyze_sensitivity(args)
    parser.error(f"Unsupported command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
