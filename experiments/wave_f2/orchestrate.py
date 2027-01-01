#!/usr/bin/env python3
"""Cycle 8 Wave F2 commensal-aware PatchTableV2, SPAT-08/09/03, and B4 v2 CLI.

Non-destructive by default: never submits AWS Batch jobs or pushes ECR images.
Provides ``dry-run``, ``generate-manifests``, ``plan-adaptive-escalation``,
``validate-prelaunch``, ``validate-patch-table``, and ``evaluate`` subcommands.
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
from wave_f2 import (
    ALLOWED_BIO_DT_S,
    DEFAULT_BIO_DT_S,
    TIER2_MIN_PAIRED_SEEDS,
    WAVE_F2_SUB_WAVES,
    WAVE_F2B_SUB_WAVE,
)
from wave_f2.configs import (
    WAVE_F2_ALL_SUB_WAVES,
    WAVE_F2B_UNIFORM_Z_SUB_WAVE,
    TUnitPatchInjection,
    load_post_wave_f1_t_unit_patch,
)
from wave_f2.evaluators import (
    F2B_EVALUATION_SUB_WAVES,
    evaluate_f2a_patch_table,
    evaluate_f2b_spat_microscopy,
    evaluate_f2c_b4_v2,
    validate_f2_prelaunch,
)
from wave_f2.manifests import (
    build_sub_wave_manifest,
    dumps_strict_json,
    write_adaptive_escalation_manifests,
    write_wave_f2_manifests,
)
from wave_f2.patch_table_gate import LIVE_SCHEMA_V2_PATH


def _add_bio_dt_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--bio-dt-s",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=DEFAULT_BIO_DT_S,
        help="Tentative Wave F2 bio_dt in seconds (marks pending_wave_f0_lock=True).",
    )
    parser.add_argument(
        "--wave-f0-signed-bio-dt",
        type=float,
        choices=list(ALLOWED_BIO_DT_S),
        default=None,
        help="Wave F0 signed-off bio_dt in seconds (clears pending_wave_f0_lock).",
    )


def _add_sub_wave_arg(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--sub-waves",
        nargs="+",
        choices=list(WAVE_F2_ALL_SUB_WAVES),
        default=list(WAVE_F2_SUB_WAVES),
        help="Subset of bounded Wave F2 base or extended sub-waves (<= 150 arms each).",
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Cycle 8 Wave F2 commensal-aware PatchTableV2, SPAT-08/09/03 "
            "lean-snapshot microscopy, and B4 v2 orchestration CLI"
        )
    )
    sub = parser.add_subparsers(dest="command", required=True)

    dry = sub.add_parser("dry-run", help="Validate sub-wave configs and arm ceilings in memory")
    _add_bio_dt_args(dry)
    _add_sub_wave_arg(dry)
    dry.add_argument(
        "--t-unit-patch-json",
        default=None,
        help="Post-Wave-F1 t_unit_patch JSON artifact (required for colicin & B4 v2 sub-waves)",
    )
    dry.add_argument("--image", default=None, help="Optional canonical ECR image@sha256 URI")

    gen = sub.add_parser("generate-manifests", help="Write Wave F2 arm configs & Batch manifests")
    gen.add_argument("--output-dir", required=True, help="Output directory for configs & manifests")
    _add_bio_dt_args(gen)
    _add_sub_wave_arg(gen)
    gen.add_argument(
        "--t-unit-patch-json",
        default=None,
        help="Post-Wave-F1 t_unit_patch JSON artifact (CALIBRATED_POST_WAVE_F1)",
    )
    gen.add_argument("--image", default=None, help="Canonical ECR image@sha256 URI")
    gen.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    gen.add_argument("--upstream-git-sha", default=None, help="Optional upstream Git SHA provenance")

    esc = sub.add_parser(
        "plan-adaptive-escalation",
        help="Generate <= 150-arm adaptive escalation manifests for knots with CV > 0.21",
    )
    esc.add_argument("--output-dir", required=True, help="Output directory for escalation batches")
    group = esc.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--results-dir",
        default=None,
        help="Directory of per-seed PatchTableV2 JSON outputs",
    )
    group.add_argument(
        "--knot-cv-json",
        default=None,
        help="JSON list of {stratum, oxygen_regime, supply_mult, cv, [n]} records",
    )
    _add_bio_dt_args(esc)
    esc.add_argument("--image", default=None, help="Canonical ECR image@sha256 URI")
    esc.add_argument(
        "--t-unit-patch-json",
        default=None,
        help="Post-Wave-F1 t_unit injection artifact (required when colicin knots escalate)",
    )
    esc.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    esc.add_argument("--upstream-git-sha", default=None)

    pre = sub.add_parser("validate-prelaunch", help="Fail-closed prelaunch validation of a manifest")
    pre.add_argument("--manifest", required=True, help="Path to generated Wave F2 manifest JSON")
    pre.add_argument("--config-root", default=None, help="Root directory for relative arm JSONs")
    pre.add_argument("--skip-aws", action="store_true", help="Skip live AWS ECR verification")
    pre.add_argument(
        "--require-signed-bio-dt",
        action="store_true",
        help="Reject manifests still carrying pending_wave_f0_lock=True",
    )

    ptv = sub.add_parser(
        "validate-patch-table",
        help="Validate compiled PatchTableV2 JSON (or assemble from results-dir) against Schema v2",
    )
    ptv.add_argument("--patch-table", default=None, help="Path to compiled patch_table_v2_locked.json")
    ptv.add_argument("--results-dir", default=None, help="Directory of raw calibration seed outputs")
    ptv.add_argument("--t-unit-patch-json", default=None, help="Post-Wave-F1 t_unit_patch JSON")
    ptv.add_argument("--wave-f0-signoff", default=None, help="Signed Wave F0 signoff JSON")
    ptv.add_argument("--git-sha", default=None, help="Git SHA for provenance block")
    ptv.add_argument("--ecr-archival-tag", default=None, help="Permanent ECR archival tag")
    ptv.add_argument(
        "--coupled-takeover-json",
        default=None,
        help="JSON list of >= 10 coupled Layer-2->Layer-3 takeover check records",
    )
    ptv.add_argument(
        "--require-coupled-takeover",
        action="store_true",
        help="Fail closed if coupled 10-seed takeover check JSON is absent",
    )
    ptv.add_argument("--schema", default=str(LIVE_SCHEMA_V2_PATH))
    ptv.add_argument("--output-patch-table", default=None)
    ptv.add_argument("--output-report", default=None)

    ev = sub.add_parser("evaluate", help="Evaluate F2a, F2b (SPAT-08/09/03), or F2c (B4 v2) outputs")
    ev.add_argument("--wave", choices=["F2a", "F2b", "F2c"], required=True)
    ev.add_argument(
        "--sub-wave",
        choices=list(F2B_EVALUATION_SUB_WAVES),
        default=WAVE_F2B_SUB_WAVE,
        help="Wave F2b microscopy sub-wave to evaluate (default: F2b_spat_microscopy)",
    )
    ev.add_argument("--arms-index", default=None, help="JSON index of F2b or F2c arm outputs")
    ev.add_argument("--patch-table", default=None, help="Compiled PatchTableV2 JSON (for F2a)")
    ev.add_argument("--coupled-takeover-json", default=None, help="10-seed takeover JSON (for F2a)")
    ev.add_argument("--manifest", nargs="*", default=None, help="Optional manifest JSON(s)")
    ev.add_argument("--output", default=None, help="Optional output JSON report path")
    ev.add_argument("--n-bootstrap", type=int, default=2000)
    ev.add_argument("--tost-margin", type=float, default=0.05)
    ev.add_argument("--min-paired-seeds", type=int, default=TIER2_MIN_PAIRED_SEEDS)
    return parser


def _live_ecr_client() -> Any:
    import boto3

    return boto3.client("ecr", region_name="us-east-1")


def _maybe_load_t_unit(path: str | None) -> TUnitPatchInjection | None:
    if path is None:
        return None
    return load_post_wave_f1_t_unit_patch(path)


def _load_expected_arm_ids(manifest_paths: list[str] | None) -> list[str] | None:
    if not manifest_paths:
        return None
    ids: list[str] = []
    for raw_path in manifest_paths:
        data = json.loads(validate_input_path(raw_path).read_text(encoding="utf-8"))
        ids.extend(str(a["arm_id"]) for a in data.get("arms", []))
    return ids


def _cmd_dry_run(args: argparse.Namespace) -> int:
    t_unit = _maybe_load_t_unit(args.t_unit_patch_json)
    summary: dict[str, Any] = {"sub_waves": {}, "total_arms": 0}
    for sub_wave in args.sub_waves:
        manifest, _ = build_sub_wave_manifest(
            sub_wave,
            bio_dt_s=args.bio_dt_s,
            wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
            t_unit_injection=t_unit,
            image=args.image,
            skip_aws=True,
        )
        summary["sub_waves"][sub_wave] = {
            "total_arms": manifest["total_arms"],
            "block_arm_counts": manifest["block_arm_counts"],
            "bio_dt_s": manifest["bio_dt_s"],
            "pending_wave_f0_lock": manifest["pending_wave_f0_lock"],
            "oxygen_preset_hash": manifest["oxygen_preset_hash"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
        }
        summary["total_arms"] += manifest["total_arms"]
    print(dumps_strict_json(summary), end="")
    return 0


def _cmd_generate_manifests(args: argparse.Namespace) -> int:
    t_unit = _maybe_load_t_unit(args.t_unit_patch_json)
    ecr = None if args.skip_aws else _live_ecr_client()
    summary = write_wave_f2_manifests(
        Path(args.output_dir),
        sub_waves=tuple(args.sub_waves),
        bio_dt_s=args.bio_dt_s,
        wave_f0_signed_bio_dt=args.wave_f0_signed_bio_dt,
        t_unit_injection=t_unit,
        image=args.image,
        ecr=ecr,
        skip_aws=args.skip_aws,
        upstream_git_sha=args.upstream_git_sha,
    )
    print(dumps_strict_json(summary), end="")
    return 0


def _cmd_plan_adaptive_escalation(args: argparse.Namespace) -> int:
    ecr = None if args.skip_aws else _live_ecr_client()
    knot_cv_map: dict[tuple[str, str, float], float] | None = None
    existing_n: dict[tuple[str, str, float], int] | None = None
    existing_seeds: dict[tuple[str, str, float], set[int]] | None = None
    if args.knot_cv_json:
        raw_rows = json.loads(validate_input_path(args.knot_cv_json).read_text(encoding="utf-8"))
        if isinstance(raw_rows, dict) and "knots" in raw_rows:
            raw_rows = raw_rows["knots"]
        knot_cv_map = {}
        existing_n = {}
        existing_seeds = {}
        for row in raw_rows:
            key = (str(row["stratum"]), str(row["oxygen_regime"]), float(row["supply_mult"]))
            knot_cv_map[key] = float(row["cv"])
            if "completed_seeds" in row and row["completed_seeds"] is not None:
                raw_seeds = row["completed_seeds"]
                if not isinstance(raw_seeds, list) or not raw_seeds:
                    raise ValueError(
                        f"knot {key}: completed_seeds must be a non-empty list of integers"
                    )
                parsed_seeds: set[int] = set()
                for s in raw_seeds:
                    if isinstance(s, bool) or not isinstance(s, int):
                        raise TypeError(f"knot {key}: invalid seed {s!r} in completed_seeds")
                    parsed_seeds.add(int(s))
                existing_seeds[key] = parsed_seeds
            if "n" in row and row["n"] is not None:
                n_val = int(row["n"])
                existing_n[key] = n_val
                if key in existing_seeds and len(existing_seeds[key]) != n_val:
                    raise ValueError(
                        f"knot {key}: n={n_val} disagrees with len(completed_seeds)="
                        f"{len(existing_seeds[key])}"
                    )
                if n_val > 10 and key not in existing_seeds:
                    raise ValueError(
                        f"knot {key}: follow-up escalation with n={n_val} > 10 requires "
                        "'completed_seeds' in --knot-cv-json or --results-dir so previously "
                        "run escalation seeds are not repeated"
                    )
            elif key in existing_seeds:
                existing_n[key] = len(existing_seeds[key])

    esc_injection = None
    if args.t_unit_patch_json:
        esc_injection = load_post_wave_f1_t_unit_patch(validate_input_path(args.t_unit_patch_json))
    summary = write_adaptive_escalation_manifests(
        Path(args.output_dir),
        knot_cv_map=knot_cv_map,
        results_dir=args.results_dir,
        existing_n_by_knot=existing_n if existing_n else None,
        existing_seeds_by_knot=existing_seeds if existing_seeds else None,
        t_unit_injection=esc_injection,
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
    result = validate_f2_prelaunch(
        manifest,
        config_root=resolved_root,
        require_config_root=True,
        ecr=ecr,
        skip_aws=args.skip_aws,
        allow_pending_wave_f0_lock=not args.require_signed_bio_dt,
    )
    print(dumps_strict_json(result), end="")
    return 0


def _load_coupled_takeover(path: str | None) -> dict[str, Any] | list[dict[str, Any]] | None:
    if path is None:
        return None
    raw = json.loads(validate_input_path(path).read_text(encoding="utf-8"))
    if isinstance(raw, dict):
        return raw
    if isinstance(raw, list):
        return raw
    raise ValueError(f"coupled takeover JSON must be a list or ledger object, got {type(raw).__name__}")


def _cmd_validate_patch_table(args: argparse.Namespace) -> int:
    coupled = _load_coupled_takeover(args.coupled_takeover_json)
    report = evaluate_f2a_patch_table(
        patch_table=args.patch_table,
        results_dir=args.results_dir,
        t_unit_patch_json=args.t_unit_patch_json,
        wave_f0_signoff=args.wave_f0_signoff,
        git_sha=args.git_sha,
        ecr_archival_tag=args.ecr_archival_tag,
        coupled_takeover_check=coupled,
        require_coupled_takeover_check=args.require_coupled_takeover,
        require_coupled_takeover_table_match=args.require_coupled_takeover,
        schema_path=args.schema,
        output_patch_table_path=args.output_patch_table,
    )
    report_text = dumps_strict_json(report)
    if args.output_report:
        write_text_file(args.output_report, report_text, allow_external=True)
    print(report_text, end="")
    return 0 if report["passed"] else 1


def _cmd_evaluate(args: argparse.Namespace) -> int:
    if args.wave == "F2a":
        if not args.patch_table:
            raise ValueError("evaluate --wave F2a requires --patch-table")
        report = evaluate_f2a_patch_table(
            patch_table=args.patch_table,
            coupled_takeover_check=_load_coupled_takeover(args.coupled_takeover_json),
        )
    else:
        if not args.arms_index:
            raise ValueError(f"evaluate --wave {args.wave} requires --arms-index")
        payload = json.loads(validate_input_path(args.arms_index).read_text(encoding="utf-8"))
        records = payload.get("arms", payload) if isinstance(payload, dict) else payload
        expected_ids = _load_expected_arm_ids(args.manifest)
        if args.wave == "F2b":
            min_seeds = (
                args.min_paired_seeds if args.sub_wave == WAVE_F2B_UNIFORM_Z_SUB_WAVE else None
            )
            report = evaluate_f2b_spat_microscopy(
                records,
                sub_wave=args.sub_wave,
                expected_arm_ids=expected_ids,
                min_seeds_per_condition=min_seeds,
                n_bootstrap=args.n_bootstrap,
                require_execution_provenance=True,
            )
            if isinstance(payload, dict) and payload.get("exclusions"):
                # Disclose index-build exclusions so a pass can never silently
                # omit arms; the evaluation itself remains fail-closed on the
                # reduced replication count.
                report["arms_index_exclusions"] = sorted(str(x) for x in payload["exclusions"])
        else:
            report = evaluate_f2c_b4_v2(
                records,
                expected_arm_ids=expected_ids,
                min_paired_seeds=args.min_paired_seeds,
                tost_margin=args.tost_margin,
                n_bootstrap=args.n_bootstrap,
                require_execution_provenance=True,
            )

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
        "plan-adaptive-escalation": _cmd_plan_adaptive_escalation,
        "validate-prelaunch": _cmd_validate_prelaunch,
        "validate-patch-table": _cmd_validate_patch_table,
        "evaluate": _cmd_evaluate,
    }
    return dispatch[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
