"""Deterministic Stage 3 held-out scorecard v2 generator and Wave F1-F4 ingestion CLI."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import (
    validate_input_path_within,
    write_json_file,
    write_text_file,
)
from stage3_scorecard import (
    ALLOWED_POST_CYCLE8_VERDICTS,
    AMR_DURC_STEWARDSHIP_BOUNDARIES,
    BIOSAFETY_SCOPE_BOUNDARIES,
    CAPABILITY_CAPPED_STATUS,
    CAPABILITY_EVALUABLE_STATUS,
    OPERATOR_NONE,
    PENDING_CYCLE8_LOCKED_RUNS,
    PENDING_POST_CYCLE8_VERDICT,
    PR552_NOT_SCORED,
    SCHEMA_VERSION,
    SCORECARD_V2_COLUMNS,
    STAGE3_PROTOCOL_CAPPED_DEMOTION_IDS,
    UPSTREAM_BASELINE_COMMIT,
    UPSTREAM_BASELINE_FULL_SHA,
)
from stage3_scorecard.hygiene_validator import (
    DEFAULT_CAPABILITY_SUMMARY_REL,
    DEFAULT_PR552_SCORES_REL,
    load_strict_json,
    validate_scorecard_v2,
)

DEFAULT_PATCH_SPEC_REL = Path(
    "experiments/stage3_scorecard/data/scorecard_hygiene_patch_spec_v2.json"
)
DEFAULT_OUTPUT_CSV_REL = Path(
    "experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_pre_campaign.csv"
)
DEFAULT_OUTPUT_JSON_REL = Path(
    "experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_pre_campaign.json"
)

_VERDICT_PASS = "pass"
_VERDICT_FAIL = "fail"
_VERDICT_PARTIAL = "partial"
_VERDICT_CAPPED = "protocol_capped"
_VERDICT_INCONCLUSIVE = "inconclusive"


def _format_scalar(value: Any) -> str:
    """Format finite numeric/string scalars deterministically without NaN/Infinity."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"Non-finite floating-point value rejected: {value!r}")
        return f"{value:.12g}"
    return str(value).strip()


def load_pr552_locked_scores(
    path: str | Path = DEFAULT_PR552_SCORES_REL,
    *,
    trusted_root: Path = REPO_ROOT,
) -> dict[str, dict[str, str]]:
    """Read the authoritative PR #552 locked baseline CSV keyed by ``target_id``."""
    safe_path = validate_input_path_within(trusted_root, path)
    records: dict[str, dict[str, str]] = {}
    with safe_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            tid = str(row.get("target_id", "")).strip()
            if tid:
                records[tid] = dict(row)
    return records


def _build_single_row(
    target_spec: Mapping[str, Any],
    cap_entry: Mapping[str, Any],
    pr552_entry: Mapping[str, str] | None,
) -> dict[str, str]:
    rid = str(target_spec["record_id"])
    evaluable = bool(cap_entry.get("evaluable")) and (
        rid not in STAGE3_PROTOCOL_CAPPED_DEMOTION_IDS
    )
    cap_status = CAPABILITY_EVALUABLE_STATUS if evaluable else CAPABILITY_CAPPED_STATUS
    op_module = str(cap_entry.get("operator_module") or OPERATOR_NONE) if evaluable else OPERATOR_NONE
    op_function = str(cap_entry.get("operator_function") or OPERATOR_NONE) if evaluable else OPERATOR_NONE
    wave_stage = str(target_spec["wave_readiness_stage"])

    if evaluable:
        readiness_status = (
            f"Ready for {wave_stage} ({UPSTREAM_BASELINE_COMMIT})"
        )
    else:
        readiness_status = (
            f"Protocol-Capped at {UPSTREAM_BASELINE_COMMIT} "
            f"(not evaluated in Cycle 8 Waves F1-F4)"
        )

    patches = ";".join(str(p) for p in target_spec.get("hygiene_defect_classes", []))

    return {
        "record_id": str(target_spec["record_id"]),
        "pillar": str(target_spec["pillar"]),
        "validation_role": str(target_spec["validation_role"]),
        "peer_review_status": str(target_spec["peer_review_status"]),
        "study": str(target_spec["study"]),
        "year": str(target_spec["year"]),
        "doi": str(target_spec["doi"]),
        "companion_primary_doi": str(target_spec.get("companion_primary_doi", "")),
        "source_depth": str(target_spec["patched_source_depth"]),
        "host_system": str(target_spec["host_system"]),
        "target_scope": str(target_spec["target_scope"]),
        "assay_stratum": str(target_spec["assay_stratum"]),
        "assay_unit": str(target_spec["assay_unit"]),
        "metric_name": str(target_spec["metric_name"]),
        "empirical_target_value": str(target_spec["empirical_target_value"]),
        "capability_status": cap_status,
        "capability_operator_module": op_module,
        "capability_operator_function": op_function,
        "wave_readiness_stage": wave_stage,
        "readiness_status": readiness_status,
        "upstream_baseline_commit": UPSTREAM_BASELINE_COMMIT,
        "pre_redesign_pr552_verdict": (
            str(pr552_entry["verdict"]).strip()
            if pr552_entry is not None
            else PR552_NOT_SCORED
        ),
        "pre_redesign_pr552_observed_median": (
            str(pr552_entry.get("observed_median", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_observed_q1": (
            str(pr552_entry.get("observed_q1", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_observed_q3": (
            str(pr552_entry.get("observed_q3", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_observed_unit": (
            str(pr552_entry.get("observed_unit", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_n_replicates": (
            str(pr552_entry.get("n_replicates", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_discrepancy": (
            str(pr552_entry.get("discrepancy", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "pre_redesign_pr552_discrepancy_unit": (
            str(pr552_entry.get("discrepancy_unit", "")).strip()
            if pr552_entry is not None
            else ""
        ),
        "post_cycle8_locked_verdict": PENDING_POST_CYCLE8_VERDICT,
        "post_cycle8_locked_observed_value": PENDING_CYCLE8_LOCKED_RUNS,
        "post_cycle8_locked_observed_unit": "",
        "post_cycle8_locked_n_replicates": "",
        "post_cycle8_locked_ci95_low": "",
        "post_cycle8_locked_ci95_high": "",
        "post_cycle8_locked_wave_source": "",
        "post_cycle8_locked_provenance_sha": "",
        "hygiene_patches_applied": patches,
        "provenance_and_caveats": str(target_spec["provenance_and_caveats"]),
        "related_adv_gates": str(target_spec["related_adv_gates"]),
    }


def _summarize_rows(rows: Sequence[Mapping[str, str]]) -> dict[str, Any]:
    evaluable = sum(
        1 for r in rows if r["capability_status"] == CAPABILITY_EVALUABLE_STATUS
    )
    capped = sum(
        1 for r in rows if r["capability_status"] == CAPABILITY_CAPPED_STATUS
    )
    pr552_counts: dict[str, int] = {}
    post_counts: dict[str, int] = {}
    source_depth_counts: dict[str, int] = {}
    validation_role_counts: dict[str, int] = {}
    evaluable_by_role: dict[str, int] = {}
    capped_by_role: dict[str, int] = {}
    for row in rows:
        pv = row["pre_redesign_pr552_verdict"]
        pr552_counts[pv] = pr552_counts.get(pv, 0) + 1
        cv = row["post_cycle8_locked_verdict"]
        post_counts[cv] = post_counts.get(cv, 0) + 1
        sd = row["source_depth"]
        source_depth_counts[sd] = source_depth_counts.get(sd, 0) + 1
        vr = row["validation_role"]
        validation_role_counts[vr] = validation_role_counts.get(vr, 0) + 1
        if row["capability_status"] == CAPABILITY_EVALUABLE_STATUS:
            evaluable_by_role[vr] = evaluable_by_role.get(vr, 0) + 1
            capped_by_role.setdefault(vr, 0)
        else:
            capped_by_role[vr] = capped_by_role.get(vr, 0) + 1
            evaluable_by_role.setdefault(vr, 0)

    return {
        "total_targets": len(rows),
        "evaluable_targets": evaluable,
        "protocol_capped_targets": capped,
        "evaluable_fraction": round(evaluable / len(rows), 4) if rows else 0.0,
        "validation_role_counts": dict(sorted(validation_role_counts.items())),
        "evaluable_by_validation_role": dict(sorted(evaluable_by_role.items())),
        "protocol_capped_by_validation_role": dict(sorted(capped_by_role.items())),
        "pre_redesign_pr552_verdict_counts": dict(sorted(pr552_counts.items())),
        "post_cycle8_locked_verdict_counts": dict(sorted(post_counts.items())),
        "source_depth_counts": dict(sorted(source_depth_counts.items())),
    }


def build_scorecard_v2(
    *,
    patch_spec_path: str | Path = DEFAULT_PATCH_SPEC_REL,
    capability_summary_path: str | Path = DEFAULT_CAPABILITY_SUMMARY_REL,
    pr552_scores_path: str | Path = DEFAULT_PR552_SCORES_REL,
    trusted_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Deterministically build and fail-closed validate the v2 pre-campaign scorecard."""
    patch_spec = load_strict_json(patch_spec_path, trusted_root=trusted_root)
    capability_summary = load_strict_json(
        capability_summary_path, trusted_root=trusted_root
    )
    pr552_scores = load_pr552_locked_scores(
        pr552_scores_path, trusted_root=trusted_root
    )

    cap_by_id = {
        str(entry["target_id"]): entry
        for entry in capability_summary.get("targets", [])
    }

    rows: list[dict[str, str]] = []
    for target_spec in patch_spec.get("targets", []):
        rid = str(target_spec["record_id"])
        if rid not in cap_by_id:
            raise KeyError(f"Target {rid!r} missing from capability_summary.json")
        rows.append(_build_single_row(target_spec, cap_by_id[rid], pr552_scores.get(rid)))

    pr552_verdicts = {tid: rec["verdict"] for tid, rec in pr552_scores.items()}
    audit = validate_scorecard_v2(
        rows,
        capability_summary=capability_summary,
        pr552_baseline_verdicts=pr552_verdicts,
        trusted_root=trusted_root,
        raise_on_error=True,
    )

    return {
        "schema_version": SCHEMA_VERSION,
        "upstream_baseline_commit": UPSTREAM_BASELINE_COMMIT,
        "upstream_baseline_full_sha": UPSTREAM_BASELINE_FULL_SHA,
        "campaign_state": "PRE_CAMPAIGN_READY_FOR_CYCLE8_INGESTION",
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "amr_durc_stewardship_boundaries": dict(AMR_DURC_STEWARDSHIP_BOUNDARIES),
        "patch_summary": dict(patch_spec.get("patch_summary", {})),
        "portfolio_summary": _summarize_rows(rows),
        "hygiene_validation": audit,
        "columns": list(SCORECARD_V2_COLUMNS),
        "rows": rows,
    }


def serialize_scorecard_csv(rows: Sequence[Mapping[str, str]]) -> str:
    """Serialize v2 scorecard rows deterministically to UTF-8 CSV with LF newlines."""
    buf = io.StringIO()
    writer = csv.DictWriter(
        buf,
        fieldnames=list(SCORECARD_V2_COLUMNS),
        lineterminator="\n",
        extrasaction="raise",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({col: str(row.get(col, "")) for col in SCORECARD_V2_COLUMNS})
    return buf.getvalue()


def write_scorecard_artifacts(
    payload: Mapping[str, Any],
    *,
    output_csv: str | Path = DEFAULT_OUTPUT_CSV_REL,
    output_json: str | Path = DEFAULT_OUTPUT_JSON_REL,
    allow_external: bool = False,
) -> tuple[Path, Path]:
    """Write validated CSV and strict JSON scorecard artifacts via safe path helpers."""
    csv_text = serialize_scorecard_csv(payload["rows"])
    csv_target = Path(output_csv)
    json_target = Path(output_json)
    write_text_file(csv_target, csv_text, allow_external=allow_external)
    write_json_file(json_target, dict(payload), allow_external=allow_external)
    return csv_target, json_target


def _normalize_verdict(raw_verdict: Any, passed_flag: Any = None) -> str:
    if raw_verdict is not None and str(raw_verdict).strip():
        v = str(raw_verdict).strip().lower()
        if v in ALLOWED_POST_CYCLE8_VERDICTS:
            return v
        if v in ("passed", "ok", "true"):
            return _VERDICT_PASS
        if v in ("failed", "false"):
            return _VERDICT_FAIL
        if v in ("capped", "protocol-capped"):
            return _VERDICT_CAPPED
        raise ValueError(f"Unsupported post-Cycle-8 verdict token: {raw_verdict!r}")
    if isinstance(passed_flag, bool):
        return _VERDICT_PASS if passed_flag else _VERDICT_FAIL
    return _VERDICT_INCONCLUSIVE



def _make_post_cycle8_update(
    *,
    verdict: str,
    observed_value: Any,
    observed_unit: str,
    n_replicates: Any,
    ci95_low: Any,
    ci95_high: Any,
    wave_source: str,
    provenance_sha: str,
) -> dict[str, str]:
    """Construct a canonical post-Cycle-8 column update dictionary."""
    return {
        "post_cycle8_locked_verdict": verdict,
        "post_cycle8_locked_observed_value": _format_scalar(observed_value),
        "post_cycle8_locked_observed_unit": str(observed_unit),
        "post_cycle8_locked_n_replicates": _format_scalar(n_replicates),
        "post_cycle8_locked_ci95_low": _format_scalar(ci95_low),
        "post_cycle8_locked_ci95_high": _format_scalar(ci95_high),
        "post_cycle8_locked_wave_source": str(wave_source),
        "post_cycle8_locked_provenance_sha": str(provenance_sha),
    }


UNSPECIFIED_READOUT_PROVENANCE = "UNSPECIFIED_IN_READOUT"
_HELD_OUT_PARTITION = "held_out_frozen_validation"


def _resolve_readout_provenance_sha(
    payload: Mapping[str, Any], explicit_sha: str | None = None
) -> str:
    """Resolve execution commit SHA strictly from readout/run metadata; never fabricate baseline."""
    if explicit_sha and str(explicit_sha).strip():
        return str(explicit_sha).strip()
    run_meta = payload.get("run_metadata")
    meta_sha = (
        run_meta.get("execution_git_sha") or run_meta.get("git_sha") or run_meta.get("commit_sha")
        if isinstance(run_meta, Mapping)
        else None
    )
    resolved = (
        payload.get("execution_git_sha")
        or payload.get("provenance_sha")
        or payload.get("git_sha")
        or payload.get("commit_sha")
        or meta_sha
    )
    if resolved and str(resolved).strip():
        return str(resolved).strip()
    return UNSPECIFIED_READOUT_PROVENANCE


def _extract_f2b_metric_and_conds(
    tid: str, gate: Mapping[str, Any]
) -> tuple[Any, str, list[str], str | None]:
    """Map native Wave F2b gate fields to (observed_value, observed_unit, condition_ids, metric_key)."""
    if "mean_gt_outer_inner_ratio" in gate:
        conds = [str(c) for c in gate.get("conditions", []) if c]
        return gate["mean_gt_outer_inner_ratio"], "gt_outer_inner_ratio", conds, "spat08_gt_outer_inner_ratio"
    if "mean_outer_inner_ratio" in gate:
        conds = [str(c) for c in gate.get("conditions", []) if c]
        return gate["mean_outer_inner_ratio"], "outer_inner_ratio", conds, None
    if "mean_frac_outside_inner_50um" in gate:
        cond = str(gate.get("condition", "")).strip()
        conds = [cond] if cond else []
        return (
            gate["mean_frac_outside_inner_50um"],
            "frac_outside_inner_50um",
            conds,
            "spat09_frac_outside_inner_50um",
        )
    if "mean_seeded_morans_i" in gate:
        conds = ["spat03_lattice_local_seeded"] if tid == "SPAT-03" else []
        return gate["mean_seeded_morans_i"], "morans_i", conds, "spat03_morans_i"
    return gate.get("observed_value", ""), str(gate.get("observed_unit", "")), [], None


def _extract_f2b_replicates_and_ci(
    gate: Mapping[str, Any],
    condition_summaries: Mapping[str, Any],
    cond_ids: Sequence[str],
    metric_key: str | None,
) -> tuple[Any, Any, Any]:
    """Derive condition-scoped replicates and 95% CI without inheriting total wave arms."""
    n_rep: Any = gate.get("n_replicates", "")
    if n_rep == "" and cond_ids and isinstance(condition_summaries, Mapping):
        matched_counts = [
            int(condition_summaries[c]["n"])
            for c in cond_ids
            if isinstance(condition_summaries.get(c), Mapping)
            and condition_summaries[c].get("n") is not None
        ]
        if len(matched_counts) == len(cond_ids):
            n_rep = sum(matched_counts)

    ci_lo: Any = gate.get("ci95_low", "")
    ci_hi: Any = gate.get("ci95_high", "")
    if (
        ci_lo == ""
        and ci_hi == ""
        and len(cond_ids) == 1
        and metric_key
        and isinstance(condition_summaries, Mapping)
    ):
        csum = condition_summaries.get(cond_ids[0])
        metrics = csum.get("metrics") if isinstance(csum, Mapping) else None
        mblock = metrics.get(metric_key) if isinstance(metrics, Mapping) else None
        if isinstance(mblock, Mapping):
            ci_lo = mblock.get("ci95_low", "")
            ci_hi = mblock.get("ci95_high", "")
    return n_rep, ci_lo, ci_hi


def _extract_wave_f2b_updates(
    payload: Mapping[str, Any], wave_src: str, prov_sha: str
) -> dict[str, dict[str, str]]:
    updates: dict[str, dict[str, str]] = {}
    cond_summaries = payload.get("condition_summaries", {})
    for tid, gate in payload.get("target_gates", {}).items():
        if not isinstance(gate, Mapping) or not gate.get("evaluated", True):
            continue
        obs_val, obs_unit, cond_ids, metric_key = _extract_f2b_metric_and_conds(str(tid), gate)
        n_rep, ci_lo, ci_hi = _extract_f2b_replicates_and_ci(
            gate, cond_summaries, cond_ids, metric_key
        )
        updates[str(tid)] = _make_post_cycle8_update(
            verdict=_normalize_verdict(gate.get("verdict"), gate.get("passed")),
            observed_value=obs_val,
            observed_unit=obs_unit,
            n_replicates=n_rep,
            ci95_low=ci_lo,
            ci95_high=ci_hi,
            wave_source=wave_src,
            provenance_sha=prov_sha,
        )
    return updates


def _extract_ci_pair_from_container(container: Any) -> tuple[Any, Any]:
    """Read (ci95_low, ci95_high) from either mapping or 2-element sequence."""
    if isinstance(container, Mapping):
        lo = container.get("ci95_low", container.get("low", ""))
        hi = container.get("ci95_high", container.get("high", ""))
        if lo != "" or hi != "":
            return lo, hi
        return "", ""
    if isinstance(container, Sequence) and not isinstance(container, (str, bytes)) and len(container) >= 2:
        return container[0], container[1]
    return "", ""


def _extract_f2c_ci95(delta: Mapping[str, Any], *, use_median: bool) -> tuple[Any, Any]:
    """Extract 95% CI matching the reported F2c estimator (bootstrap_median for median)."""
    preferred_keys = (
        ("bootstrap_median", "bootstrap_ci95", "ci95", "bootstrap_mean", "student_t")
        if use_median
        else ("bootstrap_mean", "student_t", "bootstrap_ci95", "ci95", "bootstrap_median")
    )
    for key in preferred_keys:
        if key not in delta:
            continue
        lo, hi = _extract_ci_pair_from_container(delta.get(key))
        if lo != "" or hi != "":
            return lo, hi
    return "", ""


def _extract_wave_f2c_updates(
    payload: Mapping[str, Any], wave_src: str, prov_sha: str
) -> dict[str, dict[str, str]]:
    delta = payload.get("delta_f_c")
    if not isinstance(delta, Mapping):
        return {}
    has_median = "median" in delta and delta.get("median") is not None
    obs_val = delta["median"] if has_median else delta.get("mean", "")
    ci_lo, ci_hi = _extract_f2c_ci95(delta, use_median=has_median)
    verdict = _normalize_verdict(payload.get("verdict"), payload.get("passed"))
    return {
        str(tid): _make_post_cycle8_update(
            verdict=verdict,
            observed_value=obs_val,
            observed_unit="delta_f_c_paired_contrast",
            n_replicates=payload.get("n_paired_seeds", ""),
            ci95_low=ci_lo,
            ci95_high=ci_hi,
            wave_source=wave_src,
            provenance_sha=prov_sha,
        )
        for tid in (payload.get("target_ids") or ["COL-04"])
    }


def _extract_f3_observed_and_unit(rec: Mapping[str, Any]) -> tuple[Any, str]:
    """Extract observed value and unit from explicit or native Wave F3 benchmark records."""
    if "observed_median" in rec:
        return rec["observed_median"], str(rec.get("observed_unit", rec.get("unit", "")))
    if "observed_value" in rec:
        return rec["observed_value"], str(rec.get("observed_unit", rec.get("unit", "")))
    if "point_estimate" in rec:
        return rec["point_estimate"], str(rec.get("observed_unit", rec.get("unit", "")))
    if "relative_abundance_percent_mean" in rec:
        return rec["relative_abundance_percent_mean"], "percent_relative_abundance"
    return "", str(rec.get("observed_unit", rec.get("unit", "")))


def _extract_wave_f3_updates(
    payload: Mapping[str, Any], wave_src: str, prov_sha: str
) -> dict[str, dict[str, str]]:
    updates: dict[str, dict[str, str]] = {}
    for section in ("pillar2_mucus", "pillar3_hosts", "pillar4_longitudinal_and_kin"):
        block = payload.get(section)
        if not isinstance(block, Mapping):
            continue
        for tid, rec in block.items():
            if not isinstance(rec, Mapping):
                continue
            partition = rec.get("partition")
            if partition is not None and str(partition) != _HELD_OUT_PARTITION:
                continue
            if rec.get("eligible_for_exit_gate") is False:
                continue
            obs_val, obs_unit = _extract_f3_observed_and_unit(rec)
            # Keep score validity (scored_valid) strictly separate from held-out benchmark verdict.
            verdict = _normalize_verdict(rec.get("verdict"), rec.get("passed"))
            updates[str(tid)] = _make_post_cycle8_update(
                verdict=verdict,
                observed_value=obs_val,
                observed_unit=obs_unit,
                n_replicates=rec.get("n_replicates", rec.get("n", "")),
                ci95_low=rec.get("ci95_low", rec.get("ci_low", "")),
                ci95_high=rec.get("ci95_high", rec.get("ci_high", "")),
                wave_source=wave_src,
                provenance_sha=prov_sha,
            )
    return updates


def _extract_wave_f4_updates(
    payload: Mapping[str, Any], wave_src: str, prov_sha: str
) -> dict[str, dict[str, str]]:
    stage = str(payload.get("stage", ""))
    is_exploratory = (
        stage == "F4a"
        or bool(payload.get("barred_from_manuscript_null_or_interaction_claims"))
        or str(payload.get("statistical_tier", "")).upper().startswith("EXPLORATORY")
    )
    if is_exploratory:
        raise ValueError(
            "Refusing to ingest Tier 1 exploratory Wave F4a screening report into locked "
            "held-out scorecard columns; only Tier 2 confirmatory readouts with explicit "
            "target_updates are permitted."
        )

    target_map = payload.get("target_updates")
    if not isinstance(target_map, Mapping) or not target_map:
        raise ValueError(
            f"Wave {stage} report lacks an explicit per-target 'target_updates' mapping; "
            "native Wave F4b factorial summaries must be mapped to held-out target_ids "
            "via 'target_updates' or canonical 'targets' before ingestion."
        )

    updates: dict[str, dict[str, str]] = {}
    for tid, rec in target_map.items():
        if not isinstance(rec, Mapping):
            continue
        updates[str(tid)] = _make_post_cycle8_update(
            verdict=_normalize_verdict(rec.get("verdict"), rec.get("passed")),
            observed_value=rec.get("observed_value", ""),
            observed_unit=str(rec.get("observed_unit", "")),
            n_replicates=rec.get("n_replicates", ""),
            ci95_low=rec.get("ci95_low", ""),
            ci95_high=rec.get("ci95_high", ""),
            wave_source=wave_src,
            provenance_sha=prov_sha,
        )
    return updates


def _extract_canonical_target_updates(
    payload: Mapping[str, Any], wave_src: str, prov_sha: str
) -> dict[str, dict[str, str]]:
    raw_targets = payload.get("targets")
    items: list[tuple[str, Mapping[str, Any]]] = []
    if isinstance(raw_targets, Mapping):
        items = [(str(k), v) for k, v in raw_targets.items() if isinstance(v, Mapping)]
    elif isinstance(raw_targets, Sequence) and not isinstance(raw_targets, (str, bytes)):
        items = [
            (str(rec["record_id"]), rec)
            for rec in raw_targets
            if isinstance(rec, Mapping) and rec.get("record_id")
        ]
    return {
        tid: _make_post_cycle8_update(
            verdict=_normalize_verdict(rec.get("verdict"), rec.get("passed")),
            observed_value=rec.get("observed_value", ""),
            observed_unit=str(rec.get("observed_unit", "")),
            n_replicates=rec.get("n_replicates", ""),
            ci95_low=rec.get("ci95_low", ""),
            ci95_high=rec.get("ci95_high", ""),
            wave_source=str(rec.get("wave_source", wave_src)),
            provenance_sha=str(rec.get("provenance_sha", prov_sha)),
        )
        for tid, rec in items
    }


def extract_readout_updates(
    payload: Mapping[str, Any],
    *,
    provenance_sha: str | None = None,
) -> dict[str, dict[str, str]]:
    """Extract per-target post-Cycle-8 updates from Wave F2b/F2c/F3/F4b or canonical JSON."""
    wave_src = str(
        payload.get("wave")
        or payload.get("stage")
        or payload.get("schema_version")
        or "cycle8_readout"
    )
    prov_sha = _resolve_readout_provenance_sha(payload, explicit_sha=provenance_sha)

    if payload.get("wave") == "F2b":
        return _extract_wave_f2b_updates(payload, wave_src, prov_sha)
    if payload.get("wave") == "F2c":
        return _extract_wave_f2c_updates(payload, wave_src, prov_sha)
    if str(payload.get("schema_version", "")).startswith("wave_f3"):
        return _extract_wave_f3_updates(payload, wave_src, prov_sha)
    if str(payload.get("stage", "")) in ("F4a", "F4b"):
        return _extract_wave_f4_updates(payload, wave_src, prov_sha)
    if "targets" in payload:
        return _extract_canonical_target_updates(payload, wave_src, prov_sha)
    raise ValueError(
        "Unrecognized Cycle 8 readout payload schema; expected Wave F2b/F2c/F3/F4b or canonical 'targets'"
    )


def _apply_target_update(
    by_id: Mapping[str, dict[str, str]],
    tid: str,
    fields: Mapping[str, str],
) -> None:
    if tid not in by_id:
        raise KeyError(f"Readout references unknown held-out target_id {tid!r}")
    row = by_id[tid]
    if (
        row["capability_status"] == CAPABILITY_CAPPED_STATUS
        and fields["post_cycle8_locked_verdict"] != _VERDICT_CAPPED
    ):
        raise ValueError(
            f"Refusing to score Protocol-Capped target {tid!r} with verdict "
            f"{fields['post_cycle8_locked_verdict']!r}"
        )
    for col, val in fields.items():
        if not col.startswith("post_cycle8_locked_"):
            raise ValueError(
                f"Readout attempted to overwrite non-post-Cycle-8 column {col!r}"
            )
        row[col] = val


def ingest_cycle8_readouts(
    scorecard_payload: Mapping[str, Any],
    readout_payloads: Sequence[Mapping[str, Any]],
    *,
    capability_summary: Mapping[str, Any] | None = None,
    pr552_baseline_verdicts: Mapping[str, str] | None = None,
    provenance_sha: str | None = None,
    trusted_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Ingest one or more Wave F2-F4b readout dicts into a copy of the v2 scorecard.

    Preserves all ``pre_redesign_pr552_*`` columns verbatim, refuses exploratory
    Wave F4a screening reports and Protocol-Capped target scoring, and runs
    fail-closed ``validate_scorecard_v2()`` before returning.
    """
    rows = [dict(r) for r in scorecard_payload["rows"]]
    by_id = {r["record_id"]: r for r in rows}

    applied_targets: list[str] = []
    for readout in readout_payloads:
        updates = extract_readout_updates(readout, provenance_sha=provenance_sha)
        for tid, fields in updates.items():
            _apply_target_update(by_id, tid, fields)
            applied_targets.append(tid)

    audit = validate_scorecard_v2(
        rows,
        capability_summary=capability_summary,
        pr552_baseline_verdicts=pr552_baseline_verdicts,
        trusted_root=trusted_root,
        raise_on_error=True,
    )

    updated = dict(scorecard_payload)
    updated["campaign_state"] = (
        "POST_CAMPAIGN_PARTIAL_OR_COMPLETE_INGESTED"
        if applied_targets
        else scorecard_payload.get("campaign_state", "PRE_CAMPAIGN_READY_FOR_CYCLE8_INGESTION")
    )
    updated["ingested_target_ids"] = sorted(set(applied_targets))
    updated["portfolio_summary"] = _summarize_rows(rows)
    updated["hygiene_validation"] = audit
    updated["rows"] = rows
    return updated


def _load_scorecard_rows_from_file(
    input_path: str | Path, *, trusted_root: Path = REPO_ROOT
) -> list[dict[str, str]]:
    safe_path = validate_input_path_within(trusted_root, input_path)
    if safe_path.suffix.lower() == ".json":
        data = load_strict_json(safe_path, trusted_root=trusted_root)
        return [dict(r) for r in data["rows"]]
    with safe_path.open("r", encoding="utf-8", newline="") as handle:
        return [dict(r) for r in csv.DictReader(handle)]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Stage 3 held-out scorecard v2 generator, validator, and Cycle 8 ingestion CLI."
    )
    sub = parser.add_subparsers(dest="command")

    p_regen = sub.add_parser(
        "regenerate",
        help="Regenerate and fail-closed validate the v2 pre-campaign scorecard CSV + JSON.",
    )
    p_regen.add_argument(
        "--output-csv", default=str(DEFAULT_OUTPUT_CSV_REL), help="Output CSV path inside repo."
    )
    p_regen.add_argument(
        "--output-json", default=str(DEFAULT_OUTPUT_JSON_REL), help="Output JSON path inside repo."
    )

    p_val = sub.add_parser(
        "validate",
        help="Run fail-closed hygiene validation on an existing v2 scorecard CSV or JSON.",
    )
    p_val.add_argument(
        "--input",
        default=str(DEFAULT_OUTPUT_CSV_REL),
        help="Scorecard CSV or JSON path inside repo.",
    )

    p_ing = sub.add_parser(
        "ingest-cycle8-readouts",
        help="Ingest one or more Cycle 8 Wave F1-F4 readout JSON files into the v2 scorecard.",
    )
    p_ing.add_argument(
        "--readout",
        action="append",
        required=True,
        help="Path (inside repo) to a Cycle 8 Wave F2/F3/F4 readout JSON (repeatable).",
    )
    p_ing.add_argument(
        "--output-csv",
        required=True,
        help="Output CSV path inside repo for the updated post-campaign scorecard.",
    )
    p_ing.add_argument(
        "--output-json",
        required=True,
        help="Output JSON path inside repo for the updated post-campaign scorecard.",
    )
    p_ing.add_argument(
        "--provenance-sha",
        default=None,
        help="Optional execution git SHA when native wave summaries omit run metadata.",
    )

    args = parser.parse_args(argv)
    cmd = args.command or "regenerate"

    if cmd == "regenerate":
        payload = build_scorecard_v2(trusted_root=REPO_ROOT)
        write_scorecard_artifacts(
            payload,
            output_csv=args.output_csv,
            output_json=args.output_json,
            allow_external=False,
        )
        print(
            json.dumps(
                {
                    "command": "regenerate",
                    "csv_path": str(args.output_csv),
                    "json_path": str(args.output_json),
                    "portfolio_summary": payload["portfolio_summary"],
                    "hygiene_passed": payload["hygiene_validation"]["passed"],
                },
                indent=2,
            )
        )
        return 0

    if cmd == "validate":
        rows = _load_scorecard_rows_from_file(args.input, trusted_root=REPO_ROOT)
        pr552_verdicts = {
            tid: rec["verdict"] for tid, rec in load_pr552_locked_scores().items()
        }
        report = validate_scorecard_v2(
            rows,
            pr552_baseline_verdicts=pr552_verdicts,
            trusted_root=REPO_ROOT,
            raise_on_error=True,
        )
        print(json.dumps(report, indent=2))
        return 0

    if cmd == "ingest-cycle8-readouts":
        base_payload = build_scorecard_v2(trusted_root=REPO_ROOT)
        readout_payloads = [
            load_strict_json(rpath, trusted_root=REPO_ROOT) for rpath in args.readout
        ]
        pr552_verdicts = {
            tid: rec["verdict"] for tid, rec in load_pr552_locked_scores().items()
        }
        updated = ingest_cycle8_readouts(
            base_payload,
            readout_payloads,
            pr552_baseline_verdicts=pr552_verdicts,
            provenance_sha=args.provenance_sha,
            trusted_root=REPO_ROOT,
        )
        write_scorecard_artifacts(
            updated,
            output_csv=args.output_csv,
            output_json=args.output_json,
            allow_external=False,
        )
        print(
            json.dumps(
                {
                    "command": "ingest-cycle8-readouts",
                    "ingested_target_ids": updated["ingested_target_ids"],
                    "csv_path": str(args.output_csv),
                    "json_path": str(args.output_json),
                    "portfolio_summary": updated["portfolio_summary"],
                    "hygiene_passed": updated["hygiene_validation"]["passed"],
                },
                indent=2,
            )
        )
        return 0

    parser.error(f"Unknown command: {cmd}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
