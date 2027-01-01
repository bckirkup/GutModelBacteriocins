"""Fail-closed hygiene validator for Cycle 9 held-out scorecards and Markdown tables."""

from __future__ import annotations

import json
import re
import sys
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path_within

from stage3_scorecard import (
    ALLOWED_POST_CYCLE8_VERDICTS,
    ALLOWED_VALIDATION_ROLES,
    BARUA_2025_DOI,
    CAPABILITY_CAPPED_STATUS,
    CAPABILITY_EVALUABLE_STATUS,
    CZI_PROTOCOL_CAPPED_IDS,
    MUC_QPCR_01_COMPANION_DOI,
    OPERATOR_NONE,
    PAYWALLED_ABSTRACT_ONLY_IDS,
    PAYWALLED_SOURCE_DEPTH_TAG,
    PR552_ALLOWED_VERDICTS,
    PR552_NOT_SCORED,
    STAGE3_CALIBRATION_SET_IDS,
    STAGE3_PROTOCOL_CAPPED_DEMOTION_IDS,
    UPGRADED_FULLTEXT_IDS,
    VALIDATION_ROLE_CALIBRATION,
    VALIDATION_ROLE_HELD_OUT,
)

DEFAULT_CAPABILITY_SUMMARY_REL = Path(
    "python/gut_ibm_tools/forward_ops/capability_summary.json"
)
DEFAULT_PR552_SCORES_REL = Path(
    "experiments/adv015_held_out_scoring/HELD_OUT_LOCKED_SCORES.csv"
)

_EXPECTED_TOTAL_TARGETS = 32
_PORTFOLIO_RECORD_ID = "PORTFOLIO"
_MISWIRED_OP_NAME = "convert_mucus_strata"
_RULE_CAPABILITY_MISMATCH = "capability_summary_mismatch"
_RULE_MISWIRED_CZI = "miswired_czi_operator"
_FIELD_CAPABILITY_STATUS = "capability_status"
_FIELD_CAPABILITY_OP_FN = "capability_operator_function"
_FIELD_PR552_VERDICT = "pre_redesign_pr552_verdict"
_FIELD_PROVENANCE_CAVEATS = "provenance_and_caveats"
_FIELD_VALIDATION_ROLE = "validation_role"

# Reject retired pre-#529 anchors (PR #523, PR #526) alongside superseded PR #529/#530/#543.
_STALE_PR_PATTERN = re.compile(
    r"(?i)(?<![a-z0-9])PR(?:\s{1,4}#\s{0,2}|\s{1,4}|#\s{0,2})?(?:523|526|529|530|543)\b"
)
_NESTED_DUPLICATE_PATTERN = re.compile(
    r"(?i)([a-z][a-z0-9_#-]{3,}(?:\s+[a-z0-9_#().:/-]{2,}){2,})\s{0,4}[(;,]\s{0,4}[^)]{0,80}\1"
)


def _quarantined_literal_pattern(
    mantissa_digits: str,
    exponent: int,
    *,
    trailing_zeros: bool = False,
) -> re.Pattern[str]:
    """Build a quarantined numeric regex without embedding the literal in this enforcer."""
    zero_padding = "0*" if trailing_zeros else ""
    return re.compile(
        rf"(?i)(?<![\d.]){mantissa_digits[0]}\.{mantissa_digits[1:]}{zero_padding}e-0?{exponent}(?!\d)"
    )


_QUARANTINED_LITERAL_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("quarantined toxin point estimate", _quarantined_literal_pattern("3139272", 8)),
    (
        "quarantined prophage induction upper bound",
        _quarantined_literal_pattern("19", 7, trailing_zeros=True),
    ),
)
_FORBIDDEN_ENTRY_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    (
        "Mailhe 2018 (retracted)",
        re.compile(r"(?i)\bMailhe\b[^;\n]{0,40}\b2018\b"),
    ),
    (
        "10.1186/s12866-018-1304-7 (Mailhe 2018 retracted DOI)",
        re.compile(r"(?i)10\.1186/s12866-018-1304-7"),
    ),
    (
        "Pasqualini 2023 (unreviewed preprint)",
        re.compile(r"(?i)\bPasqualini\b[^;\n]{0,40}\b2023\b"),
    ),
    (
        "Shoemaker 2023 (unreviewed preprint)",
        re.compile(r"(?i)(?<!Wolff,\s)\bShoemaker\s{1,4}(?:et\s{1,2}al\.?(?:,\s{0,2}|\s{1,2}))?\(?2023\b"),
    ),
    (
        "Helander & Fandriks 2014 (excluded surface-area paper)",
        re.compile(r"(?i)\bHelander\s*(?:&|and)\s*F[a\u00e4]ndriks\b"),
    ),
    (
        "10.3109/00365521.2014.898326 (Helander & Fandriks 2014 DOI)",
        re.compile(r"(?i)10\.3109/00365521\.2014\.898326"),
    ),
    (
        "WS2A-ColB-FepA (confounded negative control)",
        re.compile(r"(?i)\bWS2A-ColB-FepA\b"),
    ),
    (
        "non-BtuB ColE1 mislabeling (ColE1 is BtuB-matched)",
        re.compile(r"(?i)\bnon[-\s]?BtuB\b[^;\n]{0,60}\bColE1\b|\bColE1\b[^;\n]{0,60}\bnon[-\s]?BtuB\b"),
    ),
    (
        "Barnes 2007 pagination typo (153:2902-2910; verified 153(Pt 9):2823-2827)",
        re.compile(r"(?i)153\s*:\s*2902\s*[-–]\s*2910"),
    ),
)
_REQUIRED_PROVENANCE_FIELDS: tuple[str, ...] = (
    "record_id",
    _FIELD_VALIDATION_ROLE,
    "doi",
    "source_depth",
    _FIELD_PR552_VERDICT,
    "post_cycle8_locked_verdict",
)


@dataclass(frozen=True)
class HygieneViolation:
    """Single deterministic hygiene rule violation."""

    rule: str
    record_id: str
    field: str
    detail: str


class ScorecardHygieneError(ValueError):
    """Raised when fail-closed Stage 3 scorecard hygiene validation fails."""

    def __init__(self, violations: Sequence[HygieneViolation]) -> None:
        self.violations = tuple(violations)
        preview = "; ".join(
            f"[{v.rule}] {v.record_id}.{v.field}: {v.detail}"
            for v in self.violations[:8]
        )
        suffix = (
            f" (+{len(self.violations) - 8} more)"
            if len(self.violations) > 8
            else ""
        )
        super().__init__(
            f"Scorecard hygiene validation failed with {len(self.violations)} violation(s): "
            f"{preview}{suffix}"
        )


def reject_nonstandard_json_constant(token: str) -> None:
    """Strict JSON parse_constant handler rejecting NaN/Infinity tokens."""
    raise ValueError(f"Non-standard JSON constant rejected: {token}")


def load_strict_json(path: str | Path, *, trusted_root: Path = REPO_ROOT) -> Any:
    """Load strict JSON from a path validated inside ``trusted_root``."""
    safe_path = validate_input_path_within(trusted_root, path)
    return json.loads(
        safe_path.read_text(encoding="utf-8"),
        parse_constant=reject_nonstandard_json_constant,
    )


def _has_repeated_word_ngram(text: str, *, ngram_size: int = 4) -> str | None:
    """Detect duplicated non-trivial multi-word phrases inside a single field."""
    nested = _NESTED_DUPLICATE_PATTERN.search(text)
    if nested:
        return nested.group(1)
    tokens = re.findall(r"[A-Za-z0-9_#.-]+", text.lower())
    if len(tokens) < ngram_size * 2:
        return None
    seen: dict[tuple[str, ...], int] = {}
    for idx in range(len(tokens) - ngram_size + 1):
        gram = tuple(tokens[idx : idx + ngram_size])
        if sum(len(tok) for tok in gram) < 16:
            continue
        prev = seen.get(gram)
        if prev is not None and idx - prev >= ngram_size:
            return " ".join(gram)
        seen.setdefault(gram, idx)
    return None


def find_text_hygiene_violations(
    text: str,
    *,
    record_id: str,
    field: str,
    check_duplicates: bool = True,
) -> list[HygieneViolation]:
    """Scan a single text value for stale PR refs, forbidden entries, literals, and duplicates."""
    violations: list[HygieneViolation] = []
    if not text:
        return violations

    stale_match = _STALE_PR_PATTERN.search(text)
    if stale_match:
        violations.append(
            HygieneViolation(
                rule="stale_pr_ref",
                record_id=record_id,
                field=field,
                detail=f"Stale PR reference detected: {stale_match.group(0)!r}",
            )
        )

    for label, pattern in _FORBIDDEN_ENTRY_PATTERNS:
        if pattern.search(text):
            violations.append(
                HygieneViolation(
                    rule="forbidden_literature_or_control",
                    record_id=record_id,
                    field=field,
                    detail=f"Forbidden entry detected: {label}",
                )
            )

    for lit_label, lit_pattern in _QUARANTINED_LITERAL_PATTERNS:
        if lit_pattern.search(text):
            violations.append(
                HygieneViolation(
                    rule="quarantined_calibration_literal",
                    record_id=record_id,
                    field=field,
                    detail=f"Hardcoded quarantined calibration literal detected: {lit_label}",
                )
            )

    if check_duplicates:
        dup_phrase = _has_repeated_word_ngram(text)
        if dup_phrase is not None:
            violations.append(
                HygieneViolation(
                    rule="duplicate_substring_corruption",
                    record_id=record_id,
                    field=field,
                    detail=f"Duplicated text corruption detected: {dup_phrase!r}",
                )
            )

    return violations


def validate_markdown_tables_no_latex(
    markdown_text: str,
    *,
    document_label: str = "markdown",
) -> list[HygieneViolation]:
    """Reject any LaTeX ``$`` math delimiter inside Markdown table rows."""
    violations: list[HygieneViolation] = []
    for line_no, line in enumerate(markdown_text.splitlines(), start=1):
        stripped = line.lstrip()
        if stripped.startswith("|") and "$" in stripped:
            violations.append(
                HygieneViolation(
                    rule="markdown_table_latex_dollar",
                    record_id=document_label,
                    field=f"line_{line_no}",
                    detail="Markdown table row contains forbidden '$' LaTeX math delimiter",
                )
            )
    return violations


def count_unescaped_markdown_table_columns(row_line: str) -> int:
    """Count GFM pipe-table columns while ignoring backslash-escaped pipes (``\\|``)."""
    stripped = row_line.strip()
    stripped = stripped.removeprefix("|")
    if stripped.endswith("|"):
        trailing_bs = 0
        idx = len(stripped) - 2
        while idx >= 0 and stripped[idx] == "\\":
            trailing_bs += 1
            idx -= 1
        if trailing_bs % 2 == 0:
            stripped = stripped[:-1]
    cols = 1
    pos = 0
    length = len(stripped)
    while pos < length:
        if stripped[pos] == "\\" and pos + 1 < length:
            pos += 2
            continue
        if stripped[pos] == "|":
            cols += 1
        pos += 1
    return cols


def validate_markdown_table_column_counts(
    markdown_text: str,
    *,
    document_label: str = "markdown",
) -> list[HygieneViolation]:
    """Verify every Markdown table row has the exact unescaped column count of its header."""
    violations: list[HygieneViolation] = []
    in_code_fence = False
    expected_cols: int | None = None
    for line_no, line in enumerate(markdown_text.splitlines(), start=1):
        stripped = line.lstrip()
        if stripped.startswith("```"):
            in_code_fence = not in_code_fence
            expected_cols = None
            continue
        if in_code_fence:
            continue
        if not stripped.startswith("|"):
            expected_cols = None
            continue
        cols = count_unescaped_markdown_table_columns(stripped)
        if expected_cols is None:
            expected_cols = cols
        elif cols != expected_cols:
            violations.append(
                HygieneViolation(
                    rule="markdown_table_column_mismatch",
                    record_id=document_label,
                    field=f"line_{line_no}",
                    detail=(
                        f"Markdown table row has {cols} unescaped column(s), "
                        f"expected {expected_cols} to match header"
                    ),
                )
            )
    return violations


def _check_required_and_verdict_fields(
    row: Mapping[str, Any], rid: str
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    for req_field in _REQUIRED_PROVENANCE_FIELDS:
        if not str(row.get(req_field, "")).strip():
            violations.append(
                HygieneViolation(
                    rule="missing_provenance_field",
                    record_id=rid,
                    field=req_field,
                    detail=f"Required provenance field {req_field!r} is missing or empty",
                )
            )

    role = str(row.get(_FIELD_VALIDATION_ROLE, "")).strip()
    if role:
        if role not in ALLOWED_VALIDATION_ROLES:
            violations.append(
                HygieneViolation(
                    rule="invalid_validation_role_partition",
                    record_id=rid,
                    field=_FIELD_VALIDATION_ROLE,
                    detail=f"Unexpected validation_role {role!r}; allowed={ALLOWED_VALIDATION_ROLES}",
                )
            )
        else:
            expected_role = (
                VALIDATION_ROLE_CALIBRATION
                if rid in STAGE3_CALIBRATION_SET_IDS
                else VALIDATION_ROLE_HELD_OUT
            )
            if role != expected_role:
                violations.append(
                    HygieneViolation(
                        rule="invalid_validation_role_partition",
                        record_id=rid,
                        field=_FIELD_VALIDATION_ROLE,
                        detail=f"Expected validation_role {expected_role!r} for {rid}, got {role!r}",
                    )
                )

    pr552_verdict = str(row.get(_FIELD_PR552_VERDICT, "")).strip()
    if pr552_verdict and pr552_verdict not in PR552_ALLOWED_VERDICTS:
        violations.append(
            HygieneViolation(
                rule="invalid_pr552_verdict",
                record_id=rid,
                field=_FIELD_PR552_VERDICT,
                detail=f"Unexpected pre-redesign PR #552 verdict {pr552_verdict!r}",
            )
        )

    post_verdict = str(row.get("post_cycle8_locked_verdict", "")).strip()
    if post_verdict and post_verdict not in ALLOWED_POST_CYCLE8_VERDICTS:
        violations.append(
            HygieneViolation(
                rule="invalid_post_cycle8_verdict",
                record_id=rid,
                field="post_cycle8_locked_verdict",
                detail=f"Unexpected post-Cycle-8 verdict {post_verdict!r}",
            )
        )
    return violations


def _is_verified_full_text_source_depth(source_depth: str) -> bool:
    """Return True only when source_depth positively asserts verified full text."""
    lower = source_depth.strip().lower()
    return (
        lower.startswith("full-text")
        and "abstract-only" not in lower
        and "not retrieved" not in lower
    )


def _check_source_depth_and_anchors(
    row: Mapping[str, Any], rid: str
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    source_depth = str(row.get("source_depth", "")).strip()

    if rid in UPGRADED_FULLTEXT_IDS and not _is_verified_full_text_source_depth(source_depth):
        violations.append(
            HygieneViolation(
                rule="stale_abstract_only_source_depth",
                record_id=rid,
                field="source_depth",
                detail=f"{rid} must be upgraded to Full-Text source_depth, got {source_depth!r}",
            )
        )
    if rid in PAYWALLED_ABSTRACT_ONLY_IDS and source_depth != PAYWALLED_SOURCE_DEPTH_TAG:
        violations.append(
            HygieneViolation(
                rule="invalid_paywalled_source_depth",
                record_id=rid,
                field="source_depth",
                detail=(
                    f"{rid} must carry {PAYWALLED_SOURCE_DEPTH_TAG!r}, "
                    f"got {source_depth!r}"
                ),
            )
        )

    if rid == "MUC-QPCR-01":
        comp_doi = str(row.get("companion_primary_doi", "")).strip()
        if MUC_QPCR_01_COMPANION_DOI not in comp_doi:
            violations.append(
                HygieneViolation(
                    rule="missing_companion_primary_doi",
                    record_id=rid,
                    field="companion_primary_doi",
                    detail=(
                        f"MUC-QPCR-01 must preserve companion primary DOI "
                        f"{MUC_QPCR_01_COMPANION_DOI}"
                    ),
                )
            )

    caveats = str(row.get(_FIELD_PROVENANCE_CAVEATS, ""))
    if rid == "LONG-01" and (BARUA_2025_DOI not in caveats or "74%" not in caveats):
        violations.append(
            HygieneViolation(
                rule="missing_long01_cohort_caveat",
                record_id=rid,
                field=_FIELD_PROVENANCE_CAVEATS,
                detail=(
                    f"LONG-01 must preserve Barua et al. 2025 ({BARUA_2025_DOI}) "
                    "74% IBD / 26% normal cohort caveat"
                ),
            )
        )

    if rid == "SPAT-DS-02" and ("3458641" not in caveats or "3458642" not in caveats):
        violations.append(
            HygieneViolation(
                rule="missing_spat_ds02_zenodo_note",
                record_id=rid,
                field=_FIELD_PROVENANCE_CAVEATS,
                detail="SPAT-DS-02 must preserve Zenodo 3458641 vs. 3458642 DOI note",
            )
        )
    return violations


def _check_czi_unwiring(row: Mapping[str, Any], rid: str) -> list[HygieneViolation]:
    if rid not in CZI_PROTOCOL_CAPPED_IDS:
        return []
    violations: list[HygieneViolation] = []
    for field_name, val in row.items():
        if _MISWIRED_OP_NAME in str(val):
            violations.append(
                HygieneViolation(
                    rule=_RULE_MISWIRED_CZI,
                    record_id=rid,
                    field=str(field_name),
                    detail=f"Forbidden {_MISWIRED_OP_NAME!r} wiring found on {rid}",
                )
            )

    cap_status = str(row.get(_FIELD_CAPABILITY_STATUS, "")).strip()
    op_fn = str(row.get(_FIELD_CAPABILITY_OP_FN, "")).strip()
    if cap_status != CAPABILITY_CAPPED_STATUS:
        violations.append(
            HygieneViolation(
                rule=_RULE_MISWIRED_CZI,
                record_id=rid,
                field=_FIELD_CAPABILITY_STATUS,
                detail=f"{rid} must be {CAPABILITY_CAPPED_STATUS!r}, got {cap_status!r}",
            )
        )
    if op_fn not in ("", OPERATOR_NONE):
        violations.append(
            HygieneViolation(
                rule=_RULE_MISWIRED_CZI,
                record_id=rid,
                field=_FIELD_CAPABILITY_OP_FN,
                detail=f"{rid} must have unwired operator {OPERATOR_NONE!r}, got {op_fn!r}",
            )
        )
    return violations


def _effective_evaluable(rid: str, cap: Mapping[str, Any]) -> bool:
    """Apply Stage-3 honest 20/32 Protocol-Capped demotions over read-only capability_summary."""
    return bool(cap.get("evaluable")) and (rid not in STAGE3_PROTOCOL_CAPPED_DEMOTION_IDS)


def _check_capability_summary_totals(
    n_rows: int,
    summary: Mapping[str, Any],
    cap_by_id: Mapping[str, Mapping[str, Any]],
) -> tuple[int, int, list[HygieneViolation]]:
    violations: list[HygieneViolation] = []
    expected_total = int(summary.get("total_held_out_targets", _EXPECTED_TOTAL_TARGETS))
    miswired_czi = int(summary.get("miswired_czi_operators", -1))

    if expected_total != _EXPECTED_TOTAL_TARGETS or n_rows != _EXPECTED_TOTAL_TARGETS:
        violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=_PORTFOLIO_RECORD_ID,
                field="total_held_out_targets",
                detail=(
                    f"Expected {_EXPECTED_TOTAL_TARGETS} targets; "
                    f"summary={expected_total}, rows={n_rows}"
                ),
            )
        )

    if miswired_czi != 0:
        violations.append(
            HygieneViolation(
                rule=_RULE_MISWIRED_CZI,
                record_id=_PORTFOLIO_RECORD_ID,
                field="miswired_czi_operators",
                detail=f"capability_summary reports miswired_czi_operators={miswired_czi} (must be 0)",
            )
        )

    raw_eval = sum(1 for cap in cap_by_id.values() if bool(cap.get("evaluable")))
    raw_capped = len(cap_by_id) - raw_eval
    declared_eval = summary.get("evaluable_targets")
    declared_capped = summary.get("protocol_capped_targets")
    declared_valid = (
        isinstance(declared_eval, int)
        and not isinstance(declared_eval, bool)
        and isinstance(declared_capped, int)
        and not isinstance(declared_capped, bool)
    )
    if (
        not declared_valid
        or declared_eval != raw_eval
        or declared_capped != raw_capped
        or declared_eval + declared_capped != expected_total
    ):
        violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=_PORTFOLIO_RECORD_ID,
                field="declared_capability_summary_counts",
                detail=(
                    f"Declared capability_summary counts (evaluable_targets={declared_eval!r}, "
                    f"protocol_capped_targets={declared_capped!r}) do not match unmodified "
                    f"per-target entries (evaluable={raw_eval}, protocol_capped={raw_capped}, "
                    f"total={expected_total})"
                ),
            )
        )

    effective_eval = sum(
        1 for rid, cap in cap_by_id.items() if _effective_evaluable(rid, cap)
    )
    effective_capped = len(cap_by_id) - effective_eval

    col07_capped = not _effective_evaluable("COL-07", cap_by_id.get("COL-07", {}))
    allowed_eval_capped = (19, 13) if col07_capped else (20, 12)
    if (effective_eval, effective_capped) != allowed_eval_capped:
        violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=_PORTFOLIO_RECORD_ID,
                field="evaluable_vs_protocol_capped",
                detail=(
                    f"Effective Stage-3 counts ({effective_eval}/{effective_capped}) do not match "
                    f"expected honest ceiling {allowed_eval_capped}"
                ),
            )
        )
    return effective_eval, effective_capped, violations


def _check_single_row_capability(
    rid: str,
    row: Mapping[str, Any],
    cap: Mapping[str, Any],
) -> tuple[int, int, list[HygieneViolation]]:
    row_violations: list[HygieneViolation] = []
    eff_eval = _effective_evaluable(rid, cap)
    expected_status = CAPABILITY_EVALUABLE_STATUS if eff_eval else CAPABILITY_CAPPED_STATUS
    actual_status = str(row.get(_FIELD_CAPABILITY_STATUS, "")).strip()
    is_eval = int(actual_status == CAPABILITY_EVALUABLE_STATUS)
    is_capped = int(actual_status == CAPABILITY_CAPPED_STATUS)

    if actual_status != expected_status:
        row_violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=rid,
                field=_FIELD_CAPABILITY_STATUS,
                detail=f"Expected {expected_status!r} under Stage-3 20/32 ceiling, got {actual_status!r}",
            )
        )
    expected_fn = (
        str(cap.get("operator_function") or OPERATOR_NONE) if eff_eval else OPERATOR_NONE
    )
    actual_fn = str(row.get(_FIELD_CAPABILITY_OP_FN, "")).strip() or OPERATOR_NONE
    if actual_fn != expected_fn:
        row_violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=rid,
                field=_FIELD_CAPABILITY_OP_FN,
                detail=f"Expected operator {expected_fn!r}, got {actual_fn!r}",
            )
        )
    return is_eval, is_capped, row_violations


def _check_capability_parity(
    rows: Sequence[Mapping[str, Any]],
    capability_summary: Mapping[str, Any],
) -> list[HygieneViolation]:
    summary = capability_summary.get("summary", {})
    cap_by_id = {str(t["target_id"]): t for t in capability_summary.get("targets", [])}
    expected_eval, expected_capped, violations = _check_capability_summary_totals(
        len(rows), summary, cap_by_id
    )

    row_by_id = {str(r.get("record_id", "")).strip(): r for r in rows}
    if set(row_by_id) != set(cap_by_id):
        missing = sorted(set(cap_by_id) - set(row_by_id))
        extra = sorted(set(row_by_id) - set(cap_by_id))
        violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=_PORTFOLIO_RECORD_ID,
                field="target_id_set",
                detail=f"Target ID mismatch vs capability_summary: missing={missing}, extra={extra}",
            )
        )

    actual_eval = 0
    actual_capped = 0
    for rid, row in row_by_id.items():
        cap = cap_by_id.get(rid)
        if cap is None:
            continue
        inc_eval, inc_capped, row_viols = _check_single_row_capability(rid, row, cap)
        actual_eval += inc_eval
        actual_capped += inc_capped
        violations.extend(row_viols)

    if actual_eval != expected_eval or actual_capped != expected_capped:
        violations.append(
            HygieneViolation(
                rule=_RULE_CAPABILITY_MISMATCH,
                record_id=_PORTFOLIO_RECORD_ID,
                field="capability_counts",
                detail=(
                    f"Scorecard counts evaluable={actual_eval}, protocol_capped={actual_capped} "
                    f"mismatch effective Stage-3 ceiling ({expected_eval}/{expected_capped})"
                ),
            )
        )
    return violations


def _check_pr552_baseline_parity(
    rows: Sequence[Mapping[str, Any]],
    pr552_baseline_verdicts: Mapping[str, str],
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    for row in rows:
        rid = str(row.get("record_id", "")).strip()
        expected = pr552_baseline_verdicts.get(rid, PR552_NOT_SCORED)
        actual = str(row.get(_FIELD_PR552_VERDICT, "")).strip()
        if actual != expected:
            violations.append(
                HygieneViolation(
                    rule="pr552_baseline_mismatch",
                    record_id=rid,
                    field=_FIELD_PR552_VERDICT,
                    detail=f"Expected PR #552 baseline verdict {expected!r}, got {actual!r}",
                )
            )
    return violations


def validate_scorecard_v2(
    rows: Sequence[Mapping[str, Any]],
    *,
    capability_summary: Mapping[str, Any] | None = None,
    pr552_baseline_verdicts: Mapping[str, str] | None = None,
    markdown_documents: Mapping[str, str] | None = None,
    trusted_root: Path = REPO_ROOT,
    raise_on_error: bool = True,
) -> dict[str, Any]:
    """Run all fail-closed Stage 3 scorecard hygiene gates."""
    cap = (
        capability_summary
        if capability_summary is not None
        else load_strict_json(DEFAULT_CAPABILITY_SUMMARY_REL, trusted_root=trusted_root)
    )

    violations: list[HygieneViolation] = []
    seen_ids: set[str] = set()

    for row in rows:
        rid = str(row.get("record_id", "")).strip() or "<missing_record_id>"
        if rid in seen_ids:
            violations.append(
                HygieneViolation(
                    rule="duplicate_record_id",
                    record_id=rid,
                    field="record_id",
                    detail=f"Duplicate record_id {rid!r} in scorecard",
                )
            )
        seen_ids.add(rid)

        violations.extend(_check_required_and_verdict_fields(row, rid))
        violations.extend(_check_source_depth_and_anchors(row, rid))
        violations.extend(_check_czi_unwiring(row, rid))
        for field_name, val in row.items():
            violations.extend(
                find_text_hygiene_violations(
                    str(val),
                    record_id=rid,
                    field=str(field_name),
                    check_duplicates=True,
                )
            )

    violations.extend(_check_capability_parity(rows, cap))
    if pr552_baseline_verdicts is not None:
        violations.extend(_check_pr552_baseline_parity(rows, pr552_baseline_verdicts))

    if markdown_documents:
        for doc_label, md_text in markdown_documents.items():
            violations.extend(
                validate_markdown_tables_no_latex(md_text, document_label=doc_label)
            )
            violations.extend(
                validate_markdown_table_column_counts(md_text, document_label=doc_label)
            )
            violations.extend(
                find_text_hygiene_violations(
                    md_text,
                    record_id=doc_label,
                    field="markdown_body",
                    check_duplicates=False,
                )
            )

    report = {
        "passed": len(violations) == 0,
        "n_rows": len(rows),
        "n_violations": len(violations),
        "violations": [asdict(v) for v in violations],
    }
    if violations and raise_on_error:
        raise ScorecardHygieneError(violations)
    return report


__all__ = [
    "DEFAULT_CAPABILITY_SUMMARY_REL",
    "DEFAULT_PR552_SCORES_REL",
    "HygieneViolation",
    "ScorecardHygieneError",
    "count_unescaped_markdown_table_columns",
    "find_text_hygiene_violations",
    "load_strict_json",
    "reject_nonstandard_json_constant",
    "validate_markdown_table_column_counts",
    "validate_markdown_tables_no_latex",
    "validate_scorecard_v2",
]
