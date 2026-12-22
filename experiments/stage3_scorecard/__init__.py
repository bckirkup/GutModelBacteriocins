"""Cycle 9 Stage 3 held-out scorecard hygiene pipeline and prospective v2 templates.

Self-contained Stage 3 preparation package anchored at ``origin/main @ 0201dd88``.
Provides:
- ``hygiene_validator``: fail-closed validator rejecting stale PR references,
  duplicated text corruption, miswired CZI operators, forbidden literature/controls,
  quarantined calibration literals, capability-summary drift, missing provenance,
  and LaTeX ``$`` delimiters in Markdown tables.
- ``regenerate_scorecard_v2``: deterministic 32-target scorecard generator and
  post-campaign Wave F1-F4 ingestion CLI hook.
- ``prospective_predictions``: v2.0 purely computational ASM mSystems prospective
  falsifiable prediction schemas and Markdown renderers for ``adv001`` and ``adv016``.
"""

from __future__ import annotations

SCHEMA_VERSION: str = "stage3_scorecard_v2.0.0"
PATCH_SPEC_SCHEMA_VERSION: str = "stage3_scorecard_patch_spec_v2.0.0"
PROSPECTIVE_SCHEMA_VERSION: str = "stage3_prospective_v2.0.0"

UPSTREAM_BASELINE_COMMIT: str = "0201dd88"
UPSTREAM_BASELINE_FULL_SHA: str = "0201dd885d9acea44bcba41ee7dbeee598c25a2b"

CAPABILITY_EVALUABLE_STATUS: str = "Evaluable"
CAPABILITY_CAPPED_STATUS: str = "Protocol-Capped"
OPERATOR_NONE: str = "none"

PR552_NOT_SCORED: str = "not_scored_in_pr552"
PR552_ALLOWED_VERDICTS: tuple[str, ...] = ("partial", "fail", PR552_NOT_SCORED)

PENDING_POST_CYCLE8_VERDICT: str = "PENDING_CYCLE8_WAVES"
PENDING_CYCLE8_LOCKED_RUNS: str = "PENDING_CYCLE8_LOCKED_RUNS"
ALLOWED_POST_CYCLE8_VERDICTS: tuple[str, ...] = (
    PENDING_POST_CYCLE8_VERDICT,
    "pass",
    "partial",
    "fail",
    "protocol_capped",
    "inconclusive",
)

CZI_PROTOCOL_CAPPED_IDS: tuple[str, ...] = ("SPAT-DS-01", "SPAT-DS-02")
UPGRADED_FULLTEXT_IDS: tuple[str, ...] = ("SPAT-05", "TR-12")
PAYWALLED_ABSTRACT_ONLY_IDS: tuple[str, ...] = (
    "COL-06",
    "COL-07",
    "KIN-COL-10",
    "LONG-01",
    "LONG-02",
)
PAYWALLED_SOURCE_DEPTH_TAG: str = "Abstract-Only (Paywalled)"
MUC_QPCR_01_COMPANION_DOI: str = "10.1038/s41598-019-51878-3"
BARUA_2025_DOI: str = "10.1371/journal.pone.0328147"

BIOSAFETY_SCOPE_BOUNDARIES: dict[str, int | bool] = {
    "conjugation_modeled": 0,
    "transduction_modeled": False,
    "orthogonal_kill_switch_required": True,
}

STRATIFIED_PROPHAGE_ENDPOINTS: tuple[str, ...] = (
    "primary_prophage_induction",
    "lysogen_normalized_hazard",
    "secondary_lytic_kills",
    "lysogenic_conversions",
)

SCORECARD_V2_COLUMNS: tuple[str, ...] = (
    "record_id",
    "pillar",
    "validation_role",
    "peer_review_status",
    "study",
    "year",
    "doi",
    "companion_primary_doi",
    "source_depth",
    "host_system",
    "target_scope",
    "assay_stratum",
    "assay_unit",
    "metric_name",
    "empirical_target_value",
    "capability_status",
    "capability_operator_module",
    "capability_operator_function",
    "wave_readiness_stage",
    "readiness_status",
    "upstream_baseline_commit",
    "pre_redesign_pr552_verdict",
    "pre_redesign_pr552_observed_median",
    "pre_redesign_pr552_observed_q1",
    "pre_redesign_pr552_observed_q3",
    "pre_redesign_pr552_observed_unit",
    "pre_redesign_pr552_n_replicates",
    "pre_redesign_pr552_discrepancy",
    "pre_redesign_pr552_discrepancy_unit",
    "post_cycle8_locked_verdict",
    "post_cycle8_locked_observed_value",
    "post_cycle8_locked_observed_unit",
    "post_cycle8_locked_n_replicates",
    "post_cycle8_locked_ci95_low",
    "post_cycle8_locked_ci95_high",
    "post_cycle8_locked_wave_source",
    "post_cycle8_locked_provenance_sha",
    "hygiene_patches_applied",
    "provenance_and_caveats",
    "related_adv_gates",
)

__all__ = [
    "ALLOWED_POST_CYCLE8_VERDICTS",
    "BARUA_2025_DOI",
    "BIOSAFETY_SCOPE_BOUNDARIES",
    "CAPABILITY_CAPPED_STATUS",
    "CAPABILITY_EVALUABLE_STATUS",
    "CZI_PROTOCOL_CAPPED_IDS",
    "MUC_QPCR_01_COMPANION_DOI",
    "OPERATOR_NONE",
    "PATCH_SPEC_SCHEMA_VERSION",
    "PAYWALLED_ABSTRACT_ONLY_IDS",
    "PAYWALLED_SOURCE_DEPTH_TAG",
    "PENDING_CYCLE8_LOCKED_RUNS",
    "PENDING_POST_CYCLE8_VERDICT",
    "PR552_ALLOWED_VERDICTS",
    "PR552_NOT_SCORED",
    "PROSPECTIVE_SCHEMA_VERSION",
    "SCHEMA_VERSION",
    "SCORECARD_V2_COLUMNS",
    "STRATIFIED_PROPHAGE_ENDPOINTS",
    "UPGRADED_FULLTEXT_IDS",
    "UPSTREAM_BASELINE_COMMIT",
    "UPSTREAM_BASELINE_FULL_SHA",
]
