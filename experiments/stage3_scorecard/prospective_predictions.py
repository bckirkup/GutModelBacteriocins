"""v2.0 purely computational ASM mSystems prospective prediction schemas and renderers.

Covers Advisory Board Gates ``adv001`` (B12 corrinoid receptor-shielding attenuation
and BtuB-competitive colicin selectivity) and ``adv016`` (coupled Layer 1-2-3
bacteriocin-prophage perturbation and longitudinal invasion/purge predictions).
"""

from __future__ import annotations

import argparse
import json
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

from gut_ibm_tools.path_utils import write_json_file, write_text_file
from stage3_scorecard import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    PENDING_CYCLE8_LOCKED_RUNS,
    PROSPECTIVE_SCHEMA_VERSION,
    STRATIFIED_PROPHAGE_ENDPOINTS,
    UPSTREAM_BASELINE_COMMIT,
    UPSTREAM_BASELINE_FULL_SHA,
)
from stage3_scorecard.hygiene_validator import (
    HygieneViolation,
    ScorecardHygieneError,
    find_text_hygiene_violations,
    validate_markdown_tables_no_latex,
)

STUDY_MODALITY_COMPUTATIONAL = "purely_computational_prospective_falsifiable_prediction"
_WAVE_F4_AB = "Wave F4a / F4b"
_MD_TABLE_SEP_3 = "| :--- | :--- | :--- |"
TARGET_VENUE = "ASM mSystems"
TIER1_LABEL = "EXPLORATORY_TIER1"
TIER2_LABEL = "CONFIRMATORY_TIER2"
SHIELDING_MIN_ATTENUATION = 0.95

_STATISTICAL_STANDARDS: dict[str, Any] = {
    "tier1_exploratory": {
        "label": TIER1_LABEL,
        "role": (
            "In vitro calibration, comparator decomposition, and phase-boundary "
            "mapping (Wave F4a / F1); explicitly barred from manuscript null or "
            "interaction claims."
        ),
        "barred_from_manuscript_null_or_interaction_claims": True,
    },
    "tier2_confirmatory": {
        "label": TIER2_LABEL,
        "role": (
            "Locked paired-seed confirmatory Wave F2c, F3, and F4b evaluations "
            "supporting prospective manuscript claims."
        ),
        "proportion_ci_methods": [
            "Wilson score interval",
            "Clopper-Pearson exact interval",
            "Logit-transformed bootstrap CI",
        ],
        "proportion_ci_domain": "[0, 1]",
        "multiplicity_correction": "Holm-Bonferroni FWER step-down across primary contrasts",
        "equivalence_framework": (
            "Two One-Sided Tests (TOST, one-sided alpha = 0.05 per bound; 90% CI) "
            "against pre-registered +/- 2.5x (+/- 0.398 log10) biosafety margin"
        ),
        "prophage_stratified_endpoints": list(STRATIFIED_PROPHAGE_ENDPOINTS),
        "reservoir_depletion_stratified": True,
        "unstratified_suppression_claim_barred": True,
    },
}

_REQUIRED_SPEC_KEYS: tuple[str, ...] = (
    "schema_version",
    "prediction_id",
    "advisory_gate_id",
    "title",
    "target_venue",
    "study_modality",
    "wet_lab_arm_planned",
    "wet_lab_arm_assumed",
    "execution_status",
    "upstream_baseline_commit",
    "upstream_baseline_full_sha",
    "biosafety_scope_boundaries",
    "statistical_reporting_standards",
    "related_held_out_targets",
    "mechanistic_equations",
    "anchored_model_parameters",
    "predictions",
    "falsification_decision_rules",
    "peer_reviewed_anchors",
)



def _make_prediction(
    *,
    pid: str,
    hypothesis: str,
    wave_source: str,
    primary_metric: str,
    metric_unit: str,
    falsification_threshold: str,
    statistical_tier: str = TIER2_LABEL,
) -> dict[str, str]:
    """Construct a pre-campaign prospective falsifiable prediction entry."""
    return {
        "id": pid,
        "hypothesis": hypothesis,
        "wave_source": wave_source,
        "statistical_tier": statistical_tier,
        "primary_metric": primary_metric,
        "metric_unit": metric_unit,
        "falsification_threshold": falsification_threshold,
        "post_cycle8_result": PENDING_CYCLE8_LOCKED_RUNS,
        "post_cycle8_ci95": PENDING_CYCLE8_LOCKED_RUNS,
        "post_cycle8_verdict": PENDING_CYCLE8_LOCKED_RUNS,
    }


def _make_prediction_spec(
    *,
    prediction_id: str,
    advisory_gate_id: str,
    title: str,
    related_held_out_targets: list[str],
    mechanistic_equations: list[str],
    anchored_model_parameters: list[dict[str, str]],
    predictions: list[dict[str, str]],
    falsification_decision_rules: list[str],
    peer_reviewed_anchors: list[dict[str, str]],
) -> dict[str, Any]:
    """Assemble a canonical v2.0 purely computational prospective prediction spec."""
    return {
        "schema_version": PROSPECTIVE_SCHEMA_VERSION,
        "prediction_id": prediction_id,
        "advisory_gate_id": advisory_gate_id,
        "title": title,
        "target_venue": TARGET_VENUE,
        "study_modality": STUDY_MODALITY_COMPUTATIONAL,
        "wet_lab_arm_planned": False,
        "wet_lab_arm_assumed": False,
        "execution_status": PENDING_CYCLE8_LOCKED_RUNS,
        "upstream_baseline_commit": UPSTREAM_BASELINE_COMMIT,
        "upstream_baseline_full_sha": UPSTREAM_BASELINE_FULL_SHA,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "statistical_reporting_standards": json.loads(json.dumps(_STATISTICAL_STANDARDS)),
        "related_held_out_targets": related_held_out_targets,
        "mechanistic_equations": mechanistic_equations,
        "anchored_model_parameters": anchored_model_parameters,
        "predictions": predictions,
        "falsification_decision_rules": falsification_decision_rules,
        "peer_reviewed_anchors": peer_reviewed_anchors,
    }

def build_adv001_v2_prediction() -> dict[str, Any]:
    """Return the structured v2.0 purely computational ADV-001 prediction spec."""
    return _make_prediction_spec(
        prediction_id='adv001',
        advisory_gate_id='ADV-001',
        title='ADV-001 v2.0 Purely Computational Prospective Falsifiable Predictions: B12 Corrinoid Receptor-Shielding Attenuation and BtuB-Competitive Colicin Selectivity',
        related_held_out_targets=['COL-04', 'KIN-COL-09', 'KIN-COL-11', 'TR-12', 'LONG-01', 'LONG-07'],
        mechanistic_equations=['[B12]_eff = ([B12]_total * b12_free_fraction) / corrinoid_analog_kd_ratio', 'apparent_Kd = kd_colicinE_btuB * (1 + [B12]_eff / kd_b12_btuB)', 'occupancy = receptor_expr * [tox] / (apparent_Kd + [tox])', 'P(kill) = 1 - exp(-kill_rate * occupancy * immunity_eff * dt)', 'corrinoid_analog_kd_ratio = 1 / sum_i (w_i,free / r_i), where r_i = K_i,BtuB / K_Cbl,BtuB'],
        anchored_model_parameters=[{'parameter': 'kd_colicinE_btuB', 'value': '5e-7 mol/m^3 (0.5 nM)', 'anchor': 'Kurisu et al. 2003 (DOI: 10.1038/nsb997) ColE3 R-domain-BtuB Kd = 0.9 +/- 0.2 nM; Masi et al. 2007 (DOI: 10.1128/JB.01448-06) 5 uM B12 competitive block of ColE1 killing'}, {'parameter': 'kd_b12_btuB', 'value': '1e-6 mol/m^3 (1.0 nM)', 'anchor': 'FixReceptor::toxin_occupancy competitive BtuB corrinoid binding'}, {'parameter': 'B12_eff shielding ladder', 'value': '1 pM -> 3 nM -> 44.3 nM -> 1 uM', 'anchor': 'CF = 1.001x / 4.000x / 45.30x / 1001x; apparent ColE2 Kd = 0.5005 / 2.000 / 22.65 / 500.5 nM across luminal and mucosal regimes (Allen & Stabler 2008; Kelly et al. 2019; Wexler et al. 2018)'}, {'parameter': 'shielding_min_attenuation_gate', 'value': '>= 0.95 (95% attenuation from 1 pM to 1 uM)', 'anchor': 'Wave F4a b12_shielding_check confirmatory receptor-block gate'}, {'parameter': 'non_btub_comparator_selection', 'value': 'Clean non-BtuB comparator selected in Wave F4a decomposition', 'anchor': 'Confounded FepA/TonB negative controls removed in Stage 0; zero per-benchmark cost overrides permitted'}],
        predictions=[
            _make_prediction(
                pid='ADV001-P1',
                hypothesis='Monotonic BtuB competitive shielding attenuates ColE2 receptor occupancy and nuclease-driven prophage hazard (h_nuclease) across 1 pM -> 3 nM -> 44.3 nM -> 1 uM [B12]_eff, reaching >= 95% pooled attenuation between 1 pM and 1 uM.',
                wave_source=_WAVE_F4_AB,
                primary_metric='pooled_h_nuclease_attenuation_1pM_to_1uM',
                metric_unit='dimensionless fraction (0 to 1)',
                falsification_threshold='pooled_attenuation < 0.95 or non-monotonic dose reversal',
            ),
            _make_prediction(
                pid='ADV001-P2',
                hypothesis='BtuB-competitive selectivity decouples receptor classes: the locked non-BtuB comparator retains killing efficacy and induction stability across 1 pM vs 1 uM [B12]_eff while BtuB-targeting ColE2 collapses.',
                wave_source=_WAVE_F4_AB,
                primary_metric='btub_vs_non_btub_shielding_interaction_delta',
                metric_unit='log10 contrast (1 uM minus 1 pM)',
                falsification_threshold='Holm-Bonferroni adjusted p >= 0.05 for receptor x [B12]_eff interaction or non-BtuB comparator attenuation >= 50%',
            ),
            _make_prediction(
                pid='ADV001-P3',
                hypothesis='Carriage-cost crossover under high free corrinoid load: when [B12]_eff >= 44.3 nM (CF >= 45.3x), paired producer-minus-kill_null competitive advantage collapses toward zero while producer-minus-null becomes dominated by uniform plasmid carriage cost.',
                wave_source='Wave F2c / F3a',
                primary_metric='paired_delta_f_c_at_high_vs_low_b12',
                metric_unit='producer fraction contrast (delta f_c)',
                falsification_threshold='High-B12 producer-minus-kill_null remains positive within +/- 25% of unshielded 1 pM advantage or requires per-benchmark cost overrides',
            ),
            _make_prediction(
                pid='ADV001-P4',
                hypothesis='Mucosal sequestration rescue: lowering mucosal b12_free_fraction consistent with Bacteroides BtuG/BtBEV sequestration (KD ~ 0.19 pM) restores localized BtuB ColE2 activity inside colonic mucus patches even when bulk luminal corrinoids exceed 44.3 nM.',
                wave_source='Wave F2c / F4b',
                primary_metric='mucosal_vs_luminal_cole2_kill_ratio',
                metric_unit='paired log10 kill ratio',
                falsification_threshold='Mucosal ColE2 advantage fails to exceed bulk-unsequestered 44.3 nM shielded baseline under Holm-Bonferroni correction',
            ),
        ],
        falsification_decision_rules=['Purely computational falsification: no wet-lab arm is planned or assumed; all prospective claims are adjudicated directly against locked Cycle 8 Wave F1-F4 paired-seed AWS simulation readouts.', 'Any Tier 1 (EXPLORATORY_TIER1) screen finding from Wave F4a is reported strictly as exploratory parameter mapping and barred from confirmatory manuscript null or interaction claims.', 'All proportion confidence intervals must lie strictly in [0, 1] using Wilson, Clopper-Pearson, or logit-bootstrap estimators.', 'No hardcoded quarantined calibration constants and no per-benchmark carriage-cost overrides are permitted.'],
        peer_reviewed_anchors=[{'citation': 'Kurisu et al. (2003), Nature Structural Biology 10(11):948-954', 'doi': '10.1038/nsb997', 'role': 'ColE3 R-domain-BtuB affinity (Kd = 0.9 +/- 0.2 nM)'}, {'citation': 'Masi et al. (2007), Journal of Bacteriology 189(7):2667-2676', 'doi': '10.1128/JB.01448-06', 'role': 'Competitive vitamin B12 block of BtuB colicin uptake'}, {'citation': 'Allen & Stabler (2008), Am J Clin Nutr 87(5):1324-1335', 'doi': '10.1093/ajcn/87.5.1324', 'role': 'Human fecal corrinoid bulk speciation (966 nM total, 1.4% Cbl)'}, {'citation': 'Degnan et al. (2014a), Cell Metabolism 20(5):769-778', 'doi': '10.1016/j.cmet.2014.10.002', 'role': 'Gut microbial corrinoid ecology and transporter diversity'}, {'citation': 'Degnan et al. (2014b), Cell Host & Microbe 15(1):47-57', 'doi': '10.1016/j.chom.2013.12.007', 'role': 'Corrinoid analog specificity across gut Bacteroides'}, {'citation': 'Wexler et al. (2018), eLife 7:e37138', 'doi': '10.7554/eLife.37138', 'role': 'BtuG2 femtomolar cobalamin binding (KD = 1.87 +/- 0.76e-13 M)'}, {'citation': 'Kelly et al. (2019), Gut Microbes 10(6):654-662', 'doi': '10.1080/19490976.2019.1597667', 'role': 'C57BL/6 murine cecal (59.0 nM) and fecal (44.3 nM) cobalamin baseline'}, {'citation': 'Juodeikis et al. (2022), J Extracellular Biology 1:e61', 'doi': '10.1002/jex2.61', 'role': 'Bacteroides extracellular vesicle (BtBEV) luminal cobamide scavenging'}, {'citation': 'Abellon-Ruiz et al. (2023), Nature Communications 14:4714', 'doi': '10.1038/s41467-023-40427-2', 'role': 'Outer-membrane BtuB-BtuG high-affinity B12 capture complex'}],
    )

def build_adv016_v2_prediction() -> dict[str, Any]:
    """Return the structured v2.0 purely computational ADV-016 prediction spec."""
    return _make_prediction_spec(
        prediction_id='adv016',
        advisory_gate_id='ADV-016',
        title='ADV-016 v2.0 Purely Computational Prospective Falsifiable Predictions: Coupled Layer 1-2-3 Bacteriocin-Prophage Perturbation and Longitudinal Invasion/Purge Dynamics',
        related_held_out_targets=['COL-04', 'COL-07', 'KIN-COL-09', 'KIN-COL-11', 'LONG-01', 'LONG-05', 'LONG-07', 'MUC-16S-05', 'TR-12'],
        mechanistic_equations=['h_total(t) = h_spont + h_ros(t) + h_nuclease(t)   [lysogen-normalized hazard, /s]', 'R_PL = log10(PFU_free / CFU_lysogen)   [denominator-controlled phage-to-lysogen ratio]', 'lambda_ind = (dP/dt + (delta_P + 1/tau) * P) / (B * L)   [De Paepe et al. 2016 mass balance]', '4-endpoint stratification = {primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, lysogenic_conversions}'],
        anchored_model_parameters=[{'parameter': 'prior_vivo_canary_PR526 (381b97d7, 10 d, n=5)', 'value': 'cole2 median 5,965 [4,202, 7,765] inductions, 0.176754 /bact/day vs cole2_kill_null 9,619 [8,215, 10,600], 0.171236 /bact/day (paired +0.002887 /bact/day, +1.69%)', 'anchor': 'Pre-redesign denominator-decoupling benchmark (unstratified raw count drops while per-cell hazard rises)'}, {'parameter': 'prior_vitro_canary_PR523 (7b63b7d0, 6 h, n=20)', 'value': 'cole2 0.231638 /bact/day and sublethal_dnase 0.222113 /bact/day vs cole2_kill_null 0.166901 /bact/day (paired +0.057050 /bact/day, +34.2%)', 'anchor': 'Acute sublethal DNase SOS cross-induction benchmark'}, {'parameter': 'empirical_murine_prophage_band', 'value': '0.151 to 0.864 /bact/day (0.0063 to 0.036 /h; 95% CI)', 'anchor': 'De Paepe et al. 2016 (DOI: 10.1371/journal.pgen.1005861)'}, {'parameter': 'tost_biosafety_equivalence_margin', 'value': '+/- 2.5x (+/- 0.398 log10), one-sided alpha = 0.05 per bound (90% CI)', 'anchor': 'Confirmatory Tier 2 bounded cross-induction biosafety gate'}, {'parameter': 'wave_f3_exit_gate', 'value': '>= 16/32 scored held-out targets and >= 4/32 paired demographic-null wins', 'anchor': 'Wave F3 Layer-3 integrated suite exit criteria (origin/main @ 0201dd88)'}, {'parameter': 'biosafety_scope_boundaries', 'value': 'conjugation_modeled=0, transduction_modeled=false, orthogonal_kill_switch_required=true', 'anchor': 'Frozen solver scope boundaries; HGT/transduction explicitly unmodeled'}],
        predictions=[
            _make_prediction(
                pid='ADV016-P1',
                hypothesis='Denominator decoupling across coupled Layer 1-2-3 dynamics: active ColE2 reduces surviving lysogen count while elevating lysogen-normalized nuclease hazard (h_nuclease) relative to carriage-matched cole2_kill_null; all four stratified prophage endpoints are reported separately and unstratified raw-count suppression claims are barred.',
                wave_source=_WAVE_F4_AB,
                primary_metric='paired_delta_h_nuclease_and_4endpoint_profile',
                metric_unit='hazard (/s and /bact/day) plus stratified event counts',
                falsification_threshold='Missing any of the 4 stratified endpoints, reservoir_depletion_stratified != True, or failure of sublethal DNase arm to elevate h_nuclease over cole2_kill_null',
            ),
            _make_prediction(
                pid='ADV016-P2',
                hypothesis='Bounded in vivo prophage cross-induction: coupled 10-day Layer 1-2-3 lysogen-normalized hazard under ColE2 remains statistically equivalent to cole2_kill_null within the +/- 2.5x (+/- 0.398 log10) TOST biosafety margin and within the De Paepe et al. 2016 murine band (0.151-0.864 /bact/day).',
                wave_source='Wave F4b',
                primary_metric='tost_90pct_ci_log10_hazard_contrast_cole2_vs_kill_null',
                metric_unit='log10 ratio (dimensionless)',
                falsification_threshold='TOST 90% CI exits [-0.398, +0.398] log10 or median inducible rate exceeds 0.864 /bact/day triggering runaway lytic cascade',
            ),
            _make_prediction(
                pid='ADV016-P3',
                hypothesis='Longitudinal invasion, clonal turnover, and purge recovery: the coupled mechanistic Layer 1-2-3 suite beats the matched genotype-blind demographic null on >= 4 held-out benchmarks while achieving >= 16/32 validly scored held-out targets, including LONG-07 dual absolute+simplex reporting and transparent COL-07 Day-84 reporting.',
                wave_source='Wave F3a / F3b / F2c',
                primary_metric='wave_f3_exit_gate_scored_targets_and_null_wins',
                metric_unit='count of held-out targets (out of 32)',
                falsification_threshold='scored_valid_heldout_count < 16, heldout_null_wins_count < 4, or any proportion CI outside [0, 1]',
            ),
            _make_prediction(
                pid='ADV016-P4',
                hypothesis='Post-cleansing mucosal superficial enrichment and transit scaling: introducing bowel-cleansing purge dynamics (MUC-16S-05) and comparative host transit sweeps (TR-12) reproduces directional superficial mucus enrichment and high-turnover selection against colicinogeny without violating particle conservation or Poisson event-count sanity.',
                wave_source='Wave F2b / F3a / F3b',
                primary_metric='purge_superficial_enrichment_and_transit_scaling_direction',
                metric_unit='superficial/deep ratio and producer frequency slope',
                falsification_threshold='Post-purge superficial/deep ratio <= 1.0, inverse transit scaling, conservation failure, or Poisson |z| > 3.0 / p < 0.01',
            ),
        ],
        falsification_decision_rules=['Purely computational falsification: no wet-lab or animal arm is planned or assumed; prospective claims are evaluated solely on locked Cycle 8 Wave F1-F4 paired-seed computational runs.', 'Mandatory biosafety scope disclaimer: conjugation_modeled = 0, transduction_modeled = false, and orthogonal_kill_switch_required = true must be preserved verbatim in every manuscript table and summary JSON.', 'Mandatory 4-endpoint prophage stratification: primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, and lysogenic_conversions must all be reported; unstratified suppression claims are programmatically barred.', 'Tier 1 (EXPLORATORY_TIER1) outputs are strictly segregated from Tier 2 (CONFIRMATORY_TIER2) Holm-Bonferroni and TOST inference.'],
        peer_reviewed_anchors=[{'citation': 'De Paepe et al. (2016), PLoS Genetics 12(2):e1005861', 'doi': '10.1371/journal.pgen.1005861', 'role': 'Murine gut lambda prophage induction rate (0.151-0.864 /bact/day)'}, {'citation': 'Majeed, Gillor, Kerr & Riley (2010), ISME J 5:71-81', 'doi': '10.1038/ismej.2010.90', 'role': 'Sub-lethal DNase colicin SOS cross-induction and mutual exclusion'}, {'citation': 'Kirkup & Riley (2004), Nature 428:412-414', 'doi': '10.1038/nature02429', 'role': 'In vivo murine colicin competition dynamics'}, {'citation': 'Bosak et al. (2018), Scientific Reports 8:12244', 'doi': '10.1038/s41598-018-30729-7', 'role': 'Spatial niche segregation and murine bacteriocin competition'}, {'citation': 'Ghazaryan et al. (2019), Microorganisms 7(11):564', 'doi': '10.3390/microorganisms7110564', 'role': 'ColE2 24 h M9 relative fitness w = 1.94 +/- 0.38'}, {'citation': 'Barnes, Sidhu & Gordon (2007), Microbiology 153:2902-2910', 'doi': '10.1099/mic.0.2007/007120-0', 'role': 'Host transit turnover scaling of colicinogeny (Table 1 N = 497, F = 5.05, tau = 3.96 h)'}, {'citation': 'Yilmaz et al. (2026), Gut Microbes', 'doi': '10.1080/19490976.2026.2635866', 'role': 'Post-bowel-cleansing superficial mucus Enterobacteriaceae enrichment'}, {'citation': 'Stirling et al. (2017), Molecular Cell 68(4):686-697.e3', 'doi': 'PMID:29149596', 'role': 'SOS-orthogonal thermal Cryodeath kill-switch context (orthogonal_kill_switch_required = true)'}, {'citation': 'Rottinghaus et al. (2022), Nature Communications 13:672', 'doi': '10.1038/s41467-022-28163-5', 'role': 'EcN biocontainment and RecA/SOS incompatibility of chromosomal CRISPR cleavage'}, {'citation': 'Nguyen, Wang, Li & Chan (2025), iScience', 'doi': '10.1016/j.isci.2025.113027', 'role': 'Cellobiose-regulated plasmid clearance in EcN (non-chromosomal biocontainment context)'}],
    )


def render_prospective_prediction_markdown(spec: Mapping[str, Any]) -> str:
    """Deterministically render a validated v2.0 prospective prediction spec to Markdown.

    Guarantees zero LaTeX ``$`` delimiters in Markdown tables and explicit
    ``PENDING_CYCLE8_LOCKED_RUNS`` placeholders for all unexecuted Cycle 8 outputs.
    """
    biosafety = spec["biosafety_scope_boundaries"]
    stats_std = spec["statistical_reporting_standards"]
    t1 = stats_std["tier1_exploratory"]
    t2 = stats_std["tier2_confirmatory"]

    lines: list[str] = [
        f"# {spec['title']}",
        "",
        f"**Prediction ID:** {spec['prediction_id']} (Advisory Gate {spec['advisory_gate_id']})  ",
        f"**Schema Version:** {spec['schema_version']}  ",
        f"**Target Venue:** {spec['target_venue']}  ",
        (
            "**Study Modality:** Purely computational prospective falsifiable prediction "
            "(wet-lab arm planned: no; wet-lab arm assumed: no)  "
        ),
        f"**Execution Status:** {spec['execution_status']}  ",
        (
            f"**Upstream Baseline Commit:** `origin/main @ {spec['upstream_baseline_commit']}` "
            f"(`{spec['upstream_baseline_full_sha']}`)  "
        ),
        f"**Related Held-Out Targets:** {', '.join(spec['related_held_out_targets'])}",
        "",
        "---",
        "",
        "## 1. Mandatory Biosafety Scope Boundaries",
        "",
        "| Scope Parameter | Frozen Computational Value | Operational Interpretation |",
        _MD_TABLE_SEP_3,
        f"| `conjugation_modeled` | `{biosafety['conjugation_modeled']}` | Conjugative plasmid transfer is excluded from the solver; results cannot rule out HGT by conjugation. |",
        f"| `transduction_modeled` | `{str(biosafety['transduction_modeled']).lower()}` | Generalized and specialized phage transduction are unmodeled outside solver scope. |",
        f"| `orthogonal_kill_switch_required` | `{str(biosafety['orthogonal_kill_switch_required']).lower()}` | Any translational deployment requires an independent SOS-orthogonal kill switch outside the computational scope. |",
        "",
        "## 2. Two-Tier Statistical Reporting Standards",
        "",
        "| Reporting Element | Locked Stage 3 / ASM mSystems Standard |",
        "| :--- | :--- |",
        f"| Tier 1 Exploratory (`{t1['label']}`) | {t1['role']} |",
        f"| Tier 2 Confirmatory (`{t2['label']}`) | {t2['role']} |",
        f"| Proportion CI Estimators | {', '.join(t2['proportion_ci_methods'])} (strictly bounded in {t2['proportion_ci_domain']}) |",
        f"| Multiplicity Control | {t2['multiplicity_correction']} |",
        f"| Biosafety Equivalence | {t2['equivalence_framework']} |",
        f"| 4-Endpoint Prophage Stratification | {', '.join(t2['prophage_stratified_endpoints'])} (reservoir_depletion_stratified={str(t2['reservoir_depletion_stratified']).lower()}, unstratified_suppression_claim_barred={str(t2['unstratified_suppression_claim_barred']).lower()}) |",
        "",
        "## 3. Mechanistic Formulation and Anchored Parameters",
        "",
        "```text",
        *spec["mechanistic_equations"],
        "```",
        "",
        "| Parameter / Benchmark Anchor | Locked Value | Provenance Anchor |",
        _MD_TABLE_SEP_3,
    ]

    for item in spec["anchored_model_parameters"]:
        lines.append(
            f"| {item['parameter']} | {item['value']} | {item['anchor']} |"
        )

    lines.extend(
        [
            "",
            "## 4. Prospective Falsifiable Predictions (Pre-Campaign Placeholders)",
            "",
            "| Prediction ID | Wave Source | Tier | Primary Metric (Unit) | Falsification Threshold | Post-Cycle-8 Observed Value | Post-Cycle-8 95% CI | Post-Cycle-8 Verdict |",
            "| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
        ]
    )

    for pred in spec["predictions"]:
        lines.append(
            f"| {pred['id']} | {pred['wave_source']} | {pred['statistical_tier']} | "
            f"{pred['primary_metric']} ({pred['metric_unit']}) | "
            f"{pred['falsification_threshold']} | {pred['post_cycle8_result']} | "
            f"{pred['post_cycle8_ci95']} | {pred['post_cycle8_verdict']} |"
        )

    lines.extend(["", "### Detailed Prospective Hypotheses", ""])
    for pred in spec["predictions"]:
        lines.append(f"- **{pred['id']} ({pred['wave_source']}, {pred['statistical_tier']}):** {pred['hypothesis']}")

    lines.extend(["", "## 5. Pre-Registered Falsification and Governance Rules", ""])
    for idx, rule in enumerate(spec["falsification_decision_rules"], start=1):
        lines.append(f"{idx}. {rule}")

    lines.extend(
        [
            "",
            "## 6. Peer-Reviewed Literature Anchors",
            "",
            "| Reference | Identifier | Modeling Role |",
            _MD_TABLE_SEP_3,
        ]
    )
    for ref in spec["peer_reviewed_anchors"]:
        lines.append(f"| {ref['citation']} | {ref['doi']} | {ref['role']} |")

    lines.append("")
    return "\n".join(lines)


def _validate_prediction_structure(
    spec: Mapping[str, Any], pred_id: str
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    for key in _REQUIRED_SPEC_KEYS:
        if key not in spec:
            violations.append(
                HygieneViolation(
                    rule="missing_prospective_field",
                    record_id=pred_id,
                    field=key,
                    detail=f"Required prospective prediction field {key!r} is missing",
                )
            )

    if spec.get("study_modality") != STUDY_MODALITY_COMPUTATIONAL:
        violations.append(
            HygieneViolation(
                rule="invalid_study_modality",
                record_id=pred_id,
                field="study_modality",
                detail=(
                    f"Expected purely computational modality {STUDY_MODALITY_COMPUTATIONAL!r}, "
                    f"got {spec.get('study_modality')!r}"
                ),
            )
        )
    if spec.get("wet_lab_arm_planned") is not False or spec.get("wet_lab_arm_assumed") is not False:
        violations.append(
            HygieneViolation(
                rule="wet_lab_arm_forbidden_in_v2",
                record_id=pred_id,
                field="wet_lab_arm_planned",
                detail="v2.0 prospective templates must set wet_lab_arm_planned=False and wet_lab_arm_assumed=False",
            )
        )
    if spec.get("biosafety_scope_boundaries") != dict(BIOSAFETY_SCOPE_BOUNDARIES):
        violations.append(
            HygieneViolation(
                rule="invalid_biosafety_scope_boundaries",
                record_id=pred_id,
                field="biosafety_scope_boundaries",
                detail="biosafety_scope_boundaries must match frozen Stage 3 / Wave F4 contract",
            )
        )
    return violations


def _validate_statistical_standards(
    spec: Mapping[str, Any], pred_id: str
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    stats_std = spec.get("statistical_reporting_standards")
    if not isinstance(stats_std, Mapping):
        return [
            HygieneViolation(
                rule="missing_statistical_standards",
                record_id=pred_id,
                field="statistical_reporting_standards",
                detail="statistical_reporting_standards must be a mapping",
            )
        ]

    t1 = stats_std.get("tier1_exploratory", {})
    t2 = stats_std.get("tier2_confirmatory", {})
    if t1.get("label") != TIER1_LABEL or t1.get("barred_from_manuscript_null_or_interaction_claims") is not True:
        violations.append(
            HygieneViolation(
                rule="invalid_statistical_standards",
                record_id=pred_id,
                field="tier1_exploratory",
                detail="Tier 1 must declare EXPLORATORY_TIER1 and bar manuscript null/interaction claims",
            )
        )
    if (
        t2.get("label") != TIER2_LABEL
        or t2.get("proportion_ci_domain") != "[0, 1]"
        or tuple(t2.get("prophage_stratified_endpoints", ())) != STRATIFIED_PROPHAGE_ENDPOINTS
        or t2.get("reservoir_depletion_stratified") is not True
        or t2.get("unstratified_suppression_claim_barred") is not True
    ):
        violations.append(
            HygieneViolation(
                rule="invalid_statistical_standards",
                record_id=pred_id,
                field="tier2_confirmatory",
                detail="Tier 2 must declare unit-interval CIs and 4-endpoint prophage stratification",
            )
        )
    return violations


def _validate_prediction_items(
    predictions: Any,
    pred_id: str,
    *,
    require_pending_placeholders: bool,
) -> list[HygieneViolation]:
    violations: list[HygieneViolation] = []
    if not isinstance(predictions, Sequence) or not predictions:
        return [
            HygieneViolation(
                rule="empty_predictions",
                record_id=pred_id,
                field="predictions",
                detail="At least one prospective falsifiable prediction is required",
            )
        ]
    if not require_pending_placeholders:
        return violations
    for pred in predictions:
        pid = str(pred.get("id", pred_id))
        for pfield in ("post_cycle8_result", "post_cycle8_ci95", "post_cycle8_verdict"):
            if pred.get(pfield) != PENDING_CYCLE8_LOCKED_RUNS:
                violations.append(
                    HygieneViolation(
                        rule="non_pending_pre_campaign_placeholder",
                        record_id=pid,
                        field=pfield,
                        detail=(
                            f"Pre-campaign template must hold {PENDING_CYCLE8_LOCKED_RUNS!r}, "
                            f"got {pred.get(pfield)!r}"
                        ),
                    )
                )
    return violations


def validate_prospective_prediction_v2(
    spec: Mapping[str, Any],
    *,
    markdown_text: str | None = None,
    require_pending_placeholders: bool = True,
    raise_on_error: bool = True,
) -> dict[str, Any]:
    """Validate a v2.0 purely computational prospective prediction spec and Markdown."""
    pred_id = str(spec.get("prediction_id", "<unknown_prediction>"))
    violations = _validate_prediction_structure(spec, pred_id)
    violations.extend(_validate_statistical_standards(spec, pred_id))

    predictions = spec.get("predictions", [])
    violations.extend(
        _validate_prediction_items(
            predictions,
            pred_id,
            require_pending_placeholders=require_pending_placeholders,
        )
    )

    serialized = json.dumps(spec, ensure_ascii=False)
    violations.extend(
        find_text_hygiene_violations(
            serialized,
            record_id=pred_id,
            field="spec_json",
            check_duplicates=False,
        )
    )

    if markdown_text is not None:
        violations.extend(
            validate_markdown_tables_no_latex(markdown_text, document_label=pred_id)
        )
        violations.extend(
            find_text_hygiene_violations(
                markdown_text,
                record_id=pred_id,
                field="rendered_markdown",
                check_duplicates=False,
            )
        )

    report = {
        "passed": len(violations) == 0,
        "prediction_id": pred_id,
        "n_predictions": len(predictions) if isinstance(predictions, Sequence) else 0,
        "n_violations": len(violations),
        "violations": [
            {
                "rule": v.rule,
                "record_id": v.record_id,
                "field": v.field,
                "detail": v.detail,
            }
            for v in violations
        ],
    }
    if violations and raise_on_error:
        raise ScorecardHygieneError(violations)
    return report


def generate_all_v2_templates(
    output_dir: str | Path = Path("experiments/stage3_scorecard/templates"),
    *,
    allow_external: bool = False,
) -> dict[str, Any]:
    """Generate, validate, and write both adv001 and adv016 v2.0 JSON + Markdown templates."""
    out_base = Path(output_dir)
    builders = {
        "adv001": build_adv001_v2_prediction,
        "adv016": build_adv016_v2_prediction,
    }
    summary: dict[str, Any] = {}
    for pred_id, builder in builders.items():
        spec = builder()
        md = render_prospective_prediction_markdown(spec)
        audit = validate_prospective_prediction_v2(
            spec,
            markdown_text=md,
            require_pending_placeholders=True,
            raise_on_error=True,
        )
        md_path = out_base / f"{pred_id}_prospective_prediction_v2_template.md"
        json_path = out_base / f"{pred_id}_prospective_prediction_v2_template.json"
        write_text_file(md_path, md, allow_external=allow_external)
        write_json_file(json_path, spec, allow_external=allow_external)
        summary[pred_id] = {
            "markdown_path": str(md_path),
            "json_path": str(json_path),
            "validation": audit,
        }
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generate and validate v2.0 purely computational ADV-001 and ADV-016 templates."
    )
    parser.add_argument(
        "--output-dir",
        default="experiments/stage3_scorecard/templates",
        help="Output directory inside the repository for v2.0 templates.",
    )
    args = parser.parse_args(argv)
    summary = generate_all_v2_templates(args.output_dir, allow_external=False)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = [
    "SHIELDING_MIN_ATTENUATION",
    "STUDY_MODALITY_COMPUTATIONAL",
    "TARGET_VENUE",
    "TIER1_LABEL",
    "TIER2_LABEL",
    "build_adv001_v2_prediction",
    "build_adv016_v2_prediction",
    "generate_all_v2_templates",
    "render_prospective_prediction_markdown",
    "validate_prospective_prediction_v2",
]
