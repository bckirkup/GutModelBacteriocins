# ADV-016 v2.0 Purely Computational Prospective Falsifiable Predictions: Coupled Layer 1-2-3 Bacteriocin-Prophage Perturbation and Longitudinal Invasion/Purge Dynamics

**Prediction ID:** adv016 (Advisory Gate ADV-016)  
**Schema Version:** stage3_prospective_v2.0.0  
**Target Venue:** ASM mSystems  
**Study Modality:** Purely computational prospective falsifiable prediction (wet-lab arm planned: no; wet-lab arm assumed: no)  
**Execution Status:** PENDING_CYCLE8_LOCKED_RUNS  
**Upstream Baseline Commit:** `origin/main @ 0201dd88` (`0201dd885d9acea44bcba41ee7dbeee598c25a2b`)  
**Related Held-Out Targets:** COL-04, COL-07, KIN-COL-09, KIN-COL-11, LONG-01, LONG-05, LONG-07, MUC-16S-05, TR-12

---

## 1. Mandatory Biosafety Scope Boundaries

| Scope Parameter | Frozen Computational Value | Operational Interpretation |
| :--- | :--- | :--- |
| `conjugation_modeled` | `0` | Conjugative plasmid transfer is excluded from the solver; results cannot rule out HGT by conjugation. |
| `transduction_modeled` | `false` | Generalized and specialized phage transduction are unmodeled outside solver scope. |
| `orthogonal_kill_switch_required` | `true` | Any translational deployment requires an independent SOS-orthogonal kill switch outside the computational scope. |

## 2. Two-Tier Statistical Reporting Standards

| Reporting Element | Locked Stage 3 / ASM mSystems Standard |
| :--- | :--- |
| Tier 1 Exploratory (`EXPLORATORY_TIER1`) | In vitro calibration, comparator decomposition, and phase-boundary mapping (Wave F4a / F1); explicitly barred from manuscript null or interaction claims. |
| Tier 2 Confirmatory (`CONFIRMATORY_TIER2`) | Locked paired-seed confirmatory Wave F2c, F3, and F4b evaluations supporting prospective manuscript claims. |
| Proportion CI Estimators | Wilson score interval, Clopper-Pearson exact interval, Logit-transformed bootstrap CI (strictly bounded in [0, 1]) |
| Multiplicity Control | Holm-Bonferroni FWER step-down across primary contrasts |
| Biosafety Equivalence | Two One-Sided Tests (TOST, one-sided alpha = 0.05 per bound; 90% CI) against pre-registered +/- 2.5x (+/- 0.398 log10) biosafety margin |
| 4-Endpoint Prophage Stratification | primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, lysogenic_conversions (reservoir_depletion_stratified=true, unstratified_suppression_claim_barred=true) |

## 3. Mechanistic Formulation and Anchored Parameters

```text
h_total(t) = h_spont + h_ros(t) + h_nuclease(t)   [lysogen-normalized hazard, /s]
R_PL = log10(PFU_free / CFU_lysogen)   [denominator-controlled phage-to-lysogen ratio]
lambda_ind = (dP/dt + (delta_P + 1/tau) * P) / (B * L)   [De Paepe et al. 2016 mass balance]
4-endpoint stratification = {primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, lysogenic_conversions}
```

| Parameter / Benchmark Anchor | Locked Value | Provenance Anchor |
| :--- | :--- | :--- |
| prior_vivo_canary_PR526 (381b97d7, 10 d, n=5) | cole2 median 5,965 [4,202, 7,765] inductions, 0.176754 /bact/day vs cole2_kill_null 9,619 [8,215, 10,600], 0.171236 /bact/day (paired +0.002887 /bact/day, +1.69%) | Pre-redesign denominator-decoupling benchmark (unstratified raw count drops while per-cell hazard rises) |
| prior_vitro_canary_PR523 (7b63b7d0, 6 h, n=20) | cole2 0.231638 /bact/day and sublethal_dnase 0.222113 /bact/day vs cole2_kill_null 0.166901 /bact/day (paired +0.057050 /bact/day, +34.2%) | Acute sublethal DNase SOS cross-induction benchmark |
| empirical_murine_prophage_band | 0.151 to 0.864 /bact/day (0.0063 to 0.036 /h; 95% CI) | De Paepe et al. 2016 (DOI: 10.1371/journal.pgen.1005861) |
| tost_biosafety_equivalence_margin | +/- 2.5x (+/- 0.398 log10), one-sided alpha = 0.05 per bound (90% CI) | Confirmatory Tier 2 bounded cross-induction biosafety gate |
| wave_f3_exit_gate | >= 16/32 scored held-out targets and >= 4/32 paired demographic-null wins | Wave F3 Layer-3 integrated suite exit criteria (origin/main @ 0201dd88) |
| biosafety_scope_boundaries | conjugation_modeled=0, transduction_modeled=false, orthogonal_kill_switch_required=true | Frozen solver scope boundaries; HGT/transduction explicitly unmodeled |

## 4. Prospective Falsifiable Predictions (Pre-Campaign Placeholders)

| Prediction ID | Wave Source | Tier | Primary Metric (Unit) | Falsification Threshold | Post-Cycle-8 Observed Value | Post-Cycle-8 95% CI | Post-Cycle-8 Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| ADV016-P1 | Wave F4a / F4b | CONFIRMATORY_TIER2 | paired_delta_h_nuclease_and_4endpoint_profile (hazard (/s and /bact/day) plus stratified event counts) | Missing any of the 4 stratified endpoints, reservoir_depletion_stratified != True, or failure of sublethal DNase arm to elevate h_nuclease over cole2_kill_null | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P2 | Wave F4b | CONFIRMATORY_TIER2 | tost_90pct_ci_log10_hazard_contrast_cole2_vs_kill_null (log10 ratio (dimensionless)) | TOST 90% CI exits [-0.398, +0.398] log10 or median inducible rate exceeds 0.864 /bact/day triggering runaway lytic cascade | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P3 | Wave F3a / F3b / F2c | CONFIRMATORY_TIER2 | wave_f3_exit_gate_scored_targets_and_null_wins (count of held-out targets (out of 32)) | scored_valid_heldout_count < 16, heldout_null_wins_count < 4, or any proportion CI outside [0, 1] | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P4 | Wave F2b / F3a / F3b | CONFIRMATORY_TIER2 | purge_superficial_enrichment_and_transit_scaling_direction (superficial/deep ratio and producer frequency slope) | Post-purge superficial/deep ratio <= 1.0, inverse transit scaling, conservation failure, or Poisson |z| > 3.0 / p < 0.01 | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |

### Detailed Prospective Hypotheses

- **ADV016-P1 (Wave F4a / F4b, CONFIRMATORY_TIER2):** Denominator decoupling across coupled Layer 1-2-3 dynamics: active ColE2 reduces surviving lysogen count while elevating lysogen-normalized nuclease hazard (h_nuclease) relative to carriage-matched cole2_kill_null; all four stratified prophage endpoints are reported separately and unstratified raw-count suppression claims are barred.
- **ADV016-P2 (Wave F4b, CONFIRMATORY_TIER2):** Bounded in vivo prophage cross-induction: coupled 10-day Layer 1-2-3 lysogen-normalized hazard under ColE2 remains statistically equivalent to cole2_kill_null within the +/- 2.5x (+/- 0.398 log10) TOST biosafety margin and within the De Paepe et al. 2016 murine band (0.151-0.864 /bact/day).
- **ADV016-P3 (Wave F3a / F3b / F2c, CONFIRMATORY_TIER2):** Longitudinal invasion, clonal turnover, and purge recovery: the coupled mechanistic Layer 1-2-3 suite beats the matched genotype-blind demographic null on >= 4 held-out benchmarks while achieving >= 16/32 validly scored held-out targets, including LONG-07 dual absolute+simplex reporting and transparent COL-07 Day-84 reporting.
- **ADV016-P4 (Wave F2b / F3a / F3b, CONFIRMATORY_TIER2):** Post-cleansing mucosal superficial enrichment and transit scaling: introducing bowel-cleansing purge dynamics (MUC-16S-05) and comparative host transit sweeps (TR-12) reproduces directional superficial mucus enrichment and high-turnover selection against colicinogeny without violating particle conservation or Poisson event-count sanity.

## 5. Pre-Registered Falsification and Governance Rules

1. Purely computational falsification: no wet-lab or animal arm is planned or assumed; prospective claims are evaluated solely on locked Cycle 8 Wave F1-F4 paired-seed computational runs.
2. Mandatory biosafety scope disclaimer: conjugation_modeled = 0, transduction_modeled = false, and orthogonal_kill_switch_required = true must be preserved verbatim in every manuscript table and summary JSON.
3. Mandatory 4-endpoint prophage stratification: primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, and lysogenic_conversions must all be reported; unstratified suppression claims are programmatically barred.
4. Tier 1 (EXPLORATORY_TIER1) outputs are strictly segregated from Tier 2 (CONFIRMATORY_TIER2) Holm-Bonferroni and TOST inference.

## 6. Peer-Reviewed Literature Anchors

| Reference | Identifier | Modeling Role |
| :--- | :--- | :--- |
| De Paepe et al. (2016), PLoS Genetics 12(2):e1005861 | 10.1371/journal.pgen.1005861 | Murine gut lambda prophage induction rate (0.151-0.864 /bact/day) |
| Majeed, Gillor, Kerr & Riley (2010), ISME J 5:71-81 | 10.1038/ismej.2010.90 | Sub-lethal DNase colicin SOS cross-induction and mutual exclusion |
| Kirkup & Riley (2004), Nature 428:412-414 | 10.1038/nature02429 | In vivo murine colicin competition dynamics |
| Bosak et al. (2018), Scientific Reports 8:12244 | 10.1038/s41598-018-30729-7 | Spatial niche segregation and murine bacteriocin competition |
| Ghazaryan et al. (2019), Microorganisms 7(11):564 | 10.3390/microorganisms7110564 | ColE2 24 h M9 relative fitness w = 1.94 +/- 0.38 |
| Barnes, Sidhu & Gordon (2007), Microbiology 153:2902-2910 | 10.1099/mic.0.2007/007120-0 | Host transit turnover scaling of colicinogeny (Table 1 N = 497, F = 5.05, tau = 3.96 h) |
| Yilmaz et al. (2026), Gut Microbes | 10.1080/19490976.2026.2635866 | Post-bowel-cleansing superficial mucus Enterobacteriaceae enrichment |
| Stirling et al. (2017), Molecular Cell 68(4):686-697.e3 | PMID:29149596 | SOS-orthogonal thermal Cryodeath kill-switch context (orthogonal_kill_switch_required = true) |
| Rottinghaus et al. (2022), Nature Communications 13:672 | 10.1038/s41467-022-28163-5 | EcN biocontainment and RecA/SOS incompatibility of chromosomal CRISPR cleavage |
| Nguyen, Wang, Li & Chan (2025), iScience | 10.1016/j.isci.2025.113027 | Cellobiose-regulated plasmid clearance in EcN (non-chromosomal biocontainment context) |
