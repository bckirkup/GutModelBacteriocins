# ADV-016 v2.1 Purely Computational Prospective Falsifiable Predictions: Coupled Layer 1-2-3 Bacteriocin-Prophage Perturbation and Longitudinal Invasion/Purge Dynamics

**Prediction ID:** adv016 (Advisory Gate ADV-016)  
**Schema Version:** stage3_prospective_v2.1.0  
**Target Venue:** ASM mSystems  
**Study Modality:** Purely computational prospective falsifiable prediction (wet-lab arm planned: no; wet-lab arm assumed: no)  
**Execution Status:** PENDING_CYCLE8_LOCKED_RUNS  
**Upstream Baseline Commit:** `origin/main @ 0201dd88` (`0201dd885d9acea44bcba41ee7dbeee598c25a2b`)  
**Related Held-Out Targets:** COL-04, COL-07, KIN-COL-09, KIN-COL-11, LONG-01, LONG-05, LONG-07, MUC-16S-05, TR-12

---

## 1. Mandatory Biosafety and AMR/DURC Stewardship Scope Boundaries

| Scope Parameter | Frozen Computational Value | Operational Interpretation |
| :--- | :--- | :--- |
| `conjugation_modeled` | `0` | Conjugative plasmid transfer is excluded from the solver; results cannot rule out HGT by conjugation. |
| `transduction_modeled` | `false` | Generalized and specialized phage transduction are unmodeled outside solver scope. |
| `orthogonal_kill_switch_required` | `true` | Any translational deployment requires an independent SOS-orthogonal kill switch outside the computational scope. |
| `amr_selection_modeled` | `false` | Antimicrobial resistance (AMR) selection and resistance-gene transfer are unmodeled outside computational scope. |
| `durc_wet_lab_protocol_excluded` | `true` | No wet-lab, animal, or dual-use research of concern (DURC) optimization protocols are designed or endorsed. |
| `wet_lab_gain_of_function_prohibited` | `true` | Gain-of-function or enhanced-virulence engineering is strictly outside and prohibited from study scope. |

## 2. Two-Tier Statistical Reporting Standards

| Reporting Element | Locked Stage 3 / ASM mSystems Standard |
| :--- | :--- |
| Tier 1 Exploratory (`EXPLORATORY_TIER1`) | In vitro calibration, comparator decomposition, and phase-boundary mapping (Wave F4a / F1); explicitly barred from manuscript null or interaction claims. |
| Tier 2 Confirmatory (`CONFIRMATORY_TIER2`) | Locked paired-seed confirmatory Wave F2c, F3, and F4b evaluations supporting prospective manuscript claims. |
| Proportion CI Estimators | Wilson score interval, Clopper-Pearson exact interval, Logit-transformed bootstrap CI (strictly bounded in [0, 1]) |
| Multiplicity Control | Holm-Bonferroni FWER step-down across primary contrasts |
| Poisson Reconciliation Gate | wave_f4_poisson_reconciliation_gate.v2 (PR #645 post hoc amendment): grand-total abs(z) <= 3.0, cell chi-square GOF p >= 0.01, exact integral consistency, and Holm-Bonferroni FWER = 0.01 outlier detection across active per-arm and pooled-cell tests with verbatim unadjusted warnings archived |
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
| human_f4b_baseline_hazard (susceptible:cole2:1pM, n=20) | h_total_1pM = 1.833e-7 s^-1 (0.0158 /bact/day; h_spont = 1.200e-7 s^-1, h_nuclease = 6.330e-8 s^-1, h_ros = 0.0) | Post-redesign human Wave F4b handoff (F4B_PROPHAGE_HAZARD_HANDOFF.json); human basal h_spont (1.2e-7 s^-1) is 16.7x lower than murine (2.0e-6 s^-1), placing human F4b ~10x below the De Paepe 2016 murine band by host physiology |
| host_matched_murine_f4a_wave_f3d_scale (phase_screen:murine:cole2:1pM, n=10) | h_total_1pM = 2.166e-6 s^-1 (0.1872 /bact/day; h_spont = 2.000e-6 s^-1, h_nuclease = 1.662e-7 s^-1) | Host-matched Wave F3d / murine Wave F4a scale reconciling directly inside the De Paepe et al. 2016 murine prophage induction band (0.151 to 0.864 /bact/day) |
| empirical_murine_prophage_band | 0.151 to 0.864 /bact/day (0.0063 to 0.036 /h; 95% CI) | De Paepe et al. 2016 (DOI: 10.1371/journal.pgen.1005861); murine reference band applies to host-matched murine F4a / Wave F3d scale (2.166e-6 s^-1 = 0.1872 /bact/day), distinct from human F4b baseline (0.0158 /bact/day) |
| tost_biosafety_equivalence_margin | +/- 2.5x (+/- 0.398 log10), one-sided alpha = 0.05 per bound (90% CI) | Confirmatory Tier 2 bounded cross-induction biosafety gate |
| amended_poisson_reconciliation_gate (PR #645) | wave_f4_poisson_reconciliation_gate.v2: grand-total abs(z) <= 3.0, cell chi-square GOF p >= 0.01, exact integral consistency, Holm-Bonferroni FWER = 0.01 | Post hoc amendment (PR #645) replacing the repealed unadjusted per-arm/pooled gate; all unadjusted diagnostic warnings are archived verbatim in WAVE_F4B_PR645_DISCLOSURE_SUPPLEMENT.md |
| wave_f3_exit_gate | >= 16/32 scored targets (out of honest 20/32 Evaluable ceiling: 16 Evaluable held_out_falsification + 4 calibration_set) and >= 4 paired demographic-null wins | Wave F3 Layer-3 integrated suite exit criteria with explicit calibration_set vs held_out_falsification split |
| biosafety_scope_boundaries | conjugation_modeled=0, transduction_modeled=false, orthogonal_kill_switch_required=true | Frozen solver scope boundaries; HGT/transduction explicitly unmodeled |
| amr_durc_stewardship_boundaries | amr_selection_modeled=false, durc_wet_lab_protocol_excluded=true, wet_lab_gain_of_function_prohibited=true | Purely computational ecology scope; AMR selection and DURC wet-lab protocols excluded |

## 4. Prospective Falsifiable Predictions (Pre-Campaign Placeholders)

| Prediction ID | Wave Source | Tier | Primary Metric (Unit) | Falsification Threshold | Post-Cycle-8 Observed Value | Post-Cycle-8 95% CI | Post-Cycle-8 Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| ADV016-P1 | Wave F4a / F4b | CONFIRMATORY_TIER2 | paired_delta_h_nuclease_and_4endpoint_profile (hazard (/s and /bact/day) plus stratified event counts) | Missing any of the 4 stratified endpoints, reservoir_depletion_stratified != True, or failure of sublethal DNase arm to elevate h_nuclease over cole2_kill_null | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P2 | Wave F4a / F4b / F3d | CONFIRMATORY_TIER2 | tost_90pct_ci_log10_hazard_contrast_and_host_reconciled_scale (log10 ratio (dimensionless) and /bact/day (s^-1)) | TOST 90% CI exits [-0.398, +0.398] log10 on human F4b contrast or host-matched murine F4a / Wave F3d scale exits the De Paepe 2016 murine band (0.151-0.864 /bact/day) | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P3 | Wave F3a / F3b / F2c | CONFIRMATORY_TIER2 | wave_f3_exit_gate_scored_targets_and_null_wins (count of scored targets (honest ceiling 20/32)) | scored_valid_count < 16, null_wins_count < 4, calibration_set leakage into held_out_falsification totals, or any proportion CI outside [0, 1] | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV016-P4 | Wave F2b / F3a / F3b / F4b | CONFIRMATORY_TIER2 | purge_superficial_enrichment_transit_scaling_and_pr645_poisson_gate (superficial/deep ratio, producer slope, and Holm FWER = 0.01 gate) | Post-purge superficial/deep ratio <= 1.0, inverse transit scaling, conservation failure, or failure of PR #645 amended Poisson reconciliation gate (wave_f4_poisson_reconciliation_gate.v2, Holm-Bonferroni FWER = 0.01, grand-total abs(z) <= 3.0, cell chi-square GOF p >= 0.01, integral consistency; post hoc amendment replacing repealed unadjusted gate with verbatim unadjusted warning disclosure) | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |

### Detailed Prospective Hypotheses

- **ADV016-P1 (Wave F4a / F4b, CONFIRMATORY_TIER2):** Denominator decoupling across coupled Layer 1-2-3 dynamics: active ColE2 reduces surviving lysogen count while elevating lysogen-normalized nuclease hazard (h_nuclease) relative to carriage-matched cole2_kill_null; all four stratified prophage endpoints are reported separately and unstratified raw-count suppression claims are barred.
- **ADV016-P2 (Wave F4a / F4b / F3d, CONFIRMATORY_TIER2):** Bounded host-reconciled in vivo prophage cross-induction: coupled 10-day human Wave F4b lysogen-normalized hazard under ColE2 (human F4b baseline h_total_1pM = 0.0158 /bact/day, reflecting ~16.7x lower human h_spont = 1.2e-7 s^-1) remains statistically equivalent to cole2_kill_null within the +/- 2.5x (+/- 0.398 log10) TOST biosafety margin, while the host-matched Wave F3d / murine F4a scale (2.166e-6 s^-1 = 0.1872 /bact/day) falls squarely within the De Paepe et al. 2016 murine band (0.151-0.864 /bact/day).
- **ADV016-P3 (Wave F3a / F3b / F2c, CONFIRMATORY_TIER2):** Longitudinal invasion, clonal turnover, and purge recovery: across the honest 20/32 Evaluable ceiling (partitioned into 4 calibration_set targets LONG-04, LONG-06, LONG-07, COL-07 and 16 Evaluable held_out_falsification targets), the coupled mechanistic Layer 1-2-3 suite beats the matched genotype-blind demographic null on >= 4 benchmarks while achieving >= 16/32 validly scored targets, including LONG-07 dual absolute+simplex reporting and transparent COL-07 Day-84 reporting.
- **ADV016-P4 (Wave F2b / F3a / F3b / F4b, CONFIRMATORY_TIER2):** Post-cleansing mucosal superficial enrichment and transit scaling: introducing bowel-cleansing purge dynamics (MUC-16S-05) and comparative host transit sweeps (TR-12) reproduces directional superficial mucus enrichment and high-turnover selection against colicinogeny without violating particle conservation or the PR #645 amended Holm-Bonferroni Poisson reconciliation gate (wave_f4_poisson_reconciliation_gate.v2, FWER = 0.01).

## 5. Pre-Registered Falsification and Governance Rules

1. Purely computational falsification: no wet-lab or animal arm is planned or assumed; prospective claims are evaluated solely on locked Cycle 8 Wave F1-F4 paired-seed computational runs.
2. Mandatory biosafety and AMR/DURC stewardship disclaimer: conjugation_modeled = 0, transduction_modeled = false, orthogonal_kill_switch_required = true, amr_selection_modeled = false, and durc_wet_lab_protocol_excluded = true must be preserved verbatim in every manuscript table and summary JSON.
3. Mandatory 4-endpoint prophage stratification: primary_prophage_induction, lysogen_normalized_hazard, secondary_lytic_kills, and lysogenic_conversions must all be reported; unstratified suppression claims are programmatically barred.
4. Post hoc Poisson gate amendment transparency (PR #645): wave_f4_poisson_reconciliation_gate.v2 (Holm-Bonferroni FWER = 0.01 across active per-arm and pooled-cell tests plus grand-total abs(z) <= 3.0, cell chi-square GOF p >= 0.01, and exact integral consistency) supersedes the repealed unadjusted gate; all unadjusted diagnostic warnings are disclosed verbatim.
5. Tier 1 (EXPLORATORY_TIER1) outputs are strictly segregated from Tier 2 (CONFIRMATORY_TIER2) Holm-Bonferroni and TOST inference.

## 6. Peer-Reviewed Literature Anchors

| Reference | Identifier | Modeling Role |
| :--- | :--- | :--- |
| De Paepe et al. (2016), PLoS Genetics 12(2):e1005861 | 10.1371/journal.pgen.1005861 | Murine gut lambda prophage induction rate (0.151-0.864 /bact/day) |
| Majeed, Gillor, Kerr & Riley (2010), ISME J 5:71-81 | 10.1038/ismej.2010.90 | Sub-lethal DNase colicin SOS cross-induction and mutual exclusion |
| Kirkup & Riley (2004), Nature 428:412-414 | 10.1038/nature02429 | In vivo murine colicin competition dynamics (calibration_set COL-07) |
| Bosak et al. (2018), Scientific Reports 8:12244 | 10.1038/s41598-018-30729-7 | Spatial niche segregation and murine bacteriocin competition |
| Ghazaryan et al. (2019), Microorganisms 7(11):564 | 10.3390/microorganisms7110564 | ColE2 24 h M9 relative fitness w = 1.94 +/- 0.38 |
| Barnes, Sidhu & Gordon (2007), Microbiology 153(Pt 9):2823-2827 | 10.1099/mic.0.2007/007120-0 | Host transit turnover scaling of colicinogeny (Table 1 N = 497, F = 5.05, tau = 3.96 h; PMID:17768227) |
| Yilmaz et al. (2026), Gut Microbes | 10.1080/19490976.2026.2635866 | Post-bowel-cleansing superficial mucus Enterobacteriaceae enrichment |
| Stirling et al. (2017), Molecular Cell 68(4):686-697.e3 | PMID:29149596 | SOS-orthogonal thermal Cryodeath kill-switch context (orthogonal_kill_switch_required = true) |
| Rottinghaus et al. (2022), Nature Communications 13:672 | 10.1038/s41467-022-28163-5 | EcN biocontainment and RecA/SOS incompatibility of chromosomal CRISPR cleavage |
| Nguyen, Wang, Li & Chan (2025), iScience | 10.1016/j.isci.2025.113027 | Cellobiose-regulated plasmid clearance in EcN (non-chromosomal biocontainment context) |
