# ADV-001 v2.0 Purely Computational Prospective Falsifiable Predictions: B12 Corrinoid Receptor-Shielding Attenuation and BtuB-Competitive Colicin Selectivity

**Prediction ID:** adv001 (Advisory Gate ADV-001)  
**Schema Version:** stage3_prospective_v2.0.0  
**Target Venue:** ASM mSystems  
**Study Modality:** Purely computational prospective falsifiable prediction (wet-lab arm planned: no; wet-lab arm assumed: no)  
**Execution Status:** PENDING_CYCLE8_LOCKED_RUNS  
**Upstream Baseline Commit:** `origin/main @ 0201dd88` (`0201dd885d9acea44bcba41ee7dbeee598c25a2b`)  
**Related Held-Out Targets:** COL-04, KIN-COL-09, KIN-COL-11, TR-12, LONG-01, LONG-07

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
[B12]_eff = ([B12]_total * b12_free_fraction) / corrinoid_analog_kd_ratio
apparent_Kd = kd_colicinE_btuB * (1 + [B12]_eff / kd_b12_btuB)
occupancy = receptor_expr * [tox] / (apparent_Kd + [tox])
P(kill) = 1 - exp(-kill_rate * occupancy * immunity_eff * dt)
corrinoid_analog_kd_ratio = 1 / sum_i (w_i,free / r_i), where r_i = K_i,BtuB / K_Cbl,BtuB
```

| Parameter / Benchmark Anchor | Locked Value | Provenance Anchor |
| :--- | :--- | :--- |
| kd_colicinE_btuB | 5e-7 mol/m^3 (0.5 nM) | Kurisu et al. 2003 (DOI: 10.1038/nsb997) ColE3 R-domain-BtuB Kd = 0.9 +/- 0.2 nM; Masi et al. 2007 (DOI: 10.1128/JB.01448-06) 5 uM B12 competitive block of ColE1 killing |
| kd_b12_btuB | 1e-6 mol/m^3 (1.0 nM) | FixReceptor::toxin_occupancy competitive BtuB corrinoid binding |
| B12_eff shielding ladder | 1 pM -> 3 nM -> 44.3 nM -> 1 uM | CF = 1.001x / 4.000x / 45.30x / 1001x; apparent ColE2 Kd = 0.5005 / 2.000 / 22.65 / 500.5 nM across luminal and mucosal regimes (Allen & Stabler 2008; Kelly et al. 2019; Wexler et al. 2018) |
| shielding_min_attenuation_gate | >= 0.95 (95% attenuation from 1 pM to 1 uM) | Wave F4a b12_shielding_check confirmatory receptor-block gate |
| non_btub_comparator_selection | Clean non-BtuB comparator selected in Wave F4a decomposition | Confounded FepA/TonB negative controls removed in Stage 0; zero per-benchmark cost overrides permitted |

## 4. Prospective Falsifiable Predictions (Pre-Campaign Placeholders)

| Prediction ID | Wave Source | Tier | Primary Metric (Unit) | Falsification Threshold | Post-Cycle-8 Observed Value | Post-Cycle-8 95% CI | Post-Cycle-8 Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| ADV001-P1 | Wave F4a / F4b | CONFIRMATORY_TIER2 | pooled_h_nuclease_attenuation_1pM_to_1uM (dimensionless fraction (0 to 1)) | pooled_attenuation < 0.95 or non-monotonic dose reversal | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV001-P2 | Wave F4a / F4b | CONFIRMATORY_TIER2 | btub_vs_non_btub_shielding_interaction_delta (log10 contrast (1 uM minus 1 pM)) | Holm-Bonferroni adjusted p >= 0.05 for receptor x [B12]_eff interaction or non-BtuB comparator attenuation >= 50% | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV001-P3 | Wave F2c / F3a | CONFIRMATORY_TIER2 | paired_delta_f_c_at_high_vs_low_b12 (producer fraction contrast (delta f_c)) | High-B12 producer-minus-kill_null remains positive within +/- 25% of unshielded 1 pM advantage or requires per-benchmark cost overrides | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |
| ADV001-P4 | Wave F2c / F4b | CONFIRMATORY_TIER2 | mucosal_vs_luminal_cole2_kill_ratio (paired log10 kill ratio) | Mucosal ColE2 advantage fails to exceed bulk-unsequestered 44.3 nM shielded baseline under Holm-Bonferroni correction | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS | PENDING_CYCLE8_LOCKED_RUNS |

### Detailed Prospective Hypotheses

- **ADV001-P1 (Wave F4a / F4b, CONFIRMATORY_TIER2):** Monotonic BtuB competitive shielding attenuates ColE2 receptor occupancy and nuclease-driven prophage hazard (h_nuclease) across 1 pM -> 3 nM -> 44.3 nM -> 1 uM [B12]_eff, reaching >= 95% pooled attenuation between 1 pM and 1 uM.
- **ADV001-P2 (Wave F4a / F4b, CONFIRMATORY_TIER2):** BtuB-competitive selectivity decouples receptor classes: the locked non-BtuB comparator retains killing efficacy and induction stability across 1 pM vs 1 uM [B12]_eff while BtuB-targeting ColE2 collapses.
- **ADV001-P3 (Wave F2c / F3a, CONFIRMATORY_TIER2):** Carriage-cost crossover under high free corrinoid load: when [B12]_eff >= 44.3 nM (CF >= 45.3x), paired producer-minus-kill_null competitive advantage collapses toward zero while producer-minus-null becomes dominated by uniform plasmid carriage cost.
- **ADV001-P4 (Wave F2c / F4b, CONFIRMATORY_TIER2):** Mucosal sequestration rescue: lowering mucosal b12_free_fraction consistent with Bacteroides BtuG/BtBEV sequestration (KD ~ 0.19 pM) restores localized BtuB ColE2 activity inside colonic mucus patches even when bulk luminal corrinoids exceed 44.3 nM.

## 5. Pre-Registered Falsification and Governance Rules

1. Purely computational falsification: no wet-lab arm is planned or assumed; all prospective claims are adjudicated directly against locked Cycle 8 Wave F1-F4 paired-seed AWS simulation readouts.
2. Any Tier 1 (EXPLORATORY_TIER1) screen finding from Wave F4a is reported strictly as exploratory parameter mapping and barred from confirmatory manuscript null or interaction claims.
3. All proportion confidence intervals must lie strictly in [0, 1] using Wilson, Clopper-Pearson, or logit-bootstrap estimators.
4. No hardcoded quarantined calibration constants and no per-benchmark carriage-cost overrides are permitted.

## 6. Peer-Reviewed Literature Anchors

| Reference | Identifier | Modeling Role |
| :--- | :--- | :--- |
| Kurisu et al. (2003), Nature Structural Biology 10(11):948-954 | 10.1038/nsb997 | ColE3 R-domain-BtuB affinity (Kd = 0.9 +/- 0.2 nM) |
| Masi et al. (2007), Journal of Bacteriology 189(7):2667-2676 | 10.1128/JB.01448-06 | Competitive vitamin B12 block of BtuB colicin uptake |
| Allen & Stabler (2008), Am J Clin Nutr 87(5):1324-1335 | 10.1093/ajcn/87.5.1324 | Human fecal corrinoid bulk speciation (966 nM total, 1.4% Cbl) |
| Degnan et al. (2014a), Cell Metabolism 20(5):769-778 | 10.1016/j.cmet.2014.10.002 | Gut microbial corrinoid ecology and transporter diversity |
| Degnan et al. (2014b), Cell Host & Microbe 15(1):47-57 | 10.1016/j.chom.2013.12.007 | Corrinoid analog specificity across gut Bacteroides |
| Wexler et al. (2018), eLife 7:e37138 | 10.7554/eLife.37138 | BtuG2 femtomolar cobalamin binding (KD = 1.87 +/- 0.76e-13 M) |
| Kelly et al. (2019), Gut Microbes 10(6):654-662 | 10.1080/19490976.2019.1597667 | C57BL/6 murine cecal (59.0 nM) and fecal (44.3 nM) cobalamin baseline |
| Juodeikis et al. (2022), J Extracellular Biology 1:e61 | 10.1002/jex2.61 | Bacteroides extracellular vesicle (BtBEV) luminal cobamide scavenging |
| Abellon-Ruiz et al. (2023), Nature Communications 14:4714 | 10.1038/s41467-023-40427-2 | Outer-membrane BtuB-BtuG high-affinity B12 capture complex |
