# Cycle-8 Campaign Results Readout

**Status:** complete reduction of the executed v2.1.3 Wave F2 evidence and replacement v2.2.0 Wave F3/F3d evidence. This is a results boundary, not a pass claim: the Wave F3 exit gate fails.

## 1. Execution lineage and validity boundary

| Evidence line | Execution SHA | Scope | Collection validity |
|---|---:|---|---:|
| v2.1.3 Wave F2 | `d02a34923687a4f6242db8274d37f66fa8b740fa` | F2c canary 40 + F2a 90 + F2b 40 | **170/170 valid readout arms** |
| v2.1.3 Wave F3/F3d | `d02a34923687a4f6242db8274d37f66fa8b740fa` | canceled after PR #674 repaired Layer-3 PatchTableV2 wiring | **quarantined; not used** |
| v2.2.0 replacement Wave F3/F3d | `fceb08b1b818569da6914d32d70d4367e1845837` | 20-arm canary + 588-arm main package | **608/608 valid completion receipts** |

The v2.2.0 main collection is `588/588` valid with zero failures and zero recovery candidates (`work_main_collection/CYCLE8_COLLECTION.json`). The separate 20-arm canary collection is also `20/20` valid. Batch success was never treated as scientific validity; the counts above are strict collector/receipt results.

## 2. Wave F2 results (v2.1.3, unaffected by the Layer-3 bug)

### F2c paired B4 canary

The fixed replicate-tie evaluator passes the already-collected 40/40 canary without rerunning it:

- paired seeds: **20/20**, all retained unweighted;
- mean producer-minus-kill-null advantage `delta_f_c = 0.001292236` (Student 95% CI `[0.0011778, 0.0014067]`; Wilcoxon `p=1.91e-6`);
- TOST equivalence within the wide `±0.05` margin: true;
- execution independence: pass;
- the discrete-state seed tie `20263009`/`20263016` remains transparent telemetry: largest tie cluster `2/20 = 0.10`, below the `0.20` structural-collapse threshold, with distinct jobs/inputs/receipts.

### F2a colicin robustness

`F2a_colicin_robustness_90` extracted `90/90` records cleanly, but implied `t_unit` is **not** a single invariant scalar across supply/regime knots:

| Regime | Supply scale | Implied `t_unit` means (mol/m³) |
|---|---:|---:|
| healthy | 0.25 | `2.93e-9` to `3.34e-9` |
| healthy | 4.0 | `1.60e-8` to `2.22e-8` |
| antibiotic | 1.0 | `1.06e-8` to `1.19e-8` |

Reference injected value: `1.4370106621732902e-8` mol/m³. Cross-seed CVs are low (`0.099–0.176`), so the spread is systematic regime/supply dependence rather than replicate noise. This is a constraint-setting negative robustness result.

### F2b uniform-z negative control

`F2b_uniform_z_control` is execution-valid (`40/40`, 20 paired seeds) but fails its artificial depth-uniform SPAT gates:

- SPAT-08 mean outer/inner ratio `0.619 < 1.0`;
- SPAT-09 distal fraction outside inner 50 µm `0.543 < 0.8`;
- healthy-vs-inflamed SPAT-09 contrast is TOST-equivalent within `±0.05`.

Interpretation: this is the intended negative-control behavior of a uniform-z manipulation, not canonical evidence about physiological SPAT-08/09 and not a receipt/runtime failure.

## 3. Wave F3 evaluation (replacement v2.2.0)

Execution independence passes for all 388 suite records. Nevertheless, the locked Cycle-8 exit gate fails:

| Gate component | Result | Requirement |
|---|---:|---:|
| scored valid held-out targets | **14** | `>= 16` |
| demographic-null wins | **1** (`LONG-01`) | `>= 4` |
| LONG-07 dual absolute+simplex reporting | present | required |
| COL-07 transparent Day-84 reporting | present | required |

**Exit gate: FAIL.** This is a substantive coverage/validation result, not an evaluator crash or collection defect.

### Target-level measurements

| Target | Result | Key measured value |
|---|---|---:|
| MUC-16S-01 | fail | copy-weighted relative abundance `0.0618%`, below `0.68–3.81%` target band |
| MUC-16S-05 | pass | superficial/deep ratio `11.784` |
| MUC-QPCR-02 | pass | right-colon/cecum-site `5.499 log10 genomes/g` within `4.68 ± 1.21` target (95% CI `[5.495, 5.504]`) |
| MUC-QPCR-03 | pass | left-colon/descending-site `5.496 log10 genomes/g` within `4.71 ± 0.83` target (95% CI `[5.489, 5.503]`) |
| TR-12 | fail | producer frequency vs turnover `rho=-0.3` (from measured `rho=+0.3` vs transit time), `p=0.624`; target strong negative scaling |
| HOST-ECO-01 | fail | regional AMOVA `58.14%` vs `15–40%`; proximal-to-distal producer gradient reversed (`delta=-0.291`) |
| KIN-COL-09 | inconclusive | SOS-lysis proxy fold above basal `0.481`; artifact is not single-cell GFP operon fluorescence |
| KIN-COL-10 | fail | terminal C fraction `0.0005437` (`0.054%`) vs `0.15–0.65`; terminal `R/(R+S)=0.099` vs `>=0.65` |
| COL-07 | fail | C persistence `3/6` cages meets that component, but multi-strain coexistence `0/6` cages fails |
| LONG-01 | pass, operational | final extant richness mean `6.35` strains/host; all 20 hosts exceed the operational regional-structure criterion |
| LONG-02 | pass, operational | conditional immigrant fraction of extant newcomers `0.899` (95% CI `[0.801, 0.998]`); 6/20 arms have an extant mutant |
| LONG-08 | pass, operational | nonresident abundance fraction mean `0.0271` (target band `0.005–0.08`) |
| KIN-COL-11 | unscored | observability gap: v2.2.0 artifacts contain no luminal-toxin time series |

### Demographic-null comparison

Only `LONG-01` beats the demographic null under the locked paired operational error comparison:

- `LONG-01`: mechanistic mean absolute error `0.0`, null `0.0499`, Wilcoxon `p=9.54e-7`, delta BIC `-694`;
- `LONG-02`, `LONG-08`, `HOST-ECO-01`, `KIN-COL-10`, and `COL-07` do not beat the null.

Important interpretation caveat: LONG-01/02/08 use disclosed operational final-chain census/provenance reductions, not direct biopsy-level literature replication. The exact-zero LONG-01 mechanistic error partly reflects the binary operational regional-structure criterion, so the null win is real within that reduction but should not be over-read as full literature replication.

### Purge protocol

Rebound is non-discriminating under the disclosed operational endpoint (`terminal total mucosal cells >= 50%` of immediate pre-purge census):

- coordinated mucosal flush: `20/20` rebound;
- lumen-only: `20/20` rebound;
- mechanical-only negative control: `20/20` rebound;
- coordinated-minus-mechanical delta: `0.0`.

Thus purge does not provide discriminating ecological evidence in this reduction.

## 4. Wave F3d lysogen evaluation (replacement v2.2.0)

The complete-design evaluator passes all fail-closed invariants across **220/220** arms:

- exact 11-cell roster and exact prescribed 20-seed sets;
- maximum ChainLedger relative error `0.0` at tolerance `1e-12`;
- zero prophage deaths routed into colicin bursts;
- hazard/death consistency exactly satisfied;
- canonical four-key biosafety boundaries verified;
- execution independence and pairwise trajectory uniqueness pass.

Key endpoint readouts (`log10` surviving lysogen abundance):

| Contrast | Mean paired difference | Holm result |
|---|---:|---|
| human D1 `1 pM` vs control | `-0.001` | statistically significant but TOST-equivalent; practically negligible |
| human D1 `1 pM` vs `1 uM` shielded | approximately `0` | TOST-equivalent |
| murine D2 `1 pM` vs control | `-1.344 log10` | significant, not equivalent |
| murine D2 `1 uM` vs control | `-1.364 log10` | significant, not equivalent |
| murine `1 pM` vs human comparator | `-1.250 log10` | significant scale gap |
| murine `1 pM` vs `1 uM` | `+0.021 log10` | TOST-equivalent |
| D3/D4 human uncertainty brackets vs D1/control | approximately `0` | TOST-equivalent with tiny statistically significant differences |

Hazards are host-separated as designed: human `1 pM` approximately `1.833e-7/s` (`0.01584/day`), murine `1 pM` `2.166e-6/s` (`0.1872/day`). Murine hazard falls inside the stated murine literature band used by ADV-016, but the full ADV016-P2 prediction remains pending because the locked human F4b TOST evidence chain was not executed.

## 5. Global sensitivity

No Sobol indices are available because the executed design did not supply independent Sobol outputs. PRCC/VIF results:

- murine CSR and human multiguild single-host blocks: `64` LHS samples each, `meets_min_lhs_draws=true`, max VIF `1.335`, no collinearity warning;
- no parameter survives Holm correction in either 12-parameter block;
- largest nominal human multiguild PRCC: `t_unit_patch_mol_m3`, `PRCC=-0.263`, unadjusted `p=0.0569`, Holm `p=0.683`;
- COL-07 cohousing coupling block: `18` samples, `meets_min_lhs_draws=false` under the generic 50-draw auditor because this is the designed coupling block, not a generic 50-draw LHS design;
- coprophagy transfer rate is the largest nominal coupling effect (`PRCC=-0.500`, unadjusted `p=0.0487`) but does not survive Holm correction (`p=0.146`).

## 6. Stage-3 scorecard and prospective-template refresh

The post-campaign scorecard validates with zero hygiene violations. Among 32 total rows:

- `pass`: **7** (`COL-04`, `MUC-16S-05`, `MUC-QPCR-02`, `MUC-QPCR-03`, `LONG-01`, `LONG-02`, `LONG-08`);
- `fail`: **5** (`MUC-16S-01`, `TR-12`, `HOST-ECO-01`, `COL-07`, `KIN-COL-10`);
- `inconclusive`: **1** (`KIN-COL-09`);
- `PENDING_CYCLE8_WAVES`: **19**, including 12 protocol-capped rows and unexecuted/non-ingested surfaces.

Files:

- canonical explicit target readout: `work_reduction/stage3_canonical_wave_f3_readout.json`;
- post-campaign scorecard CSV/JSON: `experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_post_campaign.{csv,json}`;
- post-campaign prospective snapshots: `experiments/stage3_scorecard/templates/*_post_campaign_snapshot.{json,md}`.

The locked pre-campaign ADV-001/ADV-016 templates are preserved unchanged. In the post-campaign snapshots, only ADV016-P3 is fully adjudicated: it is **FALSIFIED** because scored targets are `14 < 16` and demographic-null wins are `1 < 4`. Wave-F4-dependent predictions remain explicitly pending; no F4 surrogate evidence is imputed.

## 7. Reduction contracts and observability caveats

These are explicit limitations of the current evidence, not hidden implementation details:

1. Canceled v2.1.3 F3/F3d outputs are invalid for the replacement science line and were not used.
2. KIN-COL-11 cannot be exactly scored because checkpoints expose only final toxin scalars, not a luminal-toxin trajectory.
3. LONG-01/02/08 are operational final-census/provenance reductions rather than full literature assay replications.
4. MUC-16S background reconstruction is approximate and depth-homogeneous where forced by artifact scope.
5. MUC-QPCR values use the documented wet-mucosa density conversion (`1 ml ~= 1 g`, so cells/ml is numerically genomes/g after the one-cell/one-genome and fixed 16S copy-number assumptions). MUC-QPCR-02 uses the cecum region as the model right-colon proxy; MUC-QPCR-03 uses the descending region as the model left-colon proxy.
6. Purge rebound uses the disclosed `>=50%` terminal/pre-purge mucosal endpoint and is non-discriminating in the negative control.
7. F2b uniform-z is an artificial negative control and was not ingested as canonical physiological SPAT evidence.
8. No Wave F4a/F4b confirmatory evidence was executed or imputed.

## 8. Bottom line

The campaign execution is clean and fully receipt-valid, and the PR-674 PatchTableV2 wiring is confirmed in the replacement v2.2.0 evidence. The science outcome is still predominantly negative at the locked decision level: the Wave F3 exit gate fails, purge is non-discriminating, and the mechanistic model beats the demographic null on only one operational longitudinal target. The strongest positive results are the F2c paired producer advantage, superficial mucosal enrichment, both site-resolved mucosal qPCR targets, and the operational LONG-01/02/08 target concordances; these do not compensate for the failed exit gate.
