# Multiscale diagnostics readout

**Evidence class:** empirical engine-behavior diagnostics for multiscale redesign (NOT held-out scoring or parameter retuning).

Measured locally on the serial CPU binary with git provenance `ba69b1264ee8073ccda4edb6df81a0435a225ce6` against branch baseline `ba69b1264ee8073ccda4edb6df81a0435a225ce6`; interpretations below are labeled inferred where they go beyond direct rows. Seeds are embedded in the CSVs. No AWS Batch jobs were submitted; GPU use was 0.0 GPU-h and cloud spend was 0.00 USD.

Serial one-job-at-a-time wall time: Probe 1 398.5 s, Probe 2 3778 s, Probe 3 executable subset 55.23 s.

## Direct diagnostic answers

### Track A / Probe 1: carbon ladder and oxygen clipping

- Question answered: are the compiled Layer-2 patch-table capacity/growth rows still accurate under locked Phase-3 physics, and where does oxygen clipping appear?
- Replication: n=3 seeds at 1x/2x and n=1 elsewhere.
- Measured answer at the replicated x2 supply: the compiled capacity row is not accurate under locked Phase-3 physics. Median new/old peak ratios are 0.226 (A x2) and 0.172 (B x2); equivalently the compiled peak is 4.43x and 5.81x as high as the measured medians.
- Single-seed x4 evidence points the same way but remains a hypothesis pending replication: new/old peak ratios are 0.0866 (A x4) and 0.0711 (B x4), so the compiled peaks are 11.6x and 14.1x as high as those measured runs. The x0.25/x0.5 rows and the measured x1 peaks remain founder-floor-censored, so their ratios do not validate capacity.
- Compiled-table comparison by supply: 0.25x: A peak-ratio 1 (median peak 100, mu/mumax 0.0282), B peak-ratio 1 (median peak 100, mu/mumax 0.037); 0.5x: A peak-ratio 1 (median peak 100, mu/mumax 0.0667), B peak-ratio 1 (median peak 100, mu/mumax 0.0764); 1x: A peak-ratio 0.82 (median peak 100, mu/mumax 0.144), B peak-ratio 0.82 (median peak 100, mu/mumax 0.126); 2x: A peak-ratio 0.226 (median peak 240, mu/mumax 0.212), B peak-ratio 0.172 (median peak 183, mu/mumax 0.214); 4x: A peak-ratio 0.0866 (median peak 783, mu/mumax 0.256), B peak-ratio 0.0711 (median peak 643, mu/mumax 0.252).
- At 200x200x100 um with tissue_robin_healthy, maximum oxygen negative-excursion count was 2.14e+07 across the ladder, with 0 delivery-infeasible lines and termination causes ['horizon_reached', 'population_stop'].
- Matched 60 um sink pairs: 1x: sink 0.10 -> population_stop, peak 20, final 1, O2 events 2.25e+05; sink 0 -> population_stop, peak 20, final 1, O2 events 0; 2x: sink 0.10 -> population_stop, peak 20, final 1, O2 events 6.72e+05; sink 0 -> population_stop, peak 20, final 1, O2 events 0.
- Measured oxygen-clipping contrast: at 1x, setting vbf_sink to zero eliminated the measured negative-O2 excursions in this geometry; at 2x, setting vbf_sink to zero eliminated the measured negative-O2 excursions in this geometry.
- Measured bonus outcome: population_stop persisted in both sink settings at both supply levels. Thus vbf_sink=0.10 is required for the negative-O2 clipping phenotype in these matched rows but is not necessary for the 60 um extinction phenotype; doubling carbon did not rescue either sink arm in this single-seed check.
- At sink 0.10, doubling supply changed the 60 um peak from 20 to 20 and O2 events from 2.25e+05 to 6.72e+05; this is the direct carbon-supply contrast.
- At sink 0, doubling supply changed the 60 um peak from 20 to 20 and O2 events from 0 to 0; this is the direct carbon-supply contrast.
- Box height cannot be isolated cleanly from these rows alone: the 60 um cube and the 200x200x100 um ladder differ in footprint, grid, founder count/placement, and volume as well as height, so cross-box event-count differences are hypothesis-generating rather than a height-only measurement.
- Inference boundary: these are engine-behavior measurements at the listed seeds; small peak-ratio differences are not separated from seed noise unless the replicated rows support them.

### Track B / Probe 2: chemostat phase map

- Question answered: does the locked neutral Layer-1 chemostat contain a sub-guard resident equilibrium without C++ edits?
- Best 24 h candidates by absolute terminal slope: C=0.001 mol/m^3, D=0.1/h, N=318, terminal slope 0.0263 log10/h, detrended max oscillation 0.0472 log10; C=0.0025 mol/m^3, D=0.25/h, N=690, terminal slope 0.0307 log10/h, detrended max oscillation 0.0399 log10; C=0.005 mol/m^3, D=0.4/h, N=2673, terminal slope 0.0445 log10/h, detrended max oscillation 0.0239 log10.
- 72 h confirmation: 2 of 3 selected cells remained in the sub-guard window (C=0.001, D=0.1/h, N=2084, slope 0.0133, detrended max oscillation 0.013 log10; C=0.0025, D=0.25/h, N=4376, slope 0.00662, detrended max oscillation 0.00709 log10; C=0.005, D=0.4/h, N=10135, slope none, detrended max oscillation none log10).
- Measured answer: at least one selected cell retains a resident sub-guard population through 72 h. However, no persistent cell satisfies the explicit practical-equilibrium reporting band: largest |terminal slope| is 0.0133 log10/h and largest detrended residual is 0.013 log10. The persistent state is therefore a slowly drifting and/or oscillatory bounded state, not a confirmed non-oscillatory equilibrium.
- Inference boundary: every Probe-2 cell is the requested single seed 20261201, so cell-to-cell sign/mechanism claims are measured for that seed but broader phase-map generality remains a hypothesis.

### Track D / Probe 3: Layer-3 sensitivity

- Question answered: which JSON-only Layer-3 regional redistribution levers are available under zero-C++ scope, and do area scaling or purge move the left/right balance?
- Median within-seed descending/cecum terminal density ratios: baseline_locked 0.0499; area_scaled_pool_exit 0.0424; post_purge_baseline 0.0836.
- Executable-lever contrast: area_scaled_pool_exit changes the ratio by -15.1% relative to baseline; post_purge_baseline changes the ratio by 67.5% relative to baseline.
- Regional mean-CFU decomposition shows whether ratio movement is distal gain or proximal-denominator change: area_scaled_pool_exit: cecum 4.31% and descending -0.556% vs their baselines; post_purge_baseline: cecum -23.1% and descending 0% vs their baselines.
- Verified parser constraint: desc_access_0p30, desc_access_0p70, desc_access_0p90 cannot be executed as JSON-only conditions at this SHA because no input-parser branch writes regional mucus_accessibility. The accessibility sensitivity question is therefore unanswered, not zero.
- Host-scale warning present in executable evidence: False; all aggregate rows ledger-closed: True.

## Probe 1 ladder rows

| ladder_arm | supply_mult | seed | termination_cause | peak_agents | final_agents | measured_mu_frac | peak_ratio_new_vs_old | oxygen_negative_excursion_events |
|---|---|---|---|---|---|---|---|---|
| ladder_A | 0.25 | 20261201 | population_stop | 100 | 1 | 0.02817 | 1 | 0 |
| ladder_A | 0.5 | 20261201 | horizon_reached | 100 | 5 | 0.06673 | 1 | 0 |
| ladder_A | 1 | 20261201 | horizon_reached | 100 | 61 | 0.1514 | 0.8197 | 0 |
| ladder_A | 1 | 20261202 | horizon_reached | 100 | 33 | 0.1347 | 0.8197 | 0 |
| ladder_A | 1 | 20261203 | horizon_reached | 100 | 69 | 0.1438 | 0.8197 | 0 |
| ladder_A | 2 | 20261201 | horizon_reached | 364 | 359 | 0.2126 | 0.3424 | 0 |
| ladder_A | 2 | 20261202 | horizon_reached | 100 | 87 | 0.2112 | 0.09407 | 0 |
| ladder_A | 2 | 20261203 | horizon_reached | 240 | 240 | 0.2124 | 0.2258 | 0 |
| ladder_A | 4 | 20261201 | horizon_reached | 783 | 783 | 0.2564 | 0.08656 | 0 |
| ladder_B | 0.25 | 20261201 | horizon_reached | 100 | 4 | 0.03699 | 1 | 57472 |
| ladder_B | 0.5 | 20261201 | horizon_reached | 100 | 9 | 0.07643 | 1 | 88215 |
| ladder_B | 1 | 20261201 | population_stop | 100 | 1 | 0.1127 | 0.8197 | 125573 |
| ladder_B | 1 | 20261202 | horizon_reached | 100 | 15 | 0.1258 | 0.8197 | 96605 |
| ladder_B | 1 | 20261203 | horizon_reached | 100 | 19 | 0.1263 | 0.8197 | 179912 |
| ladder_B | 2 | 20261201 | horizon_reached | 146 | 146 | 0.2137 | 0.1373 | 2074620 |
| ladder_B | 2 | 20261202 | horizon_reached | 183 | 183 | 0.2255 | 0.1722 | 2802840 |
| ladder_B | 2 | 20261203 | horizon_reached | 347 | 344 | 0.2045 | 0.3264 | 9695650 |
| ladder_B | 4 | 20261201 | horizon_reached | 643 | 639 | 0.2516 | 0.07108 | 21443300 |

## Probe 1 60 um sink-isolation rows

| supply_mult | oxygen_mode | termination_cause | reached_time_h | peak_agents | final_agents | measured_mu_frac | oxygen_negative_excursion_events | wall_s |
|---|---|---|---|---|---|---|---|---|
| 1 | tissue_robin_healthy_vbf_sink0 | population_stop | 2.7 | 20 | 1 | 0.1933 | 0 | 1.68 |
| 2 | tissue_robin_healthy_vbf_sink0 | population_stop | 1.083 | 20 | 1 | 0.2815 | 0 | 0.67 |
| 1 | tissue_robin_healthy | population_stop | 4.433 | 20 | 1 | 0.18 | 225296 | 2.72 |
| 2 | tissue_robin_healthy | population_stop | 7.233 | 20 | 1 | 0.2905 | 672252 | 4.26 |

## Probe 2 rows

| carbon_boundary_conc_mol_m3 | dilution_per_h | horizon_h | stability_confirmation | termination_cause | final_agents | min_agents | max_agents | mu_over_D | dN_dt_last_6h | wall_s |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.0005 | 0.1 | 24 | 0 | horizon_reached | 28 | 27 | 120 | 0.7884 | -0.04178 | 61 |
| 0.0005 | 0.25 | 24 | 0 | horizon_reached | 2 | 2 | 120 | 0.3024 | -0.03486 | 52.3 |
| 0.0005 | 0.4 | 24 | 0 | population_stop | 1 | 1 | 120 | 0.2079 | none | 26.84 |
| 0.0005 | 0.6 | 24 | 0 | population_stop | 1 | 1 | 120 | 0.1392 | none | 15.98 |
| 0.001 | 0.1 | 24 | 0 | horizon_reached | 318 | 84 | 324 | 1.516 | 0.02629 | 64.13 |
| 0.001 | 0.25 | 24 | 0 | horizon_reached | 11 | 11 | 120 | 0.6451 | -0.03082 | 53.24 |
| 0.001 | 0.4 | 24 | 0 | population_stop | 1 | 1 | 120 | 0.4698 | none | 37.6 |
| 0.001 | 0.6 | 24 | 0 | population_stop | 1 | 1 | 120 | 0.2676 | none | 30.95 |
| 0.0025 | 0.1 | 24 | 0 | horizon_reached | 6008 | 105 | 6008 | 1.796 | 0.04978 | 240.2 |
| 0.0025 | 0.25 | 24 | 0 | horizon_reached | 690 | 84 | 733 | 1.263 | 0.03073 | 80.36 |
| 0.0025 | 0.4 | 24 | 0 | horizon_reached | 25 | 14 | 120 | 0.909 | -0.03435 | 54.64 |
| 0.0025 | 0.6 | 24 | 0 | population_stop | 1 | 1 | 120 | 0.624 | none | 47.06 |
| 0.005 | 0.1 | 24 | 0 | dysbiosis_guard | 10969 | 107 | 10969 | 1.742 | none | 336.2 |
| 0.005 | 0.25 | 24 | 0 | horizon_reached | 6525 | 92 | 6543 | 1.169 | 0.02614 | 300.3 |
| 0.005 | 0.4 | 24 | 0 | horizon_reached | 2673 | 80 | 2673 | 1.251 | 0.04447 | 111.2 |
| 0.005 | 0.6 | 24 | 0 | horizon_reached | 72 | 46 | 124 | 0.978 | 0.003633 | 57.01 |
| 0.001 | 0.1 | 72 | 1 | horizon_reached | 2084 | 84 | 2084 | 1.292 | 0.01331 | 314.5 |
| 0.0025 | 0.25 | 72 | 1 | horizon_reached | 4376 | 84 | 4376 | 1.068 | 0.006615 | 637.4 |
| 0.005 | 0.4 | 72 | 1 | dysbiosis_guard | 10135 | 80 | 10231 | 0.99 | none | 1257 |

## Probe 3 rows

| condition | region | occupancy_frac | patch_cells | pool_cells | mean_cfu_ml | log10_genome_equiv_per_g | left_over_right_ratio | stool_cfu_per_g | host_scale_warning | ledger_closed |
|---|---|---|---|---|---|---|---|---|---|---|
| baseline_locked | cecum | 0.0425 | 23 | 86 | 4188 | 3.622 | 0.04993 | 1.496e+06 | 0 | 1 |
| baseline_locked | transverse | 0.0125 | 6 | 39 | 1125 | 3.051 | 0.04993 | 1.496e+06 | 0 | 1 |
| baseline_locked | descending | 0.0025 | 1 | 15 | 186.2 | 2.27 | 0.04993 | 1.496e+06 | 0 | 1 |
| area_scaled_pool_exit | cecum | 0.04 | 23 | 114 | 4369 | 3.64 | 0.04239 | 1.688e+06 | 0 | 1 |
| area_scaled_pool_exit | transverse | 0.0075 | 4 | 33 | 759.1 | 2.88 | 0.04239 | 1.688e+06 | 0 | 1 |
| area_scaled_pool_exit | descending | 0.0025 | 1 | 15 | 185.2 | 2.268 | 0.04239 | 1.688e+06 | 0 | 1 |
| post_purge_baseline | cecum | 0.0275 | 18 | 46 | 3222 | 3.508 | 0.08363 | 1.296e+06 | 0 | 1 |
| post_purge_baseline | transverse | 0.01 | 5 | 34 | 922.4 | 2.965 | 0.08363 | 1.296e+06 | 0 | 1 |
| post_purge_baseline | descending | 0.0025 | 1 | 14 | 186.2 | 2.27 | 0.08363 | 1.296e+06 | 0 | 1 |

## Measurement definitions

- Probe 1 `measured_mu_frac` is the cell-time-weighted mean of per-minute console `mu_avg`, divided by `5e-4 /s`; the founder count at t=0 is included in `peak_agents` but not in the mu average. Console mu values carry the engine's three-significant-digit progress precision.
- Probe 2 `dN_dt_last_6h` is a least-squares slope of `log10(N)` over the final 6 h of that row's horizon, using per-minute console rows with N > 0. Times use the exact fixed step index because rounded console time strings lose precision after the first progress line. The oscillation diagnostics reported in the direct answer are the maximum absolute and RMS residuals around that fitted line. The practical-equilibrium reporting band is |slope| <= 0.001 log10/h (about 1.4% net change over 6 h) plus detrended max residual <= 0.01 log10 (about +/-2.3% in N); these are explicit readout criteria, not engine parameters.
- Probe 3 regional values are medians across five seeds of each seed's median over hourly terminal samples from 66 through 72 h. Following the exact PR-552 driver, the engine `total_time` is 259260 s (72 h plus one 60 s step), while the terminal extraction window ends at 259200 s exactly.
- `log10_genome_equiv_per_g` applies the PR-552 Lyra forward chain explicitly to the five-seed median `mean_cfu_ml`: cells/mL to CFU/mg at mucus density 1.0 g/mL, seven 16S operons per genome, mg-to-g scaling, then division by seven operons per genome. At density 1.0 the constants cancel numerically, but the full chain is retained for provenance. Transforming the median density keeps zero-density seeds inside the median instead of dropping them because log10(0) is undefined.
- `left_over_right_ratio` is the median across seeds of descending/cecum terminal median `mean_cfu_ml` within each seed.
- Probe 3 aggregation rows are condition-level medians across the five seeds, not independent seed rows; per-seed extraction records remain in the transient work tree during execution but are not the committed deliverable.

## Scope and reproducibility boundary

All generated live-engine JSONs passed `pin_and_validate_campaign_numerics` and explicit locked-physics pin validation. Non-live Layer-3 JSONs omit QSSA keys because the campaign numerics validator rejects them there. Transient HDF5 files were deleted immediately after extraction and are not committed.

The Probe-1 bonus is implemented as the minimal matched 2x2 factorial (two supply levels times two sink settings) because a two-run version cannot isolate supply from sink; this is a design correction to the internally inconsistent prompt text, not an additional physics arm. Its 60 um geometry follows the PR-552 spatial proxy grid, legacy founder placement, and distal length, while retaining the requested 12 h horizon and using per-minute console extraction.

The three non-baseline accessibility perturbations are reported as parser-blocked under the zero-C++ guardrail. No inert JSON keys were written and no accessibility sensitivity is inferred from the baseline preset. Consequently only 15 of the requested 30 Probe-3 seed runs are executable as honest JSON-only conditions; doubling the measured executable-subset wall time implies the full six-condition set cannot meet the prompt's sub-minute CPU bound on this VM even if the parser surface existed.
