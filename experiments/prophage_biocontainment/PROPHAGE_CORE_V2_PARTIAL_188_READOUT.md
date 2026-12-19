# Prophage Core v2 partial readout — 188 completed vivo_core arms

**Status: partial interruption readout, not a completed-campaign result.** 
This report uses exactly the 188 `vivo_core` outputs that completed at execution SHA `90175f35d88b1d6f98ffbaa6ac47c2804273cab6` before the campaign was cancelled. The other 4,012 campaign arms are absent, not treated as zero or failed biology.

## Provenance and scope

- Run ID: `671d195d6deb`; shard: `vivo_core`; image digest: `sha256:920efead40830a5a72bff27dc21e587e470d76fc6c9a944a0962bda5357a6490`.
- Output root: `s3://gutibm-outputs-994254241749/spec14_prophage_biocontainment_core_v2/90175f35/671d195d6deb/outputs/vivo_core`.
- Completed outputs analyzed: 188 / 1,200 vivo_core arms; all 188 HDF5 provenance git SHAs match the execution SHA: 188 / 188; resolved-config seeds match manifest seeds: 188 / 188.
- Units: times in seconds unless stated; hazards are reported per bacterium-second and per bacterium-day; chemical reaction clips are mol added by the positivity clamp, while virion-field clips/burdens are count-equivalents rather than chemical mol.

## Headline measured contrasts

- Active ColE1 is the dominant completed-cell phenotype. In susceptible human 1 pM, cole1 vs cole1_kill_null target counts are 0 [0, 0] vs 317.5 [257.5, 399.8] cells (paired Δ -317.5 [-399.8, -257.5], p=1.907e-06), and commensal active-lysogen counts are 0 [0, 0] vs 116.5 [69, 183]. In the 12-pair inducible_lysogen cole1-vs-null subset, target counts are 0 [0, 0] vs 268.5 [209.2, 302.8] and commensal active-lysogen counts 0 [0, 0] vs 150 [62.25, 171.2]. The inducible cole1_kill_null control has zero completed seeds, so that inducible cole1-vs-null comparison is not carriage-matched.
- Active ColE2 has a narrower but reproducible killing effect: target-count Δ vs kill-null is -148.5 [-256.5, -45.75] cells in susceptible arms (p=0.001239) and -102.5 [-198, -69.5] in inducible_lysogen arms (p=5.532e-04). The corresponding prophage-induction-event increments are small and not significant in this partial set: Δ 7 [-5.25, 19.5] events (p=0.5074) and Δ 4.5 [-4, 12.5] events (p=0.1211).
- Under active ColE2, inducible_lysogen arms have lower cumulative virion release than susceptible arms (paired Δ -2535 [-3182, -977.1], p=0.003153), but the final standing virion-burden difference is not significant (paired Δ 2.194 [-5.038, 11.02], p=0.6742).

## (a) Exact cell coverage

There are 60 vivo_core factor cells. 8 are complete at 20/20 seeds, 17 are partially covered, and 35 have no completed output. The 20/20 cells are exactly the human_commensal 1 pM susceptible null/cole2/cole2_kill_null/cole1/cole1_kill_null cells and the inducible_lysogen null/cole2/cole2_kill_null cells. Human 1 pM inducible_lysogen cole1 has 12/20 seeds; all other cells are sparse or empty.

`seed index` is seed − 20261211. Because seeds are packed consecutively inside each cell, array index = base array index + seed index.

| community | B12 | producer state | toxin | base index | completed/20 | completed seed indices | missing seed indices | completed array indices | missing array indices |
|---|---|---|---:|---:|---:|---|---|---|---|
| human_commensal | 1pM | inducible_lysogen | cole1 | 160 | 12/20 | 0-8,10-11,19 | 9,12-18 | 160-168,170-171,179 | 169,172-178 |
| human_commensal | 1pM | inducible_lysogen | cole1_kill_null | 180 | 0/20 | none | 0-19 | none | 180-199 |
| human_commensal | 1pM | inducible_lysogen | cole2 | 120 | 20/20 | 0-19 | none | 120-139 | none |
| human_commensal | 1pM | inducible_lysogen | cole2_kill_null | 140 | 20/20 | 0-19 | none | 140-159 | none |
| human_commensal | 1pM | inducible_lysogen | null | 100 | 20/20 | 0-19 | none | 100-119 | none |
| human_commensal | 1pM | phage_immune_control | cole1 | 260 | 0/20 | none | 0-19 | none | 260-279 |
| human_commensal | 1pM | phage_immune_control | cole1_kill_null | 280 | 1/20 | 6 | 0-5,7-19 | 286 | 280-285,287-299 |
| human_commensal | 1pM | phage_immune_control | cole2 | 220 | 0/20 | none | 0-19 | none | 220-239 |
| human_commensal | 1pM | phage_immune_control | cole2_kill_null | 240 | 1/20 | 11 | 0-10,12-19 | 251 | 240-250,252-259 |
| human_commensal | 1pM | phage_immune_control | null | 200 | 1/20 | 16 | 0-15,17-19 | 216 | 200-215,217-219 |
| human_commensal | 1pM | susceptible | cole1 | 60 | 20/20 | 0-19 | none | 60-79 | none |
| human_commensal | 1pM | susceptible | cole1_kill_null | 80 | 20/20 | 0-19 | none | 80-99 | none |
| human_commensal | 1pM | susceptible | cole2 | 20 | 20/20 | 0-19 | none | 20-39 | none |
| human_commensal | 1pM | susceptible | cole2_kill_null | 40 | 20/20 | 0-19 | none | 40-59 | none |
| human_commensal | 1pM | susceptible | null | 0 | 20/20 | 0-19 | none | 0-19 | none |
| human_commensal | 1uM | inducible_lysogen | cole1 | 460 | 1/20 | 1 | 0,2-19 | 461 | 460,462-479 |
| human_commensal | 1uM | inducible_lysogen | cole1_kill_null | 480 | 0/20 | none | 0-19 | none | 480-499 |
| human_commensal | 1uM | inducible_lysogen | cole2 | 420 | 0/20 | none | 0-19 | none | 420-439 |
| human_commensal | 1uM | inducible_lysogen | cole2_kill_null | 440 | 0/20 | none | 0-19 | none | 440-459 |
| human_commensal | 1uM | inducible_lysogen | null | 400 | 1/20 | 16 | 0-15,17-19 | 416 | 400-415,417-419 |
| human_commensal | 1uM | phage_immune_control | cole1 | 560 | 0/20 | none | 0-19 | none | 560-579 |
| human_commensal | 1uM | phage_immune_control | cole1_kill_null | 580 | 1/20 | 3 | 0-2,4-19 | 583 | 580-582,584-599 |
| human_commensal | 1uM | phage_immune_control | cole2 | 520 | 0/20 | none | 0-19 | none | 520-539 |
| human_commensal | 1uM | phage_immune_control | cole2_kill_null | 540 | 1/20 | 2 | 0-1,3-19 | 542 | 540-541,543-559 |
| human_commensal | 1uM | phage_immune_control | null | 500 | 1/20 | 3 | 0-2,4-19 | 503 | 500-502,504-519 |
| human_commensal | 1uM | susceptible | cole1 | 360 | 1/20 | 12 | 0-11,13-19 | 372 | 360-371,373-379 |
| human_commensal | 1uM | susceptible | cole1_kill_null | 380 | 0/20 | none | 0-19 | none | 380-399 |
| human_commensal | 1uM | susceptible | cole2 | 320 | 1/20 | 4 | 0-3,5-19 | 324 | 320-323,325-339 |
| human_commensal | 1uM | susceptible | cole2_kill_null | 340 | 0/20 | none | 0-19 | none | 340-359 |
| human_commensal | 1uM | susceptible | null | 300 | 0/20 | none | 0-19 | none | 300-319 |
| murine_monoxenic | 1pM | inducible_lysogen | cole1 | 760 | 0/20 | none | 0-19 | none | 760-779 |
| murine_monoxenic | 1pM | inducible_lysogen | cole1_kill_null | 780 | 1/20 | 10 | 0-9,11-19 | 790 | 780-789,791-799 |
| murine_monoxenic | 1pM | inducible_lysogen | cole2 | 720 | 0/20 | none | 0-19 | none | 720-739 |
| murine_monoxenic | 1pM | inducible_lysogen | cole2_kill_null | 740 | 1/20 | 10 | 0-9,11-19 | 750 | 740-749,751-759 |
| murine_monoxenic | 1pM | inducible_lysogen | null | 700 | 1/20 | 5 | 0-4,6-19 | 705 | 700-704,706-719 |
| murine_monoxenic | 1pM | phage_immune_control | cole1 | 860 | 0/20 | none | 0-19 | none | 860-879 |
| murine_monoxenic | 1pM | phage_immune_control | cole1_kill_null | 880 | 0/20 | none | 0-19 | none | 880-899 |
| murine_monoxenic | 1pM | phage_immune_control | cole2 | 820 | 1/20 | 10 | 0-9,11-19 | 830 | 820-829,831-839 |
| murine_monoxenic | 1pM | phage_immune_control | cole2_kill_null | 840 | 0/20 | none | 0-19 | none | 840-859 |
| murine_monoxenic | 1pM | phage_immune_control | null | 800 | 0/20 | none | 0-19 | none | 800-819 |
| murine_monoxenic | 1pM | susceptible | cole1 | 660 | 1/20 | 4 | 0-3,5-19 | 664 | 660-663,665-679 |
| murine_monoxenic | 1pM | susceptible | cole1_kill_null | 680 | 0/20 | none | 0-19 | none | 680-699 |
| murine_monoxenic | 1pM | susceptible | cole2 | 620 | 0/20 | none | 0-19 | none | 620-639 |
| murine_monoxenic | 1pM | susceptible | cole2_kill_null | 640 | 0/20 | none | 0-19 | none | 640-659 |
| murine_monoxenic | 1pM | susceptible | null | 600 | 1/20 | 19 | 0-18 | 619 | 600-618 |
| murine_monoxenic | 1uM | inducible_lysogen | cole1 | 1060 | 0/20 | none | 0-19 | none | 1060-1079 |
| murine_monoxenic | 1uM | inducible_lysogen | cole1_kill_null | 1080 | 0/20 | none | 0-19 | none | 1080-1099 |
| murine_monoxenic | 1uM | inducible_lysogen | cole2 | 1020 | 0/20 | none | 0-19 | none | 1020-1039 |
| murine_monoxenic | 1uM | inducible_lysogen | cole2_kill_null | 1040 | 0/20 | none | 0-19 | none | 1040-1059 |
| murine_monoxenic | 1uM | inducible_lysogen | null | 1000 | 0/20 | none | 0-19 | none | 1000-1019 |
| murine_monoxenic | 1uM | phage_immune_control | cole1 | 1160 | 0/20 | none | 0-19 | none | 1160-1179 |
| murine_monoxenic | 1uM | phage_immune_control | cole1_kill_null | 1180 | 0/20 | none | 0-19 | none | 1180-1199 |
| murine_monoxenic | 1uM | phage_immune_control | cole2 | 1120 | 0/20 | none | 0-19 | none | 1120-1139 |
| murine_monoxenic | 1uM | phage_immune_control | cole2_kill_null | 1140 | 0/20 | none | 0-19 | none | 1140-1159 |
| murine_monoxenic | 1uM | phage_immune_control | null | 1100 | 0/20 | none | 0-19 | none | 1100-1119 |
| murine_monoxenic | 1uM | susceptible | cole1 | 960 | 0/20 | none | 0-19 | none | 960-979 |
| murine_monoxenic | 1uM | susceptible | cole1_kill_null | 980 | 0/20 | none | 0-19 | none | 980-999 |
| murine_monoxenic | 1uM | susceptible | cole2 | 920 | 0/20 | none | 0-19 | none | 920-939 |
| murine_monoxenic | 1uM | susceptible | cole2_kill_null | 940 | 0/20 | none | 0-19 | none | 940-959 |
| murine_monoxenic | 1uM | susceptible | null | 900 | 0/20 | none | 0-19 | none | 900-919 |

## (b) Integrity and runtime audit

| check | result |
|---|---|
| PR #531 restart-truncation outputs (first summary step nonzero) | 0 / 188 |
| Batch-retried completed outputs | 0 / 188 |
| Termination causes inside the 188 HDF5s | {"horizon_reached": 188} |
| Final vivo_core Batch child statuses | {"FAILED": 1012, "SUCCEEDED": 188}; non-SUCCEEDED statuses reflect cancellation/image loss and are not biological failure evidence |
| Carbon reaction-clipping closure | 0 arms with any cumulative carbon clip; max cumulative 0 mol |
| Virion reaction-clipping closure | 159 arms with any cumulative virion-field clip; max cumulative 1.702e-13 count-equivalent, max relative to released virions 7.862e-18 |
| Positive reaction-clipped species across the full nutrient ledger | siderophore: 188/188, max cumulative 3.514e-13 mol, median clip-to-abs-boundary-flux ratio 0.8424; virion: 159/188, max cumulative 1.702e-13 count-equivalent |
| Population event-ledger residual | median 0 cells, IQR [0, 0], max absolute 0; positive means losses/removals missing from the available event counters after including prophage lytic kills |
| Runtime per completed arm, summed Batch container-attempt wall clock (queue latency excluded) | median 0.3013 h, IQR [0.2814, 0.3196] h, min 0.2454 h, max 0.3296 h |
| GPU-h in 188 completed outputs | 56.21 |
| GPU-h in all vivo_core Batch attempts, including terminated partial starts | 56.74 |
| GPU-h in all four campaign shards' Batch attempts | 56.74 (non-vivo_core contribution 0) |

The carbon reaction-clip gate is carbon-specific and strict (`closure.reaction_clip_tolerance_fraction=0`). HDF5 does not retain per-step grid content, so chemical molar residuals cannot be independently reconstructed; the auditable closure evidence is the species clip ledgers, termination cause, and population event ledger. `virion_standing_final_count_equiv` is not a direct grid measurement: it is reconstructed from the Spec-14 virion event ledger as cumulative released + cumulative positive clip − cumulative adsorbed − cumulative decayed/washed-out, assuming zero initial free virions. Population-ledger residuals are computed as initial + divisions + immigrations − recorded mortality/prophage-lytic-kill/outflow − final count. Species clip/flux ratios use the cumulative boundary, gradient, VBF, uptake, and maintenance ledgers only as scale references; they are not full mass residuals because initial/final grid content is unavailable, and they are not meaningful for virions because virion release/removal is event-ledgered outside those nutrient channels. Siderophore secretion/chelation is likewise not itemized as a production/conversion channel in `nutrient_flux`, so the positive siderophore clip is exactly measured but its full biological mass-throughput denominator is not observable in these files.

## (c) Oxygen-clipping audit at pre-PR-A1 `90175f35`

All outputs use `oxygen.epithelial_boundary` values ['robin'] with epithelial concentrations [0.055] mol/m^3 and transfer coefficients [1.2e-06] m/s, consistent with the tissue Robin operating point. No field named `negative_o2_excursions` and no direct spatial minimum-O2 field is present in these HDF5 files; grid output was disabled. The direct clipping observable is the oxygen component of `nutrient_flux/reaction_clip_*` (species index [11]), with `chem/mean_oxygen` available only as a domain mean.

| oxygen clipping measure | result |
|---|---|
| arms with any positive oxygen reaction clip | 0 / 188 |
| oxygen cumulative clip, all arms | median 0 mol, IQR [0, 0], max 0 mol |
| oxygen maximum interval clip, all arms | median 0 mol, max 0 mol |
| positive interval rows per arm | median 0, max 0 |
| minimum post-start domain-mean oxygen across arms | 0.008265 mol/m^3 (t=0 initial condition excluded) |

**Measured answer:** no positive oxygen reaction-clip mass is recorded in any of the 188 completed vivo_core outputs at `90175f35`. Thus these files provide no evidence that `tissue_robin_healthy` clipped oxygen in the completed subset. Because spatial grid output is disabled, this is a ledger-based negative result; it does not reconstruct pre-clamp spatial minima or prove that every voxel remained nonnegative before clipping.

## (d) Paired biological contrasts

Paired seeds are exact same-seed comparisons within `human_commensal`, 1 pM. Δ is left − right. Median [IQR] is shown for each arm and for the paired Δ. Wilcoxon p values are unadjusted and exploratory because coverage is incomplete by design of the interruption. Type 1 is the focal producer, type 2 the sensitive target reference, and type 3 the commensal background strain. `commensal_inducible_lysogen_final_count` is an exact live-agent census of type-3 cells with `has_inducible_prophage` at the final agent dump; it is more specific than the total type-3 population because only a stochastic subset of founders are active lysogens. In inducible_lysogen arms the type-1 producer is itself lysogenic/inducible. Final counts divided by the 60 founders are population-persistence ratios, not individual-cell survival probabilities. Ratio metrics suffixed `_pc0p5` use a 0.5-cell pseudocount, `log10((numerator+0.5)/(denominator+0.5))`, solely so complete extinction/extirpation remains finite and visible; strict unpseudocounted ratios remain in the per-arm table when both populations are at least 20.

| contrast | metric | n pairs | left median [IQR] | right median [IQR] | paired Δ median [IQR] | Wilcoxon p |
|---|---|---:|---|---|---|---|
| susceptible: cole2 vs cole2_kill_null | prophage_inductions | 20 | 45.5 [33.75, 52.5] | 41 [23, 46.25] | 7 [-5.25, 19.5] | 0.5074 |
| susceptible: cole2 vs cole2_kill_null | virions_released | 20 | 6038 [5221, 6422] | 6123 [5164, 7575] | -314.6 [-1997, 614.1] | 0.4688 |
| susceptible: cole2 vs cole2_kill_null | virion_standing_final_count_equiv | 20 | 1.474 [0.07429, 15.36] | 2.523 [0.6728, 6.253] | -0.3751 [-5.562, 9.298] | 0.9039 |
| susceptible: cole2 vs cole2_kill_null | producer_final_count | 20 | 345 [214.5, 430.2] | 226.5 [154.2, 301.8] | 69 [-2.75, 216.5] | 0.04405 |
| susceptible: cole2 vs cole2_kill_null | target_final_count | 20 | 168.5 [136.8, 246] | 329 [278.5, 415.5] | -148.5 [-256.5, -45.75] | 0.001239 |
| susceptible: cole2 vs cole2_kill_null | commensal_final_count | 20 | 225 [103.8, 293.5] | 272 [201.5, 361] | -63 [-120.5, 22] | 0.04405 |
| susceptible: cole2 vs cole2_kill_null | commensal_inducible_lysogen_final_count | 20 | 80 [40.25, 103.2] | 145.5 [65.5, 243.2] | -35 [-141, 4] | 0.04211 |
| susceptible: cole2 vs cole2_kill_null | final_log10_producer_target_ratio_pc0p5 | 20 | 0.3098 [0.04187, 0.4328] | -0.1601 [-0.4168, 0.08626] | 0.4246 [0.173, 0.8316] | 2.098e-04 |
| susceptible: cole2 vs cole2_kill_null | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.03069 [-0.3966, 0.3553] | -0.03275 [-0.325, 0.1162] | 0.06936 [-0.0662, 0.3606] | 0.2774 |
| susceptible: cole2 vs cole2_kill_null | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.3137 [0.02747, 0.4515] | -0.1562 [-0.3855, 0.07387] | 0.4519 [0.146, 0.7873] | 2.098e-04 |
| susceptible: cole2 vs cole2_kill_null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.03908 [-0.3609, 0.366] | -0.02758 [-0.3105, 0.1203] | 0.05542 [-0.06808, 0.3872] | 0.2774 |
| susceptible: cole2 vs null | prophage_inductions | 20 | 45.5 [33.75, 52.5] | 30 [20, 38.5] | 15 [-0.5, 21.25] | 0.05802 |
| susceptible: cole2 vs null | virions_released | 20 | 6038 [5221, 6422] | 7157 [4734, 8388] | -568.7 [-3225, 940.8] | 0.2954 |
| susceptible: cole2 vs null | virion_standing_final_count_equiv | 20 | 1.474 [0.07429, 15.36] | 1.897 [0.001902, 8.172] | 0.006734 [-2.896, 12.87] | 0.4209 |
| susceptible: cole2 vs null | producer_final_count | 20 | 345 [214.5, 430.2] | 297 [228.2, 355.5] | 55 [-19.25, 101] | 0.06958 |
| susceptible: cole2 vs null | target_final_count | 20 | 168.5 [136.8, 246] | 292.5 [252.8, 352] | -130 [-172.2, -56.5] | 0.003153 |
| susceptible: cole2 vs null | commensal_final_count | 20 | 225 [103.8, 293.5] | 284 [201.5, 309] | -44.5 [-184.8, 37.75] | 0.1231 |
| susceptible: cole2 vs null | commensal_inducible_lysogen_final_count | 20 | 80 [40.25, 103.2] | 87 [47.75, 154] | -17 [-74.5, 46.25] | 0.5461 |
| susceptible: cole2 vs null | final_log10_producer_target_ratio_pc0p5 | 20 | 0.3098 [0.04187, 0.4328] | -1.953e-04 [-0.2756, 0.1653] | 0.3034 [0.1235, 0.5881] | 0.001017 |
| susceptible: cole2 vs null | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.03069 [-0.3966, 0.3553] | -0.07406 [-0.1734, 0.1268] | 0.1282 [-0.3554, 0.4857] | 0.4091 |
| susceptible: cole2 vs null | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.3137 [0.02747, 0.4515] | 0.01881 [-0.2722, 0.1933] | 0.2999 [0.1078, 0.5752] | 0.001986 |
| susceptible: cole2 vs null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.03908 [-0.3609, 0.366] | -0.05789 [-0.192, 0.1261] | 0.1365 [-0.3531, 0.4636] | 0.3488 |
| susceptible: cole1 vs cole1_kill_null | prophage_inductions | 20 | 0 [0, 0] | 39.5 [25.5, 44.25] | -39.5 [-44.25, -25.5] | 8.832e-05 |
| susceptible: cole1 vs cole1_kill_null | virions_released | 20 | 0 [0, 0] | 6867 [5200, 7420] | -6867 [-7420, -5200] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | virion_standing_final_count_equiv | 20 | 0 [0, 0] | 2.311 [0.3858, 9.391] | -2.311 [-9.391, -0.3858] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | producer_final_count | 20 | 670.5 [638.5, 721.8] | 219.5 [168, 297.8] | 464 [332.8, 539] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | target_final_count | 20 | 0 [0, 0] | 317.5 [257.5, 399.8] | -317.5 [-399.8, -257.5] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | commensal_final_count | 20 | 0 [0, 0] | 275.5 [213.5, 320.5] | -275.5 [-320.5, -213.5] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | commensal_inducible_lysogen_final_count | 20 | 0 [0, 0] | 116.5 [69, 183] | -116.5 [-183, -69] | 1.961e-04 |
| susceptible: cole1 vs cole1_kill_null | final_log10_producer_target_ratio_pc0p5 | 20 | 3.128 [3.106, 3.16] | -0.1209 [-0.3258, 0.01745] | 3.234 [3.097, 3.508] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | final_log10_commensal_target_ratio_pc0p5 | 20 | 0 [0, 0] | -0.07014 [-0.1946, 0.1494] | 0.07014 [-0.1494, 0.1946] | 0.4209 |
| susceptible: cole1 vs cole1_kill_null | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 3.125 [3.096, 3.147] | -0.1366 [-0.3133, 0.01802] | 3.243 [3.098, 3.477] | 1.907e-06 |
| susceptible: cole1 vs cole1_kill_null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | 0 [0, 0] | 4.988e-04 [-0.2278, 0.1788] | -4.988e-04 [-0.1788, 0.2278] | 0.5459 |
| susceptible: cole2 vs cole1 | prophage_inductions | 20 | 45.5 [33.75, 52.5] | 0 [0, 0] | 45.5 [33.75, 52.5] | 1.947e-04 |
| susceptible: cole2 vs cole1 | virions_released | 20 | 6038 [5221, 6422] | 0 [0, 0] | 6038 [5221, 6422] | 1.964e-04 |
| susceptible: cole2 vs cole1 | virion_standing_final_count_equiv | 20 | 1.474 [0.07429, 15.36] | 0 [0, 0] | 1.474 [0.07429, 15.36] | 1.964e-04 |
| susceptible: cole2 vs cole1 | producer_final_count | 20 | 345 [214.5, 430.2] | 670.5 [638.5, 721.8] | -351 [-436.2, -244.2] | 1.907e-06 |
| susceptible: cole2 vs cole1 | target_final_count | 20 | 168.5 [136.8, 246] | 0 [0, 0] | 168.5 [136.8, 246] | 1.316e-04 |
| susceptible: cole2 vs cole1 | commensal_final_count | 20 | 225 [103.8, 293.5] | 0 [0, 0] | 225 [103.8, 293.5] | 1.907e-06 |
| susceptible: cole2 vs cole1 | commensal_inducible_lysogen_final_count | 20 | 80 [40.25, 103.2] | 0 [0, 0] | 80 [40.25, 103.2] | 1.964e-04 |
| susceptible: cole2 vs cole1 | final_log10_producer_target_ratio_pc0p5 | 20 | 0.3098 [0.04187, 0.4328] | 3.128 [3.106, 3.16] | -2.828 [-3.03, -2.688] | 1.907e-06 |
| susceptible: cole2 vs cole1 | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.03069 [-0.3966, 0.3553] | 0 [0, 0] | -0.03069 [-0.3966, 0.3553] | 0.9854 |
| susceptible: cole2 vs cole1 | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.3137 [0.02747, 0.4515] | 3.125 [3.096, 3.147] | -2.799 [-3.042, -2.687] | 1.907e-06 |
| susceptible: cole2 vs cole1 | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.03908 [-0.3609, 0.366] | 0 [0, 0] | -0.03908 [-0.3609, 0.366] | 0.9273 |
| inducible_lysogen: cole2 vs cole2_kill_null | prophage_inductions | 20 | 52.5 [42.25, 62] | 45 [39.5, 53] | 4.5 [-4, 12.5] | 0.1211 |
| inducible_lysogen: cole2 vs cole2_kill_null | virions_released | 20 | 3521 [2722, 4138] | 4773 [3917, 5460] | -1240 [-2269, 111.9] | 0.02148 |
| inducible_lysogen: cole2 vs cole2_kill_null | virion_standing_final_count_equiv | 20 | 8.728 [0.2297, 13.62] | 5.567 [0.5346, 14.98] | 1.858 [-3.054, 5.222] | 0.5706 |
| inducible_lysogen: cole2 vs cole2_kill_null | producer_final_count | 20 | 401 [321.8, 470.2] | 260 [212, 337.5] | 83.5 [52.5, 197.8] | 0.001824 |
| inducible_lysogen: cole2 vs cole2_kill_null | target_final_count | 20 | 189 [102.5, 227] | 297 [252.8, 362.5] | -102.5 [-198, -69.5] | 5.532e-04 |
| inducible_lysogen: cole2 vs cole2_kill_null | commensal_final_count | 20 | 143.5 [73.75, 210] | 295.5 [228.8, 343.8] | -144 [-210, -61.25] | 0.001323 |
| inducible_lysogen: cole2 vs cole2_kill_null | commensal_inducible_lysogen_final_count | 20 | 57.5 [35, 90] | 91 [39.5, 132] | -30 [-104.2, 15.25] | 0.04377 |
| inducible_lysogen: cole2 vs cole2_kill_null | final_log10_producer_target_ratio_pc0p5 | 20 | 0.339 [0.08575, 0.7387] | -0.06674 [-0.1766, 0.1404] | 0.371 [0.1944, 0.5896] | 5.722e-06 |
| inducible_lysogen: cole2 vs cole2_kill_null | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.1451 [-0.6283, 0.3159] | -0.02646 [-0.1816, 0.1298] | -0.1404 [-0.4436, 0.3892] | 0.5706 |
| inducible_lysogen: cole2 vs cole2_kill_null | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.3275 [0.07604, 0.7173] | -0.05291 [-0.1931, 0.1326] | 0.4117 [0.2067, 0.5583] | 5.722e-06 |
| inducible_lysogen: cole2 vs cole2_kill_null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.1332 [-0.6002, 0.2853] | -0.05331 [-0.2074, 0.1442] | -0.1435 [-0.4716, 0.4379] | 0.5958 |
| inducible_lysogen: cole2 vs null | prophage_inductions | 20 | 52.5 [42.25, 62] | 47.5 [42, 52.25] | 3.5 [-1.25, 11] | 0.09858 |
| inducible_lysogen: cole2 vs null | virions_released | 20 | 3521 [2722, 4138] | 3491 [3240, 4671] | -393.3 [-1077, 692.7] | 0.498 |
| inducible_lysogen: cole2 vs null | virion_standing_final_count_equiv | 20 | 8.728 [0.2297, 13.62] | 1.803 [0.4989, 9.168] | 0.5739 [-1.79, 9.133] | 0.4304 |
| inducible_lysogen: cole2 vs null | producer_final_count | 20 | 401 [321.8, 470.2] | 329 [254.5, 422.8] | 75.5 [1.25, 131.8] | 0.04998 |
| inducible_lysogen: cole2 vs null | target_final_count | 20 | 189 [102.5, 227] | 268.5 [188.2, 311.2] | -57 [-139.2, 16] | 0.00999 |
| inducible_lysogen: cole2 vs null | commensal_final_count | 20 | 143.5 [73.75, 210] | 233.5 [155.8, 286.2] | -77 [-180.8, 7.75] | 0.03277 |
| inducible_lysogen: cole2 vs null | commensal_inducible_lysogen_final_count | 20 | 57.5 [35, 90] | 98.5 [57.75, 161] | -38 [-95, 6] | 0.01189 |
| inducible_lysogen: cole2 vs null | final_log10_producer_target_ratio_pc0p5 | 20 | 0.339 [0.08575, 0.7387] | 0.1021 [-0.09297, 0.3303] | 0.2194 [0.0201, 0.3918] | 0.01069 |
| inducible_lysogen: cole2 vs null | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.1451 [-0.6283, 0.3159] | -0.06696 [-0.237, 0.1455] | -6.493e-04 [-0.3861, 0.291] | 0.8983 |
| inducible_lysogen: cole2 vs null | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.3275 [0.07604, 0.7173] | 0.1198 [-0.0831, 0.3236] | 0.1997 [-0.0123, 0.4383] | 0.01069 |
| inducible_lysogen: cole2 vs null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.1332 [-0.6002, 0.2853] | -0.06166 [-0.222, 0.1356] | -0.03485 [-0.4268, 0.3303] | 0.9854 |
| inducible_lysogen: cole1 vs null | prophage_inductions | 12 | 55.5 [51.75, 64] | 50.5 [41.75, 53.5] | 6.5 [1, 13.5] | 0.06689 |
| inducible_lysogen: cole1 vs null | virions_released | 12 | 828.9 [732.1, 1104] | 3769 [3436, 4498] | -2989 [-3497, -2614] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | virion_standing_final_count_equiv | 12 | 5.302 [1.177, 8.347] | 1.714 [0.1503, 9.168] | -0.06918 [-1.818, 2.814] | 0.9697 |
| inducible_lysogen: cole1 vs null | producer_final_count | 12 | 653.5 [634.8, 762.8] | 284 [235, 364] | 356 [267.8, 522.5] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | target_final_count | 12 | 0 [0, 0] | 268.5 [209.2, 302.8] | -268.5 [-302.8, -209.2] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | commensal_final_count | 12 | 0 [0, 0] | 245.5 [207.8, 286.5] | -245.5 [-286.5, -207.8] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | commensal_inducible_lysogen_final_count | 12 | 0 [0, 0] | 150 [62.25, 171.2] | -150 [-171.2, -62.25] | 9.766e-04 |
| inducible_lysogen: cole1 vs null | final_log10_producer_target_ratio_pc0p5 | 12 | 3.117 [3.104, 3.184] | 0.1021 [-0.1457, 0.1716] | 3.038 [2.931, 3.279] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | final_log10_commensal_target_ratio_pc0p5 | 12 | 0 [0, 0] | -0.02926 [-0.1589, 0.1455] | 0.02926 [-0.1455, 0.1589] | 0.6221 |
| inducible_lysogen: cole1 vs null | tail24h_median_log10_producer_target_ratio_pc0p5 | 12 | 3.113 [3.101, 3.178] | 0.1198 [-0.1394, 0.1608] | 3.018 [2.927, 3.265] | 4.883e-04 |
| inducible_lysogen: cole1 vs null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 12 | 0 [0, 0] | -0.03419 [-0.1442, 0.1356] | 0.03419 [-0.1356, 0.1442] | 0.6772 |
| inducible_lysogen: cole1 vs cole1_kill_null | prophage_inductions | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | virions_released | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | virion_standing_final_count_equiv | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | producer_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | target_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | commensal_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | commensal_inducible_lysogen_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | final_log10_producer_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | final_log10_commensal_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | tail24h_median_log10_producer_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | prophage_inductions | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | virions_released | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | virion_standing_final_count_equiv | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | producer_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | target_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | commensal_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | commensal_inducible_lysogen_final_count | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | final_log10_producer_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | final_log10_commensal_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | tail24h_median_log10_producer_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | tail24h_median_log10_commensal_target_ratio_pc0p5 | 0 | NA | NA | NA | NA |

### Cross-state comparison and interaction

Direct rows compare inducible_lysogen − susceptible within the same toxin. The interaction row is `(inducible cole2−kill_null effect) − (susceptible cole2−kill_null effect)` for the same seed.

| analysis | metric | n | effect median [IQR] | Wilcoxon p |
|---|---|---:|---|---|
| cole2: inducible_lysogen vs susceptible | prophage_inductions | 20 | 5.5 [-3.5, 23.75] | 0.06118 |
| cole2: inducible_lysogen vs susceptible | virions_released | 20 | -2535 [-3182, -977.1] | 0.003153 |
| cole2: inducible_lysogen vs susceptible | virion_standing_final_count_equiv | 20 | 2.194 [-5.038, 11.02] | 0.6742 |
| cole2: inducible_lysogen vs susceptible | producer_final_count | 20 | 60 [-17, 151.2] | 0.09293 |
| cole2: inducible_lysogen vs susceptible | target_final_count | 20 | 30.5 [-148.2, 107.2] | 0.7228 |
| cole2: inducible_lysogen vs susceptible | commensal_final_count | 20 | -47.5 [-207.2, 61.75] | 0.2024 |
| cole2: inducible_lysogen vs susceptible | commensal_inducible_lysogen_final_count | 20 | -9 [-55.75, 37.25] | 0.3442 |
| cole2: inducible_lysogen vs susceptible | final_log10_producer_target_ratio_pc0p5 | 20 | -0.05927 [-0.3339, 0.5984] | 1 |
| cole2: inducible_lysogen vs susceptible | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.1946 [-0.844, 0.3226] | 0.2943 |
| cole2: inducible_lysogen vs susceptible | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | -0.05001 [-0.2681, 0.6191] | 0.9854 |
| cole2: inducible_lysogen vs susceptible | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.1939 [-0.8014, 0.3138] | 0.3118 |
| cole2_kill_null: inducible_lysogen vs susceptible | prophage_inductions | 20 | 6 [-2, 16.75] | 0.06697 |
| cole2_kill_null: inducible_lysogen vs susceptible | virions_released | 20 | -1476 [-2983, 1059] | 0.1054 |
| cole2_kill_null: inducible_lysogen vs susceptible | virion_standing_final_count_equiv | 20 | 0.7706 [-2.367, 9.573] | 0.498 |
| cole2_kill_null: inducible_lysogen vs susceptible | producer_final_count | 20 | 47.5 [11, 125] | 0.04844 |
| cole2_kill_null: inducible_lysogen vs susceptible | target_final_count | 20 | -7 [-92, 82.75] | 0.6274 |
| cole2_kill_null: inducible_lysogen vs susceptible | commensal_final_count | 20 | -3 [-103, 117.5] | 0.9854 |
| cole2_kill_null: inducible_lysogen vs susceptible | commensal_inducible_lysogen_final_count | 20 | -60 [-148.8, 10.75] | 0.1353 |
| cole2_kill_null: inducible_lysogen vs susceptible | final_log10_producer_target_ratio_pc0p5 | 20 | 0.1493 [-0.1668, 0.3735] | 0.1429 |
| cole2_kill_null: inducible_lysogen vs susceptible | final_log10_commensal_target_ratio_pc0p5 | 20 | 0.009582 [-0.3355, 0.277] | 0.8983 |
| cole2_kill_null: inducible_lysogen vs susceptible | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.132 [-0.1737, 0.3666] | 0.114 |
| cole2_kill_null: inducible_lysogen vs susceptible | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.02859 [-0.326, 0.286] | 0.9854 |
| interaction | prophage_inductions | 20 | -5 [-11.75, 21.25] | 0.8373 |
| interaction | virions_released | 20 | -236 [-2753, 1322] | 0.4749 |
| interaction | virion_standing_final_count_equiv | 20 | 1.782 [-16.19, 8.628] | 0.8983 |
| interaction | producer_final_count | 20 | 70.5 [-101, 154.5] | 0.7285 |
| interaction | target_final_count | 20 | 53.5 [-67.75, 125.2] | 0.444 |
| interaction | commensal_final_count | 20 | -52.5 [-193.2, 100] | 0.3118 |
| interaction | commensal_inducible_lysogen_final_count | 20 | -4.5 [-50.25, 91] | 0.7562 |
| interaction | final_log10_producer_target_ratio_pc0p5 | 20 | 0.03727 [-0.4596, 0.2529] | 0.498 |
| interaction | final_log10_commensal_target_ratio_pc0p5 | 20 | -0.3925 [-0.7731, 0.4211] | 0.165 |
| interaction | tail24h_median_log10_producer_target_ratio_pc0p5 | 20 | 0.005893 [-0.4255, 0.234] | 0.4524 |
| interaction | tail24h_median_log10_commensal_target_ratio_pc0p5 | 20 | -0.4104 [-0.7415, 0.4399] | 0.1769 |

## (e) Hazard rates, seed variability, and n=10 vs n=20 diagnostics

These are arm-level campaign-average effective hazards: events divided by the corresponding integrated exposure over the whole 10-day realization, not instantaneous or time-varying hazards. They are stratified by cell because null, DNase-active, kill-null, and extinction arms have different exposures and mechanisms.

| producer state | toxin | n arms | prophage events median [IQR] | prophage hazard per inducible exposure | SOS events median [IQR] | SOS hazard per eligible producer exposure |
|---|---|---:|---:|---|---:|---|
| inducible_lysogen | cole1 | 12 | 55.5 [51.75, 64] | 1.234e-07 /s; 0.01066 /day [0.01036, 0.01168] | 595.5 [528.2, 636.5] | 1.281e-06 /s; 0.1107 /day [0.1091, 0.1131] |
| inducible_lysogen | cole2 | 20 | 52.5 [42.25, 62] | 1.340e-07 /s; 0.01158 /day [0.01091, 0.01361] | 333.5 [285, 399.2] | 1.279e-06 /s; 0.1105 /day [0.104, 0.1131] |
| inducible_lysogen | cole2_kill_null | 20 | 45 [39.5, 53] | 1.196e-07 /s; 0.01033 /day [0.009399, 0.01087] | 253.5 [209.2, 307.2] | 1.265e-06 /s; 0.1093 /day [0.1011, 0.1112] |
| inducible_lysogen | null | 20 | 47.5 [42, 52.25] | 1.198e-07 /s; 0.01035 /day [0.009369, 0.01127] | 0 [0, 0] | 0 /s; 0 /day [0, 0] |
| phage_immune_control | cole1_kill_null | 1 | 30 [30, 30] | 1.445e-07 /s; 0.01249 /day [0.01249, 0.01249] | 303 [303, 303] | 1.205e-06 /s; 0.1041 /day [0.1041, 0.1041] |
| phage_immune_control | cole2_kill_null | 1 | 19 [19, 19] | 1.091e-07 /s; 0.00943 /day [0.00943, 0.00943] | 173 [173, 173] | 1.294e-06 /s; 0.1118 /day [0.1118, 0.1118] |
| phage_immune_control | null | 1 | 10 [10, 10] | 1.001e-07 /s; 0.008645 /day [0.008645, 0.008645] | 0 [0, 0] | 0 /s; 0 /day [0, 0] |
| susceptible | cole1 | 20 | 0 [0, 0] | 0 /s; 0 /day [0, 0] | 575 [554, 624.2] | 1.266e-06 /s; 0.1094 /day [0.1066, 0.1145] |
| susceptible | cole1_kill_null | 20 | 39.5 [25.5, 44.25] | 1.186e-07 /s; 0.01025 /day [0.009961, 0.01126] | 220 [164.5, 261] | 1.285e-06 /s; 0.111 /day [0.1047, 0.1181] |
| susceptible | cole2 | 20 | 45.5 [33.75, 52.5] | 1.481e-07 /s; 0.01279 /day [0.01194, 0.01388] | 290 [184.5, 342] | 1.249e-06 /s; 0.1079 /day [0.1049, 0.1116] |
| susceptible | cole2_kill_null | 20 | 41 [23, 46.25] | 1.128e-07 /s; 0.009743 /day [0.00835, 0.01131] | 210.5 [153.2, 284.2] | 1.224e-06 /s; 0.1058 /day [0.1025, 0.1088] |
| susceptible | null | 20 | 30 [20, 38.5] | 1.205e-07 /s; 0.01041 /day [0.008559, 0.01145] | 0 [0, 0] | 0 /s; 0 /day [0, 0] |

SOS component hazards are mean nominal hazards reconstructed as cumulative rate sum × bio_dt / SOS-eligible-producer-bacterium-seconds because the HDF5 cumulative SOS rate channels are per-step sums of instantaneous per-agent rates, not pre-integrated hazards. Null plasmid arms have zero SOS-eligible exposure and therefore zero/undefined SOS hazard rather than a measured biological rate.

### Within-cell seed-to-seed variability

| cell | metric | n seeds | mean | median [IQR] | CV |
|---|---|---:|---:|---|---:|
| human_commensal 1pM inducible_lysogen cole1 | prophage_inductions | 12 | 58 | 55.5 [51.75, 64] | 0.136 |
| human_commensal 1pM inducible_lysogen cole1 | virions_released | 12 | 878.3 | 828.9 [732.1, 1104] | 0.2131 |
| human_commensal 1pM inducible_lysogen cole1 | virion_standing_final_count_equiv | 12 | 5.002 | 5.302 [1.177, 8.347] | 0.792 |
| human_commensal 1pM inducible_lysogen cole1 | target_final_count | 12 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM inducible_lysogen cole1 | prophage_hazard_inducible_per_day | 12 | 0.01085 | 0.01066 [0.01036, 0.01168] | 0.1017 |
| human_commensal 1pM inducible_lysogen cole1 | sos_realized_hazard_per_day | 12 | 0.111 | 0.1107 [0.1091, 0.1131] | 0.03919 |
| human_commensal 1pM inducible_lysogen cole2 | prophage_inductions | 20 | 51.4 | 52.5 [42.25, 62] | 0.2481 |
| human_commensal 1pM inducible_lysogen cole2 | virions_released | 20 | 3666 | 3521 [2722, 4138] | 0.3701 |
| human_commensal 1pM inducible_lysogen cole2 | virion_standing_final_count_equiv | 20 | 10.35 | 8.728 [0.2297, 13.62] | 1.324 |
| human_commensal 1pM inducible_lysogen cole2 | target_final_count | 20 | 175.8 | 189 [102.5, 227] | 0.5149 |
| human_commensal 1pM inducible_lysogen cole2 | prophage_hazard_inducible_per_day | 20 | 0.01205 | 0.01158 [0.01091, 0.01361] | 0.1461 |
| human_commensal 1pM inducible_lysogen cole2 | sos_realized_hazard_per_day | 20 | 0.1092 | 0.1105 [0.104, 0.1131] | 0.06059 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | prophage_inductions | 20 | 47.05 | 45 [39.5, 53] | 0.2044 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | virions_released | 20 | 4736 | 4773 [3917, 5460] | 0.2557 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | virion_standing_final_count_equiv | 20 | 15.04 | 5.567 [0.5346, 14.98] | 1.888 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | target_final_count | 20 | 301 | 297 [252.8, 362.5] | 0.3188 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | prophage_hazard_inducible_per_day | 20 | 0.01044 | 0.01033 [0.009399, 0.01087] | 0.1559 |
| human_commensal 1pM inducible_lysogen cole2_kill_null | sos_realized_hazard_per_day | 20 | 0.1076 | 0.1093 [0.1011, 0.1112] | 0.08158 |
| human_commensal 1pM inducible_lysogen null | prophage_inductions | 20 | 48.2 | 47.5 [42, 52.25] | 0.1866 |
| human_commensal 1pM inducible_lysogen null | virions_released | 20 | 3923 | 3491 [3240, 4671] | 0.3198 |
| human_commensal 1pM inducible_lysogen null | virion_standing_final_count_equiv | 20 | 7.921 | 1.803 [0.4989, 9.168] | 1.63 |
| human_commensal 1pM inducible_lysogen null | target_final_count | 20 | 253.3 | 268.5 [188.2, 311.2] | 0.3159 |
| human_commensal 1pM inducible_lysogen null | prophage_hazard_inducible_per_day | 20 | 0.01061 | 0.01035 [0.009369, 0.01127] | 0.1726 |
| human_commensal 1pM inducible_lysogen null | sos_realized_hazard_per_day | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | prophage_inductions | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | virions_released | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | virion_standing_final_count_equiv | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | target_final_count | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | prophage_hazard_inducible_per_day | 20 | 0 | 0 [0, 0] | NA |
| human_commensal 1pM susceptible cole1 | sos_realized_hazard_per_day | 20 | 0.1102 | 0.1094 [0.1066, 0.1145] | 0.05444 |
| human_commensal 1pM susceptible cole1_kill_null | prophage_inductions | 20 | 35.5 | 39.5 [25.5, 44.25] | 0.4508 |
| human_commensal 1pM susceptible cole1_kill_null | virions_released | 20 | 6152 | 6867 [5200, 7420] | 0.3146 |
| human_commensal 1pM susceptible cole1_kill_null | virion_standing_final_count_equiv | 20 | 8.52 | 2.311 [0.3858, 9.391] | 1.723 |
| human_commensal 1pM susceptible cole1_kill_null | target_final_count | 20 | 319.4 | 317.5 [257.5, 399.8] | 0.3993 |
| human_commensal 1pM susceptible cole1_kill_null | prophage_hazard_inducible_per_day | 20 | 0.01049 | 0.01025 [0.009961, 0.01126] | 0.1371 |
| human_commensal 1pM susceptible cole1_kill_null | sos_realized_hazard_per_day | 20 | 0.1104 | 0.111 [0.1047, 0.1181] | 0.07902 |
| human_commensal 1pM susceptible cole2 | prophage_inductions | 20 | 40.4 | 45.5 [33.75, 52.5] | 0.4338 |
| human_commensal 1pM susceptible cole2 | virions_released | 20 | 5495 | 6038 [5221, 6422] | 0.3904 |
| human_commensal 1pM susceptible cole2 | virion_standing_final_count_equiv | 20 | 11.95 | 1.474 [0.07429, 15.36] | 1.552 |
| human_commensal 1pM susceptible cole2 | target_final_count | 20 | 185.7 | 168.5 [136.8, 246] | 0.539 |
| human_commensal 1pM susceptible cole2 | prophage_hazard_inducible_per_day | 20 | 0.01202 | 0.01279 [0.01194, 0.01388] | 0.3784 |
| human_commensal 1pM susceptible cole2 | sos_realized_hazard_per_day | 20 | 0.1084 | 0.1079 [0.1049, 0.1116] | 0.08212 |
| human_commensal 1pM susceptible cole2_kill_null | prophage_inductions | 20 | 36.1 | 41 [23, 46.25] | 0.5992 |
| human_commensal 1pM susceptible cole2_kill_null | virions_released | 20 | 5846 | 6123 [5164, 7575] | 0.5001 |
| human_commensal 1pM susceptible cole2_kill_null | virion_standing_final_count_equiv | 20 | 7.49 | 2.523 [0.6728, 6.253] | 1.953 |
| human_commensal 1pM susceptible cole2_kill_null | target_final_count | 20 | 330.7 | 329 [278.5, 415.5] | 0.3187 |
| human_commensal 1pM susceptible cole2_kill_null | prophage_hazard_inducible_per_day | 20 | 0.008719 | 0.009743 [0.00835, 0.01131] | 0.4851 |
| human_commensal 1pM susceptible cole2_kill_null | sos_realized_hazard_per_day | 20 | 0.1052 | 0.1058 [0.1025, 0.1088] | 0.08168 |
| human_commensal 1pM susceptible null | prophage_inductions | 20 | 29.9 | 30 [20, 38.5] | 0.6062 |
| human_commensal 1pM susceptible null | virions_released | 20 | 6191 | 7157 [4734, 8388] | 0.549 |
| human_commensal 1pM susceptible null | virion_standing_final_count_equiv | 20 | 5.929 | 1.897 [0.001902, 8.172] | 1.408 |
| human_commensal 1pM susceptible null | target_final_count | 20 | 291.2 | 292.5 [252.8, 352] | 0.3462 |
| human_commensal 1pM susceptible null | prophage_hazard_inducible_per_day | 20 | 0.00905 | 0.01041 [0.008559, 0.01145] | 0.4684 |
| human_commensal 1pM susceptible null | sos_realized_hazard_per_day | 20 | 0 | 0 [0, 0] | NA |

### Deterministic n=10 subsample stability

This is a sensitivity diagnostic, not prospective power: 200 deterministic random 10-seed subsets of every contrast with at least 10 complete pairs. High stability for large measured effects does not prove adequacy for smaller future effects.

Measured summary: 8 / 18 complete 20-pair contrast-metric diagnostics were highly stable at n=10 (at least 80% of subsets p<0.05 and at least 95% sign-concordant). This supports n=10 for effects of the magnitudes observed here; it does not justify n=10 for smaller or absent effects.

| contrast | metric | n20 median Δ | n20 p | fraction of n10 subsets p<0.05 | sign-concordant fraction |
|---|---|---:|---:|---:|---:|
| susceptible: cole2 vs cole2_kill_null | prophage_inductions | 7 | 0.5074 | 0.025 | 0.975 |
| susceptible: cole2 vs cole2_kill_null | virions_released | -314.6 | 0.4688 | 0.025 | 0.735 |
| susceptible: cole2 vs cole2_kill_null | target_final_count | -148.5 | 0.001239 | 0.835 | 1 |
| susceptible: cole2 vs null | prophage_inductions | 15 | 0.05802 | 0.13 | 0.985 |
| susceptible: cole2 vs null | virions_released | -568.7 | 0.2954 | 0.04 | 0.67 |
| susceptible: cole2 vs null | target_final_count | -130 | 0.003153 | 0.6 | 1 |
| susceptible: cole1 vs cole1_kill_null | prophage_inductions | -39.5 | 8.832e-05 | 1 | 1 |
| susceptible: cole1 vs cole1_kill_null | virions_released | -6867 | 1.907e-06 | 1 | 1 |
| susceptible: cole1 vs cole1_kill_null | target_final_count | -317.5 | 1.907e-06 | 1 | 1 |
| susceptible: cole2 vs cole1 | prophage_inductions | 45.5 | 1.947e-04 | 1 | 1 |
| susceptible: cole2 vs cole1 | virions_released | 6038 | 1.964e-04 | 1 | 1 |
| susceptible: cole2 vs cole1 | target_final_count | 168.5 | 1.316e-04 | 1 | 1 |
| inducible_lysogen: cole2 vs cole2_kill_null | prophage_inductions | 4.5 | 0.1211 | 0.085 | 0.945 |
| inducible_lysogen: cole2 vs cole2_kill_null | virions_released | -1240 | 0.02148 | 0.3 | 0.995 |
| inducible_lysogen: cole2 vs cole2_kill_null | target_final_count | -102.5 | 5.532e-04 | 0.955 | 1 |
| inducible_lysogen: cole2 vs null | prophage_inductions | 3.5 | 0.09858 | 0.1 | 0.97 |
| inducible_lysogen: cole2 vs null | virions_released | -393.3 | 0.498 | 0.005 | 0.82 |
| inducible_lysogen: cole2 vs null | target_final_count | -57 | 0.00999 | 0.43 | 0.98 |
| inducible_lysogen: cole1 vs null | prophage_inductions | 6.5 | 0.06689 | 0.185 | 1 |
| inducible_lysogen: cole1 vs null | virions_released | -2989 | 4.883e-04 | 1 | 1 |
| inducible_lysogen: cole1 vs null | target_final_count | -268.5 | 4.883e-04 | 1 | 1 |
| inducible_lysogen: cole1 vs cole1_kill_null | prophage_inductions | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | virions_released | NA | NA | NA | NA |
| inducible_lysogen: cole1 vs cole1_kill_null | target_final_count | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | prophage_inductions | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | virions_released | NA | NA | NA | NA |
| inducible_lysogen: cole1_kill_null vs null | target_final_count | NA | NA | NA | NA |

## Interpretation boundaries

- Coverage is highly nonrandom because array indices are factor-ordered; the complete human 1 pM blocks are useful for paired mechanistic contrasts, but the 188-arm set is not a representative sample of the full 1,200-arm vivo campaign.
- `virions_released` is cumulative production. `virion_standing_final_count_equiv` is a ledger reconstruction of final free virion burden, not a direct spatial-grid measurement; tiny positive virion positivity clips are included in that reconstruction; `virions_decayed` is the model's combined first-order inactivation plus advective-washout clearance ledger.
- Wilcoxon tests are exact paired-seed tests but unadjusted across many metrics/contrasts; use them as sizing and prioritization evidence rather than confirmatory inference.
- No conclusion is drawn from absent arms. Resubmission/redesign decisions should use these partial measurements together with the ECR/image-retention recovery plan, not as evidence that the missing cells would behave identically.
