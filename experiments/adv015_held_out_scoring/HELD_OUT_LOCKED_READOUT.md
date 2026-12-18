# ADV-015 held-out locked-physics scoring readout

This readout reports locked-physics predictions without retuning. The execution policy was local CPU-only, serial `build-serial/gut_ibm`, one simulation at a time. No AWS Batch or GPU resource was used.

## Fixed scoring rubric

- **pass**: Observed median lies inside the empirical central interval or satisfies the qualitative direction with replicate consistency, and the numerator, denominator, matrix, and protocol are directly comparable.
- **partial**: Central-interval agreement or correct qualitative direction is present but a material protocol/scope mismatch exists, or the discrepancy remains within one order of magnitude. Protocol-mismatched targets are capped at partial.
- **fail**: Wrong direction, no signal, or a discrepancy larger than one log10 unit/order of magnitude after the declared forward conversion.
- **fold_rule_without_central_interval**: When the empirical target supplies no central interval, fold distance <=2 is pass, <=10 is partial, and >10 is fail before any protocol/scope cap. These thresholds are fixed scoring rules, not fitted values.
- **evidence_sufficiency_rule**: A nominal ratio produced without focal evidence in both compared strata, or after early termination before the requested horizon, is not eligible for pass or partial credit.
- **col04_rule**: COL-04 is scored only from the fixed nutrient_hetero60 primary arm. Because the 1:1 mucosal-patch contrast is protocol-mismatched to the 1:100 batch assay, it is capped at partial; partial requires positive producer direction and discrepancy <=log10(2) from log10(w). Dose-arm central-band hits are reported but never used to select or improve the verdict.

The rubric is intentionally conservative: numerator or denominator mismatches are disclosed rather than hidden, and protocol-mismatched rows cannot be upgraded to pass merely because a numeric median overlaps a target band.

## Summary

| Target | Verdict | Empirical target | Observed median [IQR] | Discrepancy | Key caveat |
|---|---|---|---|---|---|
| COL-04 | partial | w = 1.94 +/- 0.38 (24 h, 1:100 batch M9) | 0.1629 [-0.01264, 0.3521] paired producer-vs-kill-null log10 decades (nutrient_hetero60 primary) | -0.1249 log10 decades relative to log10(w) | Simulation is a 1:1 producer:null chemostat-like mucosal patch contrast, not Ghazaryan's 1:100 batch M9 relative-fitness assay |
| MUC-QPCR-01 | fail | median 4.25e7 total bacterial 16S copies/mg mucus (healthy controls; Earley Table 1 IQR width 1.26e8) | 4.2e+05 [4.2e+05, 4.2e+05] qpcr_copies_per_mg | 101.2 fold distance from empirical median | Uses the fixed Layer-3 FISH-scale total-community denominator |
| MUC-QPCR-02 | partial | Lyra 2012 right colon: 4.68 +/- 1.21 log10 genomes/g | 3.665 [3.567, 3.742] log10 operon-corrected genome equivalents/g | -1.015 log10 units relative to target mean | Model numerator is focal E. coli used as an Enterobacteriaceae proxy, not the whole Enterobacteriaceae family |
| MUC-QPCR-03 | fail | Lyra 2012 left colon: 4.71 +/- 0.83 log10 genomes/g | 2.293 [2.255, 2.628] log10 operon-corrected genome equivalents/g | -2.417 log10 units relative to target mean | Model numerator is focal E. coli used as an Enterobacteriaceae proxy, not the whole Enterobacteriaceae family |
| MUC-16S-01 | fail | 0.68%-3.81% unclassified Enterobacteriaceae individual means | 0.003193 [0.002753, 0.003748] relative_abundance_percent | 213 fold outside nearest empirical range boundary | Model numerator is focal E. coli used as an Enterobacteriaceae proxy |
| MUC-16S-03 | fail | 19.3% Proteobacteria in distal colonic mucosa-associated microbiota | 0.000327 [0.0002995, 0.0007264] relative_abundance_percent | 5.903e+04 fold distance from empirical value | Explicit denominator/scope mismatch: the model numerator is focal E. coli only, whereas Ringel's numerator is the entire Proteobacteria phylum |
| MUC-16S-05 | fail | post-cleansing Enterobacteriaceae expansion enriched in superficial versus deep human colonic mucus | 1 [1, 1] superficial_to_deep_ratio | 0 enrichment above flat null ratio | Layer-3 output has no z coordinate and the evidence ensemble is explicitly no-purge baseline, whereas Yilmaz's superficial enrichment is a post-bowel-cleansi... |
| SPAT-08 | fail | 29.2-fold outer vs inner mucus Gammaproteobacteria enrichment (log2FC = +4.87) | 0.8842 [0.7245, 3.974] superficial/deep radial optical intensity ratio | 33.02 fold shortfall below 29.2x target | Duncan is mouse mucosal 16S/DESeq2 outer-vs-inner enrichment over 100 um inner plus 50 um outer LCM strata |

## Per-target quantitative detail

### COL-04

**Verdict: partial**

- Empirical target: w = 1.94 +/- 0.38 (24 h, 1:100 batch M9) (dimensionless relative fitness w); Ghazaryan et al. 2019, doi:10.3390/microorganisms7110564.
- Observed median [IQR]: 0.1629 [-0.01264, 0.3521] paired producer-vs-kill-null log10 decades (nutrient_hetero60 primary) across n=20 replicates.
- Discrepancy: -0.1249 log10 decades relative to log10(w).
- Scope/protocol caveat: Simulation is a 1:1 producer:null chemostat-like mucosal patch contrast, not Ghazaryan's 1:100 batch M9 relative-fitness assay; protocol mismatch caps the verdict at partial.
- Notes: nutrient_hetero60 is the primary protocol-nearest arm by fixed convention; all dose arms are reported and no dose was selected to improve agreement.
- Locked paired tail contrasts:
  - `eff1pM`: median 0.8278 decades, IQR [0.6115, 1.162], positive seeds 100.00%.
  - `eff3nM`: median 0.2704 decades, IQR [0.09917, 0.3436], positive seeds 80.00%.
  - `eff44p3nM`: median 0.1372 decades, IQR [0.02686, 0.2658], positive seeds 85.00%.
  - `nutrient_hetero60`: median 0.1629 decades, IQR [-0.01264, 0.3521], positive seeds 70.00%.
- Friedman dose-response across eff1pM/eff3nM/eff44p3nM: statistic 25.9, p 2.376e-06.

### MUC-QPCR-01

**Verdict: fail**

- Empirical target: median 4.25e7 total bacterial 16S copies/mg mucus (healthy controls; Earley Table 1 IQR width 1.26e8) (qpcr_copies_per_mg); Earley 2019 doi:10.1038/s41598-019-51878-3 Table 1 (median 4.25e7, IQR width 1.26e8); Earley 2021 doi:10.1038/s41598-021-86166-6.
- Observed median [IQR]: 4.2e+05 [4.2e+05, 4.2e+05] qpcr_copies_per_mg across n=20 replicates.
- Discrepancy: 101.2 fold distance from empirical median.
- Scope/protocol caveat: Uses the fixed Layer-3 FISH-scale total-community denominator; qPCR detects DNA from live and dead cells, so the census is an upper-bound-like assay relative to viable model cells. The non-live Layer-3 lumen applies acid inhibition unconditionally despite the explicit disabled pin.
- Notes: Total-community target is denominator-limited rather than dynamically responsive to seed noise.

### MUC-QPCR-02

**Verdict: partial**

- Empirical target: Lyra 2012 right colon: 4.68 +/- 1.21 log10 genomes/g (log10 genomes/g mucosa); Lyra et al. 2012, doi:10.3748/wjg.v18.i32.4404; Methods: wet-weight genomes/g corrected for genome size and 16S rDNA copy number.
- Observed median [IQR]: 3.665 [3.567, 3.742] log10 operon-corrected genome equivalents/g across n=20 replicates.
- Discrepancy: -1.015 log10 units relative to target mean.
- Scope/protocol caveat: Model numerator is focal E. coli used as an Enterobacteriaceae proxy, not the whole Enterobacteriaceae family; Lyra's operon-corrected genome-equivalent convention is matched by explicit inverse 16S copy correction, with wet mucosal sample mass approximated as mucus at 1 g/mL.
- Notes: median lies inside the empirical mean +/- SD interval
- Model left/right terminal-density ratio: median 0.05595, IQR [0.03938, 0.1051]; Lyra mean-implied ratio 1.072.
- Raw-copy sensitivity before operon correction: median 4.51 log10 16S copies/g; the scored estimand divides those copies by 7 operons/genome because Lyra's Methods state that genome equivalents account for genome size and 16S rDNA copy number.

### MUC-QPCR-03

**Verdict: fail**

- Empirical target: Lyra 2012 left colon: 4.71 +/- 0.83 log10 genomes/g (log10 genomes/g mucosa); Lyra et al. 2012, doi:10.3748/wjg.v18.i32.4404; Methods: wet-weight genomes/g corrected for genome size and 16S rDNA copy number.
- Observed median [IQR]: 2.293 [2.255, 2.628] log10 operon-corrected genome equivalents/g across n=20 replicates.
- Discrepancy: -2.417 log10 units relative to target mean.
- Scope/protocol caveat: Model numerator is focal E. coli used as an Enterobacteriaceae proxy, not the whole Enterobacteriaceae family; Lyra's operon-corrected genome-equivalent convention is matched by explicit inverse 16S copy correction, with wet mucosal sample mass approximated as mucus at 1 g/mL.
- Notes: more than one log10 unit from the empirical target
- Model left/right terminal-density ratio: median 0.05595, IQR [0.03938, 0.1051]; Lyra mean-implied ratio 1.072.
- Raw-copy sensitivity before operon correction: median 3.138 log10 16S copies/g; the scored estimand divides those copies by 7 operons/genome because Lyra's Methods state that genome equivalents account for genome size and 16S rDNA copy number.

### MUC-16S-01

**Verdict: fail**

- Empirical target: 0.68%-3.81% unclassified Enterobacteriaceae individual means (relative_abundance_percent); Hong et al. 2011, doi:10.1371/journal.pone.0025042, Table 2 individual means across right colon/left colon/rectum duplicate biopsies.
- Observed median [IQR]: 0.003193 [0.002753, 0.003748] relative_abundance_percent across n=20 replicates.
- Discrepancy: 213 fold outside nearest empirical range boundary.
- Scope/protocol caveat: Model numerator is focal E. coli used as an Enterobacteriaceae proxy; the Hong numerator is unclassified Enterobacteriaceae, so exact scope agreement is impossible.
- Notes: Central-range agreement would still be partial because of the numerator proxy.

### MUC-16S-03

**Verdict: fail**

- Empirical target: 19.3% Proteobacteria in distal colonic mucosa-associated microbiota (relative_abundance_percent); Ringel et al. 2015, doi:10.1080/19490976.2015.1044711, Results/Figure 3 distal mucosa 19.3% vs feces 9.3%.
- Observed median [IQR]: 0.000327 [0.0002995, 0.0007264] relative_abundance_percent across n=20 replicates.
- Discrepancy: 5.903e+04 fold distance from empirical value.
- Scope/protocol caveat: Explicit denominator/scope mismatch: the model numerator is focal E. coli only, whereas Ringel's numerator is the entire Proteobacteria phylum; background is fixed total flora minus focal cells.
- Notes: This is a lower-bound proxy for phylum Proteobacteria and cannot legitimately pass as an exact phylum measurement.

### MUC-16S-05

**Verdict: fail**

- Empirical target: post-cleansing Enterobacteriaceae expansion enriched in superficial versus deep human colonic mucus (superficial_to_deep_ratio); Yilmaz 2026, doi:10.1080/19490976.2026.2635866, Figure 7 post-bowel-cleansing mucus spatial mapping.
- Observed median [IQR]: 1 [1, 1] superficial_to_deep_ratio across n=20 replicates.
- Discrepancy: 0 enrichment above flat null ratio.
- Scope/protocol caveat: Layer-3 output has no z coordinate and the evidence ensemble is explicitly no-purge baseline, whereas Yilmaz's superficial enrichment is a post-bowel-cleansing perturbation phenotype; the mandated strata transform is applied to an explicitly flat two-point depth profile rather than fabricating z resolution.
- Notes: A ratio of exactly 1 is the structural depth-blind prediction, not evidence of biological mixing.
- Depth-blind strata ratio by seed: 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1.

### SPAT-08

**Verdict: fail**

- Empirical target: 29.2-fold outer vs inner mucus Gammaproteobacteria enrichment (log2FC = +4.87) (outer/inner fold enrichment); Duncan et al. 2021, doi:10.1080/19490976.2021.1874815; mouse LCM Figure 2, DESeq2 log2FC=4.87, padj=1.39e-7.
- Observed median [IQR]: 0.8842 [0.7245, 3.974] superficial/deep radial optical intensity ratio across n=5 replicates.
- Discrepancy: 33.02 fold shortfall below 29.2x target.
- Scope/protocol caveat: Duncan is mouse mucosal 16S/DESeq2 outer-vs-inner enrichment over 100 um inner plus 50 um outer LCM strata; the forward assay is growth-coupled rRNA optical intensity over a locked 60 um direct live-patch proxy split at 30 um without coupled Layer-2 reseeding and with exposed-proximal 1x carbon supply rather than the crypt-first B4 audit-slot microenvironment, so exact agreement cannot be interpreted as a pass.
- Notes: Every seed hit the engine population-stop before the nominal 48 h horizon, and no seed had focal cells in both deep and superficial strata; the nominal optical ratio is therefore a background/PSF artifact rather than a measurable enrichment. Even taken at face value, the fold shortfall exceeds one order of magnitude. The committed coupled B4 summary cannot substitute because it contains no z-resolved positions or HDF5 output.
- Observed outer/inner log2FC median: -0.1775; target +4.87; log2FC shortfall 5.048.
- Alive final cells by seed: [1, 1, 1, 1, 1]; seeds with focal cells in both strata: 0 of 5.
- Reached time by seed: [4.133, 2.95, 1.8, 8.967, 3.733] h versus requested 48 h; termination causes: ['population_stop', 'population_stop', 'population_stop', 'population_stop', 'population_stop'].
- Oxygen negative-concentration excursion events by seed: [262412, 215387, 106608, 687757, 166173].
- Optical detected objects by seed: [0, 0, 0, 0, 0]; synthetic total-flora denominator by seed: [9, 9, 9, 9, 9].
- Nominal outer-direction seed fraction before evidence-sufficiency screening: 40.00%.
- Secondary crypt/exposed density ratios by seed (not the Duncan estimand): ['0', 'NA', '0', '0', 'NA'].

## Execution and conversion provenance

- Locked pins explicit in every newly generated input: `metabolism.yield_carbon=3.18`, `metabolism.acid_inhibition_enabled=false`, `metabolism.acid_inhibition_Ki=2.0`, `layer3.reattach_p0=5e-4`, `layer2.bloom_factor=100`, `layer2.live_physics_mode=inherit`, and `layer2.live_oxygen_preset=tissue_robin_healthy`.
- Every new input passed `experiments/campaign_numerics.py::pin_and_validate_campaign_numerics` fail-closed validation.
- Layer-3 evidence: 20 seeds, `human_mri`, 72 h endpoint, no purge, 400 tabulated patches per region, terminal 66-72 h median per seed and region; configured total_time is one 60 s step past the endpoint so the exact 72 h row is emitted. The terminal median is used rather than a single final sample because synchronized division waves make final-step densities phase-dependent.
- Layer-3 engine scope limitation: `metabolism.acid_inhibition_enabled=false` is explicit in every input but is inert in the non-live chain because `LumenCompartment` applies undissociated-acetate inhibition unconditionally with the pinned Ki and configured acid_inhibition_max. C++ correction is outside ADV-015 scope, so mucosal rows are engine-of-record locked-input measurements, not a clean acid-inhibition-off counterfactual.
- Layer-3 reattachment scope limitation: external chain reattachment attempts call `MucusSegment::try_deposit` directly, so the tabulated layer2 `reattach_prob_per_transit` and establishment probabilities govern local pool recycling rather than those external deposits.
- Layer-3 `human_mri` host geometry: cecum: transit 12 h, volume 0.203 L, mucosal area 0.087 m2, accessibility 0.9, pH 6.25, lumen carbon 0.008 mol/m3, background SCFA 125 mol/m3; transverse: transit 8 h, volume 0.198 L, mucosal area 0.098 m2, accessibility 0.7, pH 6.6, lumen carbon 0.005 mol/m3, background SCFA 100 mol/m3; descending: transit 10 h, volume 0.16 L, mucosal area 0.115 m2, accessibility 0.05, pH 6.8, lumen carbon 0.0025 mol/m3, background SCFA 80 mol/m3; total transit 30 h, stool input 128 g/day, hydraulic/stool ratio 3.
- Layer-3 chain numerics: base config `experiments/spec13_occupancy_sensitivity/configs/gradient_p0_1p0x_seed1001.json`, initial strain type 1 count 100, mu_max 0.0005 /s, plasmids ['ColE1']; tabulated patch geometry 300 x 300 x 150 um (volume 1.35e-05 mL), occupancy threshold 1 cell; compiled patch-table ladder domain 200 x 200 x 100 um, volume 4e-06 mL, with linear volume capacity scaling; simulated patch-grid mucosal coverage for reattachment scaling is cecum 0.0414%; transverse 0.0367%; descending 0.0313%; human preset scale_pool_exit_by_area_fraction=False, lumen carbon maintenance 2.1e-05 mol/(s kg) x anaerobic factor 5.5; explicit luminal engine defaults acid inhibition max 0.8, acetate pKa 4.76, anaerobic mu factor 0.55, anaerobic carbon cost factor 4.1, fermentation acid yield 1; hardcoded exemplar Km_carbon 0.005 mol/m3 and initial wet mass 5.76e-16 kg (lineage biomass is dynamic); lumen_seed_cells 3000, HAPC 6/day, layer2 reattach_prob_per_transit 0.05, establish_prob_single 0.01, initial_patch_fraction 0.01, initial_founder_cells 20.
- Layer-3 structural numerics caveat: reattachment attempts are multiplied by the simulated patch-grid area fractions (cecum 0.0414%; transverse 0.0367%; descending 0.0313%), while the human preset has scale_pool_exit_by_area_fraction=False. The mucosal scores therefore measure the engine's reduced patch-grid representation, not a full regional mucosal surface realization; this provenance does not establish how scores would change under another geometry.
- Layer-3 terminal occupancy state (seed medians): cecum occupancy 4.500%, total patch cells 25, pool cells 105.5, endpoint external arrivals 53, endpoint local pool reseeds 142, endpoint/terminal-median ratio 1.019, terminal acid growth multiplier 0.4703; transverse occupancy 1.250%, total patch cells 6, pool cells 37.5, endpoint external arrivals 111, endpoint local pool reseeds 20.5, endpoint/terminal-median ratio 1.181, terminal acid growth multiplier 0.6672; descending occupancy 0.250%, total patch cells 1, pool cells 14, endpoint external arrivals 95, endpoint local pool reseeds 0.5, endpoint/terminal-median ratio 1, terminal acid growth multiplier 0.7876.
- SPAT-08 evidence: 5 seeds, nominal 48 h horizon, direct 60 um live-patch-equivalent spatial snapshot proxy. 0 of 5 seeds completed the horizon; termination causes were ['population_stop'], reaching 1.8-8.967 h. The proxy lacks coupled Layer-2 luminal reseeding and patch turnover; oxygen directional-delivery clipping reported 1438337 negative-concentration excursion events across the ensemble.
- SPAT-08 initial/proxy composition: 10 null_control type-1 plus 10 sensitive type-2 founders; no ColE2 producer, matching the null-control spatial baseline; exposed_proximal supply_mult=1x, carbon boundary/initial 5e-3 mol/m3.
- Committed coupled B4 context: 20 of 20 paired seeds reached 48 h, but `hdf5_outputs_present=0` and the committed sidecars contain no z-resolved live-agent positions, so they cannot score SPAT-08 through the required microscopy operators.
- Raw HDF5 restart snapshots were used only as transient extraction artifacts and deleted immediately after operator extraction. No raw HDF5 file is part of the deliverable.
- `ConversionProvenance` chains are embedded verbatim in both CSV and JSON score outputs for every target, including explicit numerator/denominator mismatch assumptions.
