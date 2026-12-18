# ADV-014 Layer-3 longitudinal multi-genotype readout

## Execution provenance

- Clean source base: `6e070bdcbab312be8aba1cbcc6db18002f8c0964`; experiment harness and artifacts are the PR delta on that base.
- Binary SHA256: `5d3bc64739008c08f746f70f578221877adc9c9e293c4f77adb4eafb12a11ccf`; embedded clean-base source SHA present: True.
- Seeds: 20; horizon: 365 days; regions: cecum, transverse, descending.
- Mucosal patch panel: 20 patches per region, 60 um lateral by 60 um deep; initial patch fraction 0.2.
- Compute: CPU-only serial `build-serial/gut_ibm`; AWS Batch was not used, cloud spend was zero, and no GPU queue or GPU binary was used.
- Restart method: exact Layer-3 checkpoint restart at each daily boundary, with lineage stocks exported before the transient HDF5 state was replaced.
- Closure validation recomputes expected and actual population stocks from exact checkpoint state rather than the six-significant-digit provenance JSON.

## Single-seed continuous benchmark

| horizon_d | wall_s | max_rss_MiB | closure_error |
|---:|---:|---:|---:|
| 30 | 5.095 | 19.63 | 2.19e-13 |
| 180 | 27.21 | 21.04 | 1.42e-12 |
| 365 | 53.72 | 20.68 | 9.43e-12 |

## Ensemble runtime and closure

- Ensemble wall time: 810.78 s using 2 local worker(s).
- Maximum ledger closure error across accepted daily chunks: 2.51e-11.
- Nonzero exact closure values at this scale are consistent with double-precision accumulation/summation roundoff; they do not by themselves establish a population leak.

## Scope and matrix limits

- Format-version-3 Layer-3 checkpoints store lineage stocks only in cecum, transverse, and descending lumen. Stool is a cumulative boundary flux, not a lineage-resolved compartment; descending lumen is therefore labeled a stool proxy and every longitudinal endpoint is at most partial.
- The mucosal numerical panel is deliberately sparse: 20 patches per region at 20 percent initial occupancy, not the shipped 400-patch default. All results are conditional on that CPU-feasible regional resolution and must not be read as a dense-human-mucus convergence claim.
- The engine state contains focal Enterobacteriaceae genotypes only. Multi-species rows are scope-separated focal-genotype proxies, not whole-metagenome community measurements.
- Luminal lineages are continuous fractional populations rather than stochastic individuals, and reattachment can preserve a mucosal reservoir. Multi-month persistence is therefore a deterministic-reservoir measurement, not evidence of individual-lineage extinction risk.
- Non-live Layer-3 has no host-level immigration or de novo mutation mechanism in this configuration. LONG-02 and LONG-05 are not scored numerically.
- `acid_inhibition_enabled=false` is pinned exactly as required, but shipped Layer-3 luminal growth invokes acid inhibition unconditionally with Ki 2.0. The measured dynamics are therefore acid-inhibited Layer-3 dynamics, not a true acid-inhibition-disabled control.

## Target scorecard

| target | verdict | numeric comparison | measured | comparator |
|---|---|---|---|---|
| LONG-01 | partial | inconsistent | 4 [4, 4] | 3.5 genotypes/host; more than 0.50 of multi-genotype hosts regionally structured |
| LONG-02 | model_scope_limit | not_identifiable | NA | 0.83 immigration / 0.17 evolution |
| LONG-04 | partial | inconsistent | 1 [1, 1] | approximately 0.975 six-month resident retention |
| LONG-05 | model_scope_limit | not_identifiable | NA | Bacteroides fragilis multi-year coexistence |
| LONG-06 | partial | inconsistent | 1 [1, 1] | 0.93-0.95 one-year adult strain persistence |
| LONG-07 | partial | inconsistent | 0.1125 [0, 0.2411] | 0.79 fraction stationary under stochastic-logistic dynamics; gamma AFD and Taylor-law diagnostics |
| LONG-08 | partial | not_identifiable_structural_zero | 0 [0, 0] | approximately 0.025 six-month replacement |

## LONG-01 regional composition

- Mean detected distal genotypes per host: 4.
- Multi-genotype hosts: 20 of 20; regionally structured fraction among them: 0.
- Minimum final distal true genotype fraction across hosts and genotypes: 0.0519; maximum absolute true-fraction difference across regions: 4.596e-06.

## Persistence and replacement

- LONG-04: retention 1 with 95 percent CI [1, 1].
- LONG-08: replacement 0 with 95 percent CI [0, 0].
- LONG-06: persistence 1 with 95 percent CI [1, 1].

LONG-08 replacement is a structural zero in a closed genotype axis, not a biological confirmation of the empirical replacement rate.

## LONG-07 daily dynamics

- Classified genotype series: 80 of 80; ADF evaluated on 80 positive-throughout series.
- ADF SLM-stationarity proxy fraction on true fractions: 0.1125; multinomial-read-observed sensitivity: 1; median temporal coefficient of variation: 0.0002995.
- Taylor exponent alpha: 0.5103; R squared: 0.02195; Wolff reference exponent: approximately 1.8.
- Gamma AFD median moment shape: 1.115e+07; fraction with uncalibrated gamma KS p greater than 0.05: 0.9. These p values are descriptive rather than calibrated goodness-of-fit results; the very large shape values reflect extremely small temporal variance around nearly fixed compositions, not realistic ecological fluctuation.

## Estimand notes

- Detection uses multinomial amplicon read sampling with 100000 reads and a 1 percent relative-abundance LOD at each regional lumen-stock leaf.
- Numeric consistency means the empirical point or range overlaps a host-level 95 percent t interval; because no target-specific tolerance was supplied, degenerate zero-variance ensembles are left as exact intervals rather than padded with imaginary biological variance.
- Retention is the host-level fraction of day-1 detected genotypes detected at the endpoint. Replacement is the host-level fraction of endpoint-detected genotypes absent at day 1.
- Regional structure is a binary operator-visible difference in genotype detection masks across cecum, transverse, and descending lumen for hosts with at least two distal detected genotypes.
- The SLM stationary fraction is a lag-zero augmented Dickey-Fuller mean-reversion proxy at 5 percent significance after excluding the first 30 days as an artificial colonization burn-in. Its interval is a host-level t interval because same-host focal series are compositionally coupled. The exact Wolff supplement transition test was not available in the article XML, so LONG-07 is explicitly approximate.

## Artifact discipline

- No raw HDF5 checkpoint is committed. The committed artifacts are this readout, machine-readable CSV/JSON scores, the runner, the analyzer, and tests.
- Raw checkpoint state was transient and deleted after daily export; compact JSONL lineage rows remain local run evidence rather than repository artifacts.
