# B4 48 h Layer-2 CPU Spot sweep diagnostics

Fail-closed verdict: the authorized sweep executed completely, but it is not a valid producer-vs-null mechanistic readout. The producer pathway was never exercised (zero toxin kills, zero biological deaths, and no live-lineage division), so these results must not be interpreted as evidence for or against treatment efficacy.

| measurement | value |
|---|---:|
| Batch jobs `SUCCEEDED` | 40/40 |
| artifact/status/truncation checks passed | False |
| artifact hash/byte/download failures | 0 |
| Batch attempts / retries | 40 / 0 |
| summed Batch wall time | 3.53 instance-hours |
| `horizon_reached` cells | 2/40 |
| `population_stop` cells | 38/40 |
| patch-cell retention at 1 h | 5.5% (1095/20000) |
| first-hour births | 1022 |
| first-hour contraction / washout departures | 19347 / 580 |
| contraction rate / fragment loss range | 0.5–0.5 min^-1 / 0.3–0.3 |
| final null segment exclusions | 20/20 |
| paired treatment-null drift estimator | not computed; truncation gate failed |
| byte-identical producer/null timeseries pairs | 16/20 |
| seeds with both fixed live slots initially empty | 11/20 |
| producer toxin-kill deaths | 0 |
| producer biological deaths | 0 |
| nonempty-lineage cells with no division | 18/18 |
| maximum live lineage `alive_count` | 1 |
| terminal founder lineages emigrated | 360/360 |
| live-lineage extinction timing (last-alive / first-all-zero max) | 7200 s / 10800 s |
| carbon `Delivery infeasible` lines | 619 across 14/40 cells |
| nonempty live cells without delivery warnings | 4/18 |
| closure-violation lines | 0 |
| observed BloomHalted max fraction (not gate-validated) | 0.0 |

Failure classes (per-cell detail is in the CSV/JSON artifacts):

| failure class | count |
|---|---:|
| `non_horizon_time` | 38 |
| `paired_summary_error` | 1 |
| `termination_population_stop` | 38 |
| `truncation_check_failed` | 38 |

Measured facts are separated from inference here: the zero treatment signal is measured, but it is not a biological null result because the toxin pathway had zero measured events. Fixed audit slots `[0,1]` were initially empty in 11/20 pairs; in every initially nonempty slot, founders never divided and eventually emigrated. First-hour ledger totals show 19347 contraction departures versus 580 single-cell washouts, so fragment contraction is the dominant measured patch-emptying channel at segment scale. The 619 carbon delivery-infeasible lines are numerics provenance in a subset of nonempty slots; because no divisions occurred even in slots without those lines, they are not sufficient as a sole root-cause explanation. Closure and dysbiosis scans remained clean.

No Simulation HDF5 outputs exist for these Layer-2 live-audit runs and no fake HDF5 was created. Raw artifact bundles remain in immutable S3; committed outputs are lightweight CSV/JSON/Markdown only.
