# ADV-023 / ADV-026 intercept decision

**Recommendation: `CANCEL & REVISE PR #528` (`run_id=99177f8fc3f8`).**
No PR #528 Batch array was cancelled or modified during this audit.

The cancellation gate is met by direct measurement, not projection:

1. PR #528 does not pin the revised physics in any of its `4200/4200` generated inputs; it executes pre-PR-#529 defaults compiled into SHA `00463426`.
2. Locked PR #529 physics changes both prophage bridge regimes and the corrected matched-horizon Workstream-2A anchors beyond the Advisory Board `<=20%` bridge criterion (using median absolute paired shifts; `eff3nM` is seed-variable as documented below).
3. The live campaign is serialized behind `vivo_core`: at the audit timestamp only `149/1200` vivo-core children had completed while the other `3000` children had not started, with roughly `15–17` days remaining at observed placement.

## 1. Live PR #528 audit

Read-only audit timestamp: `2026-12-12T17:16:33Z`.

| shard | SUCCEEDED | RUNNING | RUNNABLE | FAILED |
|---|---:|---:|---:|---:|
| `vivo_core` | 149 | 1 | 1050 | 0 |
| `vitro_core` | 0 | 0 | 2880 | 0 |
| `acute_sos_probes` | 0 | 0 | 80 | 0 |
| `vivo_targeted_sublethal` | 0 | 0 | 40 | 0 |

Operational readout:

- Throughput over the first `47.73 h`: `3.12` vivo completions/hour; weighted concurrency `1.093` jobs.
- Observed placement was a single `g5.4xlarge`; one job consumes the full `L-3819A6DF=16` Spot vCPU quota even though the job requests fewer host resources.
- Completed runtime at audit: `52.19` GPU-hours across 149 successes; median child runtime `1175.7 s`.
- Remaining projection: `402.40` GPU-hours, `15.34` days at observed concurrency, `16.77` days strictly one-at-a-time, or `8.38` days if two `g5.2xlarge` jobs actually pack.
- Cost projection: `$169.01` at the checked-in approximate `g5.2xlarge` Spot table price (`$0.42/h`); about `$338.01` if the observed `g5.4xlarge` placement scales linearly. Live Spot-price lookup was denied to the repo role, so these are table/extrapolation values.
- Retry burden is low: `7` retried vivo children, `8` extra attempts, all Spot host terminations; `0` child failures.
- Output integrity is not the reason to stop: `146/149` completed vivo HDF5s are analyzer-ok under merged PR #531 logic, `2/149` are `truncated_restart_output` (`first_step=6480` or `12360`), and `1/149` is empty/run-provenance-only. All `149` reached the 10-day termination time.

Full machine-readable audit: `PR528_LIVE_INTERCEPT_AUDIT.json`.

## 2. Physics pinning audit

No generated PR #528 input contains any of the following keys: `yield_carbon`, `metabolism.yield_carbon`, `acid_inhibition_Ki`, `metabolism.acid_inhibition_Ki`, `reattach_p0`, `layer3.reattach_p0`, `bloom_factor`, or `layer2.bloom_factor` (`0/4200` occurrences for each). An actual S3 input (`vivo_core/0`) matched that result.

| parameter | PR #528 execution SHA `00463426` | locked PR #529/main `6808235` |
|---|---:|---:|
| `yield_carbon` | 0.5 | 3.18 |
| `acid_inhibition_Ki` | 50 mol/m^3 | 2.0 mol/m^3 |
| `reattach_p0` | 0.05 | 5.0e-4 |
| `bloom_factor` | 10 | 100 |

`acid_inhibition_enabled` remains false in both executions, so the Ki difference is latent unless acid inhibition is explicitly enabled. The Layer-2/3 `reattach_p0`/`bloom_factor` changes may not be exercised by the Layer-1 core, but `yield_carbon` is directly exercised and is sufficient to invalidate the bridge.

## 3. Workstream 2A matched-horizon locked-physics bridge

This section supersedes the horizon-confounded 6 h sensitivity table included in merged PR #534. The corrected locked rerun used the same `86400 s` (24 h) horizon as the archived PR #530 baseline. All `90/90` locked WS2A arms reached horizon with zero retries/failures; bounded estimator values are finite in `90/90` rows. Paired seeds: `20261211..20261220`.

Median paired producer-vs-control tail-separation contrasts:

| cell / contrast | pre-#529 median (decades) | locked median (decades) | median signed shift | median absolute shift | seeds with `>20%` shift |
|---|---:|---:|---:|---:|---:|
| `eff1pM producer−kill_null` | 1.7233 | 0.8932 | `-51.6%` | `51.6%` | `9/10` |
| `eff1pM producer−null` | 1.4693 | 0.6938 | `-56.1%` | `56.1%` | `9/10` |
| `eff3nM producer−kill_null` | 0.2493 | 0.1753 | `-2.4%` | `45.9%` | `8/10` |
| `eff44p3nM producer−kill_null` | 0.0707 | 0.1794 | `+90.7%` | `118.8%` | `9/10` |
| `eff1pM nutrient_hetero60 producer−kill_null` | 0.3292 | -0.0434 | `-112.5%` | `112.5%` | `9/10` |

Interpretation: matched horizons remove the artifactual locked-collapse result but do not restore bridge equivalence. The strong `eff1pM` anchor remains positive yet attenuates by about `0.83` decades; nutrient heterogeneity changes sign; `eff44p3nM` strengthens; and `eff3nM` is seed-variable. Percent shifts for `eff3nM`/`eff44p3nM` are unstable because some pre-#529 paired contrasts are near zero, so the per-seed count and absolute decade change are important context: median absolute decade changes are `0.8285` (`eff1pM producer−kill_null`), `0.8653` (`eff1pM producer−null`), `0.2220` (`eff3nM`), `0.1189` (`eff44p3nM`), and `0.2775` (`eff1pM nutrient_hetero60`).

Estimator/equifinality hygiene under the corrected 24 h bridge:

- New bounded score is finite in `90/90` WS2A rows.
- Equifinality ridge remains broken under locked physics: median treatment lysis count is `57` for `eff3nM` versus `13` for `eff1pM nutrient_hetero60`; paired Wilcoxon `p=0.001953125` (`<0.01`).

Artifacts: `WS2A24_LOCKED_BRIDGE.csv`, `WS2A24_BRIDGE_ANALYSIS.json`, `WS2A24_BRIDGE_CONTRASTS.csv`, `WS2A24_RERUN_RECORD.json`.

## 4. Prophage locked-physics bridge

Locked vitro used `n=10` paired seeds (`20261211..20261220`); locked vivo used the bounded `n=5` paired seeds (`20261211..20261215`). Archived pre-#529 PR #526 snapshots are valid baselines for PR #528 physics because `git diff 13041bba...00463426 -- src` is empty.

| regime / metric | pre-#529 median paired effect | locked median paired effect | median signed shift | median absolute shift |
|---|---:|---:|---:|---:|
| vitro hazard effect (`cole2−cole2_kill_null`, s^-1) | `6.94e-7` | `2.13e-7` | `-78.4%` | `107.0%` |
| vitro induction-count effect | 4.5 | 0.5 | `-100.0%` | `100.0%` |
| vivo hazard effect (s^-1) | `3.34e-8` | `-1.44e-8` | `-142.0%` | `174.8%` |
| vivo induction-count effect | -3654 | 1 | `+100.0%` | `100.0%` |

The vivo hazard percentages are unstable because the pre-#529 paired hazard differences are close to zero and sign-crossing. The scale change is nevertheless large and direct: old vivo treatment arms had thousands of inductions (for example `5965` and `7765` on seeds 20261211/20261212), whereas locked arms have hundreds (`325` and `301` on those seeds), and the locked paired count effects collapse to small positive or negative values.

Execution provenance: all vitro rows are AWS Batch GPU rows. Vivo seeds 20261211/20261212 are AWS Batch GPU triplets; seeds 20261213–20261215 are local CPU triplets executed with the exact branch CPU binary because the isolated GPU queue was serialized. Each seed triplet is internally platform-consistent, all `45/45` rows reached horizon, and the platform is recorded in `PROPHAGE_LOCKED_BRIDGE.csv` (`execution_platform`).

Artifacts: `PROPHAGE_LOCKED_BRIDGE.csv` and `INTERCEPT_BRIDGE_ANALYSIS.json` / `INTERCEPT_BRIDGE_CONTRASTS.csv`.

## 5. ADV-023 coupling checks

Radial oxygen: **FAIL** for the requested `<1 mmHg beyond 200–500 um` criterion under locked `tissue_robin_healthy`.

- First-order attenuation length: `1449 um` from `sqrt(D/k)` with `D=2.1e-9 m^2/s` and `k=1e-3/s`.
- Conservative planar 500-um mucus profile before additional cellular respiration: `28.89 mmHg` at 200 um and `28.28 mmHg` at 500 um.
- Independent ADV-012 patch-scale measurements under the same preset reported mean oxygen `0.05463–0.05470 mol/m^3` (`41.7 mmHg`).

PRO-04/SCFA: Layer-3 already carries regional background SCFA values (`125/100/80 mM`) and uses them for weak-acid growth inhibition. There is no implemented SCFA/propionate path into `FixProphage` RecA/induction hazard. PRO-04 is a total recovered phage-DNA fold-change endpoint (`2.13x` in vitro, `11x` in vivo), integrating burst, growth, decay, and clearance; it is not a direct microscopic propionate-to-RecA hazard multiplier. The documented decision is therefore **not** to invent or lock a direct coupling. Any such coupling is exploratory sensitivity only and requires a new explicit mechanism parameter plus paired-null validation.

Artifacts: `ADV023_COUPLING_AUDIT.md` and `ADV023_COUPLING_AUDIT.json`.

## 6. ADV-026 low-iron positive control and estimator hygiene

Implementation change: added experiment-scoped `plasmid_overrides.<plasmid>.release_mode` parsing/serialization/application. This was necessary because shipped ColIa and ColB are `PHAGE_LYSIS`, so the original low-iron arms could not exercise bacteriocin SOS lysis even when divisions occurred.

Prespecified bounded screen: carbon `{5e-3, 1e-2} mol/m^3` × `yield_carbon {3.18, 0.5}` at iron `5e-5 mol/m^3`, paired seeds `20261201..20261205`, treatments ColIa/ColB/shared kill-null/null, exogenous basal SOS probe `3e-6/s`.

Result: **no tested regime passes the full positive-control gate.**

- All `80/80` prespecified rows reached horizon; `0` dysbiosis-guard halts.
- Low carbon fails receptor expression (`min <2.7`) and lysis count.
- High carbon passes receptor expression but median lyses are only `5–7`; best killing significance is ColB at high carbon/locked yield, `p=0.0625`, missing `p<0.05`.

Probe-strength rescue at the best high-carbon/locked-yield regime:

| exogenous probe | ColIa median lyses / killing p | ColB median lyses / killing p | verdict |
|---|---:|---:|---|
| `6e-6/s` | 12 / `0.5` | 11 / `0.3125` | lysis gate passes; killing gate fails |
| `1e-5/s` | 17 / `0.3125` | 19 / `0.3125` | lysis gate passes; killing gate fails |

Thus the negative result is not simply SOS undersaturation: even when receptor expression and `10–30` median lyses are achieved with zero halts, receptor-mediated killing remains too weak/variable to meet the positive-control criterion in the tested bounded regimes.

Estimator hygiene:

- Bounded hazard/growth score is finite in `90/90` WS2A rows and `120/120` ADV-026 rows.
- All `120/120` ADV-026 rows reached horizon with zero dysbiosis-guard halts.
- Joint `(tail_separation_dec, lysis_count)` reporting breaks the `3 nM` legacy versus `1 pM nutrient_hetero60` equifinality ridge as described above.

Artifacts: `ADV026_LOWIRON_TITRATION.csv`, `ADV026_PROBE_RESCUE.csv`, `ADV026_ALL_ROWS.csv`.

## 7. Required revision before any replacement core campaign

1. Cancel the stale PR #528 arrays only after investigator approval.
2. Regenerate the factorial from the locked engine/image and explicitly pin the physics values in every JSON input rather than relying on compiled defaults.
3. Re-run a bounded canary before any 4200-child campaign. The locked-physics bridge shows that the pre-#529 WS2A and prophage outcome scale does not transfer.
4. Fix capacity planning: do not assume two-job concurrency when a one-GPU placement can consume the full 16-vCPU quota.
5. Treat the oxygen criterion as an open ADV-023 model-physics failure; it is not solved by the PR #529 bioenergetics lock.

## Validation performed

- Targeted CTest: `input_parser`, `config_ingestion`, `layer2_segment`, `bacteriocin` — `4/4` passed.
- Python estimator tests: `3/3` passed.
- Ruff over the new experiment scripts and estimator test: passed.
- AWS CPU and GPU smoke jobs reached horizon before array submission.
- Locked WS2A array: `90/90` succeeded and reached horizon.
- Locked prophage rows used for the readout: `45/45` reached horizon (`30/30` vitro, `15/15` vivo).
- ADV-026 local CPU rows: `120/120` reached horizon.
- No raw HDF5 files are committed; committed artifacts are CSV/JSON/Markdown summaries.

Run provenance is consolidated in `AWS_RUN_RECORDS.json`.
