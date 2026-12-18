# ADV-013 Host-Colicin Selection Readout

## Execution status

**Status: Batch execution intentionally not launched.** Benjamin halted all AWS Batch submission on 2026-12-18 while the `vitro_chemostat` steady-state operating envelope and COL-01/COL-04/TR-12 protocol are audited in a separate design track. This readout currently records the zero-C++ harness, local smoke measurements, protocol boundaries, and dry-run backend validation; it does **not** claim benchmark selection results.

Execution SHA for the prepared harness: `1b5220019d234019ab8b43d2c1a768579015c5a5`.

## Locked zero-C++ and CPU-only constraints

| Constraint | Status |
|---|---|
| C++ source, headers, CTest source, or CMake edits | None in this experiment branch |
| GPU use | Disabled in every generated JSON and forced off again in the Batch entrypoint; planned GPU time is 0.0 GPU-h |
| Batch queue | `gutibm-cpu-spot` only |
| Instance type | exactly `c6i.large` in the queue compute environment |
| Spot cost cap | 15 USD planned upper bound; no campaign cost incurred because no array was submitted |
| Raw HDF5 in git | prohibited; `.gitignore` excludes `*.h5` and `*.h5.gz` |

## Engine boundary: whole-gut Layer-3 TR-12 is not run

Measured/code-verified boundary at the execution SHA:

| Layer-3 mode | Verified behavior | Consequence |
|---|---|---|
| Tabulated chain without live patches | `src/layer3/chain.cpp` rejects colicin mechanism-dynamics parameters as dead knobs rather than silently accepting them | Cannot execute a colicinogeny selection mechanism |
| Live-patch chain | `src/layer3/chain.cpp` clears per-segment timeseries/provenance/checkpoint outputs; chain timeseries has region-level population/ledger fields but no per-strain producer census, `toxin_kill_deaths`, or `sos_lysis_deaths` | Required mechanism observables are not available in Layer-3 outputs |
| Live-patch checkpointing | `src/layer2/segment_io.cpp` refuses checkpoints when a live audit slot exists because embedded `Simulation` field state is not segment-serializable | Long whole-gut runs cannot be checkpointed or safely recovered |
| CPU smoke cost | approximately 38 s wall per simulated hour before checkpoint failure in the prior probe | A 14 d run is hours of CPU wall time even before replication |

Therefore TR-12 is implemented only as the explicitly labeled **Layer-1 Well-Mixed Turnover Analog (Whole-Gut Layer-3 Blocked on Live-Patch Serialization)**.

## Parser/physics lock notes

Generated configs now carry the WS2A v2 pooled corrinoid initialization `b12.initial_conc = 4.43e-5 mol/m^3`, free fraction `0.1`, and effective-corrinoid analog Kd ratio (`4430` for `eff1pM`, `0.1` for `eff44p3nM`). `ColB` `pI` is a compiled plasmid-library property. The JSON parser exposes no `plasmid_overrides` field for `pI`, so this campaign does not attempt to override it. The compiled default in force is `ColB pI = 4.5`; other JSON-exposed locked numerics are pinned in every generated config and checked by `pin_and_validate_campaign_numerics`.

Compiled-only recorded values include `ColB pI = 4.5`, ColB/ColIa burst size `5.0e4`, ColE2 burst size `5.0e4`, and colicin protease half-life `1800 s`.

## Prepared Layer-1 campaign design

The deterministic generator currently prepares 540 deduplicated cells:

| Block | Cells | Design |
|---|---:|---|
| COL-01 | 120 | rare pulse and balanced 50% positive control; 2 corrinoid levels; 3 arms; 10 paired seeds; 72 h post-invasion |
| COL-04 | 120 | 1% and 2% pulse frequencies; 2 corrinoid levels; 3 arms; 10 paired seeds; 24 h post-invasion |
| COL-04 deduplicated slices | 0 extra Batch cells | 0.5% reuses the 24 h slice of COL-01 rare; 50% reuses the 24 h slice of COL-01 balanced |
| TR-12 turnover analog | 300 | 5 dilution rates; 2 corrinoid levels; 3 arms; 10 paired seeds; balanced 50%; 24 h |

The deduplicated total is 540, not 600, because the 0.5% COL-04 condition is exactly the 24 h slice of the COL-01 rare arm and the 50% threshold-control slice is already present in COL-01 balanced.

## Local smoke measurements

| Measurement | Result | Interpretation |
|---|---|---|
| TR-12 `D=0.60 h^-1`, `shared_null`, 24 h | completed; 351 final agents; type-1/type-2 152/199; `delta_log10(P/S)=-0.117009`; zero toxin kills and zero SOS/lysis deaths | no total neutral washout at the upper dilution endpoint |
| TR-12 `D=0.0333 h^-1`, `shared_null` | dysbiosis guard at step 535, 32,100 s (about 8.9 h), 11,132 agents | human-transit analog is guard-censored before 24 h and cannot supply a valid neutral-control endpoint under locked physics |
| Resident-only `D=0.4 h^-1`, 1,000 founders | 7,529 agents at 24 h; `mu_avg` about `0.000133 s^-1` versus dilution `0.000111 s^-1` | not equilibrium at 24 h |
| Resident-only `D=0.4 h^-1`, 7,500 founders | fell transiently to about 2,864, re-entered the same growth trajectory, then hit dysbiosis guard at step 1,405 (84,300 s, about 23.4 h) with 13,110 agents | no usable sub-guard resident equilibrium; rare-invader “into resident equilibrium” is not representable under the locked zero-C++ configuration |
| Resident-only `D=0.4 h^-1`, 3,000 founders | hit dysbiosis guard at step 1,325 (about 22.1 h) with 11,600 agents | the provisional 3,000-resident pulse burn-in does not survive to the intended 24 h invasion time |
| TR-12 `D=0.4 h^-1`, ColE2 producer, 500+500 founders | stopped after 2,765 s wall at step 1,337/1,440, still incomplete | high-founder producer cost is incompatible with routine full-sweep execution without protocol redesign |
| Pushed CPU image direct smoke | 600 simulated seconds exited 0 | container runtime is functional after the libstdc++ repair |

Consequence measured before the Batch hold: the current generator's 3,000-resident pulse initialization is a controlled-density initial condition, **not** an equilibrium claim, and the resident-only smoke indicates that even this provisional condition is expected to guard-halt before the pulse. It is retained only as a frozen pre-audit design artifact, not as a validated runnable campaign protocol. Realized `N_inv_0`, `N_res_0`, `N_eq`, and `f0` are analyzer outputs from the post-pulse census rather than assumed nominal values.

Machine-readable smoke facts are committed in `ADV013_LOCAL_SMOKE_RECORD.json`.

## Backend validation without submission

The immutable CPU image is recorded in `ADV013_CPU_IMAGE_RECORD.json`. A submit dry-run at execution SHA `1b5220019d234019ab8b43d2c1a768579015c5a5` validated:

- queue `gutibm-cpu-spot` is ENABLED/VALID;
- its compute environment is SPOT and exactly `c6i.large`;
- the immutable image digest is runtime-equivalent to the execution source;
- the deduplicated array size is 540;
- no AWS Batch array job was submitted.

The full-submission path is fail-closed: it refuses to submit without a completed 20-seed canary record and again refuses if scaling the measured canary producer runtime across all cell horizons projects more than 15 USD at the conservative 0.034 USD/h planning bound. This is a conservative upper-bound gate, not a cost invoice.

The cost record cannot be final until an authorized canary/full array runs. The collector records measured child wall-hours and uses the current Spot quote when IAM permits it; otherwise it records the conservative repo-documented planning bound of 0.034 USD per c6i.large-hour and labels the result as an upper-bound estimate rather than an invoice.

Inference, not a submission-ready price: scaling the prior WS2A mean 24 h child runtime (`1342.7 s`, measured at the much cheaper 60+60-founder operating point) linearly by the proposed horizons gives about 358 instance-hours for 540 cells, or 12.2 USD at the 0.034 USD/h planning bound before Spot/VM performance differences. That is already close to the 15 USD cap; the measured 500+500-founder producer smoke is far more expensive, so the frozen pre-audit design has no credible cost margin.

## Analysis contract

`analyze_adv013_results.py` writes:

- `col01_per_arm_summary.csv`
- `col04_freq_per_arm_summary.csv`
- `tr12_turnover_per_arm_summary.csv`
- `adv013_paired_stats.json`
- `adv013_block_summaries.json`

Measured row-level observables include exact post-pulse `N_inv_0`, `N_res_0`, `N_eq`, `f0`, 24 h/end producer fractions, `log10(P/S)` changes, finite/censored relative fitness, establishment indicators, extinction indicators, cumulative toxin-kill deaths, cumulative SOS/lysis deaths, dilution outflow, and termination provenance. Paired tests are exact Wilcoxon signed-rank tests with seed-paired differences and bootstrap mean intervals; TR-12 additionally computes Spearman rank correlation only across dilution points with valid 24 h measurements.

`Private-Carbon Rescue (+4% sorbitol): Out-of-Scope (Single-Carbon Engine Limit)`.


## Verification at the boundary handoff

| Gate | Result |
|---|---|
| Python lint | `ruff` passes for the ADV-013 harness and test |
| Python tests | 464 passed, 4 deselected (`python/tests`, non-integration) |
| C++/CMake diff | empty for `src/`, `include/`, `tests/`, and `CMakeLists.txt` |
| Raw HDF5 added by this branch | none; the experiment ignores `*.h5`/`*.h5.gz` and outputs are not committed |
| GPU-hours | 0.0 GPU-h; no GPU queue/image/job was used |
| AWS Batch campaign | not submitted; no campaign job ID, instance-hour measurement, or invoice-style cost exists yet |

## Current verdict

No biological benchmark verdict is claimed. The measured protocol boundary is that locked WS2A `vitro_chemostat` physics supports the balanced TR-12 turnover analog at intermediate/high dilution but does not provide a validated resident-equilibrium rare-invader state at `D=0.4 h^-1`; the human-transit `D=0.0333 h^-1` endpoint is guard-censored before 24 h. Further Batch execution awaits the separate operating-envelope/protocol audit.
