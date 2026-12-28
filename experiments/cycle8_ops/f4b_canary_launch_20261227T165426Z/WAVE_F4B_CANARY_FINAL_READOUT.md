# Wave F4b Canary Final Readout

Launch ID: `20261227T165426Z`

## Verdict

**PASS — both authorized one-cell Wave F4b canaries satisfy the operational canary gate.** All 40 Batch children succeeded, all 40 collected outputs are readout-valid, and the strict collection/reporting path found zero failures. This is an operational launch-readiness gate, not the Tier-2 scientific production readout. No full production array is authorized or submitted by this artifact.

## Execution completion

| Sub-wave | Canary cell | Parent array | Batch outcome | Readout-valid |
|---|---|---|---:|---:|
| `F4b_primary` | `susceptible / cole2 / 1pM` | `ef624193-3f92-4737-b2e5-96ffe304b357` | 20/20 `SUCCEEDED` | 20/20 |
| `F4b_interaction` | `inducible_lysogen / cole2 / 1pM` | `57f3e69f-d047-4f61-b90b-03618ca80513` | 20/20 `SUCCEEDED` | 20/20 |

There were zero terminal Batch failures, zero repair jobs, zero replacement jobs, zero cancellation/termination actions, zero checkpoints, and zero additional submissions after the two authorized canary arrays.

## Immutable identity and trajectory validation

The final validation passed independently for all 40 collected HDF5 outputs:

- embedded `git_sha` exactly `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` in 40/40 arms;
- embedded container digest exactly `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` in 40/40 arms;
- oxygen-Robin backend exactly `host_forced_delivery` in 40/40 arms;
- GPU-compiled binary true in 40/40 arms;
- `termination_reason_code=0`, `termination_step=14400`, and `termination_time_s=864000.0` in 40/40 arms;
- summary trajectories start at step 0, reach step 14400, and have zero missing rows in 40/40 arms;
- species conservation validation passed in 40/40 arms.

## Population outcomes

These are operational sanity outcomes only, not production effect-size estimates.

| Sub-wave | Final population min | Median | Max | Zero-final arms |
|---|---:|---:|---:|---:|
| `F4b_primary` | 19 | 56 | 92 | 0 |
| `F4b_interaction` | 17 | 61 | 122 | 0 |

## Measured runtime and fallback Spot planning cost

Batch runtime is measured instance-hours, not billed-cost telemetry.

| Sub-wave | Total GPU-instance-hours | Mean/arm | Max/arm | Fallback cost at `$0.42`/GPU-h |
|---|---:|---:|---:|---:|
| `F4b_primary` | 2.7944694444444442 | 0.13972347222222223 | 0.1441838888888889 | `$1.1736771666666665` |
| `F4b_interaction` | 2.868706388888889 | 0.14343531944444446 | 0.1492447222222222 | `$1.2048566833333334` |
| **Both** | **5.663175833333334** | — | — | **`$2.37853385`** |

The measured total is slightly below the prelaunch measured-anchor projection of 5.690500777777778 GPU-hours / `$2.3900` for both canaries.

## Evidence files

- Launch record: `WAVE_F4B_CANARY_LAUNCH_RECORD.json`
- Final scan: `WAVE_F4B_SCAN_20261227T201029Z.json`
- Strict collection: `f4b_collection/CYCLE8_COLLECTION.json`
- Canary gate readout: `WAVE_F4B_CANARY_READOUT.json`
- Independent identity/trajectory validation: `WAVE_F4B_CANARY_FINAL_VALIDATION.json`

Raw `.h5` outputs were used locally for validation but are gitignored and are not committed.

## Stop condition

The standing canary gate is now read out. **Stop here.** Any full `F4b_primary` or `F4b_interaction` production submission requires Benjamin's explicit authorization.
