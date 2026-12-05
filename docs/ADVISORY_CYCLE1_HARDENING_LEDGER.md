# Advisory Cycle 1 hardening ledger

Date: 2026-12-01. Baseline: `f2601e3f54fdb180472917de09f79de2351b8f15` (`f2601e3`).

This ledger is the handoff for the first Advisory Board hardening stage. It is not a campaign result and does not authorize a full Batch array.

## Settled inputs — do not re-derive

- The exact-`f2601e3` physical AWS Batch T4 gate completed successfully in [run 46552368571](https://github.com/bckirkup/GutModelBacteriocins/actions/runs/46552368571): 25/25 GPU-labelled tests passed on hardware, including `mpi_gpu_multi_rank` and `cuda_aware_mpi_reaction`. PR [#499](https://github.com/bckirkup/GutModelBacteriocins/pull/499) made future CloudWatch logs durable as GitHub artifacts and merged. The immutable preserved transcript is `bench_results/f2601e3_baseline_gate/gpu_device_tests_run46552368571.log.gz`; the uncompressed transcript SHA-256 is `1e69e30f48f3fd7a16ae000c19eb5d247983ef7b1c27c7bb460eaa6bb2630468`.
- Main CI at `f2601e3` had already passed unit, integration, MPI/HDF5, CUDA compile, GPU-labelled, sanitizer, and parity checks in [run 45694000284](https://github.com/bckirkup/GutModelBacteriocins/actions/runs/45694000284). The integration transcript records `hdf5_roundtrip_parallel`, `hdf5_checkpoint_parallel`, `mpi_multi_rank`, `vbf_mucin_stoichiometry_mpi`, and `mpi_four_rank` passing, with 29/29 integration/slow/benchmark tests passing. The immutable preserved transcript is `bench_results/f2601e3_baseline_gate/main_ci_run45694000284.log.gz`; the uncompressed transcript SHA-256 is `08a23d689cec2fafdc27a817803244dc271c999e6c833ea937b3291cec358ad9`. The separate SonarCloud failure was a real mainline security-rating blocker, not a spurious red x.
- Lightweight post-merge Layer-2 and Layer-3 diagnostics at `f2601e3` passed their narrow checks: multi-live reseeding/death ledgers, crypt/O₂/live-delivery/prophage closure, genotype-preserving reattachment, live-patch deposits, and wipe recolonization. These short diagnostics did not measure 24–72 h occupancy saturation.
- PR [#501](https://github.com/bckirkup/GutModelBacteriocins/pull/501) measured the existing `VoxelBox` near/far partition as exact on 100/200 µm campaign-scale test cases, including periodic wrapping and a cutoff arm with nonzero far-field contribution. No FMM semantic fallback change was needed.
- PR [#500](https://github.com/bckirkup/GutModelBacteriocins/pull/500) merged the corrinoid timestamp fix and the split between community prophage induction rate and at-risk inducible-lysogen hazard.
- PR [#503](https://github.com/bckirkup/GutModelBacteriocins/pull/503) merged the `gpu_cost_benefit.py report --output` path-write fix. After merge, SonarCloud reported zero open vulnerabilities.
- PR [#509](https://github.com/bckirkup/GutModelBacteriocins/pull/509) is the proposed FMM campaign-ergonomics hardening branch. It adds optional `qssa.fmm_near_cutoff` (unset preserves legacy `toxin_cutoff` partitioning), sets Spec 14 §8 generation to `use_fmm=true`, `fmm_theta=0.3`, and `qssa.fmm_near_cutoff=20e-6`, and fixes the measured FMM weighted-retardation initialization bug that had suppressed far-field contributions. Local regression measurements on the branch: 100-source small-domain campaign partition rel-L2 `0.0078` at `theta=0.3`/20 µm; solver partition parity rel-L2 `1.43e-16`.

## New numerics measurements in this stage

Measured locally on the PR [#502](https://github.com/bckirkup/GutModelBacteriocins/pull/502) branch at `1e2382a4c5bca17aa5df4efec835c744391918d2` with the serial build, 30 biological steps (`bio_dt=60 s`, 1800 s horizon), seed `20260901`:

| arm | domain | result |
|---|---|---|
| `vitro_producer` | 100 µm cube | exit 0, `horizon_reached`, 120→120 agents, no reaction-clip closure violation |
| `vivo_producer` | 200×200×100 µm | exit 0, `horizon_reached`, 120→102 agents, no reaction-clip closure violation |

In the vivo smoke, `qssa.drift_envelope_policy=auto` activated the physical sealed-kernel path at measured `Pe_z=0.114749` (threshold `0.05`). These are short numerics smokes only; they are not outcome evidence and do not measure long-horizon occupancy or selection.

## Inferred, not measured

- Passing short Layer-2/3 diagnostics mean there is no evidence in those probes that the post-#487/#489/#491 mechanisms are broken. They do not rule out longer-horizon reseeding, bloom-freeze, crypt-drift, or occupancy-saturation failures.
- The zero-tolerance reaction-clip guard did not fire in the two 30-step campaign smokes. This does not prove it will remain silent over 6 h/10 d or across seeds.
- `drift_envelope_policy=auto` is physically motivated and now smoke-tested for dispatch, but killing/induction outcome movement relative to the legacy warning mode remains unmeasured.

## Open hypotheses / next measurements

1. Commit a lightweight multiscale harness measuring reseeds, BloomHalted state, patch occupancy/drift, count-thresholded occupancy, and ledger closure over compressed but physically labelled horizons before proposing host transit/stool-mass/mix-washout changes.
2. Measure 24–72 h occupancy saturation explicitly; do not infer it from the short diagnostics above.
3. Before any full Spec 14 Batch array, satisfy the campaign gate: geometry/seed validation, local smoke, then a canary of at least 20 seeds at one cell. Stop after the canary and report; the user decides whether the full campaign runs.
4. If a canary trips `closure_violation`, inspect the preserved failed HDF5 artifact and carbon solve rather than relaxing the guard by default.

## Next decision

Review/merge PR [#509](https://github.com/bckirkup/GutModelBacteriocins/pull/509) if its checks are acceptable. The next campaign step is the Spec 14 geometry/seed validation, local smoke, and at least a 20-seed one-cell canary; stop after the canary for the user decision. Do not start a full Batch array from this ledger.
