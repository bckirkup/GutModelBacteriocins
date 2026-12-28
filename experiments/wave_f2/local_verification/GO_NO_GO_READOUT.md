# PR #636 Layer-1 implementation and local verification readout

## Verdict

**NO-GO for Wave F2 release-candidate use.** The two RFC mechanisms are implemented as
default-off CPU physics and preserve the measured Wave F1/F4 baseline canonical state
bit-for-bit, but the widened L1 coefficient screen finds no admissible coefficient pair
and no contiguous plateau. Do not build or push ECR, do not change production Wave F2
manifests/configs, and do not treat PatchTableV2 calibration as unblocked. Any further
mechanism requires a new RFC rather than coefficient fitting inside this campaign.

## Evidence status

| Gate/evidence | Local result | Release meaning |
|---|---|---|
| Exact-state non-interference | PASS: 30/30 strict exact-equality comparisons bit-identical; 2/2 pure-tabulated dead-key rejection checks pass | mechanisms are dormant on existing Wave F1/F4/F2 CPU paths |
| Enabled-mechanism determinism/restart | PASS: repeat and continuous/restart split bit-identical, with exact additive continuity for the two documented non-checkpointed counters | L0 enabled-mode checkpoint evidence passes |
| L0 build/parser/unit behavior | CPU evidence passes; CUDA build/F4a GPU fixture pending pre-ECR, not waived | implementation-level CPU evidence only; GPU release gate remains incomplete |
| L1 widened parameter screen | FAIL: 11/96 individual cells pass; 0/12 coefficient pairs admissible; largest contiguous plateau size 0 | decisive release NO-GO |
| L2 breadth/midpoints | BLOCKED: no admissible L1 coefficient set | not waived; no arbitrary coefficients selected |
| L2 structural-prior tails | BLOCKED for the same reason | not waived |
| L3 20-seed canary | BLOCKED for the same reason | not waived |
| L4 F2b six-condition smoke | BLOCKED for the same reason | not waived |
| L4 F2c producer/kill-null smoke | PASS: producer/kill-null accounting correct and dead-key rejection returns rc=2 | pure-tabulated cross-layer plumbing works |

## L1 measured result

Full matrix: 12 coefficient pairs x 8 cells = 96 rows at 24 h, central structural priors
(`lambda_ret = 30 um`, `R_c = 3 um`), seed 20262001. 93/96 rows reached horizon; 3 dense
high-supply rows hit the preregistered 7200 s timeout (all failure-certain, see below).

| u_ret (m/s) | phi_arrest | passing cells / 8 | INV-A2 pass / evaluable contexts |
|---|---|---|---|
| 1e-8 | 0.14 | 1 | 2 / 4 |
| 1e-8 | 0.25 | 1 | 2 / 4 |
| 1e-8 | 0.50 | 2 | 1 / 4 |
| 3e-8 | 0.14 | 2 | 2 / 4 |
| 3e-8 | 0.25 | 2 | 2 / 4 |
| 3e-8 | 0.50 | 3 | 2 / 4 |
| 1e-7 | 0.14 | 0 | 2 / 4 |
| 1e-7 | 0.25 | 0 | 1 / 4 |
| 1e-7 | 0.50 | 0 | 1 / 4 |
| 3e-7 | 0.14 | 0 | 1 / 4 |
| 3e-7 | 0.25 | 0 | 0 / 3 (1 unevaluable: timeout) |
| 3e-7 | 0.50 | 0 | 0 / 3 (1 unevaluable: both rows timeout) |

INV-A2 across the whole grid: 16 pass, 30 violations, 2 unevaluable of 48 contexts.

Decisive measured facts:

- All 48 low-supply (`s = 0.25`) rows completed. 47/48 remain in positive terminal drift
  above the +0.05/h stationarity bound (up to +0.23/h); the one remaining row is flat only
  because the population collapsed below the positivity floor (terminal mean 100 cells/mm2,
  final N = 8). No low-supply cell passes at any coefficient pair.
- Because pair admissibility requires all 8 cells to pass, every coefficient pair is
  non-admissible on completed low-supply evidence alone. The no-plateau verdict does not
  depend on treating the high-supply timeouts as failures.
- All 11 individually passing cells are high-supply (`s = 4.0`) rows at weak retention
  (`u_ret <= 3e-8`); they are isolated points, not a plateau, and their coefficient pairs
  fail at low supply.
- Strong retention compresses high-supply populations far beyond the packing ceiling
  while remaining nonstationary. Measured examples at 24 h:
  - Crypt/healthy/s=4 at u=3e-7, phi=0.25: K_micro = 614,962 cells/mm2, slope +0.067/h,
    N = 64,762, mean z = 0.078 um above the epithelium, mean realized mu still positive
    at 7.4e-6/s.
  - Crypt/anoxic/s=4 at u=3e-7, phi=0.50: K_micro = 465,543 cells/mm2, slope +0.256/h,
    mean z = 0.185 um, mean realized mu = 3.1e-5/s.
  - ExposedDistal/healthy/s=4 at u=1e-7, phi=0.25: K_micro = 483,962 cells/mm2,
    slope +0.118/h.
- INV-A2 is not repaired anywhere on the grid: 30 of 46 evaluable contexts violate
  Exposed >= Crypt (e.g. exposed/crypt K ratios of 0.07-0.40 in several contexts).
- Timeout rows: 3 dense high-supply rows hit the 7200 s cap. For each one the
  conservative terminal-mean lower bound — treating every unrecorded terminal snapshot
  as zero cells — is already far above the 65,000 cells/mm2 packing ceiling, so the
  packing failure is mathematically certain rather than inferred:
  ExposedDistal/healthy/s=4 at phi=0.25: >= 578,200 cells/mm2;
  Crypt/healthy/s=4 at phi=0.50: >= 390,146 cells/mm2;
  ExposedDistal/healthy/s=4 at phi=0.50: >= 133,578 cells/mm2.
  All three were still growing when terminated (the Crypt row at N = 90,749 with mean
  realized mu = 2.4e-5/s).

Inference, not a fitted claim: the RFC's structural warning is realized. Weak retention
leaves low-supply populations in positive endogenous drift over 24 h (nothing arrests
growth at low density). Stronger retention accumulates cells against the epithelium but
compresses them into a layer ~0.1-0.2 um thick — thinner than one cell radius — where the
radius-3 um spherical probe volume is dominated by empty space even at extreme 2D packing,
so the computed occupied-volume fraction never approaches phi_arrest and realized growth
stays positive. The 3D free-volume closure as specified cannot arrest growth below the
mandated 65,000 cells/mm2 ceiling under the measured spatial organization. This is a
mechanism/acceptance mismatch, not proof that no different crowding observable could work.

Hypothesis only, not measured: some low-density positive-drift rows might eventually
reach a density-dependent stationary state beyond 24 h. That cannot satisfy the
preregistered gate and was not tested.

## Non-interference evidence

Strict CPU exact-state evidence uses clean `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` as
the primary oracle with the test-only compiled raw-state digest harness on both sides:

| Comparison | Result |
|---|---|
| baseline omitted keys vs candidate omitted keys | 8/8 bit-identical |
| candidate omitted vs candidate explicit `enabled=false` | 6/6 bit-identical (F2c instead requires dead-key rejection) |
| candidate repeat determinism | 8/8 bit-identical |
| candidate continuous vs checkpoint/restart split | 8/8 canonical-state identical plus required counter continuity |
| pure-tabulated F2c explicit-false dead-key rejection | 2/2 rejected as required |

Ledger: `ledgers/exact_state_regression_openmpi.json` (overall_pass = true, 40 rows
including supplemental archival rows).

The canonical contract excludes run provenance, the newly added observational
`negative_o2_excursions_cumulative` summary scalar, the two documented non-checkpointed
cumulative observability counters in restart comparisons (with exact additive continuity
required), and the pre-existing restart-window-dependent nested F2b derived summary
groups. Those exclusions are explicit in the committed ledger; physical canonical state
equality is strict raw IEEE/integer/string equality after canonical ordering — not
statistical similarity. Clean `5cef4d36` reproduces the same F2b continuous/split digest
behavior, so that scoped restart difference is pre-existing rather than introduced by
this branch.

The one-time user-approved archival image pull was performed (digest
`sha256:31b7ab35...` verified). All 8 supplemental archival rows exit rc=0 on both
sides. They are not strict equality evidence: 2/8 canonical digests match (the two short
F2c smokes), while 6/8 differ under the archival runtime/toolchain (F1a/F1b agent-level
paths, F2a nutrient-flux counters only, F2b nested live-slot bytes). These differences
are recorded openly in the ledger and do not weaken the primary clean-source oracle.

Wave F1/F4 generated-manifest scan: 608 JSON files scanned, zero occurrences of the new
keys. The Wave F1/F4 source-tree diff is empty.

## L0 evidence and caveats

- Serial (`-Wall -Wextra`) and MPICH warning builds complete rc=0 with zero warnings in
  branch-modified files; remaining warnings are confined to pre-existing untouched test
  files. Canonical runtime evidence uses OpenMPI because measured MPICH ch4:ofi tiny-grid
  np4 chemistry reductions were pathologically slow on this VM (~30 s/step vs ~1 s/step).
- OpenMPI full CTest on the final merged tree: 203/203 passed, 0 failed (GPU tests skip
  cleanly with no CUDA device). `space_retention` passes, covering flat/nested
  parser ingestion, validation/GPU fail-closed behavior, pure-tabulated dead-key
  rejection, probe geometry, crowding endpoints and recovery, carbon-demand consistency,
  zero RNG consumption, retention/crowding graded sensitivity, synchrony, maintenance
  invariance, and F2b live inheritance. `mpi_four_rank` passes.
- Non-integration pytest: 835 passed, 4 deselected. The full run completed before later
  verification-harness-only commits; those commits do not touch production C++ or the
  `gut_ibm_tools` package, and the affected Wave F2 harness surface is covered by the
  post-change targeted run (14/14 passed) plus CI, which reruns the full pytest suite on
  the final tree.
- CI-pinned Ruff 0.16.0 passes on the Wave F2/local-verification scope.
- CUDA build and F4a GPU fixture remain pending pre-ECR because the verification VM has
  no CUDA driver/device (`nvcc`, `nvidia-smi`, and `/dev/nvidia*` absent). This is
  explicitly not waived; the GPU plus enabled-mechanism fail-closed path is parser-tested
  but no GPU binary was built.

## F2b/F2c status

F2b coefficient inheritance is covered at unit level for Crypt, ExposedProximal, and
ExposedDistal live patches, and live provenance serializes the exact mechanism
coefficients. The six-condition 24 h production smoke is blocked because L1 selected no
admissible coefficient set; no arbitrary coefficients were substituted.

F2c producer/kill-null smoke passes (`ledgers/l4_f2c_only.json`): producer cumulative
colicin kills 0.00024114065994086884 vs kill-null exactly 0.0, both with nonzero SOS
lyses, maximum ledger relative error below 6.8e-15, and explicit Layer-1 dead keys
rejected with rc=2.

## Provenance and exclusions

- Candidate binary SHA256: `a03ed21d40421080235d4b71ad69715dcad32420f74fb5ed3dc7fb72705cce50`.
- Baseline OpenMPI binary SHA256: `16e4847c5682fce5d1bf1f88011e1fc2b51e7aab03e9ea4be1b69cd2bf65a804`.
- Candidate embedded provenance is `35d6feb1843d0a4010242071cfc9dde88a4c0c82-dirty`.
  Production `src/` is unchanged after implementation commit
  `bb53e12f3371af8b65d53eaf8ab26ca95bcd8ebd` (`git diff bb53e12..HEAD -- src` empty);
  later commits are tests, harness, evidence, or merges of evidence-only mainline
  changes.
- Raw `.h5/.h5.gz` files are not committed, per the explicit prohibition. Committed
  ledgers contain exact input config hashes, metrics, termination causes, and artifact
  SHA256 digests. This is a deliberate user-instructed deviation from RFC Section 6.6's
  older raw-output archival wording.
- AWS use was limited to the explicitly approved one-time archival-image pull. Zero AWS
  Batch submissions, zero ECR pushes, zero edits to production Wave F1/F4/F2
  manifests/configs.
- Scan compute note: 2-CPU VM; the 96-row final-binary matrix ran at 2 workers over
  ~16 h wall clock (~19 CPU-hours of row wall time, all rows executing the same final
  OpenMPI binary `a03ed21d...`; no reused rows).
  Three dense rows hit the preregistered 7200 s per-row timeout; they are labeled
  `timeout_7200s` in the finalized ledger (the first-pass scan harness mislabeled them
  `startup_error`; `finalize_l1_l3_ledger.py` corrects this and records artifact hashes).

## Post-scan review hardening

Four reviewer-identified defects were fixed after the scan completed. None of them
alters any committed measurement:

1. **Periodic-seam partial-cell coverage** (`spatial_hash.cpp`): when a periodic axis
   ends in a partial hash cell, wrap paths crossing the seam span less physical distance
   per index step than the uniform-cell bound assumes, so the occupancy query could miss
   near-seam neighbors. Fixed by widening the periodic scan span by one cell (callers
   exact-filter with the minimum-image distance, so over-fetching is behavior-neutral).
   Every verification geometry — the 300x300 um scan/F2a domains with 10 um hash cells —
   has exact-multiple axes with no partial cells, so the fix cannot change any measured
   scan, exact-state, or restart result; a dedicated partial-seam regression test was
   added and passes.
2. **Probe radius vs MPI ghost halo** (`input_parser.cpp`): enabled
   `space_limited_growth` now fails closed when `probe_radius_m` exceeds
   `domain.ghost_width`, since ghost exchange only covers that halo. All verified
   configurations use probe 3 um vs the 10 um default halo and are unaffected.
3. **Scan harness stale-artifact reuse** (`run_l1_l3_verification.py`): a failed rerun
   now deletes any stale HDF5 before executing, so a later resume cannot misattribute a
   prior artifact to new inputs. No scan row was ever reused (all 96 rows executed the
   final binary in one continuous run), so the committed matrix is unaffected.
4. **Scan harness relative-workdir resolution** (`run_l1_l3_verification.py`): CLI paths
   are canonicalized/validated up front; the scan used absolute paths throughout.

Additionally, the test-only digest harness was ported to both HDF5 API generations
(1.10 legacy and 1.12+ versioned `H5Oget_info3`) after CI exposed the newer runner
toolchain, and variable-length string handling was modernized. The rebuilt harness
reproduces the committed ledger digests bit-for-bit (verified on the F1a candidate
artifact), so the exact-state evidence stands unchanged.

The mechanisms remain default-off; none of these fixes touches any default-off physics
path, so the strict non-interference evidence requires no re-execution. The scan verdict
is doubly unaffected: the seam fix is behavior-neutral in exact-multiple geometries, and
seam undercounting would in any case only have *reduced* crowding attenuation — the dense
overpacking failure mode is structural, not seam-dependent.

## Next decision

Accept the NO-GO and retire this mechanism pair for PatchTableV2 v1, or author a new RFC
for a physically different retention/crowding closure (e.g. a 2D projected-area or
epithelial-layer occupancy observable, an adhesion/trapping state rather than a drift
velocity, or a different acceptance horizon). Do not tune `phi_arrest` upward, add a
global cap, relax INV-A2/packing/stationarity, or launch AWS Wave F2 from this result.
