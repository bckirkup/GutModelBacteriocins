# Wave F2 Successor Follow-up Diagnostic Readout and Decision Memo

**Status:** final diagnostic readout
**Execution SHA under test:** `19568a0db9032d920e5901598af5d28ae7e4140f`
**Archival baseline:** `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` / immutable image `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
**Scope:** diagnostic evidence and gate-amendment options only. No production Wave F2a/F2b/F2c manifests or configs were edited; no `v2.1.0` promotion was performed; the archival image was not modified, overwritten, or retagged.

## Evidence of record

Machine-generated evidence is committed under `ledgers/` and `generated/`:

- `ledgers/o2_excursion_diagnosis.json`: exact checkpoint-resolved probe of the original successor O2 event burst, including per-cell coordinates, magnitudes, mass accounting, final grid minima, restart parity, and forced stiff-z comparison.
- `ledgers/o2_replication_archival_comparison.json`: five-seed 24 h successor replication and five-seed archival default-off contrast for `ExposedProximal / inflamed / s = 4.0`.
- `ledgers/extended_horizon_analysis.json` and `ledgers/extended_horizon_collection.json`: 240-arm 48 h L2/L3 successor analysis across the PR #648 selected pair and two one-factor L1-passing neighbours.
- `ledgers/tail72_analysis.json` and `ledgers/tail72_collection.json`: 70-arm 72 h targeted stationarity-tail campaign.
- `ledgers/tail96_analysis.json` and `ledgers/tail96_collection.json`: 50-arm 96 h bounded confirmation campaign.
- `o2_probe_instrumentation.patch`: exact temporary diagnostic instrumentation patch. It was **not** merged into the implementation; the working tree was restored afterward.

Relevant AWS array jobs: 48 h extended `d182bef8-0be0-47f8-8a47-1d0fdb538c5c`, `47d3bc5f-e37c-4e82-919f-bbd87f54c605`; O2 successor `146b931d-a08b-4c56-b732-5e15d73afd7f`; archival baseline `38ecf6b2-26be-4ed6-bcb0-a119f87b28bb`; exact checkpoint probe `aeb4607f-4c79-4d2e-9259-a97d928301a4`; 72 h tail `d11dc228-9299-4bd5-9bda-5981bf4650cd`, `9ac66da9-d68e-4da5-a858-0dcd28db5ea2`; 96 h tail `a210a9ad-88db-4bc4-b41f-33de50e2171c`, `24080156-9070-4c0e-837c-a46d608eef49`.

## Executive decision

1. **Task 1 root cause is resolved.** The negative-O2 events are a documented intra-step directional-splitting artifact of the pre-existing historical delivery solver, not a successor solver regression and not measured persistent negative oxygen or mass-closure failure. The original hard `negative_o2_excursions == 0` gate is inconsistent with the solver numerics whenever the inflamed low-VBF preset uses the historical path.
2. **Task 2 root cause is resolved.** The 24 h failures are a mixture of slow post-founder convergence and stochastic small-population slope-estimator variance. High-population Crypt/healthy branches really do continue growing past 48 h but asymptote by 96 h; low-population branches can still produce large transient 6 h slopes even around a finite plateau. No finite horizon makes a hard fixed-seed 6 h binary statistically robust.
3. **Recommended minimal amendment:** adopt the O2 gate-semantics correction, move the equilibrium horizon to 72 h (terminal window 66–72 h), and replace the stochastic-canary slope binary with a pre-registered replicate/ensemble stationarity criterion. Keep positivity, packing, mass closure, INV-A2 as mean-`K_micro`, and non-interference gates unchanged.
4. **No implementation PR is justified from this diagnostic package.** No unambiguous non-interfering numerical bug fix was identified. A solver positivity rework would be a model/numerics change requiring its own validation campaign.
5. **Production Wave F2 remains on hold** until the researcher accepts/rejects the RFC amendment and runs the amended verification/calibration campaign.

## Task 1 — Negative-O2 excursions

### Measured

1. **The solver implementation is pre-existing.** `src/fields/chemical_field.cpp` is byte-identical at archival `5cef4d36` and successor `19568a0d` (`sha256:4313fcfe74a2280a771b7f2af45df3a171e387e73b91b65acb7d0b3d7a2e9573`).
2. **The original 75 events are one internal directional-solve burst, not 75 persistent states.** In the exact checkpoint-resume probe of seed `20262001`, all 75 events occur at absolute step 1326 in the y-directional delivery solve. They form one complete periodic line at `ix=46, iz=0`, `iy=0..74`.
3. **The undershoot is small and transient.** Event concentrations are `-7.83e-5` to `-3.23e-4 mol/m3` against line-entry concentrations `+0.0161` to `+0.0343 mol/m3`. Every post-step oxygen grid cell remains positive throughout steps 1321–1380 (`minimum final-grid oxygen >= 0.033 mol/m3`); there are zero final-state negative grid cells.
4. **The proportional negative-state mass is tiny in this instance.** Summed mass is `4.12e-21 mol`, versus approximately `1.74e-12 mol` agent O2 uptake per step (`2.36e-9` relative). This bounds the magnitude of the documented artifact in the original verification failure instance; it is not a general proof for every future configuration.
5. **`clip-to-flux` stayed zero because no final post-step negative concentration was clamped.** `reaction_clip` records mass removed by final clamping. Internal directional-substep undershoots are accounted separately as negative-delivery events/mass; when the complete-step solve recovers positivity without clamping, `reaction_clip` is zero.
6. **The original successor event is stochastic but reproducible in kind.** In the five-seed 24 h successor replication, seeds `20262001` and `20262203` each record exactly 75 events (one complete 75-cell line); the other three record zero. All five successor seeds have zero retries, zero infeasible events, rationing factor 1.0, and zero delivery reduction.
7. **The archival baseline empirically enters the stronger end-of-step delivery-limitation pathway.** In matched seed `20262001`, archival default-off final `N=7941` versus successor `N=1456`, with `603` O2 delivery retries, minimum cumulative rationing factor `0.5`, and `7.82e-11 mol` delivery reduction against `4.20e-10 mol` uptake demand. Other archival seeds (`N=1296–2600`) have zero retries. The archival HDF5 schema predates the negative-excursion counter, so exact internal-event parity is not observable.
8. **The phenomenon is broader at 48 h but remains internal in successor arms.** Inflamed high-biomass 48 h groups accumulate up to `19,015,359` internal events, while healthy/anoxic groups remain zero. Across those successor groups, delivery retries, infeasible events, rationing below 1.0, and delivery reduction are all exactly zero.
9. **The stiff z-coupled solver is normally inactive in inflamed presets.** Activation is `(max_vbf * dt / 3) >= 0.5`. Inflamed `vbf_sink=2e-4 s-1` gives `0.004` at `dt=60 s`; healthy (`0.4 s-1`) and antibiotic (`0.04 s-1`) exceed threshold. Thus inflamed cases use the sequential historical x/y/z delivery solver.
10. **Forcing stiff-z removes the probe burst but changes the model state.** It produces zero events and zero final-grid negative cells, but `N=1437` versus continuous/standard `N=1441` at step 1380 and minimum cumulative rationing `0.831`. It is mechanistic evidence, not a bit-for-bit non-interfering fix.
11. **This artifact class was already measured and deliberately accepted in the historical solver path.** PR #390 documentation (`docs/EXTERNAL_AUDIT_2026-08.md`, `docs/LANDMINES_ARCHIVE.md`) records that intra-step x/y negative delivery excursions are directional-splitting artifacts of zero-order prescribed uptake; end-of-step positivity and machine-precision ledger closure remained intact. A per-axis cap eliminated events but deferred 99.94% of prescribed mass and changed even saturated regimes, so enforcement was explicitly rejected. `docs/MULTISCALE_REDESIGN_TRACKS.md` states that stiff O2 is an activation-envelope solver, not a global replacement, and the historical path is retained outside that envelope.

### Inferred root cause

The measured mechanism is the **documented operator-splitting artifact of the pre-existing historical delivery solver**, exposed by successor-induced biomass spatial organization in low-VBF inflamed oxygen regimes. Zero-order prescribed uptake is subtracted independently in each directional substep. Under low oxygen and spatially localized demand, a periodic lateral line can go slightly negative inside one sweep even though z/boundary resupply restores positivity by end of step.

This is not a successor-introduced solver regression and, under the repository's own PR #390 decision, not an unambiguous numerical bug. It is also not evidence of persistent negative oxygen or mass-closure failure in the measured successor arms. The pre-registered gate conflated a raw internal numerical diagnostic with a hard closure violation.

### Remaining measurement gap

`negative_delivery_events` is exported, but negative-excursion created mass is not currently exported in the HDF5 nutrient-flux summary; it was measurable here only through temporary instrumentation. If the researcher wants a mass-fraction escalation threshold rather than a diagnostic count alone, a future observability-only patch should export the already-accounted negative-delivery mass. That is not a solver bug fix and was not implemented in this package.

## Task 2 — Terminal-window convergence tail

### Measured

1. **The original fixed verification seed passes all four original failing L2 cells at 48 h across all three nearby L1-passing pairs.** At `(c_site=1e13, theta_arrest=0.030)`, 42–48 h endpoint slopes are: Crypt/healthy/s=0.5 `+0.0043`; ExposedDistal/healthy/s=1.0 `+0.0042`; ExposedDistal/inflamed/s=0.5 `-0.0008`; ExposedDistal/inflamed/s=1.0 `-0.0017 h-1`.
2. **The three ExposedDistal L2 failures are slow post-founder convergence, not small-N noise.** Populations were already hundreds of cells at 18–24 h. At 42–48 h their ensemble means are `+0.004` to `+0.015 h-1`, and all 10 replicates pass the endpoint binary in every ExposedDistal group.
3. **Crypt/healthy/s=0.5 has a real high-population slow-growth tail at 48 h.** At `(1e13,0.030)`, 3/10 replicates exceed `+0.05 h-1` over 42–48 h. These are sustained trajectories, not one-cell fluctuations: seed `20262208` grows `654 -> 934`; seed `20262209` grows `566 -> 770`.
4. **Those high-population branches asymptote by 96 h.** Endpoint slopes for seeds `20262207/08/09` decay from `+0.0287/+0.0594/+0.0513 h-1` over 42–48 h to `+0.0011/+0.0028/+0.0055 h-1` over 90–96 h. Their populations plateau around `N=1678–1954`, far below packing.
5. **Low-population stochastic oscillations remain large even at plateau.** Original seed `20262001` falls from `N=105` at 84 h to `N=50` at 96 h, yielding `-0.078 h-1` over 90–96 h despite no extinction or packing failure. The 96 h ensemble mean is flat (`-0.0016 h-1`, CI half-width `0.0201`), but the fixed-seed hard binary fails. This is direct evidence that no horizon length alone makes a single-seed 6 h endpoint gate robust.
6. **At 72 h, all three Crypt/healthy parameter-pair ensembles are operationally stationary.** All 10 replicates pass the endpoint binary at windows ending 54–72 h. At the selected pair, 66–72 h mean endpoint slope is `+0.0110 h-1` (CI half-width `0.0076`, max `+0.0321`); mean regression slope is `+0.0108 h-1` (CI half-width `0.0076`).
7. **The L3 anoxic canary is operationally stationary at 72 h at ensemble level, and cleanly stationary at 96 h even per seed.** At 72 h, Crypt mean endpoint slope is `+0.0106 h-1` (CI half-width `0.0099`), but seed `20262115` is marginal at `+0.0547 h-1`. At 96 h, all 20 Crypt and all 20 ExposedDistal seeds pass; Crypt mean is `+0.0072 h-1` (max `+0.0372`).
8. **INV-A2 is a mean-density invariant and remains strongly supported.** At 96 h the paired mean ExposedDistal-minus-Crypt terminal margin is `+1899.9 cells/mm2` with CI half-width `667.4`; the lower confidence bound is positive. Nineteen of 20 pairs are positive.
9. **One stochastic inversion branch is real but does not violate the RFC's mean-`K_micro` definition.** Seed `20262120` Crypt grows `48 -> 91 -> 156 -> 280` at 24/48/72/96 h while ExposedDistal plateaus around `146 -> 159 -> 150 -> 172`, producing terminal mean margin `-1044.4 cells/mm2` (~94 cells). This is a genuine realization-level inversion, not estimator noise; it should be reported in the distribution, but the RFC defines INV-A2 in mean `K_micro`, which remains positive.
10. **Packing and completion gates are clean.** All 240 48 h arms, all 70 72 h arms, and all 50 96 h arms complete with zero analysis errors and zero packing-bound failures.

### Interpretation

The original gate failures combine three distinct effects:

- **slow deterministic equilibration** after founder crash/binding-site filling, especially ExposedDistal L2 and high-N Crypt/healthy branches;
- **demographic stochasticity** in small populations, which can produce large positive or negative 6 h slopes even after the mean population has plateaued;
- **a statistical-gate mismatch**: the verification gate treats one fixed-seed or every stochastic realization as a hard binary, while the production calibration and INV-A2 contract are ensemble/mean quantities.

Nearby passing L1 parameter pairs do not eliminate the tail at 48 h. Extended horizon does eliminate the systematic high-N growth by 96 h, but cannot eliminate demographic slope variance. Therefore the principled resolution is both an extended equilibrium horizon and a replicate-aware stationarity criterion—not parameter retuning to chase one seed.

## Decision options

### Option A — O2 gate-semantics correction (recommended)

Replace the hard `negative_o2_excursions == 0` gate with end-of-step/closure criteria:

- hard fail any post-step negative oxygen state or `delivery_infeasible > 0`;
- keep mass-balance closure and strict-zero `reaction_clip` gates unchanged;
- report delivery reduction/rationing as physical oxygen limitation, not numerical failure;
- report internal negative-delivery event count as a numerical-quality diagnostic rather than a hard closure failure;
- optionally add negative-delivery created mass to HDF5 in a future observability patch and pre-register a mass-fraction escalation threshold.

### Option B — Solver positivity rework (not recommended as a scoped fix)

Expand stiff-z activation or implement a positivity-preserving unsplit/subcycled delivery solve. This is a legitimate research direction but not an unambiguous non-interfering bug fix: prior enforcement was explicitly rejected, stiff-z is an activation-envelope solver, and forcing it changes realized uptake/state. No implementation PR now.

### Option C — 48 h horizon only (not recommended)

This resolves the original fixed-seed L2 and selected-pair L3 binaries, but it does not resolve replicated high-N Crypt/healthy growth. It would confuse passing the original seed with establishing ensemble stationarity.

### Option D — 72 h horizon plus replicate-aware stochastic criterion (recommended)

Move verification and PatchTableV2 generation to a 72 h equilibrium horizon with terminal window 66–72 h. Keep the existing `0.05 h-1` operational tolerance, but evaluate stochastic cells as ensembles rather than demanding that every realization be inside it. The measured 72 h evidence already satisfies this standard; the 96 h evidence confirms that the residual high-N branches truly asymptote.

### Option E — 96 h horizon (supporting evidence, not necessary as the default)

Use 96 h where maximum assurance is needed. It proves asymptotic behavior but quadruples the original 24 h simulated horizon and still does not make fixed-seed hard binaries robust because low-N stochastic oscillations remain.

## Recommended minimal RFC/gate amendment

The following is a concrete pre-registrable amendment, with measured data separated from the proposed gate change:

1. **O2 closure:** replace `negative_o2_excursions == 0` with `delivery_infeasible == 0`, end-of-step positivity, unchanged closure/clip criteria, and mandatory reporting of internal negative-delivery events as diagnostics.
2. **Equilibrium horizon:** use 72 h for successor verification and PatchTableV2 generation; evaluate stationarity over terminal 66–72 h rather than 18–24 h.
3. **Stochastic stationarity:** for the L3 canary and any small-`N` cell (`terminal mean N < 100` or investigator-designated stochastic tier), use at least 10 matched seeds. Compute terminal-window log-linear regression slope per seed. Pass when the ensemble mean slope's 95% confidence interval lies entirely within `[-0.05, +0.05] h-1`; report per-seed min/max and the fraction inside tolerance. Keep `horizon_reached`, positivity, packing, zero immigration, and population-stop as per-arm hard gates.
4. **Fixed-seed breadth:** retain fixed-seed L1/L2 breadth as a deterministic smoke/regression screen, but do not use one stochastic 6 h slope realization as the sole scientific proof of nonstationarity. Marginal fixed-seed slope failures trigger the replicate tier rather than automatic NO-GO.
5. **INV-A2:** keep the RFC definition as mean `K_micro`; evaluate paired stochastic INV-A2 by the paired mean margin and its confidence interval, while reporting per-seed pass rate and minimum margin. Do not reinterpret one realization-level inversion as a mean-invariant violation.
6. **Numerical-quality reporting:** report the O2 internal-event count, delivery retries/rationing/reduction, regression-vs-endpoint slope differences, and residual RMS in every verification ledger. These are diagnostics, not hidden relaxations.

### Immediate evidence under that proposed amendment

At `(c_site=1e13, theta_arrest=0.030)` and 72 h:

- Crypt/healthy/s=0.5 L2 ensemble regression slope: mean `+0.0108 h-1`, CI half-width `0.0076` — inside tolerance.
- Crypt/anoxic/s=0.25 L3 regression slope: mean `+0.0115 h-1`, CI half-width `0.0099` — inside tolerance.
- ExposedDistal/anoxic/s=0.25 L3 regression slope: mean `+0.0080 h-1`, CI half-width `0.0053` — inside tolerance.
- paired INV-A2 remains positive in mean, and 96 h gives mean margin `+1899.9 ± 667.4 cells/mm2` (95% CI half-width).
- packing passes everywhere; no post-step O2 infeasible/rationing correction occurred in the measured successor arms.

This evidence supports the amendment as scientifically principled rather than silent relaxation: the raw marginal seeds, stochastic inversion branch, internal O2 counters, and residual positive mean drifts are all explicitly preserved in the committed ledgers.

## Implementation decision

No scoped implementation PR is opened. The evidence does not identify an unambiguous non-interfering numerical bug fix. The only code-adjacent change worth considering later is observability-only export of negative-delivery created mass; that should be separated from the gate decision and validated for exact-state non-interference if pursued.

## Required next decision

The researcher should decide whether to pre-register the amendment above. If accepted, the clean next stage is a fresh amended verification campaign at the selected successor pair and horizon, followed by PatchTableV2 generation at the same 72 h equilibrium horizon. Production Wave F2a/F2b/F2c should remain held until that amended campaign passes.
