# Advisory Cycle 1 Phase 3 — successor prompt

Written at the close of Phase 2 (PR #512). Phases 1 and 2 are settled; this
file is the handoff medium. Measured baselines live in
`experiments/advisory_cycle1_phase1/PHASE1_LEDGER.md` (pre-fix, main @ `df466f6`)
and `PHASE2_LEDGER.md` (post-fix, the three Layer-2/3 fixes on `d506ef4`).

## Settled inputs (do not re-derive)

- Layer-2 live crypt incubators survive contraction under the shipped
  `live_physics_mode=inherit` default: 117/120 crypts at N>=10 by 48 h,
  neutral false exclusion 15% / 13% at 6 h / 48 h. The `shelter_scale=1`
  workaround is no longer needed.
- Layer-3 reattachment is scaled by simulated patch area / regional mucosal
  area (`layer3.<region>_mucosal_area_m2`, default 0.10 m2, an equal split of
  a sourced ~0.3 m2 colonic total). Desaturation moved two to three decades.
- The bloom bound is computed in `Real`; `bloom_factor = 1e9` no longer wraps.
- Pool->live reseeding is active (100% of live patches reached).
- Lumen pools (2.55 / 1.70 / 1.97e9 cells) and stool (2e7 CFU/g) do not move
  with `reattach_p0`.

## Deliverable (exactly one)

A committed sensitivity ledger that says which of the following assumptions
materially move outcomes, with paired-seed measurements at a named SHA — plus
focused fixes only for what the measurement shows is broken.

## Open parameter decisions left to Benjamin (do not change unilaterally)

1. `layer3.reattach_p0` default `0.05` still saturates transverse and
   descending crypt occupancy (1.00). The 0.1-15% target band sits around
   `5e-5` to `5e-4` on the Phase-2 sweep.
2. `layer2.bloom_factor` default `10` now halts 68% of live crypts by 12 h
   (median 11.0 h), reproducing ADV-007's freeze, because a crypt reaches 10x
   its 20-cell baseline in about 11 h.

## Scope

### A. Mix / washout coupling (`src/layer3/lumen.cpp`)

Scalar transport and cell washout share one time constant: `washout =
1 - exp(-dt/tau)` with `tau = transit_h * 3600`, and the scalar mixing
coefficient is literally `const Real mix = washout;`. A region therefore cannot
have fast scalar homogenization with slow cell residence, or vice versa.
Measure whether decoupling them (separate mixing time) changes occupancy,
carbon, acetate or stool; propose a fix only if it does.

### B. Host transit and stool mass

`stool_g_per_day = 128.0` (human median) and `transit_h = 10.0` per region
against `lumen_volume_L = 0.35`. Check these are one consistent host (human),
including against mucosal density and `n_patches_per_region = 400`; the
Advisory Board concern was murine-vs-human mixing. Source whatever you adopt.

### C. ADV-012 bioenergetics sensitivity

Shipped values to sweep, each paired against a null:

| Parameter | Shipped | Where |
|---|---|---|
| `yield_carbon` | `0.5` mol substrate / kg wet mass | `LumenPhysio` (`src/layer3/lumen.h`) and `FixMetabolism` (`src/fixes/fix_metabolism.h`) — two declarations of the same quantity |
| `carbon_cost_factor` | `4.1` | `LumenPhysio` |
| `anaerobic_mu_factor` | `0.55` | `LumenPhysio` |
| `ferm_acid_yield` | `1.0` mol acetate / mol carbon | `LumenPhysio` |
| `acid_inhibition_ki` / `acid_inhibition_max` / `acetate_pka` | `50.0` mol/m3 / `0.8` / `4.76` | `LumenPhysio`, `metabolic_mode::acid_inhibition` |
| `maintenance_rate` / `carbon_maintenance_rate` | `1.0e-5` 1/s / `0.0` | `FixMetabolism` |
| epithelial oxygen boundary | `oxygen.epithelial_conc`, `oxygen.epithelial_boundary`, `oxygen.epithelial_transfer_coeff`, `oxygen.epithelial_flux` | `ChemicalField` |

Specific questions carried over from the Cycle-1 request:
- Is `yield_carbon = 0.5` consistent with C6 vs C1 stoichiometry, i.e. is the
  modeled substrate a hexose or a carbon atom? The two declarations must agree.
- Only acetate is modeled (`ferm_acid_yield` is mol acetate per mol carbon).
  Does adding propionate-class stress change the acid-inhibition conclusion, or
  is acetate a sufficient proxy at the shipped `Ki`?
- Does anaerobic maintenance (`maintenance_rate`, `carbon_maintenance_rate = 0`)
  materially change luminal or patch outcomes?
- Does the mucosal pO2 boundary mode change crypt-vs-exposed outcomes?

## Non-goals

- Architectural refactors. The standing instruction is "measure first, redesign
  only what actually breaks".
- Changing `reattach_p0` or `bloom_factor` defaults without Benjamin's decision.
- Re-running the Phase-1 or Phase-2 diagnostics except as a control.

## Validation gate before PR

Focused CTests for every touched module, plus a graded sensitivity test for any
new knob (the repo's `ci-test-design` skill), and no test weakened to pass.

## Campaign gate

Local CPU first (this VM: 2 vCPU, ~7 GB, no GPU; `advisory_phase1` is the
existing harness). Any array job needs a >=20-seed canary at one cell, read out
and reported, before the rest runs. A guard-off Layer-2 arm exceeded local
memory in Phase 1, so it needs AWS Batch or a larger VM.

## Report immediately if

- A sweep invalidates a Phase-1 or Phase-2 conclusion.
- A sourced constant turns out to be the wrong host species or the wrong
  molar basis.

## Stop when

The sensitivity ledger is committed in `experiments/advisory_cycle1_phase3/`
and its canonical readout has been sent, with the decision Benjamin owns next
stated explicitly.
