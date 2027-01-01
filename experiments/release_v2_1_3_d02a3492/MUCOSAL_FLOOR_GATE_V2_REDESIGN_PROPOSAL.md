# Versioned mucosal-floor gate redesign proposal

Date: 2027-01-01
Status: proposal only; no launch or implementation authorized
Supersedes: `wave_f2_coupled_takeover_v1` as a launch-blocking gate design

## Executive recommendation

Retire the legacy 20-patch `human_mri` / `ecology_v2=false` takeover check as non-blocking evidence for Wave F3/F3d. If a prelaunch mucosal-floor control is still desired, implement a new explicitly versioned **`wave_f3_mucosal_floor_gate_v2`** as a small acute production-physics integration gate:

- 20 disjoint seeds (`839001..839020`), auxiliary only, not counted in the required 778-arm campaign;
- exact production human `ecology_v2` interface and initial-condition regime: `human_mri_v2`, sparse microcolony coupling, 400 patches/region, `lumen_seed_cells=1e8`, multiguild resident strains, locked Wave F1/F4 provenance scalars, promoted PatchTableV2 ingestion;
- 96 h acute coupling horizon with a terminal 24 h evaluation window;
- strict completion-receipt, provenance, ledger, interface-identity, density-floor, and supercritical-ceiling evaluation;
- one bounded <=150-arm CPU-Spot array using the existing digest-pinned v2.1.3 CPU image and job definition.

This is recommended over silently proceeding because the cost is very small and it tests the actual execution path rather than the retired legacy path. It is **not** a validation of PatchTableV2-driven production ecology, because current `ecology_v2` does not use PatchTableV2 knot values as its mucosal capacity/growth source.

## Measured constraints that shape the redesign

### 1. The failed v1 auxiliary gate is not production-shaped

Measured from the corrected 10/10 receipt-valid takeover rerun and source/config comparison:

| Axis | Failed auxiliary v1 gate | Production Wave F3/F3d |
|---|---|---|
| host preset | legacy `human_mri` | `human_mri_v2` or murine v2 presets |
| engine path | legacy segment/tabulated chain, `ecology_v2_enabled=false` | `ecology_v2_enabled=true` |
| interface | `interfaces_v2_mode=false` | `interfaces_v2_mode=true` |
| patches/region | 20 | 400 |
| patch lateral | 60 um | 300 um default |
| luminal seed | 0 | `1e8` |
| horizon | 4 days | 21-365 days depending on cohort |
| strain ensemble | producer + sensitive only | production multiguild or isogenic C/S/R ensembles |

The measured low-mucosa mechanism in the failed gate was a crypt-count initialization effect: seed-level terminal mucosa correlated with total crypt patches at `r=0.9967`; failing seeds drew 1-2 total crypts versus 6-11 in passes.

### 2. That crypt mechanism cannot occur in production `ecology_v2`

Production `ColicinEcologyEngine` does not draw crypt/proximal/distal patch classes. It initializes homogeneous regional patch arrays using regional `patch_supply_scale` and active-patch occupancy placement. Therefore the co-scientist's `0.9^400` calculation is not the relevant production mechanism either: that calculation would apply only if production still drew legacy patch types. The stronger statement is that the crypt multinomial mechanism is absent from the production engine path.

### 3. `ecology_v2` currently does not use PatchTableV2 knot values for mucosal capacity/growth

Measured source/table comparison:

- `src/layer3/colicin_ecology.cpp` computes mucosal `patch_K_` and `patch_mu_` from hard-coded ladders `kPatchLadderPeak` and `kPatchLadderMuFrac`, interpolated by `patch_supply_scale`.
- At production human `patch_supply_scale=1.0`, this gives `K=2100 cells` and `mu=2.8e-4/s`.
- The promoted locked PatchTableV2 healthy exposed entries at `supply_mult=1.0` report approximately `K=1740 cells` and `mu_gross=7.0e-5/s` for both exposed strata.
- The table additionally stratifies Crypt/ExposedProximal/ExposedDistal; `ecology_v2` uses one homogeneous regional ladder.

PatchTableV2 ingestion, SHA pinning, schema validation, and Wave-F1 `t_unit_patch_mol_m3` injection are still real and should be checked. However, a gate cannot honestly claim that production Wave F3/F3d mucosal ecology is dynamically driven by the promoted table's `K_micro`/`mu_gross` knot values without a separate C++ engine-wiring decision. That is a scope decision for Benjamin, not something this proposal assumes away.

## Proposed gate: `wave_f3_mucosal_floor_gate_v2`

### Scientific/operational scope

In scope:

1. acute non-collapse of the actual human production `ecology_v2` mucosal execution path;
2. supercritical luminal/stool/mucosal takeover pathology;
3. correct production interface identity and PatchTableV2 ingestion/provenance;
4. strict AWS execution independence and completion-receipt parity.

Out of scope:

1. validation of long-horizon 30-365 day endpoint targets;
2. validation of murine host presets or F3d lysogen hazard cells;
3. validation that PatchTableV2 knot `K_micro`/`mu_gross` values drive production ecology;
4. scientific benchmark scoring, which remains the job of the full Wave F3/F3d campaign evaluators.

### Configuration

Derive each config programmatically from the canonical Wave F3 production builder rather than copying literals into a parallel config writer. The intended base is the human multiguild `human_longitudinal` production configuration, with only these explicit auxiliary-gate overrides:

- `seed`: one of `839001..839020` (disjoint from all generated campaign seeds);
- `_arm_id`: `f3_mucfloor_v2_seed<seed>`;
- `total_time`: `345600 s` (96 h);
- output filenames changed only because the auxiliary arm ID changes.

All physics and ecology keys must otherwise be byte-for-byte identical to the canonical production builder output, including:

- `bio_dt=60.0`;
- `layer3.host_preset="human_mri_v2"`;
- `layer3.interfaces_v2_mode=true`;
- `layer3.coupling_mode="sparse_microcolony_occupancy"`;
- `layer3.mucosal_ph_mode="juxtamucosal_hco3_buffered"`;
- `layer3.use_patch_table_v2=true` with the promoted table path/SHA;
- `layer3.ecology_v2_enabled=true`;
- `layer3.n_patches_per_region=400`;
- `layer3.lumen_seed_cells=1e8`;
- `layer3.ecological_macro_dt_s=3600.0`;
- `layer3.stool_window_s=86400.0`;
- production multiguild resident strain definitions;
- production environmental stochasticity, immigration, mutation, costs, colicin/prophage provenance scalars, and locked scope-boundary metadata.

The effective acid-inhibition state must be recorded exactly as executed rather than assumed. Current production configs omit `metabolism.acid_inhibition_enabled`, so the parser default is `false`, matching the locked table provenance. The gate must not silently “correct” this to the buffered-acid C6 scenario.

### Evaluation window

Use hourly rows in the terminal 24 h (`72-96 h`) and compute per-arm medians. This avoids both initialization transients and single-row noise while preserving the original acute 96 h coupling-check scope.

### Derived observables

The evaluator must use correct macroscopic units. It must not repeat the v1 raw focal-cell denominator error.

For each region:

```text
patch_vol_ml = patch_lateral_m^2 * patch_depth_m * 1e6
focal_cfu_ml = patch_cells / (n_patches_per_region * patch_vol_ml)
macro_mucosal_cfu_ml = focal_cfu_ml * macro_density_scale
lumen_cfu_ml = lumen_cells / (regional_lumen_volume_L * 1000)
```

For `human_mri_v2` large-host scaling, `macro_density_scale=f_ecoli=0.003`; the implementation should read/verify the executed scaling provenance rather than hard-coding only that special case.

Report but do not gate on local occupied density, active occupancy fraction, strain composition, toxin/SOS/prophage death ledgers, luminal carbon/acetate, exact exit scales, and terminal strain registry size.

### Fail-closed execution and interface checks

Any of these is a structural gate failure in even one arm:

- missing/invalid `COMPLETION_RECEIPT.json` or arm/input/job/output SHA mismatch;
- non-distinct Batch job IDs or effective input hashes across the 20 arms;
- termination cause other than horizon completion;
- `PopulationStop`, closure violation, missing provenance/timeseries artifacts, or ledger relative error above `1e-12`;
- mismatch in any pinned production identity key listed above;
- PatchTableV2 SHA mismatch (`efc610cfe61a3a3e7cfc778c67b29eb2c091d7ea8a276eec34cc0cf38902386d` for the current promoted table);
- non-finite or negative density/ledger observables;
- `n_active_patches != 400` in any human region, or materially incorrect sparse-exit scaling (`7.25/8.17/9.58` within floating-point tolerance).

### Proposed biological thresholds

These are catastrophe boundaries, not benchmark accuracy targets.

Lower mucosal floor, using the existing Lyra ±1 log contract lower bounds:

- terminal-window median cecum `Q2 = log10(macro_mucosal_cfu_ml) >= 3.68`;
- terminal-window median descending `Q3 = log10(macro_mucosal_cfu_ml) >= 3.71`;
- exact zero regional mucosal density is recorded as extinction telemetry and necessarily violates the floor.

Supercritical takeover ceilings:

- terminal-window maximum regional `log10(lumen_cfu_ml) < 7.5` (retains the pre-existing luminal ceiling as a structural pathology boundary);
- terminal `log10(stool_cfu_per_g) < 7.5` (healthy C1/C6 are about 6.28-6.29; monoculture pathology exceeds 7.5 in the interface contract);
- terminal-window area-weighted `log10(whole_mucosa_cfu_ml) < 7.0` (healthy reference is about 5.5, monoculture about 8; this is a catastrophe ceiling, not a target band).

### Ensemble decision rule

Use a three-state gate to avoid repeating the v1 mistake of treating every isolated biological tail as proof of structural collapse:

- **PASS:** all execution/interface checks pass and all 20 arms satisfy every biological floor/ceiling.
- **STRUCTURAL FAIL:** any execution/interface/ledger/provenance failure; any supercritical ceiling violation; median ensemble floor violation; or 2 or more of 20 arms below the mucosal floor.
- **REVIEW REQUIRED:** exactly 1 of 20 arms falls below the mucosal floor while all execution/interface/ledger checks are clean. This is not asserted to be structural collapse; it may be a legitimate stochastic tail. It is still not a clean pass, so the campaign does not launch unless Benjamin explicitly adjudicates it.

## Implementation plan if approved

Python-only, no C++ or container rebuild:

1. Add `experiments/wave_f3/mucosal_floor_gate_v2.py` with `build`, `validate-prelaunch`, `submit`, `collect`, and `evaluate` stages.
2. Reuse the canonical Wave F3 config builder/provenance objects and canonical `batch_ops` receipt-validated submission path; do not fork payload logic.
3. Submit at most one 20-arm array on `gutibm-cpu-spot` with the existing digest-pinned v2.1.3 CPU image/job definition. No GPU or disabled queue use.
4. Store compact manifests, collection ledger, evaluation JSON, and readout under a release handoff directory. Do not commit redundant stdout or unsubmitted config bloat.
5. Regression tests use synthetic deterministic artifacts to cover: correct macroscopic unit conversion, exact interface identity, receipt independence, ledger closure, PASS / STRUCTURAL FAIL / REVIEW_REQUIRED branches, and no raw-focal-cell denominator misuse.
6. Stop after evaluation and report; Benjamin decides whether the 738-arm campaign proceeds.

The existing local wrapper smoke measured production-shaped Wave F3 truncated-horizon cases completing in about 4-6 s per 2-day case on the smoke host. That is directional rather than a production runtime promise, but even allowing substantial overhead, the proposed 20x96 h auxiliary array is small relative to the campaign.

## Decision branches

### Branch A — implement the aligned acute gate (recommended)

Use `wave_f3_mucosal_floor_gate_v2` above. This preserves a real launch control for systemic execution/configuration collapse without pretending to validate PatchTableV2-driven ecology.

### Branch B — retire the auxiliary gate and proceed directly

Declare `wave_f2_coupled_takeover_v1` retired as non-blocking because it is unrepresentative, accept the already validated 40/40 F2c canary plus production-shaped wrapper smoke as sufficient prelaunch evidence, and launch the 738 arms. This is defensible if Benjamin regards the full Wave F3/F3d campaign itself as the measurement rather than requiring a separate acute floor certificate. It requires an explicit gate decision because the original campaign instruction made the mucosal-floor gate blocking.

### Branch C — stop for a PatchTableV2/ecology wiring decision

Treat the hard-coded ecology ladder as incompatible with the campaign's intended meaning of “PatchTableV2-driven Layer-3 validation.” This is not automatically a physics bug: the Track C ecology appears intentionally implemented as a separate reduced prototype, and Wave F3 sensitivity propagates PatchTable uncertainty through `patch_supply_scale`. But if the intended production claim requires direct consumption of table knot values, then C++ wiring, regression validation, a new CPU image, and a fresh campaign design are required. That is outside a small gate PR and would invalidate the current v2.1.3 launch plan until revalidated.

## Explicit non-decisions

This proposal does not authorize:

- launching any arms;
- modifying `coupled_takeover.py` in place without a new schema/version;
- treating the old takeover NO-GO as production evidence;
- treating the hard-coded ecology ladder as either validated or erroneous without a scope decision;
- rebuilding the CPU image;
- merging any PR.
