# Phase 3 Locked Defaults & Multi-Host Presets — Verification Ledger

Reconciled base: `0a1718d` (`origin/main`, post-PR #532 and post-PR #534) merged into `devin/1797091907-layer3-physiology-fixes`; the first physiology reconciliation base was `460842c3671bdb99af892ed8f73f3fa97ce5e6f2` (post-PR #532).
Original PR #533 implementation base: `6808235f0b4b336470b3bde85e2d994a9a6f39e9`.
Machine: 2-vCPU CPU-only VM; no GPU and no AWS Batch, per task scope.
Harness: `experiments/advisory_cycle1_phase3/verify_phase3_locked.py`.
Committed lightweight readouts: `phase3_locked_host_lhs_summary.json`,
`phase3_locked_scalar_mix_sweep.csv`, `phase3_locked_rat_area_scaling.csv`, and
`phase3_locked_lhs_24.csv`. Raw time-series/provenance outputs remain local ignored
harness artifacts and are not the verification deliverable.
Verification seeds: `20261211, 20261212, 20261213, 20261214, 20261215`;
72 h chain endpoint, 48–72 h occupancy window, 400 patches/region.

## 1. Reconciliation Decision

PR #532 and PR #533 were independently correct on different parts of the
problem. The merged implementation is therefore a hybrid rather than a
wholesale preference for either branch:

| Component | PR #532-on-main | PR #533 | Reconciled decision |
|---|---|---|---|
| Geometry vs cohort SCFA | Cleanly separated; streptomycin murine `15.8/12/10 mM`, conventional rat `63.3/50/40 mM` | Uniform murine `40 mM`; no rat cohort | **Retain #532**, with direct rat-scale corroboration from Jakobsdottir 2013 |
| Accessibility numerics | Ratio/exponent profile `10/1/0.1`; no legacy-neutral point | Normalized `0.90/0.70/0.05`, neutral `0.5` | **Retain #533 normalization**; probabilities/retention are bounded and legacy-neutral |
| Distal barrier target | Crypt-target weighting, but also scales first luminal attachment and makes low access increase crypt disruption | Uniform attenuation across patch classes, over-sterilizing exposed outer mucus | **New hybrid:** low access restricts protected Crypt/inner-mucus refuge access; exposed outer mucus remains accessible; no first-attachment or inverse-crypt-disruption scaling |
| Proximal persistence | Independent-hazard probability scaling | Retention/shelter coupling required by the measured washout dynamics | **Retain #533 bounded retention kernel** |
| Scalar-mixing evidence | Passes adjacent `1x→2x/2x→4x` sensitivity, but reports full positive-arm occupancy range `5.448x` on human | Strict full `0.25x–4x` sweep passes on the original uniform-barrier implementation | **Rerun strict full sweep on hybrid**; five-seed mean passes, paired/regional diagnostics are exposed below |
| Mucin diffusivity | MW cube-root plus capped legacy charge law | MW^0.35, bounded `[1,3]` charge law, continuous-microcin release-aware wiring | **Retain #533**; after PR #534 merged, live-patch wiring also honors experiment-scoped per-plasmid `release_mode` overrides |

Porcine accessibility is neutral in the hybrid. Retrieved porcine data report
mucus thickness gradients but not bacterial/bead penetrability, so there is no
direct evidence for importing the rodent/human axial penetrability profile.

## 2. Acceptance Summary

| Gate | Measured result | Verdict |
|---|---|---|
| ADV-024 murine proximal colonization | `murine_consistent` occupancy C/T/D = **2.242% / 0.606% / 0.532%** (per-seed cecum **1.440%–3.640%**, descending **0.470%–0.630%**); cecum >0.1% and cecum >= descending in **5/5 seeds**; ledgers **5/5 closed**; `host_scale_warning=false` | **PASS** |
| ADV-024 scalar-mixing != mucosal washout | max mean mucosal-occupancy fold vs explicit 1x mixing: human **1.777x**, murine **1.875x**; all ledgers closed. Max paired-seed diagnostic: human **1.838x**, murine **2.077x** | **MEAN PASS / STRICTLY INTERPRETED INCONCLUSIVE: the five-seed mean passes, but the murine paired diagnostic marginally exceeds 2x and is analyzed below** |
| P3-5/ADV-013 rat preset | exact locked tuple present; hydraulic/stool ratio **0.560**; both pool-exit modes 5/5 closed ledgers, occupancy in bounds, no stool CFU/g overshoot | **PASS** |
| ADV-018 human areas + mucin diffusivity | `human_mri` gross areas **0.087/0.098/0.115 m²**; MW/charge diffusivity wired into Layer-2/3 founders and live patches; focused suites pass | **PASS** |
| ADV-015 adjacent demographic-null check | canonical 24-draw paired-seed LHS occupancy rank reversal **16.30%**, Spearman rho **0.8163**; stool reversal **0.00%**, rho **1.0000** | **PASS, marginal** |

The advisory instruction specified `n >= 5` seeds but did not define a
worst-seed quantile. The acceptance statistic used here is therefore the five-seed mean
fold-change; paired-seed maxima and regional folds are retained as diagnostics
rather than hidden. Stool CFU/g is likewise recorded but not bounded because
scalar mixing directly changes luminal carbon/biomass by design.

## 3. Implemented Physiology

1. **SPAT-10/SPAT-09 axial mucus accessibility.** Human, murine, and rat
   presets carry cecum/transverse/descending accessibility `0.90/0.70/0.05`;
   porcine remains neutral `0.5` pending direct porcine penetrability evidence.
   `0.5` is the exact legacy-neutral point. Above neutral, exposed-patch
   retention, local-pool residence, reattachment, and establishment are
   strengthened by bounded factors. Below neutral, access to the protected
   Crypt/inner-mucus refuge is attenuated while exposed outer-mucus patches
   remain anatomically accessible. Full-accessibility caps are 5% residual
   contraction entrainment, 5% residual local-pool export, 15x reattachment
   amplification, and 3x establishment amplification.
2. **Cohort SCFA separated from host geometry.** `murine_consistent` uses the
   streptomycin-SPF `15.8/12/10 mM` C/T/D cohort; `rat_consistent` uses the
   conventional-rodent `63.3/50/40 mM` cohort. Transverse/descending values
   are declared axial attenuation, not direct regional rodent measurements.
3. **Rat host preset.** Added the exact ADV-013 tuple
   `{"rat_consistent", 9.5, 3.5, 2.5, 2.8e-3, 0.7e-3, 0.7e-3, 3.45e-3, 2.25e-3, 2.40e-3, 12.0, true}`.
4. **Human non-equal gross areas.** `human_mri` uses
   `0.087/0.098/0.115 m²` (29.1%/32.7%/38.3% of 0.30 m²). The parser default
   materializes `human_mri` before user flat keys are applied, so an omitted
   `layer3.host_preset` no longer leaves the label and geometry inconsistent;
   explicit regional flat keys still override the preset afterward.
5. **Mucin diffusivity.** Layer-2/3 founders and embedded live patches use
   `D_free(MW)=4.0e-11*(50000/MW)^0.35 m²/s` and bounded charge retardation
   `R=1+2/(1+10^(pH-pI))` in `[1,3]`. Explicit per-plasmid overrides remain
   authoritative, and the legacy explicit global burst-colicin diffusivity
   contract is preserved without suppressing continuous-microcin MW scaling.

## 4. Host-Preset Measurements (72 h, 5 seeds/host)

Mean 48–72 h mucosal occupancy; occupancy is the fraction of the 400
regional patches occupied, displayed here as percentages.

| Host | Ledgers | Warning | Cecum | Transverse | Descending | Overall | Mean stool CFU/g |
|---|---:|---:|---:|---:|---:|---:|---:|
| `human_mri` | 5/5 closed | false | 4.340% | 1.070% | 0.364% | 1.925% | 1.496e6 |
| `murine_consistent` | 5/5 closed | false | **2.242%** | 0.606% | **0.532%** | 1.127% | 1.397e6 |
| `rat_consistent` | 5/5 closed | false | 4.268% | 0.552% | 0.166% | 1.662% | 2.642e5 |
| `porcine_consistent` | 5/5 closed | false | 0.300% | 1.612% | 1.870% | 1.261% | 7.515e5 |

The human/murine/rat axial profiles are proximal-dominated as intended. The
porcine row is not an axial-validation result: it intentionally keeps neutral
accessibility, and its transverse/descending-dominated occupancy is the legacy
reduced-model behavior rather than evidence about porcine mucus.

## 5. ADV-024 Scalar-Mixing Sweep

Arms: coupled baseline (`0.0`, equivalent to explicit `1.0`), `0.25x`, `1.0x`,
`2.0x`, and `4.0x` of regional transit-time mixing; five paired seeds per arm.
Fold is symmetric fold-change relative to explicit `1.0x` mucosal occupancy.

| Host | Scale | Mean occupancy fold | Max paired-seed fold | Cecal mean fold | Mean stool CFU/g fold | Ledgers |
|---|---:|---:|---:|---:|---:|---:|
| human | 0.25x | **1.777x** | 1.838x | 1.406x | 2.762x | 5/5 |
| human | 2.0x | 1.220x | 1.280x | 1.137x | 1.482x | 5/5 |
| human | 4.0x | 1.426x | 1.625x | 1.279x | 2.038x | 5/5 |
| murine | 0.25x | **1.875x** | **2.077x** | **1.000x** | 3.092x | 5/5 |
| murine | 2.0x | 1.226x | 1.381x | 1.000x | 1.814x | 5/5 |
| murine | 4.0x | 1.322x | 1.535x | 1.000x | **3.345x** | 5/5 |

Adjacent-twofold comparability with PR #532: if `<=2x sensitivity` is
interpreted as the maximum response to a local `1x->2x` or `2x->4x` mixing
perturbation (the criterion explicitly used in the pre-reconciliation #532
ledger), the hybrid passes comfortably. Derived from the committed paired CSV,
maximum mean/paired-seed occupancy folds are human **1.220x/1.311x** and murine
**1.226x/1.381x**. The marginal diagnostic below arises only under the stricter
full-excursion comparison of the `0.25x` arm against explicit `1x` mixing.

Interpretation of the marginal murine paired-seed diagnostic:

- The sensitivity is not proximal washout: murine cecal occupancy is exactly
  invariant (`1.000x` mean and paired max) across mixing arms.
- At `0.25x`, mean luminal lineage counts rise by about **3.20x** in murine
  transverse and **3.68x** in descending. Regional mucosal occupancy follows
  that increased deposition pressure (transverse **3.304x**, descending
  **3.932x**) from small sub-percent baselines; the overall occupancy increase
  is **0.985 percentage points**, not a loss of the proximal niche.
- Thus the <=2x envelope is met for the five-seed mean mucosal endpoint, but
  not for the strictest possible worst-seed/regional reading. This is reported
  explicitly rather than re-tuned: lowering streptomycin-SPF SCFA toward the
  measured `15.8 mM` cecal total legitimately makes downstream luminal growth
  more carbon-sensitive.

## 6. Rat Pool-Exit Acceptance (72 h, 5 seeds/mode)

| Mode | Ledgers | Warning | Ratio | Overall occupancy seed range | Max regional occupancy | Max stool CFU/g | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `scale_pool_exit_by_area_fraction=false` | 5/5 | false | 0.560 | 1.330%–1.777% | 4.760% | 2.590e5 | PASS |
| `scale_pool_exit_by_area_fraction=true` | 5/5 | false | 0.560 | 1.323%–1.987% | 5.360% | 2.662e5 | PASS |

Both modes are inside the requested 0.1%–15% mean-occupancy band and far below
the 1e8 CFU/g stool-overshoot guard.

## 7. Out-of-Sample LHS Check (ADV-015, adjacent legacy gate)

24 draws x 2 paired demographic seeds = 48 human-chain runs over
`reattach_p0`, acid inhibition, yield, SCFA scale, luminal maintenance, and
transit scale:

- ledgers closed: **48/48**
- occupancy Spearman rho: **0.8163**
- occupancy pairwise rank reversal: **16.30%** (target <20%, marginal pass)
- stool Spearman rho: **1.0000**
- stool pairwise rank reversal: **0.00%**
- occupancy range across draws/seeds: **0.470%–4.697%**

This check guards against the mucus-accessibility kernel collapsing the
declared `reattach_p0` sensitivity axis. The bounded 15x amplification remains
a Grade-C structural cap selected against the joint ADV-024/ADV-015 envelope,
not a literature-measured coefficient.

## 8. Literature/Provenance Caveats

- The direction of the mucus accessibility profile is measured: proximal/cecal
  inner mucus can be penetrable whereas distal inner mucus is largely
  bacteria-impenetrable (Ermund 2013, DOI `10.1152/ajpgi.00046.2013`;
  Jakobsson 2014, DOI `10.15252/embr.201439263`; Johansson 2013, DOI
  `10.1136/gutjnl-2012-303207`). Kamphuis 2017 (DOI
  `10.1038/s41598-017-08938-3`, Results/Figs. 1, 7, 8) directly reports no
  separating mucus layer in rodent proximal colon and a sterile distal barrier
  of about `35 µm` in rat and `20 µm` in mouse.
- No retrieved study reports a dimensionless transfer coefficient for this
  kernel. The numeric profile, human proximal extrapolation, and bounded
  coefficients are Grade-C structural priors.
- This is a reduced representation. SPEC13 models viable metabolically active
  E. coli in outer mucus; SPAT-09/SPAT-10 are inner-mucus penetration
  measurements. The implementation uses their axial contrast as a boundary
  condition on protected-niche access, establishment, and local retention, not
  as a claim that the simulated outer-mucus population physically occupies the
  inner layer or that exposed outer-mucus patches are sterile distally.
- Porcine mucus evidence is insufficient for the axial profile: Varum 2012
  pig cryosection thicknesses (`37.2/68.1/83.6/76.3/58.8 µm` for
  cecum/ascending/transverse/descending/rectum, transcribed in Ginoski 2025,
  DOI `10.3390/ani15192852`; original DOI
  `10.1111/j.2042-7158.2011.01399.x`) measure thickness, not penetrability or
  inner-layer sterility.
- Garner 2009 (DOI `10.1128/iai.01570-08`, Results/Fig. 4) reports murine
  cecal medians acetate `42.0→9.4 mM`, propionate `8.5→5.4 mM`, and butyrate
  `12.8→1.0 mM` after streptomycin (`63.3→15.8 mM` total). Jakobsdottir 2013
  (DOI `10.1371/journal.pone.0080476`, Tables 2 and 5) independently supports
  the rat cecal scale (`90 µmol` in `1.4 g`, about `64 µmol/g`) with diet and
  preparation caveats.
- The exact human regional area split is the locked ADV-018 specification
  (Grade C). MRI/electromagnetic-capsule studies validate segment-resolved
  length measurement (Mark 2017, DOI `10.1111/codi.13810`; Alqarni 2025, DOI
  `10.1111/nmo.70215`), but the retrieved primary text did not report the exact
  `0.087/0.098/0.115 m²` gross-area values.
- Rat transit is directly supported at the total-transit level by Enck 1989
  (`15.5 h`, carmine red; DOI `10.1136/gut.30.4.455`), measured in smaller
  female Wistar rats near `196 g`; the adult 400 g male use is composite
  scaling. The regional `9.5/3.5/2.5 h` split remains specification.
- Rat lumen volume is supported in order and cecum/colon partition by Tan 2017
  Table 4 (`0.69` and `0.35` g fresh digesta per 100 g BW in cecum and colon,
  scaling to `4.16 mL` at 400 g; DOI `10.1080/16546628.2017.1308118`). The
  equal transverse/descending subdivision remains specification.
- Rat stool scale is diet-dependent but plausible for chow-fed adults: Chen 2019
  reports `14.4 g/day` in chow controls at about `419–431 g`, versus `2.5 g/day`
  on purified AIN-93 diet (DOI `10.1016/j.jfda.2019.06.005`).
- Rat area is only order-supported if interpreted as surface-enlarged area:
  Snipes & Kriete 1991 Table 1 reports `63.8 cm²` basal and `78.0 cm²`
  surface-enlarged cecum+colon area in 298 g rats (DOI
  `10.5281/zenodo.13662562`). The exact `34.5/22.5/24.0 cm²` split and the
  use of `81.0 cm²` as "gross" area remain locked specification values, not
  independently verified primary measurements.
- Diffusivity evidence and grading are documented at the definitions in
  `docs/PARAMETERS.md`: MW scaling uses Whitehead 2022; mucus protein mobility
  context uses Olmsted 2001; charge direction uses Crater & Carrier 2010 and
  Elballa 2025. The exact 3x cationic cap is Grade C.

## 9. Build and Test Gates

- Serial HDF5 build: `cmake --build build-serial -j2` completed successfully.
- Focused CTest before the locked harness: `input_parser`, `config_ingestion`,
  `layer2_segment`, `layer3_chain` — **4/4 passed**.
- Harness: **128/128 runs reached the 72 h endpoint** (20 host + 50 scalar-mix
  + 10 rat acceptance + 48 LHS), all regional ledgers closed.
- Ruff on `verify_phase3_locked.py` with CI-pinned `ruff==0.16.0`: **0 errors**;
  `py_compile` passed.
- Final serial CTest: **144/144 non-GPU tests passed, 0 failed; 23 GPU tests
  skipped** on the GPU-less verification VM (`100% tests passed, 0 tests failed
  out of 167`, total real time `665.95 s`).
- Final pytest with the absolute `python/.venv311/bin/python` interpreter:
  **410 passed, 4 deselected**.

## 10. Reproduction

```bash
CC=gcc-13 CXX=g++-13 cmake -S . -B build-serial \
  -DCMAKE_BUILD_TYPE=Release -DGUTIBM_USE_MPI=OFF -DGUTIBM_USE_HDF5=ON \
  -DGUTIBM_USE_OPENMP=OFF -DHDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/serial \
  -DHDF5_PREFER_PARALLEL=OFF -DCMAKE_CXX_FLAGS='-Wall -Wextra'
cmake --build build-serial -j2
python3 experiments/advisory_cycle1_phase3/verify_phase3_locked.py
```

The harness uses two local workers and took approximately **313 s** on the
2-vCPU verification VM.
