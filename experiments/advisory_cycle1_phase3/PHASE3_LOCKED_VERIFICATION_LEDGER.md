# Phase 3 Locked Defaults & Multi-Host Presets — Verification Ledger

Base commit: `6808235f0b4b336470b3bde85e2d994a9a6f39e9` (`origin/main`, post-PR #531).
Branch: `devin/1797091907-layer3-physiology-fixes`.
Implementation commit: `e1930ebfe2999c02d621313c3868249dca6e32d1` (the measurements below were run on the same source tree immediately before commit).
Machine: 2-vCPU CPU-only VM; no GPU and no AWS Batch, per task scope.
Harness: `experiments/advisory_cycle1_phase3/verify_phase3_locked.py`.
Committed lightweight readouts: `phase3_locked_host_lhs_summary.json`,
`phase3_locked_scalar_mix_sweep.csv`, `phase3_locked_rat_area_scaling.csv`, and
`phase3_locked_lhs_24.csv`. Raw time-series/provenance outputs remain local ignored
harness artifacts and are not the verification deliverable.
Verification seeds: `20261211, 20261212, 20261213, 20261214, 20261215`;
72 h chain endpoint, 48–72 h occupancy window, 400 patches/region.

## 1. Acceptance Summary

| Gate | Measured result | Verdict |
|---|---|---|
| ADV-024 murine proximal colonization | `murine_consistent` occupancy C/T/D = **2.202% / 0.138% / 0.032%** (per-seed cecum **1.310%–3.640%**, descending **0.010%–0.070%**); cecum >0.1% and cecum >= descending in **5/5 seeds**; ledgers **5/5 closed**; `host_scale_warning=false` | **PASS** |
| ADV-024 scalar-mixing != mucosal washout | max mucosal-occupancy fold vs explicit 1x mixing, five-seed mean / max paired seed: human **1.720x / 1.755x**, murine **1.037x / 1.064x**; all ledgers closed | **PASS** |
| P3-5/ADV-013 rat preset | exact locked tuple present; hydraulic/stool ratio **0.560**; both pool-exit modes 5/5 closed ledgers, occupancy in bounds, no stool CFU/g overshoot | **PASS** |
| ADV-018 human areas + mucin diffusivity | `human_mri` gross areas **0.087/0.098/0.115 m²**; MW/charge diffusivity wired into Layer-2/3 founders and live patches; focused and full suites pass | **PASS** |
| ADV-015 adjacent demographic-null check | canonical 24-draw paired-seed LHS occupancy rank reversal **18.84%**, Spearman rho **0.7817**; stool reversal **0.00%**, rho **1.0000** | **PASS, marginal** |

Stool CFU/g is recorded but deliberately not bounded in the scalar-mixing
acceptance. It moves **2.762x** on human and **2.810x** on murine across the
mixing sweep because scalar mixing directly changes luminal carbon/biomass; the
ADV-024 regression being tested is mucosal washout/colonization, so the <=2x
acceptance is scoped to mucosal occupancy.

## 2. Implemented Physiology

1. **SPAT-10/SPAT-09 axial mucus accessibility.** Host presets now carry
   cecum/transverse/descending accessibility `0.90/0.70/0.05`. Above neutral
   accessibility (`0.5`), exposed-patch retention, local-pool residence,
   reattachment, and establishment are strengthened by bounded factors; below
   neutral, initial seeding and lumen-to-mucus penetration are attenuated by
   `accessibility/0.5`. Full-accessibility caps are 5% residual contraction
   entrainment, 5% residual local-pool export, 15x reattachment amplification,
   and 3x establishment amplification.
2. **Murine cohort SCFA.** `murine_consistent` uses uniform 40 mM background
   SCFA as the intact-conventional end of the requested 10–40 mM cohort band.
   Rat deliberately keeps regional Layer-3 defaults because ADV-013 did not
   lock a rat-specific cohort value.
3. **Rat host preset.** Added the exact ADV-013 tuple
   `{"rat_consistent", 9.5, 3.5, 2.5, 2.8e-3, 0.7e-3, 0.7e-3, 3.45e-3, 2.25e-3, 2.40e-3, 12.0, true}`.
4. **Human non-equal gross areas.** `human_mri` now uses
   `0.087/0.098/0.115 m²` (29.1%/32.7%/38.3% of 0.30 m²) instead of equal
   `0.10/0.10/0.10 m²`; raw flat-key construction defaults remain generic and
   host geometry is applied through `apply_layer3_host_preset()`.
5. **Mucin diffusivity.** Layer-2/3 founders and embedded live patches use
   `D_free(MW)=4.0e-11*(50000/MW)^0.35 m²/s` and bounded charge retardation
   `R=1+2/(1+10^(pH-pI))` in `[1,3]`. Explicit per-plasmid overrides remain
   authoritative, and the legacy explicit global burst-colicin diffusivity
   contract is preserved without suppressing continuous-microcin MW scaling.

## 3. Host-Preset Measurements (72 h, 5 seeds/host)

Mean 48–72 h mucosal occupancy; occupancy is the fraction of the 400
regional patches occupied, displayed here as percentages.

| Host | Ledgers | Warning | Cecum | Transverse | Descending | Overall | Mean stool CFU/g |
|---|---:|---:|---:|---:|---:|---:|---:|
| `human_mri` | 5/5 closed | false | 4.340% | 1.070% | 0.030% | 1.813% | 1.496e6 |
| `murine_consistent` | 5/5 closed | false | **2.202%** | 0.138% | **0.032%** | 0.791% | 8.000e5 |
| `rat_consistent` | 5/5 closed | false | 4.140% | 0.506% | 0.008% | 1.551% | 2.423e5 |
| `porcine_consistent` | 5/5 closed | false | 3.996% | 2.804% | 0.132% | 2.311% | 7.511e5 |

The descending occupancy is intentionally sparse under the distal inner-mucus
barrier. At 400 patches/region, small distal differences are quantized and
should not be over-interpreted as smooth physiological gradients.

## 4. ADV-024 Scalar-Mixing Sweep

Arms: coupled baseline (`0.0`, equivalent to explicit `1.0`), `0.25x`, `1.0x`,
`2.0x`, and `4.0x` of regional transit-time mixing; five paired seeds per arm.
Fold is symmetric fold-change relative to explicit `1.0x` mucosal occupancy.

| Host | Scale | Mean occupancy fold | Max paired-seed fold | Mean stool CFU/g fold | Ledgers |
|---|---:|---:|---:|---:|---:|
| human | 0.25x | **1.720x** | **1.755x** | 2.762x | 5/5 |
| human | 2.0x | 1.198x | 1.233x | 1.482x | 5/5 |
| human | 4.0x | 1.391x | 1.603x | 2.038x | 5/5 |
| murine | 0.25x | 1.037x | 1.064x | 2.290x | 5/5 |
| murine | 2.0x | 1.014x | 1.036x | 1.630x | 5/5 |
| murine | 4.0x | 1.033x | 1.060x | **2.810x** | 5/5 |

All mucosal sensitivity metrics are inside the requested <=2x envelope. The
stool response is retained as evidence that the scalar-transport perturbation
was actually exercised.

## 5. Rat Pool-Exit Acceptance (72 h, 5 seeds/mode)

| Mode | Ledgers | Warning | Ratio | Overall occupancy seed range | Max regional occupancy | Max stool CFU/g | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `scale_pool_exit_by_area_fraction=false` | 5/5 | false | 0.560 | 1.163%–1.690% | 4.620% | 2.343e5 | PASS |
| `scale_pool_exit_by_area_fraction=true` | 5/5 | false | 0.560 | 1.260%–2.023% | 5.610% | 2.448e5 | PASS |

Both modes are inside the requested 0.1%–15% occupancy band and far below the
1e8 CFU/g stool-overshoot guard.

## 6. Out-of-Sample LHS Check (ADV-015, adjacent legacy gate)

24 draws x 2 paired demographic seeds = 48 human-chain runs over
`reattach_p0`, acid inhibition, yield, SCFA scale, luminal maintenance, and
transit scale:

- ledgers closed: **48/48**
- occupancy Spearman rho: **0.7817**
- occupancy pairwise rank reversal: **18.84%** (target <20%, marginal pass)
- stool Spearman rho: **1.0000**
- stool pairwise rank reversal: **0.00%**
- occupancy range across draws/seeds: **0.450%–4.300%**

This check is not the ADV-024 acceptance endpoint, but it guards against the
mucus-accessibility kernel collapsing the declared `reattach_p0` sensitivity
axis. The earlier interpolation-to-unity implementation saturated that axis;
the bounded 15x amplification was selected as a Grade-C structural cap that
preserves both the ADV-024 mixing gate and this demographic-null gate. It is
not a literature-measured coefficient.

## 7. Literature/Provenance Caveats

- The direction of the mucus accessibility profile is measured: proximal/cecal
  inner mucus can be penetrable whereas distal inner mucus is largely
  bacteria-impenetrable (Ermund 2013, DOI `10.1152/ajpgi.00046.2013`;
  Jakobsson 2014, DOI `10.15252/embr.201439263`; Johansson 2013, DOI
  `10.1136/gutjnl-2012-303207`). No retrieved study reports a dimensionless
  transfer coefficient or species-specific coefficient for this kernel. The
  numeric profile and bounded coefficients are therefore Grade-C structural
  priors applied uniformly across shipped hosts.
- This is a reduced representation. SPEC13 models viable metabolically active
  E. coli in outer mucus; SPAT-09/SPAT-10 are inner-mucus penetration
  measurements. The implementation uses their axial contrast only as a
  boundary condition on successful mucosal access, establishment, and local
  retention, not as a claim that the simulated outer-mucus population physically
  occupies the inner layer.
- The exact human regional area split is the locked ADV-018 specification
  (Grade C). MRI/electromagnetic-capsule studies validate segment-resolved
  length measurement (Mark 2017, DOI `10.1111/codi.13810`; Alqarni 2025, DOI
  `10.1111/nmo.70215`), but the retrieved primary text did not report the exact
  `0.087/0.098/0.115 m²` gross-area values.
- Rat transit is directly supported at the total-transit level by Enck 1989
  (`15.5 h`, carmine red; DOI `10.1136/gut.30.4.455`). The regional
  `9.5/3.5/2.5 h` split remains specification.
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
- Murine 40 mM is consistent with the acetate-scale cecal concentrations in
  Garner 2009 (DOI `10.1128/iai.01570-08`) but is not a claim that total SCFA is
  axially uniform.
- Diffusivity evidence and grading are documented at the definitions in
  `docs/PARAMETERS.md`: MW scaling uses Whitehead 2022; mucus protein mobility
  context uses Olmsted 2001; charge direction uses Crater & Carrier 2010 and
  Elballa 2025. The exact 3x cationic cap is Grade C.

## 8. Build and Test Gates

- Serial HDF5 build: `cmake --build build-serial -j2` completed successfully.
- CTest (`build-serial`, CPU-only): **144/144 non-GPU tests passed, 0 failed;
  23/23 GPU tests skipped** out of 167 total.
- Python pytest (`python/.venv311/bin/python -m pytest tests/ -m "not integration" -q`):
  **407 passed, 4 deselected**.
- Ruff on `verify_phase3_locked.py`: **0 errors**; `py_compile` passed.
- `git diff --check`: clean before commit.

## 9. Reproduction

```bash
CC=gcc-13 CXX=g++-13 cmake -S . -B build-serial \
  -DCMAKE_BUILD_TYPE=Release -DGUTIBM_USE_MPI=OFF -DGUTIBM_USE_HDF5=ON \
  -DGUTIBM_USE_OPENMP=OFF -DHDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/serial \
  -DHDF5_PREFER_PARALLEL=OFF -DCMAKE_CXX_FLAGS='-Wall -Wextra'
cmake --build build-serial -j2
python3 experiments/advisory_cycle1_phase3/verify_phase3_locked.py
```

The harness uses two local workers and took approximately **250 s** on the
2-vCPU verification VM.
