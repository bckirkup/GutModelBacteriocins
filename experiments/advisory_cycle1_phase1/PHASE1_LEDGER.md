# Advisory Board Cycle 1 — Phase 1 diagnostic ledger (ADV-006/007/013)

Measure-first readout of Layer-2 multi-live-patch behaviour and Layer-3
occupancy/attachment sensitivity after the post-#496 Layer 2/3 and mucin/FMM
fixes (`f2601e3` is an ancestor of the measured revision).

- **Measured revision:** `df466f6` (main, #508). The harness only adds a
  read-only `MucusSegment::for_each_patch_colonist()` accessor; no dynamics changed.
- **Host:** local 2-vCPU / 7 GB Devin VM, serial build (`build-serial`), 2 runs in parallel.
- **Reproduce:** `experiments/advisory_cycle1_phase1/run_phase1.sh <stage>`, then
  `python3 experiments/advisory_cycle1_phase1/analyze_phase1.py`.
- **Labels:** *measured* = numbers read from the JSON outputs at the seeds listed;
  *inferred* = derived from code reading plus the measurements; *hypothesis* = not yet isolated.
- **Ledger closure:** every run listed below closed its Layer-2/Layer-3 ledger (0 closure failures).

## Settled inputs (do not re-derive)

| Item | Value |
|---|---|
| Layer-2 harness corner | `analysis/spec13_gradient` admissible corner: 60 patches, 12 live crypt patches, 60 x 60 µm patch, contraction 0.5 /min, `agent_loss_fraction` 0.2, crypt disruption 0.07, exposed 0.50, `bio_dt` 60 s, 48 h |
| Null pair | two isogenic strains (`mu_max` 5e-4 /s), 10:10 founders per live patch (240 founders per seed) |
| Pool→live | pool tags seen before a step that appear in a live patch after it |
| False exclusion | fraction of patches with N >= 10 where one neutral strain is absent (f = 0 or 1) |
| Layer-3 harness | `ColonicChain`, 400 patches per region, 72 h, occupancy averaged over 48–72 h, `flora_density_cfu_ml` 1e8 (GAP-04) |

## 1. Layer 2 multi-live-patch null pairs (ADV-006, ADV-007)

### 1a. Shipped default `live_physics_mode=inherit` empties live crypts (measured)

`inherit`, shelter scale 0 (shipped default), `bloom_factor` 10, seeds 1–10 (120 live crypts):

- Live crypts with N >= 10 at 6, 12, 24, 48 h: **0/120** at every sample.
- 7/10 seeds hit `population_stop` (whole-segment extinction) before 48 h.
- Single-seed trace (seed 1): 240 → 8 live cells in 1 h; `ladder_compat` holds 206–260 over 3 h;
  with contraction off both modes grow to about 700.

**Inferred cause.** `effective_live_crypt_disruption_prob()` (`src/layer2/layer2_config.h`)
removes the Layer-2 crypt shelter when live crypt flow is on and
`live_crypt_contraction_shelter_scale=0`, raising crypt disruption from 0.07 to
the exposed 0.50, on the assumption that Layer-1 crypt flow shelters cells instead.
It does not: the live fragment harvest (`src/layer2/segment.cpp`, top
`agent_loss_fraction` by x) ignores `Agent::flags.in_crypt`, and Layer-1 crypts
only zero the washout rate (`AdvectionField::washout_rate`). Live crypts therefore
lose shelter in both layers. **Structural artifact.**

### 1b. Shelter restored (`inherit`, shelter scale 1) and `ladder_compat` (measured)

| Arm | Seeds | Live crypts | Pool→live mean / median cells per patch | Patches with ≥1 pool cell | BloomHalted by 48 h | Halted by 12 h | Halt time median (p10–p90) |
|---|---|---|---|---|---|---|---|
| `inherit`, shelter 1, bf 10 | 1–20 | 240 | 20.9 / 14 | 99.2% | 212/240 (88%) | 4.2% | 20.7 h (13.3–33.8) |
| `ladder_compat`, bf 10 | 1–10 | 120 | 17.9 / 12 | 98.3% | 58/120 (48%) | 5.0% | 19.7 h (12.6–39.5) |
| `inherit`, shelter 1, bf 30 | 1–10 | 120 | 46.6 / 31 | 100% | 114/120 (95%) | 0% | 26.1 h (18.1–40.0) |

Neutral drift in live crypts (N >= 10):

| Arm | t | Occupied | False exclusion | mean \|f − 0.5\| | median N |
|---|---|---|---|---|---|
| `inherit` sh1 bf10 | 6 h | 142/240 | 0.732 | 0.437 | 22 |
| | 12 h | 174/240 | 0.839 | 0.454 | 64 |
| | 24 h | 205/240 | 0.805 | 0.458 | 297 |
| | 48 h | 217/240 | 0.816 | 0.465 | 310 |
| `ladder_compat` bf10 | 6 h | 62/120 | 0.774 | 0.462 | 24 |
| | 12 h | 51/120 | 0.882 | 0.485 | 57 |
| | 24 h | 47/120 | 0.830 | 0.475 | 333 |
| | 48 h | 62/108 | 0.903 | 0.487 | 353 |
| `inherit` sh1 bf30 | 6 h | 69/120 | 0.725 | 0.438 | 26 |
| | 12 h | 83/120 | 0.843 | 0.452 | 70 |
| | 24 h | 108/120 | 0.759 | 0.459 | 521 |
| | 48 h | 116/120 | 0.741 | 0.468 | 951 |

Tabulated (non-live) crypts in the same `inherit` sh1 runs: false exclusion 0.00 / 0.19 / 0.55 / 1.00
at 6 / 12 / 24 / 48 h, but only 40 / 21 / 20 / 3 of 108 have N >= 10 (median N 13–16).

**Readout.**
- Pool→live reseeding is active (measured): about 99% of live incubators receive pool cells.
- `bloom_factor` 10 does not freeze incubators at 10–12 h (measured: about 5% halted by 12 h);
  it halts most of them at about 20 h, at N ≈ 300 (15x the 20-cell baseline).
- Raising the guard 3x (bf 30) only delays the halt (median 26.1 h, N ≈ 950) and leaves 95% halted
  by 48 h (measured): the halt time is set by growth to the bound, not by a freeze.
- Neutral false exclusion is already 72–77% at 6 h in every arm, before any BloomHalted event, and is
  unchanged at bf 30, so the bloom guard is not what produces it (measured). Fixation happens between 2 and 6 h at N ≈ 12–25.
- *Hypothesis:* a neutral Wright–Fisher population of that size would take about 30 h to fix, so live
  drift is roughly 5–10x faster. The likely driver is the contiguous-x fragment harvest, which removes
  whole clonal sectors at 0.5 contractions/min. Not isolated.

### 1c. Harness limits found (measured)

- `bloom_factor=1e9` overflows the bloom bound (`std::llround(bloom_factor * baseline)` cast to
  32-bit `Int`), which halts every patch at 1.02 h (`bloom_sustain_s`). The parser accepts any
  positive value. Those runs are excluded (`out_invalid_bf1e9/`, not committed).
- The guard-off arm (`bloom_factor=1e6`) was OOM-killed (RSS 4.3 GB after 14 min, 7 GB VM). An
  unbounded live arm needs a larger host.

## 2. Layer 3 `reattach_p0` sweep (ADV-006, ADV-013)

Seeds 1–5 per cell, 72 h, occupancy averaged over 48–72 h, Layer-2 reattach 0.05 unless noted.
Crypt / exposed proximal occupancy (exposed distal is within 0.02 of proximal in every cell).

| `reattach_p0` | Cecum ≥1 | Cecum ≥10 | Transverse ≥1 | Transverse ≥10 | Descending ≥1 | Descending ≥10 |
|---|---|---|---|---|---|---|
| 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0.005 / 0 | 0.003 / 0 |
| 5e-6 | 0.079 / 0.007 | 0.002 / 0 | 0.993 / 0.432 | 0.638 / 0 | 0.999 / 0.473 | 0.896 / 0 |
| 5e-5 | 0.449 / 0.057 | 0.018 / 0 | 1.000 / 0.832 | 0.989 / 0.001 | 1.000 / 0.847 | 1.000 / 0.001 |
| 1.5e-4 | 0.723 / 0.138 | 0.062 / 0 | 1.000 / 0.919 | 0.999 / 0.003 | 1.000 / 0.932 | 1.000 / 0.005 |
| 5e-4 | 0.940 / 0.308 | 0.288 / 0 | 1.000 / 0.968 | 1.000 / 0.018 | 1.000 / 0.973 | 1.000 / 0.026 |
| 5e-3 | 1.000 / 0.729 | 0.892 / 0 | 1.000 / 0.996 | 1.000 / 0.141 | 1.000 / 0.997 | 1.000 / 0.164 |
| 0.05 (default) | 1.000 / 0.937 | 0.999 / 0.024 | 1.000 / 1.000 | 1.000 / 0.373 | 1.000 / 1.000 | 1.000 / 0.371 |
| 0.5 | 1.000 / 0.988 | 1.000 / 0.259 | 1.000 / 1.000 | 1.000 / 0.802 | 1.000 / 1.000 | 1.000 / 0.786 |

- Layer-2 reattach 0 vs 0.05 (p0 ∈ {0, 5e-4, 5e-3, 0.05}): every occupancy within 0.03 (measured, no effect).
- Lumen pool 2.55e9 / 1.70e9 / 1.97e9 cells (cecum / transverse / descending) and stool 2.0e7 CFU/g
  at every p0 (measured): the luminal population does not depend on the mucosa.
- Crypt > exposed holds in every region at every nonzero p0 (measured).
- Occupancy at ≥1 cell is saturated (≥0.99) in the transverse and descending crypts at every
  p0 ≥ 5e-6, four decades below the default. Only the cecum crypts fall in the 0.1–15% range,
  and only at p0 ≈ 5e-6 (7.9%).

**Inferred cause.** `LumenCompartment::compute()` draws reattach attempts as
`Poisson(p0 · (1 − occupancy) · dt/τ · resident)` over the region's entire luminal pool
(≈2e9 cells), and `ColonicChain::process_reattach()` deposits them all onto the 400 simulated
patches (≈1.4 mm² at 60 x 60 µm). Nothing scales the flux by the sampled mucosal area over the
region's mucosal area. That ratio is plausibly 1e-4 to 1e-5, matching the roughly 4-decade shift needed
to desaturate. **Structural artifact** (area-scaling of the lumen→mucosa flux).

## 3. Recommendation (focused fixes only; no architectural refactor)

1. **Layer 2 crypt harvest:** exclude `in_crypt` agents from the live contraction harvest (or
   ship `live_crypt_contraction_shelter_scale=1` until it does), with a paired-seed regression
   that live crypts survive contraction under `inherit`.
2. **Layer 3 reattach flux:** scale reattach attempts by (simulated patch area / region mucosal
   area) with a sourced per-region mucosal area, then rerun this sweep; the default p0 = 0.05 per
   transit (Spec 13 range 0.01–0.10) could then stay as the biological quantity.
3. **Bloom guard:** add an overflow check (reject `bloom_factor · baseline` above `INT_MAX`).
   The guard does not freeze at 10–12 h, so no redesign is needed.
4. **Neutral drift:** isolate the harvest-geometry hypothesis (random vs contiguous-x harvest,
   paired seeds) before changing anything.
5. Mix/washout coupling in `lumen.cpp` (`mix = washout`), host transit/stool-mass scaling and the
   ADV-012 bioenergetic sensitivities (carbon molar basis, anaerobic maintenance, mucosal pO2,
   SCFA stress) were **not measured** here; they are the next stage.
