# GutIBM Binding Layers 1–3 Interface Contract (`INTERFACES_V2`)

- **Contract Status:** Locked Cycle 6 Binding Specification (`INTERFACES_V2`, cross-verified across Stage 0 O₂, Layer 2 `PatchTableV2`, and Layer 3 Tracks B/C)
- **Upstream Codebase Baseline:** `bckirkup/GutModelBacteriocins`, `origin/main @ 0438578`
- **Stage 0 Cross-Lock:** Locked 1:1 with Child Subagent 6A (`python/verification/o2_radiation_bvp_verification.py`, `PR-S0-1` through `PR-S0-4`, `Wave F0`)
- **Cycle 5 Gates Addressed:** `ADV-006`, `ADV-018`, `ADV-024`, `ADV-034`, `ADV-039` (with cross-track bindings for `ADV-031`/`ADV-040`, `ADV-036`, `ADV-042`, `ADV-043`, `ADV-044`)
- **Schema & Format Versions:** `PatchTableV2` JSON Schema `v2.0.0` (`patch_table_v2_schema_v2.json`), Layer-3 JSON/HDF5 `format_version = 4`
- **Repository Contract & Verification Artifacts:**
  - `data/patch_table_v2_schema_v2.json`
  - `experiments/layer3_ecology/benchmark_partition_manifest.json`
  - `experiments/layer3_ecology/parameter_provenance_table_v2.csv`
  - `python/verification/o2_radiation_bvp_verification.py`
  - `python/tests/test_cycle6_contracts.py`

---

## 1. Executive Summary & Cycle 5 Gate Closure Matrix

Cycle 5 revealed that Tracks A, B, and C each solved local subsystem defects but left **five incompatible cross-layer interfaces** that would cause silent merge regressions, ecological takeover, or colicin collapse if merged independently. `INTERFACES_V2` locks a single, mathematically self-consistent, compile-ready contract across Layers 1–3 before any C++ PR (`PR-B1/B2`, `PR-C1/C2`) or `PatchTableV2` AWS campaign executes.

| Cycle 5 Gate | Cross-Track Conflict Resolved | Binding `INTERFACES_V2` Resolution | Quantitative Verification Signal |
| :--- | :--- | :--- | :--- |
| **`ADV-034`** | Track A monoculture `K_mult ~ 6.5x` caused `8.0–8.4 log10 CFU/mL` takeover (`INV-A1` fail), whereas uniform `K_eff` dilution collapses local colicin encounter rates. | Lock **sparse high-density micro-colony occupancy** (`f_ecoli = 0.003` human default; `K_macro = f_ecoli * K_micro`; `1 - f_ecoli` commensal-occupied) and forbid uniform `K_eff` dilution for colicin campaigns. | `C1` (`f = 0.003`) passes **5/5** gates: `Q2 = 5.45`, `Q3 = 5.52`, `L/R = 1.23`, stool `1.93e+06 CFU/g`, `0/12` ext, `kills/SOS = 3.58` (Hill `h=2`) / `5.11` (linear `h=0`) vs uniform dilution collapse (`0.0001–0.0017` Hill / `0.027–0.092` linear). |
| **`ADV-018`** | Legacy `rc.mucus_accessibility` created a `218.2x` derivative kink at `0.50` and incompatible `C¹` weight drafts between Track B and Track C. | Uniformly **deprecate `rc.mucus_accessibility`** in `format_version = 4`; lock ONE `C¹` `(inner_penetration, outer_retention)` weight set (`0.80 / 0.85 / 0.75 / 0.85 / 8.0 / 2.0`). | Max `0.05`-step reseed jump drops `3.427x -> 1.480x`; slope ratio across `0.50` drops `218.2x -> 1.193x`. |
| **`ADV-039`** | `333.3x` exit-scaling clash (`1/area_frac = 2,417–3,194x` in Track B vs `ecoli_mucosa_frac = 0.003` + `cap = 25x` in Track C), timestep clash (`dt = 60 s` vs `3600 s`), and conflicting C++ struct layouts. | Lock exact focal-habitat scaling (`S_exit = f_ecoli / area_frac` when `A_sim <= f_ecoli * A_region`; `S_exit = 1.0, n_active = round(A_focal / A_patch)` otherwise — zero arbitrary caps), lock `bio_dt_s = 60 s` (substepped under `3600 s` macro-step), and unify `format_version = 4` structs. | Human `S_exit = 7.25 / 8.17 / 9.58x` (exact Track C parity); GF `S_exit = 2,417–3,194x` / murine GF `25x` (exact Track B parity); naive `dt = 300 s` causes `+106.85%` bias; exact ledger closure `<= 5.21e-14`. |
| **`ADV-006`** | Legacy lumen-only acid bug hid descending extinction; symmetric `acid_inhibition_enabled = true` at `125/100/80 mM` SCFA risked extinction or cecal washout. | Enforce **symmetric `acid_inhibition_enabled`** across Layers 1–3 (`125/100/80 mM` SCFA, `pKa = 4.76`, `Ki = 2.0 mM`, `max_inh = 0.80`), ban lumen-only asymmetry, and lock juxtamucosal epithelial HCO₃⁻ pH buffering (`pH = 7.05`) with explicit `PRO-04` unbuffered sensitivity disclosure. | `0/12` descending extinctions under both bulk-pH (`C5`: `Q3 = 4.60`) and buffered mucosal-pH (`C6`: `Q2 = 5.32`, `Q3 = 5.61`, `L/R = 1.83`, **5/5 PASS**). |
| **`ADV-024`** | `n = 5` seeds/knot at `CV = 25%` gave `±31.04%` 95% CI half-width with no serialized variance and zero held-out validation knots. | Enforce **`seeds_per_point >= 10`** (adaptive escalation to `n = 14–15` when `CV > 0.21`), serialize per-knot `(mean, sd, n)` for Layer-3 Monte Carlo propagation, and require `4` held-out midpoint knots `[0.35, 0.71, 1.41, 2.83]` (`<= 15%` error). | `95%` CI half-width drops `±31.04% -> ±14.31%` (`n=10, CV=20%`) and `±13.84%` (`n=15, CV=25%`); Draft 2020-12 schema passes positive + `8/8` fail-closed negative tests. |
| **`ADV-031/040`, `036`, `043/044`** | Stage 0 O₂ mismatch, murine stratification gap, plasmid cost drift (`0.006` vs `0.008`), uncalibrated colicin/prophage constants. | Lock 1:1 with Subagent 6A `PR-S0-2` DtN O₂ presets (`pO2(0) = 7.204`, `pO2(150 um) = 0.909 mmHg`), lock 3 stratified murine presets, harmonize costs (`0.006 / 0.003`), bind `FixReceptor` read-only (`0438578`), and tag pending recalibrations. | Murine ordering `GF (9.05) > StrepSPF (8.03) > ConvSPF (6.15) log10 CFU/g` (`Strep-Conv gap = 1.88 >= 1.0`, `ledger_err <= 5.21e-14`); `7.37x` antibiotic & `26.16x` inflamed outer-mucus O₂ elevation. |

---

## 2. Quantitative Handshake: Sparse Micro-Colony Occupancy vs. Uniform `K_eff` Dilution (`ADV-034`)

### 2.1 Governing Coupling Law (Locked Default)

In a healthy human colon, obligate anaerobes (Bacteroidetes, Clostridia) occupy `> 95%` of the outer loose mucus biofilm (`~1e8–2e8 CFU/mL` total adherent flora; Swidsinski et al. 2005; Earley et al. 2019), restricting *E. coli* to `0.68%–3.81%` of biopsy microbiota (Hong et al. 2011) and `4.68 ± 1.21` (right colon, `MUC-QPCR-02`) / `4.71 ± 0.83` (left colon, `MUC-QPCR-03`) `log10 genomes/g` wet mucosa (`left/right = 1.072`, `n = 20`; Lyra et al. 2012). Two mathematically distinct ways exist to couple Layer-1 monoculture `PatchTableV2` capacities (`K_micro`, cells/mm²) into Layer-3 multi-species colonic mucosa:

1. **Uniform `K_eff` Dilution (REJECTED):** Reduce every mucosal patch's carrying capacity uniformly by `f_commensal in {0.005, 0.01, 0.02}`: `K_patch = f_commensal * K_micro_cells`. Every simulated patch holds a sparse monolayer (`66–272 cells/mm²`) with inter-cell distances `~60–120 um`, collapsing local colicin encounter rates below the producer SOS lysis cost.
2. **Sparse High-Density Micro-Colony Occupancy (LOCKED):** A fraction `f_ecoli` of mucosal surface area (`A_focal = f_ecoli * A_region`; human default `f_ecoli = 0.003`) is colonized by *E. coli* micro-colonies at unattenuated Layer-1 local intensive capacity `K_micro_per_mm2` (`4.8e4` inner crypt, `6.5e4` proximal outer, `5.9e4` distal outer `cells/mm²`, calibrated to `234 cells` per `60 x 60 um` B4 patch and satisfying `INV-A2` `K_outer / K_inner = 1.29 >= 1.0`), while the remaining `1 - f_ecoli` mucosal area is occupied by obligate-anaerobe commensals. Macroscopic whole-mucosa carrying capacity scales linearly as:

```text
K_micro_cells(type) = K_micro_per_mm2(type) * A_patch_mm2
K_macro(type)       = f_ecoli * K_micro_cells(type)
rho_macro_CFU_mL    = f_ecoli * (N_sim_focal / V_sim_mL)
```

while **local within-patch density** (`rho_local = N_patch / A_patch_mm2`) remains at physiological micro-colony packing (`~1.57e4–1.64e4 cells/mm²`), preserving Layer-1 colicin killing efficiency. Regional outer-mucus growth scales via first-principles Monod kinetics on combined mucin + luminal carbon `C_eff = C_mucin (0.002 mol/m³) + C_lumen (0.008 / 0.005 / 0.0025 mol/m³)` (`Km = 0.005 mol/m³`, normalized to `mu_max = 1.80 /h` at cecal `C_ref = 0.010 mol/m³`), naturally balancing cecum's `1.67x` higher contraction shear (`0.5` vs `0.3 /min`) to yield `L/R = 1.23–1.83` inside `INV-A3 [0.5, 2.0]`.

### 2.2 Complete 13-Scenario Quantitative Handshake Results (`dt = 60 s`, `72 h`, `n = 12` Seeds)

All values below are generated verbatim from `handshake_microcolony_vs_dilution.py` (`handshake_comparison_summary.csv`, `400 patches/region x 3 regions`, `human_mri_v2`, exact `origin/main @ 0438578` `FixReceptor` `BtuB` affinities `Kd_ColE = 0.5 nM`, `Kd_B12 = 1.0 nM`, `B12 = 1 pM`, area-weighted mucus retardation `2.92x`, evaluated against both locked Hill-gated `h = 2` and parameter-free linear micro-halo `h = 0` colicin kernels vs `B4`'s `34.1:1` suicidal SOS deficit `12/409 = 0.02934`):

| Scenario | Coupling Mode | Acid | f_niche | INV-A2 K_out/K_in | Q2 Cecum (log10 CFU/mL) | Q3 Desc (log10 CFU/mL) | L/R Ratio | Stool (CFU/g) | Desc Ext (n=12) | Local Occ Density (cells/mm²) | Kills/SOS (Hill h=2) | Kills/SOS (Lin h=0) | Ledger Rel Err | All 5 Pass |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `L0_PR552_Legacy_Baseline` | legacy_monoculture | Bug(Lum) | 1 | 0.10 | 3.63 | 2.27 | 0.06 | 1.50e+06 | 2/12 | 14 | 0.0000 | 0.008 | 1.44e-14 | FAIL |
| `L1_Legacy_AcidFixOnly_Extinction` | legacy_monoculture | False | 1 | 0.10 | 3.80 | 2.27 | 0.04 | 1.55e+06 | 4/12 | 12 | 0.0000 | 0.008 | 1.73e-14 | FAIL |
| `A1_Mono_LegacyShape_K6p5x` | legacy_monoculture | False | 1 | 0.10 | 8.08 | 7.44 | 0.23 | 4.10e+07 | 0/12 | 13,787 | 5.98 | 8.94 | 1.74e-14 | FAIL |
| `A2_Mono_AreaScaled_INVA2` | monoculture_v2 | False | 1 | 1.29 | 7.96 | 8.06 | 1.21 | 1.24e+08 | 0/12 | 16,032 | 3.68 | 5.23 | 6.80e-15 | FAIL |
| `B_UniformDilution_f0p005` | uniform_dilution | False | 0.005 | 1.29 | 4.55 | 4.95 | 2.47 | 1.79e+06 | 0/12 | 66 | 0.0001 | 0.027 | 2.58e-14 | FAIL |
| `B_UniformDilution_f0p01` | uniform_dilution | False | 0.01 | 1.29 | 5.44 | 5.70 | 1.71 | 2.18e+06 | 0/12 | 123 | 0.0004 | 0.043 | 3.19e-14 | FAIL |
| `B_UniformDilution_f0p02` | uniform_dilution | False | 0.02 | 1.29 | 6.10 | 6.24 | 1.40 | 3.36e+06 | 0/12 | 272 | 0.0017 | 0.092 | 1.74e-14 | FAIL |
| **C1_MicroColony_f0p003** | microcolony | False | 0.003 | 1.29 | 5.45 | 5.52 | 1.23 | 1.93e+06 | 0/12 | 15,695 | 3.58 | 5.11 | 1.10e-14 | **PASS** |
| `C2_MicroColony_f0p005` | microcolony | False | 0.005 | 1.29 | 5.65 | 5.76 | 1.26 | 2.19e+06 | 0/12 | 16,041 | 3.69 | 5.24 | 9.86e-15 | FAIL |
| `C3_MicroColony_f0p01` | microcolony | False | 0.01 | 1.29 | 5.93 | 6.08 | 1.35 | 2.82e+06 | 0/12 | 16,363 | 3.78 | 5.35 | 1.43e-14 | FAIL |
| `C4_MicroColony_f0p02` | microcolony | False | 0.02 | 1.29 | 6.25 | 6.36 | 1.28 | 4.01e+06 | 0/12 | 16,081 | 3.69 | 5.24 | 1.59e-14 | FAIL |
| `C5_MicroColony_f0p003_AcidTrue_BulkPH` | microcolony | True(Blk) | 0.003 | 1.29 | 0.52 | 4.60 | 10722.38 | 1.55e+06 | 0/12 | 1,042 | 0.0475 | 0.66 | 1.69e-14 | FAIL |
| **C6_MicroColony_f0p003_AcidTrue_MucPH** | microcolony | True(Muc) | 0.003 | 1.29 | 5.32 | 5.61 | 1.83 | 1.89e+06 | 0/12 | 15,931 | 3.72 | 5.29 | 1.16e-14 | **PASS** |

*(Diagnostic handshake figure archived in the Cycle 6 Workbench / Stage 3 Zenodo bundle; all 13 human and 3 murine summary metrics are recorded verbatim in Tables 2.2 and 6.3.)*

### 2.3 Key Mechanistic Findings from the Handshake Sweep

1. **Monoculture `PatchTableV2` Takeover (`A1`, `A2`):** Unscaled monoculture coupling produces `8.08` (`A1`, legacy `K_mult = 6.5x`) and `7.96 / 8.06` (`A2`, area-scaled `INV-A2`) `log10 CFU/mL` whole-mucosa *E. coli* (`89.7%–106.5%` of total flora) and `4.10e+07–1.24e+08 CFU/g` stool, failing `INV-A1` by `> 2.7 log10`.
2. **Uniform `K_eff` Dilution Collapses Local Colicin Efficacy (`B` series):** At `f = 0.005, 0.01, 0.02`, uniform dilution lowers whole-mucosa density (`Q2 = 4.55, 5.44, 6.10`), passing `INV-A1` at `f = 0.005–0.01`, **but dilutes local occupied density down to `66, 123, 272 cells/mm²`**. Consequently, local colicin `kills / SOS` collapses to **`0.0001–0.0017`** under Hill `h = 2` (`17x–241x` *worse* than `B4`'s suicidal `0.0293` deficit!) and **`0.027–0.092`** even under the parameter-free linear micro-halo (`h = 0`, failing break-even `1.0` by `11x–38x`). Thus colicin failure under uniform dilution is a fundamental physical encounter-rate collapse, not an artifact of the Hill threshold.
3. **Sparse High-Density Micro-Colony Occupancy Passes All 5 Criteria (`C1`, `C6`):** At `f_ecoli = 0.003` (`C1`), whole-mucosa density sits squarely inside `INV-A1` and Lyra `±1.0 log10` (`Q2 = 5.45` [`+0.77` vs Lyra `4.68`], `Q3 = 5.52` [`+0.81` vs Lyra `4.71`], whole mucosa `0.31%` of `1e8 CFU/mL`, stool `1.93e+06 CFU/g`), `INV-A2` holds (`K_out / K_in = 1.29`), `INV-A3` holds (`L/R = 1.23`), `0/12` seeds suffer descending extinction, **and** local micro-colony density (`15,695 cells/mm²`) sustains **`kills / SOS = 3.58`** (Hill `h = 2`, `121.9x` above `B4`) and **`5.11`** (linear `h = 0`, `174.3x` above `B4`). Higher `f_ecoli` (`0.005–0.02`, `C2–C4`) preserves identical local colicin viability (`3.69–3.78` Hill `h=2`) while scaling macro mucosal load smoothly into the dysbiotic / upper-physiological range (`5.65–6.36 log10 CFU/mL`).
4. **Symmetric `acid_inhibition_enabled = True` & `PRO-04` Cecal Sensitivity Boundary (`C5` vs `C6`):** When symmetric `125/100/80 mM` SCFA inhibition is applied to both lumen and mucosa (`C5`, unbuffered bulk luminal pH `6.25 / 6.60 / 6.80`), descending colon survives cleanly (`0/12` extinctions, `Q3 = 4.60` vs Lyra `4.71`), **proving zero descending carbon extinction**, while revealing the physical **`PRO-04` proximal cecal sensitivity boundary**: at bulk pH `6.25` and `125 mM` SCFA, undissociated acetic acid reaches `3.92 mM` (`53.0%` growth inhibition), reducing cecal mucosal growth (`0.85 /h`) below cecal contraction shear (`~1.10 /h`) and suppressing cecum to `Q2 = 0.52`. Incorporating physiological epithelial HCO₃⁻ juxtamucosal pH buffering (`pH = 7.05`, `19.6%` inhibition at `125 mM` SCFA; `C6`) restores proximal homeostasis and clears **all 5/5 criteria** under symmetric `Acid = True` (`Q2 = 5.32`, `Q3 = 5.61`, `L/R = 1.83`, stool `1.89e+06 CFU/g`, `0/12` ext, `kills/SOS = 3.72` Hill / `5.29` linear).

---

## 3. Locked `C¹` Decoupled Mucus Barrier Contract (`ADV-018`, `ADV-039`)

### 3.1 Uniform Deprecation of `rc.mucus_accessibility`

Across Tracks A, B, and C, `rc.mucus_accessibility` is **uniformly deprecated** and replaced by two orthogonal, `C¹`-smooth physiological controls:
- **`inner_penetration` (`alpha_in in [0, 1]`):** Governs *only* sterile inner-mucus / crypt penetration accessibility via `access_weights = [alpha_in, 1.0, 1.0]` (`Crypt`, `ExposedProximal`, `ExposedDistal`).
- **`outer_retention` (`r_out in [0, 1]`):** Governs *only* outer loose-mucus hydrodynamic shelter and pool re-attachment with **zero piecewise kinks**.

**Migration Rule:** In `format_version = 4` configs, specifying `mucus_accessibility` triggers a **hard parser error** unless an explicit `allow_legacy_v3_mucus_mapping = true` migration flag is set (which maps `alpha_in = clamp(a / 0.5, 0, 1)` and `r_out = clamp((a - 0.5) / 0.5, 0, 1)` with a deprecation warning).

### 3.2 Single Agreed Weight Set & Closed-Form Equations

Reconciling Track B's analytical smoothness bounds and Track C's outer-retention dynamics yields **one locked weight set** (`MucusBarrierConfig::locked_v2()`):

```text
w_disrupt       = 0.80   -->  p_disrupt_outer(r_out)   = BASE_DISRUPT * (1.0 - 0.80 * r_out)
w_entrainment   = 0.85   -->  f_loss_outer(r_out)      = agent_loss_fraction * (1.0 - 0.85 * r_out)
w_wash          = 0.75   -->  k_wash_outer(r_out)      = BASE_LOSS_PER_H * (1.0 - 0.75 * r_out)
w_pool_exit     = 0.85   -->  pool_exit_scale(r_out)   = 1.0 - 0.85 * r_out   (smooth floor = 0.15)
c_reattach_amp  = 8.0    -->  reattach_prob(r_out)     = min(1.0, reattach_prob_0 * (1.0 + 7.0 * r_out))
c_establish_amp = 2.0    -->  establish_single(r_out)  = min(1.0, establish_single_0 * (1.0 + 1.0 * r_out))
```

Locked `human_mri_v2` regional defaults:
- **Cecum:** `inner_penetration = 0.90`, `outer_retention = 0.50` (patchy discontinuous murine/human proximal mucus; Mondragón-Palomino et al. 2022; Duncan et al. 2021)
- **Transverse:** `inner_penetration = 0.40`, `outer_retention = 0.50`
- **Descending:** `inner_penetration = 0.05`, `outer_retention = 0.50` (dense sterile `100 um` inner mucus barrier with retained `50 um` outer loose layer; Sharba et al. 2019; Johansson et al. 2013)

### 3.3 Programmatic `C¹` Smoothness Verification

| Smoothness Metric (0.05 step on [0, 1]) | Legacy Kink (mucus_accessibility) | Locked C¹ (outer_retention) | Improvement |
| :--- | ---: | ---: | :--- |
| Max adjacent-step jump in reseed-to-exit ratio | 3.427x | 1.480x | 2.31x smoother |
| Max adjacent-step jump in exposed loss rate | 2.977x | 1.353x | 2.20x smoother |
| Total dynamic range (reseed-to-exit, 0 -> 1) | 1000.0x | 106.7x | Bounded smooth floor 0.15 |
| Right/left derivative ratio across x = 0.50 | 218.2x (kink) | 1.193x (C¹) | Kink eliminated |

---

## 4. Exit-Scaling Reconciliation, Timestep/Substepping & Symmetric Acid Policy (`ADV-006`, `ADV-039`)

### 4.1 Exact Algebraic Resolution of the `333.3x` Exit-Scaling Clash

Track B computed `S_exit = 1 / area_frac = A_region / A_sim` (`2,417–3,194x` in `human_mri_v2`), which is exact only when *E. coli* occupies `100%` of the colonic wall (`f_ecoli = 1.0`, germ-free/monoculture). Track C introduced `ecoli_mucosa_frac = 0.003` alongside an ad hoc `mucosa_exit_scale_cap = 25.0`, leaving a `333.3x` discrepancy and ungrounded cap. Under sparse micro-colony occupancy, the exact colonized focal mucosal area is `A_focal = f_ecoli * A_region`, and the simulated focal ensemble covers `A_sim = n_patches * A_patch` (`400 * 9.0e-8 m² = 3.6e-5 m²`). Exact cell-flux conservation from the colonized mucosal subset into the full regional lumen gives **one cap-free piecewise-exact law**:

```text
area_frac = min(1.0, A_sim / A_region)
A_focal   = f_ecoli * A_region

Case 1 (Large hosts / high f_ecoli: A_sim <= A_focal):
    active_focal_patches = n_patches (= 400)
    S_exit               = A_focal / A_sim = f_ecoli / area_frac     (strictly >= 1.0)
    att_area_frac        = area_frac                                 (probability lumen cell hits simulated 400 patches)
    macro_density_scale  = f_ecoli

Case 2 (Small hosts / low f_ecoli: A_focal < A_sim, e.g., rat_consistent, murine_conventional_spf):
    active_focal_patches = max(1, round(A_focal / A_patch))          (< 400; remaining patches commensal-locked)
    S_exit               = 1.0                                       (1:1 explicit patch representation; zero upscaling noise!)
    att_area_frac        = min(1.0, (active_focal_patches * A_patch) / A_region)
    macro_density_scale  = A_sim / A_region
```

This identity reduces **identically** to Track C's `7.25 / 8.17 / 9.58x` in healthy `human_mri_v2` (`f_ecoli = 0.003`), reduces **identically** to Track B's `2,416.7 / 2,722.2 / 3,194.4x` in germ-free monoculture (`f_ecoli = 1.0`), and eliminates the `72x` rodent toxin-flux spike in `rat_consistent` and `murine_conventional_spf` with **zero arbitrary `25x` or `200x` caps**:

| Host Preset | Region | A_region (m²) | f_ecoli | area_frac | Legacy 1/area_frac | Track C Cap (25x) | Unified S_exit | Active Patches | Algebraic Regime |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `human_mri_v2` | cecum | 0.0870 | 0.003 | 0.000414 | 2,416.67x | 7.25x | **7.25x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |
| `human_mri_v2` | transverse | 0.0980 | 0.003 | 0.000367 | 2,722.22x | 8.17x | **8.17x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |
| `human_mri_v2` | descending | 0.1150 | 0.003 | 0.000313 | 3,194.44x | 9.58x | **9.58x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |
| `porcine_consistent` | cecum | 0.1800 | 0.003 | 0.000200 | 5,000.00x | 15.00x | **15.00x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |
| `rat_consistent` | cecum | 0.0080 | 0.003 | 0.004500 | 222.22x | 1.00x | **1.00x** | 267/400 | A_focal < A_sim (S_exit = 1.0, n_active = 267/400 patches) |
| `murine_conventional_spf` | cecum | 0.0009 | 0.005 | 0.040000 | 25.00x | 1.00x | **1.00x** | 50/400 | A_focal < A_sim (S_exit = 1.0, n_active = 50/400 patches) |
| `murine_strep_spf` | cecum | 0.0009 | 0.1 | 0.040000 | 25.00x | 2.50x | **2.50x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |
| `murine_gf_dixenic` | cecum | 0.0009 | 1 | 0.040000 | 25.00x | 25.00x | **25.00x** | 400/400 | A_sim <= A_focal (exact S_exit = f_ecoli / area_frac) |

### 4.2 Timestep & Substepping Contract (`dt = 60 s` Physics vs `3600 s` Ecological Macro-Step)

- **Hard Physics Floor (`bio_dt_s = 60.0 s`):** Mucosal contraction firing (`k0 = 0.50 /min` in cecum) has per-step Bernoulli probability `p = k0 * dt / 60`. At `dt = 60 s`, `p = 0.50`; at naive `dt = 300 s`, `p` clips at `1.00`, causing **`+106.85%` mucosal density bias** (`694,410` vs `335,709 CFU/mL`).
- **Authorized Ecological Macro-Step (`ecological_macro_dt_s = 3600.0 s`):** Multi-week Track C ecological sweeps (`14–90 d`) may emit observables and evaluate slow ecological triggers (e.g., `PurgeProtocol`, strain-frequency snapshots) at `ecological_macro_dt_s = 3600.0 s` **ONLY** by executing `60` internal mucosal physics substeps of `bio_dt_s = 60.0 s` per macro-step (or an exact exponential-contraction integrator proved within `<= 5%` of `dt = 60 s` on `human_mri_v2`). Independent-seed `dt = 60 s` stochastic parity is `6.71%` with exact ledger closure `7.90e-15`.

### 4.3 Symmetric `acid_inhibition_enabled` Policy Across Layers 1–3 (`ADV-006`)

1. **Strict Cross-Layer Symmetry:** `acid_inhibition_enabled` is a single top-level boolean propagated identically to Layer-1 `PatchTableV2` generation, Layer-3 mucosal patch growth, and Layer-3 luminal chemostat growth. The legacy lumen-only branch (`legacy_lumen_only_acid_bug = true`) is **deleted** from C++ `format_version = 4`.
2. **Locked SCFA Parameters:** Regional human background SCFA concentrations are locked at `125.0 / 100.0 / 80.0 mM` (`cecum / transverse / descending`), `acetate_pka = 4.76`, `acid_inhibition_ki = 2.0 mM`, `acid_inhibition_max = 0.80`, with `HA = SCFA / (1 + 10^(pH - pKa))` and `inhibition = max_inh * HA / (Ki + HA)`.
3. **Juxtamucosal HCO₃⁻ pH Buffering & `PRO-04` Sensitivity Disclosure:** Default `mucosal_ph_mode = "juxtamucosal_hco3_buffered"` (`mucosal_ph_buffered = 7.05` across colonic regions, reflecting epithelial bicarbonate secretion buffering the mucus gel relative to bulk luminal pH `6.25 / 6.60 / 6.80`; Johansson et al. 2013). Every campaign running `acid_inhibition_enabled = true` MUST retain an explicit `PRO-04` sensitivity arm at unbuffered bulk luminal pH (`C5`) documenting the proximal cecal shear-vs-acid cliff (`Q2 = 0.52` vs `C6` `Q2 = 5.32`) alongside `0` descending extinctions.

---

## 5. `PatchTableV2` Schema v2.0 Contract (`patch_table_v2_schema_v2.json`)

The binding Draft 2020-12 JSON Schema (`data/patch_table_v2_schema_v2.json`) was validated via `jsonschema.Draft202012Validator` against a full conformant instance (`POSITIVE_PASS`) and **`8/8` fail-closed negative tests** (`N1: seeds < 10`, `N2: uniform_dilution mode`, `N3: mutable ECR tag`, `N4: pO2(150 um) = 9.22 > 1.0`, `N5: dysbiosis O2 ratio < 3.0x`, `N6: siderophore clip > 1e-4`, `N7: mucus_accessibility not deprecated`, `N8: < 4 held-out validation knots`).

### 5.1 Knot Replicate Power & Monte Carlo Uncertainty Propagation (`ADV-024`)

Exact two-sided Student-t relative `95%` CI half-width `100 * t_(0.975, n-1) * CV / sqrt(n)` verified programmatically:

| Seeds / Knot (n) | df | t_(0.975, df) | 95% CI Half-Width (CV=15%) | 95% CI Half-Width (CV=20%) | 95% CI Half-Width (CV=25%) | Contract Role |
| ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 3 | 2 | 4.3027 | ±37.26% | ±49.68% | ±62.10% | Insufficient |
| 5 | 4 | 2.7764 | ±18.62% | ±24.83% | ±31.04% | Legacy (REJECTED: +/-31.04% at CV=25%) |
| 8 | 7 | 2.3646 | ±12.54% | ±16.72% | ±20.90% | Insufficient |
| **10** | 9 | 2.2622 | ±10.73% | ±14.31% | ±17.88% | Hard schema floor (<=15% at CV<=20%) |
| 12 | 11 | 2.2010 | ±9.53% | ±12.71% | ±15.88% | Handshake v3 ensemble (<=15% at CV<=23.6%) |
| **14** | 13 | 2.1604 | ±8.66% | ±11.55% | ±14.43% | Adaptive escalation min (<=15% at CV=25%) |
| **15** | 14 | 2.1448 | ±8.31% | ±11.08% | ±13.84% | Adaptive escalation rec (<=14% at CV=25%) |
| 20 | 19 | 2.0930 | ±7.02% | ±9.36% | ±11.70% | High-precision |

- **Hard Schema Floor:** `seeds_per_point >= 10` (and per-knot `n >= 10` on every `knotStat` object). At `n = 10`, `95%` CI half-width drops from `±31.04%` (`n = 5, CV = 25%`) to `±14.31%` (`<= 15%` at `CV = 20%`) and `±17.88%` (`CV = 25%`).
- **Adaptive Escalation Gate:** Any calibration knot whose observed sample `CV > 0.21` automatically escalates to **`n = 14–15` seeds** (`±14.43%` / `±13.84% <= 15%` even at `CV = 25%`).
- **Serialized `(mean, sd, n)` & Layer-3 Monte Carlo Propagation:** Every knot observable (`mu_gross_per_s`, `k_micro_per_mm2`, `k_micro_cells`, `shed_rate_per_s`, `b_peak_cells`, `colicin_t_unit_mol_m3`, `colicin_kills_per_sos`) serializes `{mean, sd, n, cv, ci95_rel_half_width_pct}`. Layer-3 ensembles (`>= 10` replicates) sample knot tables from moment-matched lognormal distributions parameterized by `(mean, sd / sqrt(n))` so Layer-1 calibration uncertainty propagates transparently into Layer-3 credible intervals.
- **Held-Out Midpoint Interpolation Validation:** Alongside the `5` calibration knots `[0.25, 0.5, 1.0, 2.0, 4.0]`, the schema mandates **`4` held-out geometric-midpoint `supply_mult` validation knots `[0.35, 0.71, 1.41, 2.83]`** (`n >= 10` seeds each) with fail-closed log-linear interpolation error `<= 15.0%` on both `k_micro_per_mm2` and `mu_gross_per_s`.

### 5.2 Stage 0 Matched-DtN Radiation-BC Oxygen Preset Slots (Locked 1:1 with Subagent 6A `PR-S0-2`)

Using Subagent 6A's exact locked continuum constants (`D_O2 = 2.1e-9 m²/s`, `C_tissue = 0.055 mol/m³`, `pO2_tissue = 42.0 mmHg`, Henry conversion `763.636364 mmHg/(mol/m³)`, `robin_face_extrapolated_default = true`, `k_out = sqrt(D_O2 * vbf_sink)`), all four Stage 0 oxygen slots lock 1:1 into `patch_table_v2_schema_v2.json` (`stage0_lock_status = "LOCKED_WITH_SUBAGENT_6A_PR_S0_2"`):

| Stage 0 Preset Name | Top DtN | k_transfer (m/s) | vbf_sink (s^-1) | k_out (m/s) | lambda (um) | Bi_lambda | pO2(0) (mmHg) | pO2(150 um) (mmHg) | pO2(200 um) (mmHg) | Outer Mean (mmHg) | vs Healthy |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `anoxic` | False | 0.00e+00 | 0 | 0.0000e+00 | 0.00 | 0.0000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.00x |
| `tissue_robin_healthy_dtn` | True | 6.00e-06 | 0.4 | 2.8983e-05 | 72.46 | 0.2070 | 7.204 | 0.909 | 0.456 | 1.309 | 1.00x |
| `tissue_robin_antibiotic_dtn` | True | 6.00e-06 | 0.04 | 9.1652e-06 | 229.13 | 0.6547 | 16.617 | 8.635 | 6.942 | 9.649 | 7.37x |
| `tissue_robin_inflamed_dtn` | True | 3.60e-06 | 0.0002 | 6.4807e-07 | 3240.37 | 5.5549 | 35.593 | 33.983 | 33.462 | 34.246 | 26.16x |

- **Healthy Gates Verified:** `pO2(0) = 7.204 mmHg` in `[4.0, 10.0]` (Kelly et al. 2015), `Bi_lambda = 0.2070` in `[0.105, 0.312]`, `pO2(150 um) = 0.909 <= 1.0 mmHg` and `pO2(200 um) = 0.456 < 1.0 mmHg` (Albenberg et al. 2014), `max_negative_o2_excursions == 0`.
- **Dysbiosis Elevation Verified:** `tissue_robin_antibiotic_dtn` achieves **`7.37x`** (`>= 3.0x`) and `tissue_robin_inflamed_dtn` achieves **`26.16x`** (`>= 3.0x`) outer-mucus `[100, 150] um` mean O₂ elevation over `tissue_robin_healthy_dtn`.
- **Fail-Closed Provenance Hash:** `provenance.oxygen_preset_hash` hashes `(transfer_coeff, vbf_sink, luminal_robin_enabled, luminal_transfer_coeff, luminal_boundary_conc, robin_face_extrapolated)`, rejecting any pre-DtN Neumann table at load time.

### 5.3 Cross-Track Colicin, Receptor & Prophage Harmonization (`ADV-043`, `ADV-044`)

1. **Read-Only Binding to C++ `FixReceptor` `HEAD` (`origin/main @ 0438578`, locked with 6A `PR-S0-3`):**
   - `BtuB`: `Kd_ColE = 5.0e-7 mol/m³` (`0.5 nM`), `Kd_B12 = 1.0e-6 mol/m³` (`1.0 nM`) — *reconciles Track C's prototype `1.0 nM` ColE2 draft back to upstream `0.5 nM`*.
   - `FepA`: `Kd_ColB = 2.0e-6 mol/m³` (`2.0 nM`; note Payne et al. 1997 `20–185 nM` tracked under `ADV-033`), `Kd_FeEnt = 1.0e-6 mol/m³` (`1.0 nM`).
   - `CirA`: `Kd_ColIa = 3.0e-6 mol/m³` (`3.0 nM`), `cirA_linearized_fraction = 0.30`, `Kd_lin_enterobactin = 7.3e-3 mol/m³` (`7.3 uM`, Yang et al. 2024).
   - `FhuA`: `Kd_ferrichrome = 1.0e-5 mol/m³` (`10 nM`).
2. **Harmonized Fitness Costs (`ADV-043`):** Default `plasmid_cost = 0.006`, `resistance_cost = 0.003` across Tracks A, B, and C; per-benchmark silent cost overrides are **prohibited** (`per_benchmark_cost_override_prohibited = true`).
3. **Explicit Pending-Recalibration Provenance Tags (`ADV-044`):**
   - `T_unit_patch_mol_m3 = 3.139272e-8` carries mandatory tag `t_unit_recalibration_status = "PENDING_POST_TRACK_D_RECALIBRATION"` until Track D (`PR-D1`) chemostat washout recalibration completes.
   - `prophage_inducible_hazard` is **strictly decoupled from `producer_sos_enabled`** (allowing independent `ColE2` SOS vs prophage arms) and carries mandatory tag `prophage_recalibration_status = "PENDING_POST_FIXPROPHAGE_RECALIBRATION"` until `PR-S0-3` `FixProphage` BtuB/B₁₂ shielding recalibration completes.

---

## 6. Unified C++ Struct, JSON & HDF5 `format_version = 4` Contract (`PR-B1/B2` & `PR-C1/C2`)

### 6.1 Single Authoritative C++ Header (`src/layer3/interfaces_v2.h`)

Both Track B (`PR-B1/B2`) and Track C (`PR-C1/C2`) include `src/layer3/interfaces_v2.h` as the sole definition of Layer-3 configuration, observables, ledgers, and purge protocols, eliminating all struct/field merge conflicts:

```cpp
#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace gutibm::layer3 {

inline constexpr int kFormatVersion = 4;

enum class MicroColonyCouplingMode : std::uint8_t {
  SparseMicroColonyOccupancy = 0,  // LOCKED default (INTERFACES_V2)
  MonocultureV2              = 1,  // Germ-free / dixenic (f_ecoli == 1.0)
  UniformDilutionDiagnostic  = 2   // Diagnostic-only; REJECTED if colicin_enabled == true
};

enum class MucosalPhMode : std::uint8_t {
  JuxtamucosalHco3Buffered = 0,    // Default (pH 7.05 epithelial buffer)
  BulkLuminalUnbuffered    = 1     // PRO-04 sensitivity arm (bulk pH 6.25/6.60/6.80)
};

struct MucusBarrierConfig {
  // Locked C1 weights (INTERFACES_V2 Section 3.2; legacy mucus_accessibility DEPRECATED)
  double w_disrupt       = 0.80;
  double w_entrainment   = 0.85;
  double w_wash          = 0.75;
  double w_pool_exit     = 0.85;  // smooth floor = 0.15
  double c_reattach_amp  = 8.0;
  double c_establish_amp = 2.0;
};

struct PurgeProtocol {
  bool   enabled             = false;
  double trigger_time_h      = 168.0;
  double duration_h          = 6.0;
  double lumen_wash_mult     = 1.0;
  double mucosa_shear_mult   = 1.0;
  double f_ecoli_post_purge  = -1.0;  // < 0 keeps baseline f_ecoli
};

struct Layer3RegionConfig {
  std::string name;                          // "cecum" | "transverse" | "descending"
  // Geometry & hydrodynamics (Track B)
  double transit_h                     = 10.0;
  double lumen_volume_L                = 0.180;
  double mucosal_area_m2               = 0.100;
  double outflow_survival              = 0.90;
  double contraction_k0_per_min        = 0.40;
  // C1 decoupled mucus controls (replaces deprecated mucus_accessibility)
  double inner_penetration             = 0.40;  // [0, 1] crypt gate only
  double outer_retention               = 0.50;  // [0, 1] outer loose shelter/reattach
  double mucus_retardation_factor      = 3.5;   // 1.5 cecum, 3.5 trans/desc (mean 2.92)
  // Chemistry & symmetric acid inhibition (ADV-006)
  double bulk_lumen_ph                 = 6.60;
  double mucosal_ph_buffered           = 7.05;
  double background_scfa_mol_m3        = 100.0; // 125 / 100 / 80 mM
  double lumen_carbon_mol_m3           = 0.005;
  double c_mucin_baseline_mol_m3       = 0.002;
  // Micro-colony coupling & focal exit scaling (ADV-034, ADV-039)
  double f_ecoli                       = 0.003; // (0, 1]; human=0.003, GF=1.0, Strep=0.10, Conv=0.005
  double flora_density_cfu_ml          = 1.0e8;
  double lumen_k_scale                 = 1.0;   // 0.15 for conventional SPF luminal competition
  std::array<double, 3> k_micro_per_mm2 = {4.8e4, 6.5e4, 5.9e4}; // INV-A2: outer >= inner
  // Ecological / colicin / prophage hooks (Track C, read-only FixReceptor @ 0438578)
  double b12_conc_mol_m3               = 1.0e-9;
  double iron_siderophore_conc_mol_m3  = 1.0e-6;
  bool   producer_sos_enabled          = true;
  bool   prophage_induction_enabled    = false; // strictly decoupled from producer_sos_enabled
};

struct SegmentObservables {
  std::string region_name;
  double time_h                         = 0.0;
  double whole_mucosa_cfu_ml            = 0.0;  // macroscopic f_ecoli-scaled CFU/mL
  double mucosa_log10_cfu_ml            = -12.0;// MUC-QPCR-02 (cecum) / MUC-QPCR-03 (desc)
  double mucosa_pct_total_flora         = 0.0;
  double local_occupied_density_per_mm2 = 0.0;  // within occupied focal patches (ADV-034)
  double focal_patch_occupancy_frac     = 0.0;
  double lumen_cfu_ml                   = 0.0;
  double lumen_carbon_mol_m3            = 0.0;
  double lumen_acetate_mol_m3           = 0.0;
  double realized_mu_per_s              = 0.0;
  double local_colicin_kills_per_sos    = 0.0;
  double prophage_inductions_per_h      = 0.0;
  double effective_exit_scale           = 1.0;  // unified S_exit
  int    active_focal_patches           = 400;
  std::vector<double> strain_mucosa_fracs;
  std::vector<double> strain_lumen_fracs;
};

struct SegmentLedger {
  std::string region_name;
  double initial_cells        = 0.0;
  double mucosal_births       = 0.0;
  double luminal_births       = 0.0;
  double pool_exit_upscale    = 0.0;  // n_exit * (S_exit - 1.0)
  double inflow_from_upstream = 0.0;
  double outflow_to_downstream= 0.0;
  double transit_deaths       = 0.0;
  double colicin_deaths       = 0.0;
  double sos_lyses            = 0.0;
  double prophage_lyses       = 0.0;
  double final_cells          = 0.0;

  double closure_rel_error() const noexcept {
    const double expected = initial_cells + mucosal_births + luminal_births
        + pool_exit_upscale + inflow_from_upstream
        - outflow_to_downstream - transit_deaths
        - colicin_deaths - sos_lyses - prophage_lyses;
    const double denom = (expected > 1.0) ? expected : 1.0;
    const double diff = final_cells - expected;
    return (diff >= 0.0 ? diff : -diff) / denom;
  }
};

struct ChainLedger {
  std::array<SegmentLedger, 3> segments;
  double stool_exported_cells = 0.0;
  double stool_cfu_per_g      = 0.0;
  double left_right_ratio     = 0.0;  // descending_cfu_ml / cecum_cfu_ml (INV-A3)
  double max_closure_rel_err  = 0.0;  // fail-closed gate: <= 1.0e-12
};

}  // namespace gutibm::layer3
```

### 6.2 HDF5 `format_version = 4` Layout

| HDF5 Path | Contents & Schema Binding |
| :--- | :--- |
| `/metadata` | `format_version = 4`, `contract_id = "INTERFACES_V2"`, `gutibm_git_sha`, `ecr_archival_tag`, `bio_dt_s = 60.0`, `ecological_macro_dt_s`, `acid_inhibition_enabled`, `mucosal_ph_mode`, `coupling_mode`, `oxygen_preset_name`, `oxygen_preset_hash`, `t_unit_recalibration_status`, `prophage_recalibration_status` |
| `/config/regions/{cecum,transverse,descending}` | Exact serialized `Layer3RegionConfig`, `MucusBarrierConfig`, and `PurgeProtocol` attributes |
| `/patch_table_v2/knots` | Serialized `(mean, sd, n)` knot tables + sampled replicate draw table for Monte Carlo auditability |
| `/segments/{cecum,transverse,descending}/observables` | Time-series compound dataset matching `SegmentObservables` (hourly or `ecological_macro_dt_s`) |
| `/ledger/segment` and `/ledger/chain` | Cumulative `SegmentLedger` and `ChainLedger` datasets asserting `max_closure_rel_err <= 1.0e-12` |
| `/events/sos_prophage` | Post-gate `dt`-weighted expected-event accumulators synchronized with Subagent 6A `PR-S0-3` (`sos_eligible_bacterium_seconds`, `sos_*_expected_events`, `prophage_*_expected_events`) |

### 6.3 Three Stratified Murine Presets (`ADV-036`) — Programmatic Verification

To eliminate conflating germ-free, streptomycin-pretreated SPF, and conventional SPF mouse experiments (Gordon et al. 1998; Kirkup & Riley 2004; Furter et al. 2019; Ramiro et al. 2020), `INTERFACES_V2` locks three distinct murine presets (`stool_g_per_day = 0.8 g/d`, `transit = 2.5 / 1.5 / 1.5 h`, `A_region = 9e-4 / 6e-4 / 5e-4 m²`, `V_lumen = 1.0 / 0.5 / 0.5 mL`, symmetric `acid_inhibition_enabled = true`, buffered mucosal pH `7.05`, `n = 10` seeds, `72 h`, `dt = 60 s`):

1. **`murine_gf_dixenic`:** `f_ecoli = 1.0`, `SCFA = 0/0/0 mM`, `C_lumen = 0.024/0.016/0.012 mol/m³`, `lumen_k_scale = 1.0`, `inner_penetration = 0.90/0.70/0.50`, `outer_retention = 0.60`.
2. **`murine_strep_spf`:** `f_ecoli = 0.10`, `SCFA = 15.8/12.0/10.0 mM`, `C_lumen = 0.012/0.008/0.006 mol/m³`, `lumen_k_scale = 1.0`, `inner_penetration = 0.85/0.50/0.20`, `outer_retention = 0.55`.
3. **`murine_conventional_spf`:** `f_ecoli = 0.005`, `SCFA = 80.0/70.0/60.0 mM`, `C_lumen = 0.005/0.0035/0.002 mol/m³`, `lumen_k_scale = 0.15` (intact anaerobe luminal competition), `inner_penetration = 0.85/0.35/0.05`, `outer_retention = 0.58`.

| Murine Preset | f_ecoli | Cecum S_exit | Stool (log10 CFU/g) | Whole Mucosa (log10 CFU/mL) | L/R Ratio | Desc Ext | Kills/SOS (h=2) | Ledger Rel Err |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `murine_gf_dixenic` | 1 | 25.00x | 9.05 | 8.65 | 1.16 | 0/10 | 13.40 | 5.21e-14 |
| `murine_strep_spf` | 0.1 | 2.50x | 8.03 | 7.55 | 1.09 | 0/10 | 10.12 | 1.63e-14 |
| `murine_conventional_spf` | 0.005 | 1.00x | 6.15 | 5.82 | 0.80 | 0/10 | 5.65 | 6.66e-15 |

**Stratification Gate Result:** `CFU_GF (9.05) > CFU_StrepSPF (8.03) > CFU_ConvSPF (6.15) log10 CFU/g` with **`StrepSPF - ConvSPF = 1.88 log10`** (`>= 1.0 log10` **PASS**), `0/10` descending extinctions across all 3 presets, and exact `ChainLedger` closure **`<= 5.21e-14`** (`<= 1e-12` **PASS**).

### 6.4 Zero-Conflict PR Ownership & Merge Sequence (`PR-B1/B2` & `PR-C1/C2`)

| PR | Exclusive File Ownership | Interface Dependency |
| :--- | :--- | :--- |
| **`PR-S0-1..4` (Stage 0)** | `ecr_guard.py`, `oxygen_presets.h`, `chemical_field.cpp`, `fix_receptor.*`, `fix_prophage.*`, `fix_bacteriocin.*`, `fix_metabolism.cpp`, `simulation.cpp`, `campaign_numerics.py` | Must pass `Wave F0` before `PatchTableV2` or Layer-3 campaign runs. |
| **`PR-B1` (Contract + Physiology Core)** | `src/layer3/interfaces_v2.h`, `src/layer3/mucus_kernel.*`, `src/layer3/chain_ledger.*`, `src/io/layer3_config_v4.*`, `data/patch_table_v2_schema_v2.json` | Establishes `format_version = 4`, `C¹` mucus, unified `S_exit`, symmetric `acid_inhibition_enabled`, and `3` murine presets. |
| **`PR-B2` (Layer-3 HDF5 + Physiology Tests)** | `src/io/layer3_hdf5_v4.*`, `tests/test_layer3_interfaces_v2.cpp`, `tests/test_layer3_murine_presets.cpp` | Asserts `INV-A1/A2/A3`, `0` desc extinction, murine ordering `>= 1.0 log10`, `ledger_err <= 1e-12`, and `dt = 60 s` substepping parity. |
| **`PR-C1` (Micro-Colony Colicin & Prophage Ecology)** | `src/layer3/colicin_ecology.*`, `src/layer3/purge_protocol.*` | Consumes `Layer3RegionConfig`, `SegmentObservables`, and `PatchTableV2` v2.0 read-only; never modifies `interfaces_v2.h` fields or overrides `FixReceptor` / cost defaults. |
| **`PR-C2` (Multi-Week Ecological Benchmarks & MC Wrapper)** | `experiments/layer3_ecology/*`, `tests/test_layer3_colicin_handshake.cpp` | Runs `60 x 60 s` substepped `3600 s` macro-step + `(mean, sd, n)` Monte Carlo knot propagation; rejects `uniform_dilution` when `colicin_enabled == true`. |

---

## 7. Primary Peer-Reviewed References

All biological constants and experimental validation benchmarks in `INTERFACES_V2` are grounded strictly in peer-reviewed primary literature (zero unreviewed preprints, zero retracted articles):

1. **Albenberg L et al. (2014).** Correlation between intraluminal oxygen gradient and radial partitioning of intestinal microbiota. *Gastroenterology*, DOI `10.1053/j.gastro.2014.07.020`.
2. **Duncan K, Carey-Ewend K, Vaishnava S (2021).** Spatial analysis of gut microbiome reveals a common axis of organization. *Gut Microbes*, DOI `10.1080/19490976.2021.1874815`, PMID `33567985`.
3. **Earley H et al. (2019).** The abundance of *Akkermansia muciniphila* and its relationship with sulphated colonic mucins in health and ulcerative colitis. *Scientific Reports*, DOI `10.1038/s41598-019-51878-3`.
4. **Earley H et al. (2021).** Quantitative PCR analysis of colonic mucosal microbiota. *Scientific Reports*, DOI `10.1038/s41598-021-86166-6`.
5. **Furter M et al. (2019).** Mucus architecture and near-surface swimming affect distinct *Salmonella* Typhimurium infection patterns along the murine intestinal tract. *Cell Reports*, DOI `10.1016/j.celrep.2019.04.106`.
6. **Gordon DM, Riley MA, Pinou T (1998).** Temporal changes in the frequency of colicinogeny in *Escherichia coli* from house mice. *Microbiology*, DOI `10.1099/00221287-144-8-2233`.
7. **Hong PY et al. (2011).** Pyrosequencing-based analysis of mucosa-associated microbiota in healthy human colon. *PLoS ONE*, DOI `10.1371/journal.pone.0025042`.
8. **Johansson MEV, Sjövall H, Hansson GC (2013).** The gastrointestinal mucus system in health and disease. *Gut*, DOI `10.1136/gutjnl-2012-303207`.
9. **Kelly CJ et al. (2015).** Crosstalk between microbiota-derived short-chain fatty acids and intestinal epithelial HIF augments tissue barrier function. *Cell Host & Microbe* (apical epithelial physiological hypoxia `4–10 mmHg`, locked with Stage 0 `PR-S0-2`).
10. **Kerr B, Riley MA, Feldman MW, Bohannan BJM (2002).** Local dispersal promotes biodiversity in a real-life game of rock-paper-scissors. *Nature*, DOI `10.1038/nature00823`.
11. **Kirkup BC, Riley MA (2004).** Antibiotic-mediated antagonism leads to a bacterial game of rock-paper-scissors in vivo. *Nature*, DOI `10.1038/nature02429`.
12. **Lyra A et al. (2012).** Quantitative PCR profiling of human colonic mucosa-associated *E. coli* (`4.68 ± 1.21` right / `4.71 ± 0.83` left `log10 genomes/g`, `n = 20`). *World Journal of Gastroenterology*, DOI `10.3748/wjg.v18.i32.4404`.
13. **Mondragón-Palomino O et al. (2022).** Three-dimensional imaging for the quantification of spatial patterns in microbiota of the intestinal mucosa. *PNAS*, DOI `10.1073/pnas.2118483119`, PMID `35476531`.
14. **Payne MA et al. (1997).** Ferric enterobactin receptor FepA and colicin B binding affinity (`20–185 nM`, tracked for downstream `ADV-033`).
15. **Ramiro RS et al. (2020).** Low-diversity gut microbiota and *E. coli* adaptation in streptomycin-treated vs conventional mice. *PLoS Biology*, DOI `10.1371/journal.pbio.3000617`.
16. **Sharba S et al. (2019).** Wild-type murine inner colonic mucus barrier exclusion. *Virulence*, DOI `10.1080/21505594.2019.1635417`.
17. **Swidsinski A et al. (2005).** Spatial organization and composition of the mucosal flora in patients with inflammatory bowel disease vs controls. *Journal of Clinical Microbiology*, DOI `10.1128/jcm.43.7.3380-3389.2005`.
18. **Yang X et al. (2024).** Structural and biochemical characterization of EcoCir / EcoFepA siderophore affinities (`Kd_lin = 7.3 ± 0.4 uM`). *Frontiers in Microbiology*, `PMC11005823`.
19. **Zong X et al. (2024).** Luminal oxygenation alone is insufficient for *Enterobacteriaceae* expansion without anaerobic competitor depletion. *Gut Microbes*, DOI `10.1080/19490976.2024.2361493`.
