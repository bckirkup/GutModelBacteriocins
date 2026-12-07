# Advisory Cycle 1 Phase 3 — Sensitivity & Consistency Ledger

**Base `main` SHA:** `2ee5ba4` (`2ee5ba479877e4f73a047711b54d8314c7341a5c`) + Phase 3 focused fixes (`src/layer3/lumen.cpp` `INT32_MAX` reattachment overflow fix & optional `layer3.<region>_scalar_mix_h`, `src/layer3/chain_io.cpp` `host_scale_consistency` provenance).
**Harness:** `experiments/advisory_cycle1_phase3/run_phase3_sweeps.py` (clean serial Release+HDF5 `build-serial/gut_ibm`, 2 vCPU VM, `--jobs 2`).
**Design:** 365 local CPU simulations (215 Layer-3 72 h chain runs + 150 Layer-1 6 h patch runs) across 5 paired seeds (`20261201..20261205`), plus deterministic Layer-3 counterfactual ODEs. All 215 Layer-3 chain runs closed their ledgers (`ledger_ok = 1`, `rc = 0`). Shipped defaults (`layer3.reattach_p0 = 0.05`, `layer2.bloom_factor = 10.0`, `yield_carbon = 0.5`, `lumen_volume_L = 0.40/0.35/0.30`, `acid_inhibition_Ki = 50.0`, `scalar_mix_h = 0.0`) remain unchanged pending investigator sign-off.

> **Interpretation boundary:** Measured values cover these bounded local CPU arms only. No AWS Batch array job is authorized without geometry/seed validation, local smoke, and a >=20-seed canary at one cell reviewed by the investigator.

```bash
# Reproduce all 6 suites (5 paired seeds, resumable):
for s in A B C1 C2 C3 C4; do
  python3 experiments/advisory_cycle1_phase3/run_phase3_sweeps.py --suite "$s" --jobs 2 --resume
done
```

---

## 0. Immediate Findings (Escalations per `HANDOFF.md`)

1. **Silent `int32_t` overflow UB in `src/layer3/lumen.cpp` invalidated Phase 2's cecum occupancy readout.**
   - In `LumenCompartment::compute`, `static_cast<Int>(resident)` cast the full luminal lineage count to 32-bit `int` (`INT32_MAX = 2.14748e9`). Because the shipped human cecum equilibrates at `2.55e9` cells (`> INT32_MAX`), `static_cast<Int>(resident)` invoked C++ undefined behavior and wrapped to `INT32_MIN` (`-2,147,483,648`) on x86-64, making `std::min<Int>(draw.poisson(...), static_cast<Int>(resident)) <= 0` and **silently shutting off reattachment** for the dominant cecal lineage after ~28 h (and across all three regions whenever fast mixing pushed luminal stock above `2.15e9`).
   - Impact on `main @ 2ee5ba4` (`ADV012_POSTFIX_LEDGER.md`) and `PHASE2_LEDGER.md`:
     - At shipped `reattach_p0 = 0.05`: cecum occupancy was depressed **16.8x** (`0.040` pre-fix -> **`0.673`** post-fix), raising 3-region mean occupancy from `0.493` to **`0.704`** while transverse (`0.706`) and descending (`0.734`) — both `< 2.15e9` — remained bit-identical.
     - At `reattach_p0 = 5e-4`: cecum occupancy moved from `0.000` (overflowed) to **`0.048`**, restoring a smooth proximal-to-distal gradient (`0.048 / 0.065 / 0.081`, mean `0.0646`).
   - **Focused fix landed:** Clamped `resident` and Poisson mean to `std::numeric_limits<Int>::max()` in `src/layer3/lumen.cpp` and added `test_reattach_above_int32_max()` in `tests/test_layer3_chain.cpp`.
2. **Molar-basis error in shipped `yield_carbon = 0.5`:** Every other carbon parameter in GutIBM (`km_carbon = 5 uM`, `carbon_maintenance_rate = 2.1e-5 mol glc/(s*kg)`, `ferm_acid_yield = 1.0 mol acetate/mol hexose`) is on a **C6 hexose molar basis**. On that basis, empirical *E. coli* aerobic yield (`Y_XS = 0.50–0.524 gDW/g glc`, 30% DW; Varma & Palsson 1993) requires **`3.18–3.33 mol hexose / kg wet`** (`4.68` at Varma 1994 `0.356 gDW/g`). Shipped `0.5` is a **6.4x–9.4x underestimate** (consistent with an inverted `Y_XS` entered into a substrate-per-biomass field). Conversely, the 40x drop seen in ADV-012 at `yield_carbon = 20.0` was a **basis mismatch** (plugging a C1 yield into a C6 carbon concentration); rescaling carbon concentrations 6x and `ferm_acid_yield` 1/6x reproduces C6 `3.33` to within 1%.
3. **Human volume over-estimation & human/murine spec conflation:** Shipped human `lumen_volume_L = 0.40/0.35/0.30 = 1.05 L` is **1.9x–2.6x** above measured adult human colonic fluid/content volumes (`0.561 L` MRI, Pritchard 2014; `0.40 L`, Sender 2016), giving an implied descending outflow of `720 g/d` (`5.63x` the `128 g/d` stool denominator). Meanwhile `docs/SPEC13_MULTISCALE.md` pairs adult human Layer-3 defaults (`30 h`, `128 g/d`, `0.30 m^2`) with murine crypt/competition literature targets (Swidsinski 2005; Kirkup & Riley 2004). Mixing murine `4 h` transit with human `1.05 L` / `0.30 m^2` drives mucosal extinction (`occ = 0.0003`).

---

## Scope A — Luminal Scalar Mixing vs Cell Washout Decoupling (`src/layer3/lumen.cpp`)

**Question:** Does decoupling scalar mixing (`mix`) from cell washout (`washout = 1 - exp(-dt/tau)`) materially move occupancy, luminal biomass, carbon, acetate, or stool?

**Analytical expectation:** In a carbon-limited chemostat with cell residence time $\tau_{\text{cell}}$ and scalar mixing time $\tau_{\text{mix}}$, steady-state luminal biomass scales as
$$N^* \approx \frac{V(C_{\text{in}} - C^*)}{m_{\text{cell}}\cdot Y_C\cdot c_{\text{anaer}}}\cdot\frac{\tau_{\text{cell}}}{\tau_{\text{mix}}}$$
so faster scalar homogenization ($\tau_{\text{mix}} < \tau_{\text{cell}}$) supplies carbon faster than cells wash out, inflating luminal stock, stool exports, and mucosal reattachment proportionally, while slower scalar homogenization ($\tau_{\text{mix}} > \tau_{\text{cell}}$) starves the lumen and depresses acetate.

**Measured (Suite A: 80 chain runs, 5 paired seeds, 72 h horizon, 48–72 h occupancy window, post-overflow-fix binary):**

| arm (`scalar_mix_h / transit_h`) | mean occ (C / T / D) | paired occ ratio [min, max] | lumen cells | paired lumen ratio | stool (CFU/g) | paired stool ratio | desc C (mol/m^3) | desc Ac (mol/m^3) | closed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`p0 = 0.05` (shipped)** | | | | | | | | | |
| `r0p1` (`0.1x`) | `0.9212` (`0.918/0.924/0.922`) | `1.308x` `[1.300, 1.321]` | `5.672e+10` | `9.191x` | `1.119e+08` | `5.049x` | `3.640e-06` | `7.996e-03` | 5/5 |
| `r0p25` (`0.25x`) | `0.8573` (`0.850/0.860/0.861`) | `1.217x` `[1.214, 1.224]` | `2.323e+10` | `3.764x` | `5.336e+07` | `2.408x` | `3.444e-06` | `7.997e-03` | 5/5 |
| `r0p5` (`0.5x`) | `0.7876` (`0.773/0.790/0.800`) | `1.119x` `[1.114, 1.123]` | `1.189e+10` | `1.927x` | `3.297e+07` | `1.488x` | `3.221e-06` | `7.997e-03` | 5/5 |
| `r1p0_coupled` (`0.0`, default) | `0.7042` (`0.673/0.706/0.734`) | `1.000x` `[1.000, 1.000]` | `6.171e+09` | `1.000x` | `2.216e+07` | `1.000x` | `2.874e-06` | `7.986e-03` | 5/5 |
| `r1p0_explicit` (`1.0x`) | `0.7042` (`0.673/0.706/0.734`) | `1.000x` `[1.000, 1.000]` | `6.171e+09` | `1.000x` | `2.216e+07` | `1.000x` | `2.874e-06` | `7.986e-03` | 5/5 |
| `r2p0` (`2.0x`) | `0.6118` (`0.562/0.608/0.665`) | `0.869x` `[0.865, 0.874]` | `3.280e+09` | `0.531x` | `1.606e+07` | `0.725x` | `2.336e-06` | `7.653e-03` | 5/5 |
| `r4p0` (`4.0x`) | `0.5239` (`0.449/0.517/0.606`) | `0.744x` `[0.735, 0.754]` | `1.815e+09` | `0.294x` | `1.259e+07` | `0.568x` | `1.571e-06` | `6.370e-03` | 5/5 |
| `r10p0` (`10.0x`) | `0.4413` (`0.337/0.431/0.556`) | `0.627x` `[0.620, 0.639]` | `9.289e+08` | `0.151x` | `1.031e+07` | `0.466x` | `5.169e-07` | `4.360e-03` | 5/5 |
| **`p0 = 5e-4` (Phase-2 band)** | | | | | | | | | |
| `r0p1` (`0.1x`) | `0.2633` (`0.252/0.264/0.274`) | `4.088x` `[3.796, 4.254]` | `5.672e+10` | `9.191x` | `1.119e+08` | `5.049x` | `3.640e-06` | `7.996e-03` | 5/5 |
| `r0p25` (`0.25x`) | `0.1563` (`0.142/0.156/0.171`) | `2.426x` `[2.276, 2.569]` | `2.323e+10` | `3.764x` | `5.336e+07` | `2.408x` | `3.444e-06` | `7.997e-03` | 5/5 |
| `r0p5` (`0.5x`) | `0.0989` (`0.082/0.101/0.114`) | `1.534x` `[1.476, 1.636]` | `1.189e+10` | `1.927x` | `3.297e+07` | `1.488x` | `3.221e-06` | `7.997e-03` | 5/5 |
| `r1p0_coupled` (`0.0`, default) | `0.0646` (`0.048/0.065/0.081`) | `1.000x` `[1.000, 1.000]` | `6.171e+09` | `1.000x` | `2.216e+07` | `1.000x` | `2.874e-06` | `7.986e-03` | 5/5 |
| `r1p0_explicit` (`1.0x`) | `0.0646` (`0.048/0.065/0.081`) | `1.000x` `[1.000, 1.000]` | `6.171e+09` | `1.000x` | `2.216e+07` | `1.000x` | `2.874e-06` | `7.986e-03` | 5/5 |
| `r2p0` (`2.0x`) | `0.0425` (`0.030/0.039/0.059`) | `0.660x` `[0.620, 0.716]` | `3.280e+09` | `0.531x` | `1.606e+07` | `0.725x` | `2.336e-06` | `7.653e-03` | 5/5 |
| `r4p0` (`4.0x`) | `0.0304` (`0.017/0.026/0.048`) | `0.471x` `[0.436, 0.494]` | `1.815e+09` | `0.294x` | `1.259e+07` | `0.568x` | `1.571e-06` | `6.370e-03` | 5/5 |
| `r10p0` (`10.0x`) | `0.0229` (`0.011/0.019/0.039`) | `0.356x` `[0.306, 0.393]` | `9.288e+08` | `0.151x` | `1.031e+07` | `0.466x` | `5.169e-07` | `4.360e-03` | 5/5 |

**Verdict & fix:** **Materially moves every readout.** Across `0.1x–10x`, luminal stock moves **61x** (`9.19x` to `0.151x`), stool CFU/g moves **10.8x** (`5.05x` to `0.466x`), descending carbon moves **7.0x**, descending acetate moves **1.83x**, and occupancy moves **11.5x** at `p0 = 5e-4` (pushing `r0p1` out of the 0.1–15% band to `26.3%`) and **2.09x** at `p0 = 0.05`. `r1p0_coupled` and `r1p0_explicit` match to `0.000e+00` across all 5 seeds. Because the effect is large and clean, we landed the focused opt-in key `layer3.<region>_scalar_mix_h` (default `0.0` = bit-identical coupled `mix = washout`) with parser validation and graded CTest `test_scalar_mix_decoupling()`.

---

## Scope B — Host Transit, Stool Mass, Lumen Volume & Mucosal Area Audit

### Literature-sourced single-host parameter tables

| Parameter | Shipped default | Adult Human (literature) | Adult Mouse (~25 g) | Growing Pig (40–60 kg) |
|---|---|---|---|---|
| Total colonic transit (h) | `30.0` (`12/8/10`) | `14–30 h` (WMC/BlueDye: Nandhra 2023 `15.9–28.9 h`; Procházková 2024 `13.6 h` med; ROM `30–70 h`) | `4.0–5.5 h` provisional (Wagai 2024; Padmanabhan 2013 whole-gut `6–8 h`, colonic `~4–5.5 h`) | `20–40 h` (modeled `10/8/10 = 28 h`; Tan 2016/2018; Latymer 1990) |
| Total colonic lumen volume (L) | `1.05` (`0.40/0.35/0.30`) | `0.40–0.561 L` (**1.9x–2.6x below shipped**; Pritchard 2014 MRI `0.203/0.198/0.160 = 0.561 L`, DOI `10.1111/nmo.12243`; Sender 2016 `0.40 L`, DOI `10.1371/journal.pbio.1002533`) | `~1.0e-3 L` (`0.5/0.25/0.25 mL`; Casteleyn 2010 `0.16 + 0.21 mL` fixed lumen, wet content `~0.4–1.2 mL`, DOI `10.1258/la.2009.009112`) | `~3.0 L` (`1.2/1.0/0.8 L`; Kararli 1995 `2–4 L`, DOI `10.1002/bdd.2510160502`) |
| Gross mucosal area (m^2) | `0.30` (`0.10 x 3`) | `~0.31 m^2` (Helander & Fändriks 2014 `~2 m^2 / 6.5` macro-surface, DOI `10.3109/00365521.2014.898326`) | `~1.25e-3 m^2` (`5.4/3.5/3.6 cm^2`; Casteleyn 2010 caecum `3.5 cm x 4.9 mm` + colon `8.2 cm x 8.6 mm` circ; **~240x below human**) | `~0.60 m^2` (`0.20 x 3`; length `~2.1–3.8 m`, Kararli 1995) |
| Wet stool mass (g/day) | `128.0` | `128 g/d` median (Rose 2015, DOI `10.1080/10643389.2014.1000761`) | `~1.0 g/d` (`0.5–1.5 g/d` chow-fed adult mouse) | `~1200 g/d` (`1.0–1.5 kg/d`) |
| Implied desc. outflow / stool ratio (`V_desc*1000*(24/tau_desc)/stool`) | `5.625` (`720 / 128`) | `2.25–3.00` (consistent with distal colonic water reabsorption) | `3.0–4.0` (consistent) | `1.60` (consistent) |

### Measured (Suite B: 65 chain runs, 5 paired seeds, 72 h horizon)

| scenario | `T` (h) / `V` (L) / `A` (m^2) / `stool` (g/d) | mean occ (C / T / D) | paired occ vs shipped | lumen cells | stool (CFU/g) | hyd/stool ratio | `host_scale_warning` | closed |
|---|---|---:|---:|---:|---:|---:|---|---|
| `B_human_shipped_1p05L` | `30 / 1.05 / 0.30 / 128` | `0.7042` (`0.673/0.706/0.734`) | `1.000x` | `6.171e+09` | `2.216e+07` | `5.625` | `false` | 5/5 |
| `B_human_mri_0p56L` | `30 / 0.561 / 0.30 / 128` | `0.5884` (`0.552/0.589/0.624`) | `0.836x` `[0.831, 0.842]` | `3.149e+09` | `1.188e+07` | `3.000` | `false` | 5/5 |
| `B_human_sender_0p40L` | `30 / 0.40 / 0.30 / 128` | `0.5309` (`0.494/0.531/0.568`) | `0.754x` `[0.748, 0.760]` | `2.312e+09` | `8.615e+06` | `2.250` | `false` | 5/5 |
| `B_human_fast15h_mri` | `15 / 0.561 / 0.30 / 128` | `0.7024` (`0.664/0.709/0.734`) | `0.998x` `[0.995, 1.000]` | `3.077e+09` | `2.329e+07` | `6.000` | `false` | 5/5 |
| `B_murine_mismatched_human_vol_area` | `4 / 1.05 / 0.30 / 1.5` | `0.0003` (`0.000/0.000/0.001`) | `0.000x` (extinct) | `7.716e+03` | `2.125e+05` | `3200.0` | **`true`** | 5/5 |
| `B_murine_mismatched_human_stool` | `4 / 1e-3 / 1.25e-3 / 128` | `0.0428` (`0.000/0.004/0.125`) | `0.061x` | `1.110e+04` | `2.482e+03` | `0.031` | **`true`** | 5/5 |
| `B_murine_consistent_4h_1g` | `4 / 1e-3 / 1.25e-3 / 1.0` | `0.0428` (`0.000/0.004/0.125`) | `0.061x` | `1.110e+04` | `3.177e+05` | `4.000` | `false` | 5/5 |
| `B_murine_consistent_5p5h_1g` | `5.5 / 1e-3 / 1.25e-3 / 1.0` | `0.4158` (`0.000/0.539/0.709`) | `0.591x` `[0.585, 0.593]` | `1.833e+06` | `8.699e+06` | `3.000` | `false` | 5/5 |
| `B_porcine_consistent_28h` | `28 / 3.0 / 0.60 / 1200` | `0.7843` (`0.762/0.786/0.805`) | `1.114x` `[1.110, 1.124]` | `2.034e+10` | `7.356e+06` | `1.600` | `false` | 5/5 |
| **`n_patches_per_region` invariance (`p0 = 5e-4`, human)** | | | | | | | | |
| `B_human_p0_5e-4_n100` (`100` patches/reg) | `30 / 1.05 / 0.30 / 128` | `0.0674` (`0.053/0.061/0.089`) | `0.096x` `[0.082, 0.107]` | `6.171e+09` | `2.215e+07` | `5.625` | `false` | 5/5 |
| `B_human_p0_5e-4_n200` (`200` patches/reg) | `30 / 1.05 / 0.30 / 128` | `0.0675` (`0.048/0.064/0.091`) | `0.096x` `[0.089, 0.103]` | `6.171e+09` | `2.215e+07` | `5.625` | `false` | 5/5 |
| `B_human_p0_5e-4_n400` (`400` patches/reg) | `30 / 1.05 / 0.30 / 128` | `0.0646` (`0.048/0.065/0.081`) | `0.092x` `[0.087, 0.100]` | `6.171e+09` | `2.216e+07` | `5.625` | `false` | 5/5 |
| `B_human_p0_5e-4_n800` (`800` patches/reg) | `30 / 1.05 / 0.30 / 128` | `0.0701` (`0.053/0.068/0.089`) | `0.100x` `[0.096, 0.104]` | `6.171e+09` | `2.216e+07` | `5.625` | `false` | 5/5 |

**Key Scope B findings:**
- **Shipped defaults are a single host (adult human), except volume is 1.9x–2.6x high:** Dropping human `lumen_volume_L` from `1.05 L` to Pritchard MRI `0.561 L` (or Sender `0.40 L`) cuts luminal stock `-49.0%` (`-62.5%`), stool CFU/g `-46.4%` (`-61.1%`), and occupancy `-16.4%` (`-24.6%`).
- **`n_patches_per_region` is properly scale-invariant:** Sweeping 100 -> 200 -> 400 -> 800 patches per region leaves occupancy (`0.065–0.070`), luminal stock (`6.171e9`), and stool (`2.216e7`) invariant, confirming `n_patches_per_region` is purely a Monte Carlo sample-size control.
- **Murine washout threshold & host-mixing hazard:** At shipped anaerobic parameters (`mu_max = 5e-4 /s`, `anaerobic_mu_factor = 0.55`, `diet_c = 8 mM`, `km_carbon = 5 mM`), maximum cecal luminal growth is `mu_cecum = 1.69e-4 /s`, giving a critical washout residence time `tau_crit = 1 / 1.69e-4 = 1.64 h`. Under `1.0 / 1.5 / 1.5 h` transit, all three regions sit slightly below `tau_crit`, so only consistent murine mucosal area (`12.5 cm^2`, ~240x smaller than human) rescues distal mucosa (`0.125` vs `0.001` under human area); under `1.5 / 2.0 / 2.0 h` (5.5 h total), transverse and descending sit above `tau_crit` and achieve physiological colonization (`occ = 0.416`, `stool = 8.70e6 CFU/g`). Note also that `pool_exit_sink -> lumen.add_cells` is not scaled up by `1/area_fraction` (negligible in self-sustaining human/porcine lumens, material near washout in short-transit mouse).
- **Focused fix landed:** Added `host_scale_consistency` block to `ColonicChain::write_provenance()` flagging `host_scale_warning: true` whenever `hydraulic_to_stool_ratio > 20` or `< 0.2` (caught both mixed-host arms cleanly while leaving all 7 consistent human/murine/porcine configs clean), plus `mucosal_area_m2 > 0` validation in `ColonicChain::validate_config()`.

---

## Scope C — ADV-012 Bioenergetics Sensitivity

### C1. C6 vs C1 `yield_carbon` Molar Basis Reconciliation

**Code-level audit across `FixMetabolism` (`src/fixes/fix_metabolism.h`) and `LumenPhysio` (`src/layer3/lumen.h`):**
- Both fields default to `0.5` and synchronize at runtime (`chain.cpp:178`).
- Every coupled carbon constant uses **C6 hexose molar basis**: `km_carbon = 5e-3 mol/m^3` (`5 uM` glucose), `carbon_maintenance_rate = 2.1e-5 mol glc/(s*kg)` (Varma & Palsson 1993), `ferm_acid_yield = 1.0 mol acetate / mol hexose` (since 1 mol C2 acetate per 1 mol C1 atom would violate carbon mass balance by 200%).
- Under C6 hexose, `Y_XS = 0.524 gDW/g glc` at 30% DW (`0.30 / (0.524 * 0.18016)`) gives **`3.18 mol hexose / kg wet`** (`3.33` at `0.50 gDW/g`; `4.68` at Varma 1994 `0.356 gDW/g`). Under a C1 basis, the equivalent yield is `6x` higher (`19.1–20.0 mol C-atom / kg wet`) **only if** carbon concentrations are also scaled `6x` and `ferm_acid_yield` is scaled `1/6x`.
- **Doc/comment fix landed:** Reconciled comments across `src/fixes/fix_metabolism.h`, `src/layer3/lumen.h`, `src/io/chem_environment_config.h`, and `docs/PARAMETERS.md` (resolving the prior contradiction calling `ferm_acid_yield = 1.0` "per carbon-equivalent") without changing shipped defaults.

**Measured (Suite C1: 60 Layer-3 chain runs + 25 Layer-1 VBF patch runs, 5 paired seeds):**

| Layer-3 arm | mean occ (C / T / D) | paired occ vs `y0p5` | lumen cells | paired lumen | stool (CFU/g) | desc Ac (mol/m^3) | closed |
|---|---:|---:|---:|---:|---:|---:|---|
| **`p0 = 0.05`** | | | | | | | |
| `y0p5_shipped` (`0.5`, C6) | `0.7042` (`0.673/0.706/0.734`) | `1.000x` | `6.171e+09` | `1.0000x` | `2.216e+07` | `7.986e-03` | 5/5 |
| `y3p18_c6_varma93` (`3.18`, C6) | `0.3720` (`0.341/0.369/0.406`) | `0.528x` `[0.519, 0.537]` | `9.694e+08` | `0.1571x` | `3.668e+06` | `7.986e-03` | 5/5 |
| `y3p33_c6_std` (`3.33`, C6) | `0.3650` (`0.335/0.361/0.400`) | `0.518x` `[0.511, 0.526]` | `9.257e+08` | `0.1500x` | `3.508e+06` | `7.986e-03` | 5/5 |
| `y4p68_c6_varma94` (`4.68`, C6) | `0.3079` (`0.277/0.303/0.344`) | `0.437x` `[0.432, 0.444]` | `6.586e+08` | `0.1067x` | `2.518e+06` | `7.986e-03` | 5/5 |
| `y20p0_c1_consistent` (`20.0`, 6x C, 1/6 `ferm`) | `0.3646` (`0.341/0.356/0.396`) | `0.518x` `[0.506, 0.528]` | `9.348e+08` | `0.1515x` | `3.851e+06` | `7.988e-03` | 5/5 |
| `y20p0_c1_mismatched` (`20.0`, 1x C — ADV-012 err) | `0.1318` (`0.107/0.130/0.159`) | `0.187x` `[0.184, 0.192]` | `1.540e+08` | `0.0250x` | `6.107e+05` | `7.986e-03` | 5/5 |
| **`p0 = 5e-4`** | | | | | | | |
| `y0p5_shipped` (`0.5`, C6) | `0.0646` (`0.048/0.065/0.081`) | `1.000x` | `6.171e+09` | `1.0000x` | `2.216e+07` | `7.986e-03` | 5/5 |
| `y3p18_c6_varma93` (`3.18`, C6) | `0.0112` (`0.009/0.011/0.013`) | `0.173x` `[0.147, 0.187]` | `9.694e+08` | `0.1571x` | `3.668e+06` | `7.986e-03` | 5/5 |
| `y3p33_c6_std` (`3.33`, C6) | `0.0110` (`0.009/0.011/0.013`) | `0.170x` `[0.146, 0.184]` | `9.257e+08` | `0.1500x` | `3.507e+06` | `7.986e-03` | 5/5 |
| `y4p68_c6_varma94` (`4.68`, C6) | `0.0082` (`0.007/0.007/0.010`) | `0.126x` `[0.108, 0.150]` | `6.585e+08` | `0.1067x` | `2.518e+06` | `7.986e-03` | 5/5 |
| `y20p0_c1_consistent` (`20.0`, 6x C, 1/6 `ferm`) | `0.0111` (`0.009/0.011/0.013`) | `0.172x` `[0.138, 0.188]` | `9.348e+08` | `0.1515x` | `3.851e+06` | `7.988e-03` | 5/5 |
| `y20p0_c1_mismatched` (`20.0`, 1x C) | `0.0019` (`0.001/0.002/0.003`) | `0.029x` `[0.027, 0.031]` | `1.540e+08` | `0.0250x` | `6.107e+05` | `7.986e-03` | 5/5 |

| Layer-1 VBF delivery patch (6 h) | final N | paired N vs `y0p5` | divisions | mean C (mol/m^3) | C uptake (mol) | paired C uptake |
|---|---:|---:|---:|---:|---:|---:|
| `C1_patch_vbf_y0p5` (`0.5`) | `1424.8` | `1.000x` | `1404.8` | `1.719e-03` | `5.12e-13` | `1.000x` |
| `C1_patch_vbf_y3p18` (`3.18`) | `502.4` | `0.353x` `[0.313, 0.401]` | `482.4` | `1.698e-03` | `1.34e-12` | `2.622x` |
| `C1_patch_vbf_y3p33` (`3.33`) | `495.0` | `0.348x` `[0.301, 0.389]` | `475.0` | `1.696e-03` | `1.35e-12` | `2.656x` |
| `C1_patch_vbf_y4p68` (`4.68`) | `422.8` | `0.297x` `[0.270, 0.327]` | `402.8` | `1.691e-03` | `1.49e-12` | `2.921x` |
| `C1_patch_vbf_y20p0` (`20.0`) | `132.8` | `0.093x` `[0.084, 0.113]` | `112.8` | `1.674e-03` | `1.80e-12` | `3.508x` |

**Takeaway:** `y3p33_c6_std` and `y20p0_c1_consistent` agree to ~1% (`occ = 0.3650` vs `0.3646` at `p0=0.05`; `0.0110` vs `0.0111` at `p0=5e-4`; `lumen = 9.26e8` vs `9.35e8`; the ~1% residual and lower `C_d` reflect that exemplar `km_carbon = 5e-3 mol/m^3` has no Layer-3 config key to scale by 6x). Adopting the true C6 hexose yield (`3.18–3.33`) reduces Layer-3 luminal stock **6.4x–6.7x** (and occupancy **1.9x** at `p0=0.05`, **5.8x** at `p0=5e-4`), and reduces 6 h VBF-limited patch population **2.8x–2.9x**.

---

### C2. Anaerobic Maintenance Sensitivity (`maintenance_rate`, `carbon_maintenance_rate`, `anaerobic_maintenance_factor`)

**Measured — Layer-1 anaerobic VBF-active patch (Suite C2: 30 runs, 5 paired seeds, 6 h, `O2 = 0`, `ferm = 0.998`):**

| patch arm | final N | paired N vs `tax0_cm0` | paired N vs shipped | divisions | mean C (mol/m^3) | C uptake (mol) | C maint (mol) | `C_maint / C_up` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C2_maint_tax0_cm0` (null) | `252.8` | `1.000x` | `1.341x` `[1.243, 1.427]` | `232.8` | `1.825e-03` | `3.68e-13` | `0.00e+00` | `0%` |
| `C2_maint_tax1e-5_cm0_shipped` | `188.4` | `0.748x` `[0.701, 0.805]` | `1.000x` | `168.4` | `1.866e-03` | `2.92e-13` | `0.00e+00` | `0%` |
| `C2_maint_tax5e-5_cm0` | `83.4` | `0.331x` `[0.307, 0.349]` | `0.442x` `[0.424, 0.466]` | `63.4` | `1.955e-03` | `1.09e-13` | `0.00e+00` | `0%` |
| `C2_maint_tax1e-5_cm2p1e-5_amf1` | `182.6` | `0.724x` `[0.682, 0.762]` | `0.969x` `[0.921, 1.016]` | `162.6` | `1.854e-03` | `2.91e-13` | `2.75e-14` | `9.5%` |
| `C2_maint_tax1e-5_cm2p1e-5_amf5p5` | `181.4` | `0.719x` `[0.676, 0.750]` | `0.963x` `[0.921, 1.000]` | `161.4` | `1.802e-03` | `2.85e-13` | `1.42e-13` | **`49.8%`** |
| `C2_maint_tax1e-5_cm2p1e-5_amf15` | `176.8` | `0.701x` `[0.662, 0.739]` | `0.938x` `[0.881, 0.969]` | `156.8` | `1.707e-03` | `2.74e-13` | `3.77e-13` | **`137.6%`** |

**Measured — Layer-3 `LumenCompartment` counterfactual ODEs (72 h; null reproduces C++ `ColonicChain` to 4 sig figs):**

| counterfactual arm | lumen cells | ratio vs null | stool (CFU/g) | ratio vs null | cecum C (mol/m^3) | desc C (mol/m^3) | desc Ac (mol/m^3) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `maint_y0p5_null` (shipped `lumen.cpp`) | `6.171e+09` | `1.000x` | `2.215e+07` | `1.000x` | `4.596e-04` | `2.874e-06` | `7.986e-03` |
| `maint_y0p5_tax1e-5` (`m_rate=1e-5 /s`) | `6.019e+09` | `0.975x` | `2.106e+07` | `0.951x` | `6.853e-04` | `1.924e-04` | `7.796e-03` |
| `maint_y0p5_cm2p1e-5_amf5p5` | `1.769e+09` | **`0.287x`** (`-71.3%`) | `1.031e+07` | `0.465x` | `4.596e-04` | `0.000e+00` | `7.988e-03` |
| `maint_y0p5_cm2p1e-5_amf15` | `8.107e+08` | **`0.131x`** (`-86.9%`) | `6.106e+06` | `0.276x` | `4.658e-04` | `0.000e+00` | `7.988e-03` |
| `maint_y3p33_null` (C6 yield) | `9.257e+08` | `1.000x` | `3.507e+06` | `1.000x` | `4.596e-04` | `2.883e-06` | `7.986e-03` |
| `maint_y3p33_tax1e-5` | `9.025e+08` | `0.975x` | `3.355e+06` | `0.957x` | `6.853e-04` | `1.924e-04` | `7.796e-03` |
| `maint_y3p33_cm2p1e-5_amf5p5` | `6.555e+08` | **`0.708x`** (`-29.2%`) | `2.815e+06` | `0.803x` | `4.588e-04` | `0.000e+00` | `7.988e-03` |
| `maint_y3p33_cm2p1e-5_amf15` | `4.502e+08` | **`0.486x`** (`-51.4%`) | `2.238e+06` | `0.638x` | `4.595e-04` | `0.000e+00` | `7.988e-03` |

**Takeaway:** At patch scale, `maintenance_rate` (`1e-5 /s`) cuts 6 h growth `-25%`, while enabling `carbon_maintenance_rate = 2.1e-5` at `amf = 5.5` adds 50% extra carbon draw (modest `-3.7%` N in a Dirichlet-fed patch because boundary resupply absorbs the draw). In Layer-3's carbon-closed luminal chemostat, omitting `carbon_maintenance_rate` is a **large structural omission**: at `amf = 5.5` it inflates luminal stock **3.49x** (at `yield = 0.5`) and **1.41x** (at `yield = 3.33`), and `15x` anaerobic maintenance inflates it **7.61x** / **2.06x**.

---

### C3. Acetate vs Propionate-Class SCFA Sensitivity

**Two distinct structural findings:**
1. **Layer-3 `LumenCompartment` omits VBF background SCFA:** Luminal acetate reaches only `0.007986 mol/m^3` (`8 uM`, **10,000x below** physiological human colonic SCFA of `80–131 mM`; Cummings 1987). Consequently, even dropping `acid_inhibition_Ki` 100x (`50 -> 0.5 mol/m^3`) and shifting `pKa` to propionate (`4.76 -> 4.87`) moves C++ Layer-3 outcomes by `< 0.1%` (`occ: 0.7042 -> 0.7048`, `lumen: 6.171e9` unchanged, `stool: 2.216e7` unchanged; 10 chain runs, 5/5 closed).
2. **Shipped `acid_inhibition_Ki = 50 mol/m^3` (undissociated acid) is 20x–100x too weak:** At cecal pH `6.25`, `f_HA(pKa 4.76) = 0.0313`, so `Ki = 50 mM` undissociated requires `1.6 M` total acetate for half-maximal inhibition. Empirical *E. coli* / *Enterobacteriaceae* inhibition by weak-acid SCFA — especially **propionate** (`pKa = 4.87`, higher membrane permeability + propionyl-CoA toxicity; Roe 2002 `8 mM @ pH 6.0 -> 0.44 mM HA`, Zhang 2020 `123 mM @ pH 6.5 -> ~2.4 mM HA`, Jacobson 2018, Sorbara 2019) — corresponds to **`Ki_undiss ≈ 0.5–2.5 mM`**.

**Measured — Layer-1 anaerobic patch with physiological colonic SCFA (Suite C3: 45 patch runs, 5 paired seeds, 6 h):**

| patch arm | `[SCFA]` (mM) / pH / pKa / `Ki` (mM) | `[HA]` (mM) | final N | paired N vs null | divisions | paired div vs null |
|---|---|---:|---:|---:|---:|---:|
| `C3_patch_null_off` | `0 / 6.25 / — / off` | `0.00` | `188.6` | `1.000x` | `168.6` | `1.000x` |
| `C3_patch_ac75_ph6p25_ki50_shipped` | `75 / 6.25 / 4.76 / 50.0` | `2.35` | `172.2` | `0.913x` `[0.865, 0.958]` | `152.2` | `0.903x` `[0.850, 0.953]` |
| `C3_patch_tot125_ph6p25_ki50` | `125 / 6.25 / 4.81 / 50.0` | `4.38` | `166.6` | `0.883x` `[0.850, 0.921]` | `146.6` | `0.869x` `[0.833, 0.912]` |
| `C3_patch_dist80_ph6p8_ki50` | `80 / 6.80 / 4.81 / 50.0` | `0.81` | `179.4` | `0.951x` `[0.905, 0.978]` | `159.4` | `0.946x` `[0.894, 0.976]` |
| `C3_patch_ac75_ph6p25_ki2p5` | `75 / 6.25 / 4.76 / 2.5` | `2.35` | `62.4` | **`0.331x`** `[0.315, 0.341]` | `42.4` | **`0.251x`** `[0.232, 0.267]` |
| `C3_patch_prop125_ph6p25_ki2p5` | `125 / 6.25 / 4.87 / 2.5` | `5.00` | `40.8` | **`0.216x`** `[0.203, 0.234]` | `20.8` | **`0.123x`** `[0.109, 0.140]` |
| `C3_patch_prop125_ph6p25_ki1p0` | `125 / 6.25 / 4.87 / 1.0` | `5.00` | `28.4` | **`0.151x`** `[0.147, 0.153]` | `8.4` | **`0.050x`** `[0.045, 0.056]` |
| `C3_patch_prop125_ph6p0_ki1p0` | `125 / 6.00 / 4.87 / 1.0` | `8.62` | `25.8` | **`0.137x`** `[0.125, 0.142]` | `5.8` | **`0.034x`** `[0.028, 0.041]` |
| `C3_patch_dist80_ph6p8_ki1p0` | `80 / 6.80 / 4.87 / 1.0` | `0.93` | `62.4` | **`0.331x`** `[0.315, 0.341]` | `42.4` | **`0.251x`** `[0.232, 0.267]` |

**Measured — Layer-3 counterfactual ODEs with physiological VBF background SCFA (`125 / 100 / 80 mM` across C / T / D):**

| counterfactual arm | lumen cells | ratio vs shipped | stool (CFU/g) | ratio vs shipped | cecum C (mol/m^3) | desc C (mol/m^3) |
|---|---:|---:|---:|---:|---:|---:|
| `scfa_shipped_no_bg` (`Ki=50`, no bg) | `6.171e+09` | `1.000x` | `2.215e+07` | `1.000x` | `4.596e-04` | `2.874e-06` |
| `scfa_bg_ac_ki50_shipped` (`pKa 4.76, Ki=50`) | `6.170e+09` | `1.000x` | `2.198e+07` | `0.992x` | `4.907e-04` | `3.153e-06` |
| `scfa_bg_ac_ki2p5` (`pKa 4.76, Ki=2.5`) | `6.476e+09` | `1.049x` | `1.961e+07` | `0.885x` | `9.983e-04` | `8.322e-06` |
| `scfa_bg_prop_ki2p5` (`pKa 4.87, Ki=2.5`) | `6.460e+09` | `1.047x` | `1.839e+07` | `0.830x` | `1.879e-03` | `2.071e-05` |
| `scfa_bg_prop_ki1p0` (`pKa 4.87, Ki=1.0`) | `2.858e+09` | **`0.463x`** | `1.028e+07` | **`0.464x`** | `7.951e-03` | `5.817e-04` |
| `scfa_bg_prop_ki0p5` (`pKa 4.87, Ki=0.5`) | `1.502e+09` | **`0.243x`** | `2.948e+06` | **`0.133x`** | `7.997e-03` | `2.143e-03` |

**Answer to `HANDOFF.md` question:** At the shipped `Ki = 50 mM`, **neither** acetate nor propionate matters (`-9%` to `-12%` at patch scale, `-0.02%` in Layer-3 even with background SCFA). At empirically grounded `Ki_undiss = 0.5–2.5 mM`, propionate-class stress changes the conclusion qualitatively: it suppresses patch divisions by **88–97%** and pushes the Layer-3 cecum to the brink of washout (cutting luminal stock **54–76%** and stool **54–87%**). Acetate at `Ki = 50` is **not** a sufficient proxy for colonic SCFA colonization resistance.

---

### C4. Mucosal pO2 Boundary Mode: Crypt vs Exposed Outcomes

**Measured (Suite C4: 50 Layer-1 patches, 100x100x100 um, `dx=4 um`, 5 paired seeds, 6 h, funded delivery-limited respiration + VBF carbon sink + `carbon_maintenance_rate = 2.1e-5`, `amf = 5.5`):**
- **Crypt patch:** 40 founders at `z = 0..30 um`, `crypts_enabled = true`, sheltered from radial turnover (`radial_turnover = 1e12 s`), `carbon.boundary_conc = 1e-2`.
- **Exposed outer-mucus patch:** 40 founders at `z = 40..100 um`, `crypts_enabled = false`, `radial_turnover = 7200 s` (2 h mucus shedding), `carbon.boundary_conc = 5e-3`.

| patch arm | termination | final N | paired N vs `o2_off` | divisions | paired div vs `o2_off` | mean ferm frac | mean O2 (mol/m^3) | C maint (mol) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`crypt` (`z = 0..30 um`, sheltered)** | | | | | | | | |
| `C4_crypt_o2_off` (anoxic null) | `horizon_reached` (5/5) | `423.4` | `1.000x` | `383.4` | `1.000x` | `0.998` | `0.000e+00` | `4.03e-13` |
| `C4_crypt_o2_dir_55nM` (Preset A1: `5.5e-5 mol/m^3`) | `horizon_reached` (5/5) | `412.0` | `0.976x` `[0.904, 1.046]` | `372.0` | `0.974x` `[0.896, 1.051]` | `0.998` | `3.436e-05` | `3.98e-13` |
| `C4_crypt_o2_robin_healthy` (Preset B1: `55 uM, k=1.2e-6`) | `horizon_reached` (5/5) | `607.8` | **`1.440x`** `[1.369, 1.543]` | `567.8` | **`1.487x`** `[1.406, 1.602]` | `0.909` | `2.004e-02` | `5.07e-13` |
| `C4_crypt_o2_robin_inflamed` (Preset B2: `55 uM, k=3.6e-6`) | `horizon_reached` (5/5) | `795.6` | **`1.886x`** `[1.790, 2.005]` | `755.6` | **`1.980x`** `[1.860, 2.128]` | `0.571` | `2.351e-02` | `4.19e-13` |
| `C4_crypt_o2_dir_3p93uM` (Preset A2: `3.93e-3 mol/m^3`) | `horizon_reached` (5/5) | `1133.0` | **`2.682x`** `[2.505, 3.051]` | `1093.0` | **`2.860x`** `[2.639, 3.274]` | `0.368` | `2.317e-03` | `3.28e-13` |
| **`exposed` (`z = 40..100 um`, `rad_turn = 7200 s`)** | | | | | | | | |
| `C4_exposed_o2_off` | `population_stop` (5/5) | `<= 1` | — | `0.0` | — | `0.865`* | `0.000e+00` | `5.74e-15` |
| `C4_exposed_o2_dir_55nM` | `population_stop` (5/5) | `<= 1` | — | `0.0` | — | `0.865`* | `5.500e-05` | `5.67e-15` |
| `C4_exposed_o2_robin_healthy` | `population_stop` (5/5) | `<= 1` | — | `0.0` | — | `0.002`* | `0.000e+00`** | `2.01e-15` |
| `C4_exposed_o2_robin_inflamed` | `population_stop` (5/5) | `<= 1` | — | `0.0` | — | `0.002`* | `0.000e+00`** | `2.01e-15` |
| `C4_exposed_o2_dir_3p93uM` | `population_stop` (5/5) | `<= 1` | — | `0.0` | — | `0.000`* | `3.930e-03` | `1.93e-15` |

*\*Last recorded summary snapshot prior to `population_stop` (global `N <= 1` at `< 2.5 h`, after `>= 37/40` boundary outflows and `0` divisions). \*\*Grid dump occurred only at `step_000000` (initial `O2 = 0` before Robin boundary inflow) because the run stopped before step 360.*

**Answer to `HANDOFF.md` question:** **Yes — mucosal pO2 boundary mode strongly widens the crypt-vs-exposed outcome gap.** In sheltered crypts adjacent to `z = 0`, boundary choice spans a **2.75x** range in 6 h biomass (`412` under anoxic 55 nM Dirichlet -> `608` healthy Robin -> `796` inflamed Robin -> `1133` 3.93 uM Dirichlet, shifting fermentation from `99.8%` down to `36.8%`). Note also a subtle transport contrast: Dirichlet `3.93 uM` outperforms Robin healthy (`55 uM`, `k=1.2e-6`) because Dirichlet supplies unbounded flux at `z = 0`, whereas Robin imposes a finite epithelial permeability cap (`k * c_tissue = 6.6e-8 mol/(m^2*s)`), causing dense crypt colonies to draw down local `z = 0..30 um` O2 (`ferm = 0.909`). In exposed outer mucus (`z = 40..100 um`), advection sweeps cells to `population_stop` (`N <= 1`, `0` divisions) under all five modes, so epithelial O2 selectively amplifies crypt incubators.

---

## Focused Fixes Landed in Phase 3 (Zero Shipped Defaults Changed)

| File | Change | Verification |
|---|---|---|
| `src/layer3/lumen.cpp` | Fixed `int32_t` overflow UB in `LumenCompartment::compute` (`static_cast<Int>(resident)` clamped to `INT32_MAX`); added optional `scalar_mix_h` (`0.0` = bit-identical coupled `mix = washout`) | `test_reattach_above_int32_max()`, `test_scalar_mix_decoupling()` |
| `src/layer3/layer3_config.h`, `src/layer3/chain.cpp`, `src/io/input_parser.cpp` | Added `Layer3RegionConfig::scalar_mix_h = 0.0`, parser keys `layer3.<region>_scalar_mix_h` (`>= 0`, `ConfigError` on negative), and `mucosal_area_m2 > 0` validation | `test_layer3_flora_density_defaults_and_override()`, `test_layer3_chain` |
| `src/layer3/chain_io.cpp` | Emitted `scalar_mix_h` and `host_scale_consistency` (`total_transit_h`, `total_lumen_volume_L`, `total_mucosal_area_m2`, `stool_g_per_day`, `implied_descending_outflow_g_per_day`, `hydraulic_to_stool_ratio`, `host_scale_warning`) in chain provenance JSON | `test_host_scale_consistency_provenance()` |
| `src/fixes/fix_metabolism.h`, `src/layer3/lumen.h`, `src/io/chem_environment_config.h`, `docs/PARAMETERS.md` | Reconciled C6 hexose molar basis documentation for `yield_carbon` and `ferm_acid_yield`; documented empirical SCFA `Ki_undiss` (`0.5–2.5 mM`) vs shipped `50 mM` and `layer3.<region>_scalar_mix_h` | Build + `config_ingestion` + `input_parser` |

---

## Open Parameter & Modeling Decisions Left to Benjamin (Do Not Change Unilaterally)

1. **`layer3.reattach_p0` default (`0.05`):** With the cecum `int32_t` overflow fixed, shipped `p0 = 0.05` gives `0.673 / 0.706 / 0.734` occupancy (mean `0.704`), while `p0 = 5e-4` gives **`0.048 / 0.065 / 0.081`** (mean `0.065`, cleanly inside the 0.1–15% target band across all three regions — note that migrating `yield_carbon` to `3.18–3.33` simultaneously shifts `p0 = 5e-4` down to `0.011`, still inside 0.1–15%).
2. **`layer2.bloom_factor` default (`10.0`):** Unchanged from Phase 2 (`68%` of live crypts BloomHalted by 12 h, median `11.0 h`). Still awaiting investigator decision on intended incubator ceiling.
3. **`yield_carbon` C6 hexose migration (`0.5 -> 3.18–3.33 mol hexose/kg wet`):** Both `FixMetabolism` and `LumenPhysio` share this constant. Adopting `3.18` (Varma & Palsson 1993) or `3.33` lowers Layer-3 luminal stock `6.4x–6.7x` (`6.17e9 -> 9.26–9.69e8`) and 6 h VBF patch N `2.8x–2.9x`.
4. **Target host species & adult human `lumen_volume_L` (`1.05 L -> 0.561 L` MRI or `0.40 L` Sender):** Decide whether the primary Spec 13 campaign targets **human** (in which case consider adopting Pritchard MRI `0.203/0.198/0.160 = 0.561 L`, moving stool CFU/g `-46%`, and documenting that Swidsinski/Kirkup mouse values are cross-species priors) or **mouse** (requiring a dedicated consistent murine preset: `1.5/2.0/2.0 h` transit, `1.0 mL` volume, `12.5 cm^2` area, `1.0 g/d` stool, plus deciding whether `pool_exit_sink` should scale by `1/area_fraction`).
5. **Colonic SCFA colonization resistance (`acid_inhibition_Ki` + Layer-3 VBF background SCFA):** Decide whether to lower `acid_inhibition_Ki` from `50 mM` into the empirical undissociated acetate/propionate band (`1.0–2.5 mM`) and add a regional background SCFA concentration to `LumenCompartment` (and whether `LumenCompartment` should include anaerobic `carbon_maintenance_rate`, which moves luminal stock `1.4x–3.5x`).
6. **Canonical epithelial pO2 boundary preset for live Layer-2 crypt incubators:** Decide between `apical_dirichlet_human_anoxic` (`55 nM`, anoxic baseline), `tissue_robin_healthy` (`55 uM, k=1.2e-6`, +44% crypt biomass), or `tissue_robin_inflamed` (`+89%`), rather than unbounded `3.93 uM` Dirichlet (`+168%`).
7. **Campaign execution gate:** Any subsequent AWS Batch array sweep (including the Phase-2 deferred guard-off Layer-2 arm) must first pass geometry/seed validation, local smoke, and a **>=20-seed canary at one cell** reviewed before full submission.
