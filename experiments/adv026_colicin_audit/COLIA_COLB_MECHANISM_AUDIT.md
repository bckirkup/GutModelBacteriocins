# ADV-026 ColIa/ColB mechanism audit

## Scope and structural findings

- The CirA kill-rate conflation is fixed in `src/fixes/fix_receptor.cpp`: pure ColIa exposure now uses `kill_rate_colicin`, pure MccV exposure uses `kill_rate_microcin`, and mixed/ambiguous exposure conservatively retains the microcin coefficient because the engine stores all CirA-targeting toxin in one scalar `bacteriocin_CirA` field.
- Exact ColIa/MccV decomposition inside mixed populations is **not representable** within the strict file scope: that requires species-resolved toxin fields in QSSA/I/O/GPU code.
- Native prophage-coupled Group B release is also **not structurally implemented**: `FixProphage` lysis releases virions and increments lysis mortality but does not invoke the bacteriocin burst-release path. `ReleaseMode::PHAGE_LYSIS` toxin release instead comes from the plasmid-local independent `phage_induction_rate` hazard in `FixBacteriocin`. The native verification below therefore measures the shipped independent-hazard behavior in prophage-carrying producers, not a true prophage-to-colicin coupling.

## Local assay

- Paired seeds: `20261211..20261220` (n=10). Horizon `6.00 h`, high carbon `0.01 mol/m^3`, locked `yield_carbon=3.18`, exogenous SOS probe `1e-05/s` for the sensitivity sweep.
- Standard assay uses 60 founders/type in the 100 um chemostat cube; `mucosal_density` uses 180 founders/type (3x initial cell count) in the same cube.
- Low iron is `5e-5 mol/m^3` and iron-replete is `1e-4 mol/m^3`. The sweep uses `chemistry.toxin_evaluation=grid` and `grid_dx=4e-6` so the local CPU decomposition is tractable; the coarser grid is a diagnostic assay setting, not a changed shipped default.
- The design is fractional rather than a full cross of every axis: burst x Kd is exhaustive at the low-iron standard assay, while assay scale x iron is crossed at the native and strongest burst/Kd corners. This is the minimum design that separates the CirA fix, potency parameters, density, and iron without a multiply-week local campaign.
- Kill-null controls keep the producer/lysis carriage cost but have both kill rates set to zero, so their receptor-mediated toxin field cannot feed back into growth, mortality, or RNG consumption. Those controls therefore use exact direct QSSA rather than the FMM approximation as a runtime-only optimization; producer arms remain grid+FMM throughout.
- ColB protease half-life is held at the shipped 900 s throughout: existing `plasmid_overrides` rejects `protease_half_life`, and adding that key would require the explicitly forbidden `src/io/*` parser path. The requested 900/1800 s axis is therefore reported as blocked-by-scope rather than silently emulated.
- Native verification disables the artificial sensitivity-probe `sos_basal_rate`; otherwise every elapsed probe SOS timer would lyse the cell and release toxin, making the 'native' arm another exogenous-lysis assay. It forces lysogen prevalence and active-inducible fraction to 1.0 and uses the murine/SOS prophage preset `k_spont=2e-6/s` so prophage lysis is exercised often enough locally; plasmid `phage_induction_rate` remains the shipped native `1e-4` per generation.
- Rows: `450` of `450` planned; missing `0`; execution/analysis failures `0`; non-horizon/dysbiosis terminations `0`. The executed native planner emitted two plasmid-free null copies per seed/iron (one inside each toxin loop); those copies are bitwise-identical controls and are collapsed by the contrast lookup, so native paired n remains 10 and the redundancy affects runtime only.
- Audit completeness: `complete`.

## Sensitivity sweep

| toxin | assay | iron | burst | Kd nM | half-life s | kill rate | lyses | kills | kills/lysis | bounded score | tail sep dec | p 1-sided/2-sided | receptor | gate |
|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| ColB | mucosal_density | low | 1e+05 | 0.5 | 900 | fixed | 58.0 | 67.0 | 1.15 | 0.205 | 0.121 | 0.000977/0.00195 | 2.77 | no |
| ColB | mucosal_density | low | 1e+04 | 2.0 | 900 | fixed | 57.5 | 3.0 | 0.0494 | 0.00981 | 0.000454 | 0.278/0.557 | 2.76 | no |
| ColB | mucosal_density | replete | 1e+05 | 0.5 | 900 | fixed | 86.0 | 98.0 | 1.11 | 0.13 | 0.138 | 0.000977/0.00195 | 1.96 | no |
| ColB | mucosal_density | replete | 1e+04 | 2.0 | 900 | fixed | 88.5 | 5.5 | 0.0569 | 0.00671 | 0.0389 | 0.246/0.492 | 1.95 | no |
| ColB | standard | low | 1e+04 | 0.5 | 900 | fixed | 18.5 | 1.5 | 0.0785 | 0.0118 | -0.00732 | 0.722/0.625 | 2.73 | no |
| ColB | standard | low | 5e+04 | 0.5 | 900 | fixed | 17.5 | 9.5 | 0.523 | 0.079 | 0.0623 | 0.161/0.322 | 2.73 | no |
| ColB | standard | low | 1e+05 | 0.5 | 900 | fixed | 19.0 | 19.0 | 0.875 | 0.143 | 0.0234 | 0.577/0.922 | 2.73 | no |
| ColB | standard | low | 1e+04 | 2.0 | 900 | fixed | 19.0 | 0.5 | 0.0217 | 0.00353 | -0.0536 | 0.722/0.625 | 2.73 | no |
| ColB | standard | low | 5e+04 | 2.0 | 900 | fixed | 18.5 | 2.0 | 0.132 | 0.0164 | -0.0159 | 0.839/0.375 | 2.73 | no |
| ColB | standard | low | 1e+05 | 2.0 | 900 | fixed | 16.0 | 4.5 | 0.294 | 0.042 | -0.0195 | 0.688/0.695 | 2.73 | no |
| ColB | standard | replete | 1e+05 | 0.5 | 900 | fixed | 30.0 | 28.5 | 0.832 | 0.0709 | 0.137 | 0.0654/0.131 | 1.95 | no |
| ColB | standard | replete | 1e+04 | 2.0 | 900 | fixed | 34.5 | 1.0 | 0.0299 | 0.00272 | 0.0138 | 0.348/0.695 | 1.95 | no |
| ColIa | mucosal_density | low | 1e+05 | 0.5 | 2400 | fixed | 57.5 | 180.0 | 3.11 | 0.995 | 1.12 | 0.000977/0.00195 | 2.76 | no |
| ColIa | mucosal_density | low | 1e+04 | 3.0 | 2400 | fixed | 53.5 | 61.0 | 1.17 | 0.18 | 0.0728 | 0.00488/0.00977 | 2.76 | no |
| ColIa | mucosal_density | replete | 1e+05 | 0.5 | 2400 | fixed | 95.0 | 237.0 | 2.47 | 0.793 | 1.41 | 0.000977/0.00195 | 1.95 | no |
| ColIa | mucosal_density | replete | 1e+04 | 3.0 | 2400 | fixed | 95.5 | 127.0 | 1.35 | 0.137 | 0.0807 | 0.00977/0.0195 | 1.95 | no |
| ColIa | standard | low | 1e+04 | 0.5 | 2400 | fixed | 22.0 | 51.0 | 2.3 | 0.375 | 0.366 | 0.00684/0.0137 | 2.71 | no |
| ColIa | standard | low | 5e+04 | 0.5 | 2400 | fixed | 19.5 | 75.0 | 3.53 | 0.687 | 0.94 | 0.000977/0.00195 | 2.70 | no |
| ColIa | standard | low | 1e+05 | 0.5 | 2400 | fixed | 21.0 | 70.0 | 3.59 | 0.77 | 0.746 | 0.000977/0.00195 | 2.70 | no |
| ColIa | standard | low | 1e+04 | 3.0 | 2400 | fixed | 17.5 | 9.0 | 0.536 | 0.066 | 0.0123 | 0.461/0.922 | 2.73 | no |
| ColIa | standard | low | 1e+04 | 3.0 | 2400 | legacy_cira_microcin | 17.5 | 3.0 | 0.16 | 0.025 | 0.0477 | 0.423/0.846 | 2.73 | no |
| ColIa | standard | low | 5e+04 | 3.0 | 2400 | fixed | 21.0 | 42.0 | 1.92 | 0.306 | 0.283 | 0.00293/0.00586 | 2.72 | no |
| ColIa | standard | low | 1e+05 | 3.0 | 2400 | fixed | 20.0 | 55.0 | 2.91 | 0.483 | 0.487 | 0.000977/0.00195 | 2.71 | no |
| ColIa | standard | replete | 1e+05 | 0.5 | 2400 | fixed | 33.5 | 136.0 | 4.34 | 0.62 | 1.22 | 0.000977/0.00195 | 1.93 | no |
| ColIa | standard | replete | 1e+04 | 3.0 | 2400 | fixed | 31.0 | 25.0 | 0.675 | 0.0578 | 0.0761 | 0.0967/0.193 | 1.95 | no |

### Gate result

- Gate verdict status: `final`.
- Full low-iron positive-control passes: `0` regimes.
- Regimes passing receptor+killing-p+zero-halt before the required low-iron>replete contrast: `6`.
- The full gate additionally requires low-iron tail separation and target-receptor expression both to exceed the paired iron-replete regime.
- No tested regime satisfies the full gate. The least-bad regimes by killing p-value are:
  - `ColIa` `mucosal_density` `low` burst `1e+05`, Kd `0.5 nM`: p `0.000977`, bounded score `0.995`.
  - `ColIa` `mucosal_density` `replete` burst `1e+05`, Kd `0.5 nM`: p `0.000977`, bounded score `0.793`.
  - `ColIa` `standard` `low` burst `1e+05`, Kd `0.5 nM`: p `0.000977`, bounded score `0.77`.
  - `ColIa` `standard` `low` burst `5e+04`, Kd `0.5 nM`: p `0.000977`, bounded score `0.687`.
  - `ColIa` `standard` `replete` burst `1e+05`, Kd `0.5 nM`: p `0.000977`, bounded score `0.62`.

## Mechanistic decomposition

- CirA fix alone, native ColIa burst/Kd: fixed `median lyses 17.5, colicin deaths 9.0, tail separation 0.0123 dec, tail p 0.461 one-sided/0.922 two-sided, bounded score 0.066`; legacy-emulated microcin rate `median lyses 17.5, colicin deaths 3.0, tail separation 0.0477 dec, tail p 0.423 one-sided/0.846 two-sided, bounded score 0.025`.
- Direct paired fixed-vs-legacy contrast (10 seeds; one-sided/two-sided Wilcoxon): mortality_colicin: median delta 5.5, p 0.00195/0.00391; kills_per_lysis: median delta 0.367, p 0.00195/0.00391; bounded_kill_growth_score: median delta 0.044, p 0.000977/0.00195; tail_median_log10_ratio: median delta 0.0142, p 0.423/0.846. Thus the fix significantly increases exposure-normalized killing, but tail-mediated producer advantage remains ecologically noise-dominated at native burst/Kd.
- ColIa surface endpoints: native `median lyses 17.5, colicin deaths 9.0, tail separation 0.0123 dec, tail p 0.461 one-sided/0.922 two-sided, bounded score 0.066`; strongest tested burst/affinity corner `median lyses 21.0, colicin deaths 70.0, tail separation 0.746 dec, tail p 0.000977 one-sided/0.00195 two-sided, bounded score 0.77`.
- ColB surface endpoints: native `median lyses 19.0, colicin deaths 0.5, tail separation -0.0536 dec, tail p 0.722 one-sided/0.625 two-sided, bounded score 0.00353`; strongest tested burst/affinity corner `median lyses 19.0, colicin deaths 19.0, tail separation 0.0234 dec, tail p 0.577 one-sided/0.922 two-sided, bounded score 0.143`.
- Interpretation: at matched strongest burst `1e5` and Kd `0.5 nM`, any remaining ColB/ColIa separation is *not* explained by burst size, affinity, or the CirA kill-rate fix. It is consistent with the untested ColB protease half-life/transport/receptor-target axis, but those mechanisms are not decomposable in this strict-scope run because the half-life override is unavailable.
- Iron contrast interpretation: raw `mortality_colicin` is not a Fur-specific readout because iron-replete arms grow to larger producer/sensitive populations and therefore generate more exogenous SOS lyses and denser exposure. The gate below uses tail separation against the paired kill-null plus the low/replete receptor contrast; `kills_per_lysis` is reported as the intermediate exposure-normalized diagnostic.
- Measured iron decomposition across the crossed native/best corners: low iron raises median target-receptor expression by `0.766` to `0.809`, but every low-minus-replete tail-separation contrast is negative (`-0.477` to `-0.00792` dec). Low-minus-replete kills/lysis deltas span `-0.749` to `0.636`. Thus Fur derepression is real at the receptor level, but this assay does **not** establish a Fur-specific ecological killing advantage independent of population/exposure scaling.

## Native PHAGE_LYSIS verification

| toxin | iron | contrast | paired n | treatment lysis | control lysis | treatment colicin kills | control colicin kills | kills/lysis delta | tail p 1-sided/2-sided | bounded p 1-sided/2-sided | receptor median |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ColIa | low | colIa_producer - colIa_kill_null | 10 | 6.5 | 7.5 | 0.0 | 0.0 | 0 | 0.625/1 | nan/nan | 2.73 |
| ColIa | low | colIa_producer - null | 10 | 6.5 | 7.0 | 0.0 | 0.0 | 0 | 0.423/0.846 | nan/nan | 2.73 |
| ColIa | low | colIa_kill_null - null | 10 | 7.5 | 7.0 | 0.0 | 0.0 | 0 | 0.423/0.846 | nan/nan | 2.73 |
| ColIa | replete | colIa_producer - colIa_kill_null | 10 | 14.5 | 14.5 | 0.0 | 0.0 | 0 | nan/nan | nan/nan | 1.95 |
| ColIa | replete | colIa_producer - null | 10 | 14.5 | 15.0 | 0.0 | 0.0 | 0 | 0.884/0.275 | nan/nan | 1.95 |
| ColIa | replete | colIa_kill_null - null | 10 | 14.5 | 15.0 | 0.0 | 0.0 | 0 | 0.884/0.275 | nan/nan | 1.95 |
| ColB | low | colB_producer - colB_kill_null | 10 | 7.0 | 7.5 | 0.0 | 0.0 | 0 | 0.625/1 | nan/nan | 2.73 |
| ColB | low | colB_producer - null | 10 | 7.0 | 7.0 | 0.0 | 0.0 | 0 | 0.423/0.846 | nan/nan | 2.73 |
| ColB | low | colB_kill_null - null | 10 | 7.5 | 7.0 | 0.0 | 0.0 | 0 | 0.423/0.846 | nan/nan | 2.73 |
| ColB | replete | colB_producer - colB_kill_null | 10 | 14.5 | 14.5 | 0.0 | 0.0 | 0 | nan/nan | nan/nan | 1.95 |
| ColB | replete | colB_producer - null | 10 | 14.5 | 15.0 | 0.0 | 0.0 | 0 | 0.884/0.275 | nan/nan | 1.95 |
| ColB | replete | colB_kill_null - null | 10 | 14.5 | 15.0 | 0.0 | 0.0 | 0 | 0.884/0.275 | nan/nan | 1.95 |

- Probe `sos_inductions` total `0` across the 120 native rows, confirming the exogenous sensitivity probe was fully disabled in this verification.
- The plasmid-local bacteriocin `phage_inductions` hazard is rare but **not** zero: it fires in 20 of 120 rows (20 events, firing seeds 20261212, 20261216, 20261220; one firing seed repeats across RNG-shared toxin/treatment arms). Rows without a plasmid-hazard event are purely prophage-lysed, so the prophage pathway is exercised in every row; a firing row contains at most one plasmid-hazard lysis because both `FixProphage` and `FixBacteriocin` lysis paths increment `mortality_lysis`.
- Native colicin mortality totals `1` death(s) across all native arms (colIa_producer seed 20261216 low-iron: 1 death(s)). The prophage non-coupling conclusion is unchanged: every observed colicin death traceably follows the plasmid-local independent hazard, never a prophage-driven lysis, and even the firing events are far below ecological significance in every paired contrast.

## Conservative recommendations

1. Ship the CirA dispatch fix now; it corrects an implementation conflation without inflating any biological parameter.
2. Do **not** change shipped `burst_size`, `Kd`, or protease half-life defaults from this audit alone. The sweep is an assay/implementation sensitivity surface under an exogenous SOS probe, and the coarse-grid diagnostic numerics are deliberately different from the PR #534 assay.
3. Treat the native near-zero killing as structural, not as evidence that Group B colicins are biologically inert: prophage lysis is exercised in every row but releases no toxin, and the independent plasmid-local `phage_induction_rate=1e-4/generation` fires in only a minority of seeds (3 of 10) at this 6 h population scale, producing `1` colicin death(s) across all 120 native rows. Before locking literature-aligned ColIa/ColB defaults, resolve the two structural gaps: species-resolved CirA toxin fields for mixed ColIa/MccV exposure, and explicit coupling (or documented non-coupling) between prophage induction and Group B colicin burst release.
4. A minimal follow-up parser change should add `plasmid_overrides.<plasmid>.protease_half_life` before the deferred ColB 900/1800 s axis is interpreted. Any parameter update should then be justified from primary literature and relocked through the positive-control gate in the standard grid assay, not extrapolated solely from this fast local decomposition.
5. Redesign the iron positive control before using it as a lock gate: the current iron manipulation changes receptor expression and total population/lysis exposure together. A fixed-density assay, matched total-lysis normalization, or direct receptor-expression control is needed to isolate Fur-dependent receptor unlocking.

Lightweight machine-readable outputs: `COLIA_COLB_SENSITIVITY.csv`, `COLIA_COLB_NATIVE_CONTRASTS.csv`, `COLIA_COLB_AUDIT_ROWS.csv`, and `COLIA_COLB_AUDIT_SUMMARY.json`. Raw HDF5 files are deleted immediately after metric extraction.
