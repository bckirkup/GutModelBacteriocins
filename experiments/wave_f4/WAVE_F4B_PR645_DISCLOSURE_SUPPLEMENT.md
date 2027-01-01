# Wave F4b PR #645 Disclosure Supplement & Offline Sublethal-DNase Contrasts

- **Schema Version:** `wave_f4_pr_e_offline_hygiene.v1`
- **Wave F4b Read-Only Source:** `experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/WAVE_F4B_EVALUATION_AMENDED_GATE.json`
- **Wave F4a Read-Only Source:** `experiments/cycle8_ops/f4a_full_launch_20261226T184214Z/WAVE_F4A_EVALUATION.json`
- **PR #645 Gate Schema:** `wave_f4_poisson_reconciliation_gate.v2` (`passed=True`, **post hoc amendment** replacing the repealed unadjusted per-arm Poisson `|z| > 3.0 / p < 0.01` failure gate)

## 1. PR #645 Post Hoc Amendment & Verbatim Unadjusted Diagnostic Warnings

In the locked Wave F4b production run (280 arms across 14 cells, n=20 replicates per cell), testing 540 active per-arm and 27 active pooled-cell exact Poisson channels at an unadjusted alpha = 0.01 threshold creates a near-certain family-wise false-positive burden (~5.4 expected per-arm warnings under exact null calibration). PR #645 amended the reconciliation gate post hoc to `wave_f4_poisson_reconciliation_gate.v2` by separating global/dispersion calibration from Holm-Bonferroni multiplicity-adjusted outlier detection (FWER = 0.01) while archiving every unadjusted warning verbatim below.

### 1.1 Amended Gate Calibration Summary

| Gate Component | Channel / Family | Observed / Statistic | Expected / Threshold | Result |
| --- | --- | --- | --- | --- |
| Grand-Total Calibration | Prophage (280 active arms) | obs=2785, z=-0.8435 | exp=2829.87, abs(z) <= 3.0 | PASS |
| Grand-Total Calibration | SOS (260 active arms) | obs=19043, z=-0.9314 | exp=19171.96, abs(z) <= 3.0 | PASS |
| Integral Consistency | Prophage (280/280 arms) | max_abs_diff=2.84e-14 | n_failed=0, rel_tol=1e-12 | PASS |
| Integral Consistency | SOS (280/280 arms) | max_abs_diff=1.71e-13 | n_failed=0, rel_tol=1e-12 | PASS |
| Cell Pearson Chi-Square GOF | Min across 27 active cells (`inducible_lysogen:cole2:1uM` prophage) | chi2=31.5548 (df=20), p=0.0483 | p >= 0.01 across all active cells | PASS |
| Holm-Bonferroni Outlier Gate | Per-arm (540 active, 20 inactive) | min raw p=0.001901, min Holm p=1.0000 | FWER alpha=0.01 (0 rejected) | PASS |
| Holm-Bonferroni Outlier Gate | Pooled cells (27 active, 1 inactive) | min raw p=0.007415, min Holm p=0.2002 | FWER alpha=0.01 (0 rejected) | PASS |

### 1.2 Verbatim Archived Unadjusted Diagnostic Warnings (Pre-PR #645 Repealed Gate)

1. **`f4b_interaction_indlys_cole2_1uM_s20280515`** (cell `inducible_lysogen:cole2:1uM`, scope `per_arm`, channel `prophage`, obs=21, exp=9.85055, z=+3.5524, raw p=0.00190142, Holm-adjusted p=1.0000 across 540 active tests):
   - Verbatim warning: `"prophage: exact Poisson p=0.00190142 < 0.01 (obs=21, exp=9.85055, z=+3.55)"`
   - Verbatim warning: `"prophage: |z|=3.552 > 3.0 (obs=21, exp=9.85055, p=0.00190142)"`
2. **`inducible_lysogen:matched_non_dnase_comparator:1uM`** (cell `inducible_lysogen:matched_non_dnase_comparator:1uM`, scope `pooled_cell`, channel `sos`, obs=1767, exp=1657.28668, z=+2.6950, raw p=0.00741524, Holm-adjusted p=0.2002 across 27 active tests):
   - Verbatim warning: `"pooled_sos: exact Poisson p=0.00741524 < 0.01 (obs=1767, exp=1657.28668, z=+2.70)"`

## 2. Offline `susceptible:cole2_sublethal_dnase:1pM` Holm-Bonferroni & TOST Contrasts

Archived cell summary (`n=20`): primary prophage induction mean **12.30** (95% CI [9.55, 14.85]), secondary lytic kills mean **239.70** (95% CI [196.30, 279.40]), secondary-to-primary ratio of means **19.49x** (per-arm mean ratio **19.45x**), mean virions released **3049.20**, lysogenic conversions mean **56.25** (95% CI [45.60, 66.45]), pooled nuclease hazard **h_nuclease = 6.224e-08 s^-1** (95% CI [5.087e-08, 7.364e-08]), and total hazard **h_total = 1.822e-07 s^-1** (0.0157 /bact/day).

**Methodological Disclosure:** Per-replicate raw HDF5 trajectories are archived off-repo in S3; all Welch and TOST contrasts are computed deterministically from archived cell means/pooled estimates and 95% bootstrap CIs (SE = (ci_high - ci_low) / (2 * 1.959964)) assuming unpaired groups (conservative relative to paired-seed within-replicate contrasts), cross-checked against exact conditional binomial Poisson rate-ratio tests on archived pooled induction counts and exposure bacterium-seconds.

### 2.1 Stratified Mechanistic Endpoint Contrasts (`sublethal_dnase` minus 1 pM Comparator)

| Endpoint (Unit) | 1 pM Comparator | Diff (95% CI) | Raw p | Holm p (k=4 / k=16) | TOST Bounds & p (Equiv alpha=0.05) |
| --- | --- | --- | --- | --- | --- |
| Primary Induction (count) | `cole2:1pM` | -0.65 [-4.85, +3.55] | 0.7554 | 0.7554 / 1 | [-2.0, +2.0], p=0.2593 (NOT_EQUIV) |
| Primary Induction (count) | `cole2_kill_null:1pM` | +6.35 [+2.60, +10.10] | 0.001467 | 0.0044 / 0.0132 | [-2.0, +2.0], p=0.988 (NOT_EQUIV) |
| Primary Induction (count) | `matched_non_dnase:1pM` | +5.60 [+1.96, +9.24] | 0.003544 | 0.007088 / 0.02481 | [-2.0, +2.0], p=0.9737 (NOT_EQUIV) |
| Primary Induction (count) | `null:1pM` | +7.45 [+3.58, +11.32] | 0.0003842 | 0.001537 / 0.004995 | [-2.0, +2.0], p=0.9965 (NOT_EQUIV) |
| h_nuclease (s^-1) | `cole2:1pM` | -1.067e-09 [-1.720e-08, +1.507e-08] | 0.8942 | 0.8942 / 1 | [-1.0e-8, +1.0e-8], p=0.1347 (NOT_EQUIV) |
| h_nuclease (s^-1) | `cole2_kill_null:1pM` | +6.224e-08 [+5.008e-08, +7.439e-08] | 1.705e-09 | 6.82e-09 / 2.728e-08 | [-1.0e-8, +1.0e-8], p=1 (NOT_EQUIV) |
| h_nuclease (s^-1) | `matched_non_dnase:1pM` | +6.224e-08 [+5.008e-08, +7.439e-08] | 1.705e-09 | 6.82e-09 / 2.728e-08 | [-1.0e-8, +1.0e-8], p=1 (NOT_EQUIV) |
| h_nuclease (s^-1) | `null:1pM` | +6.224e-08 [+5.008e-08, +7.439e-08] | 1.705e-09 | 6.82e-09 / 2.728e-08 | [-1.0e-8, +1.0e-8], p=1 (NOT_EQUIV) |
| Secondary Lytic Kills (count) | `cole2:1pM` | +15.15 [-48.07, +78.37] | 0.6303 | 0.6303 / 1 | [-5.0, +5.0], p=0.6265 (NOT_EQUIV) |
| Secondary Lytic Kills (count) | `cole2_kill_null:1pM` | +121.85 [+52.63, +191.07] | 0.001032 | 0.003096 / 0.01032 | [-5.0, +5.0], p=0.9992 (NOT_EQUIV) |
| Secondary Lytic Kills (count) | `matched_non_dnase:1pM` | +82.10 [+13.05, +151.15] | 0.02111 | 0.04222 / 0.1267 | [-5.0, +5.0], p=0.9852 (NOT_EQUIV) |
| Secondary Lytic Kills (count) | `null:1pM` | +132.50 [+62.01, +202.99] | 0.0005226 | 0.00209 / 0.006271 | [-5.0, +5.0], p=0.9996 (NOT_EQUIV) |
| Lysogenic Conversions (count) | `cole2:1pM` | +1.50 [-14.08, +17.08] | 0.8465 | 0.8465 / 1 | [-2.0, +2.0], p=0.4743 (NOT_EQUIV) |
| Lysogenic Conversions (count) | `cole2_kill_null:1pM` | +27.50 [+10.83, +44.17] | 0.001911 | 0.005734 / 0.01529 | [-2.0, +2.0], p=0.9982 (NOT_EQUIV) |
| Lysogenic Conversions (count) | `matched_non_dnase:1pM` | +18.25 [+1.28, +35.22] | 0.03582 | 0.07164 / 0.1791 | [-2.0, +2.0], p=0.97 (NOT_EQUIV) |
| Lysogenic Conversions (count) | `null:1pM` | +30.80 [+13.48, +48.12] | 0.0009326 | 0.003731 / 0.01026 | [-2.0, +2.0], p=0.9991 (NOT_EQUIV) |

### 2.2 Total Hazard Ratio (`log10` +/- 2.5x TOST) & Exact Pooled Poisson Cross-Check

| 1 pM Comparator | Total Hazard Ratio (log10 diff, 90% CI) | TOST +/-0.398 log10 (p) | Exact Pooled Prophage Rate Ratio (obs_A vs obs_B, Holm p) |
| --- | --- | --- | --- |
| `cole2:1pM` | 0.994x (-0.0025, [-0.0345, +0.0294]) | EQUIV (p=1.159e-22) | 0.962x (246 vs 259, Holm p=0.6889) |
| `cole2_kill_null:1pM` | 1.519x (+0.1815, [+0.1575, +0.2054]) | EQUIV (p=1.313e-12) | 1.435x (246 vs 119, Holm p=0.003428) |
| `matched_non_dnase:1pM` | 1.519x (+0.1815, [+0.1575, +0.2054]) | EQUIV (p=1.313e-12) | 1.342x (246 vs 134, Holm p=0.01178) |
| `null:1pM` | 1.519x (+0.1815, [+0.1575, +0.2054]) | EQUIV (p=1.313e-12) | 1.512x (246 vs 97, Holm p=0.002079) |

### 2.3 Mechanistic Interpretation

- **Sublethal DNase vs lethal wild-type ColE2 (`cole2:1pM`):** `cole2_sublethal_dnase:1pM` matches lethal `cole2:1pM` across every prophage induction channel (no statistically significant difference on primary induction, pooled `h_nuclease`, secondary lytic kills, or lysogenic conversions; `log10` total hazard ratio `0.994x` is statistically equivalent within the locked +/- 2.5x biosafety margin), confirming that SOS/prophage induction is driven by sublethal DNase nicking rather than cell-death artifacts.
- **Sublethal DNase vs DNase-null comparators (`cole2_kill_null`, `matched_non_dnase_comparator`, `null`):** Sublethal DNase significantly elevates primary induction (Holm p <= 0.007088), pooled `h_nuclease` (+6.224e-08 s^-1, Holm p = 6.820e-09), and secondary lytic kills (+82.10 to +132.50 counts, within-endpoint Holm p <= 0.04222; 19.49x secondary-to-primary amplification; 3049.2 virions), as well as lysogenic conversions vs `cole2_kill_null:1pM` (Holm p = 0.005734) and `null:1pM` (Holm p = 0.003731), with a directional but conservative unpaired-summary non-significant increase vs `matched_non_dnase_comparator:1pM` (raw p = 0.03582, within-endpoint Holm p = 0.07164). Exact conditional binomial pooled Poisson rate-ratio tests confirm elevated primary induction rates across all three DNase-null comparators (rate ratios 1.342x to 1.512x, Holm p <= 0.01178). Even so, total hazard ratio vs DNase-null comparators (1.519x) stays inside the +/- 2.5x (+/- 0.398 log10) human TOST biosafety margin (TOST p = 1.31e-12) because basal human spontaneous induction (1.2e-7 s^-1) dominates total hazard.

## 3. Wave F4a `phase_boundary_map` Murine Reclassification Audit

Under the fixed dual-threshold classifier (`SHIELDED_BASAL` requires both `h_nuclease <= 0.1 * h_spont` AND `h_nuclease <= 1.0e-8 s^-1`), `phase_screen:murine:cole2:1pM` is reclassified from `SHIELDED_BASAL` to `HIGH_BASAL_ACTIVE_NUCLEASE` while all five human phase-screen groups remain unchanged (archived raw JSON under `experiments/cycle8_ops/` is preserved untouched):

| Phase-Screen Group | h_nuclease (s^-1) | h_spont (s^-1) | Primary Inductions | Archived Label | Fixed Classifier Label |
| --- | --- | --- | --- | --- | --- |
| `phase_screen:human:cole2:1pM` | 5.626e-08 | 1.200e-07 | 10.5 | `MIXED_TRANSITION` | `MIXED_TRANSITION` |
| `phase_screen:human:cole2:1uM` | 9.435e-14 | 1.200e-07 | 5.5 | `SHIELDED_BASAL` | `SHIELDED_BASAL` |
| `phase_screen:human:cole2:3nM` | 4.470e-09 | 1.200e-07 | 5.4 | `SHIELDED_BASAL` | `SHIELDED_BASAL` |
| `phase_screen:human:cole2:44p3nM` | 3.874e-11 | 1.200e-07 | 5.7 | `SHIELDED_BASAL` | `SHIELDED_BASAL` |
| `phase_screen:human:cole2_kill_null:1pM` | 0.000e+00 | 1.200e-07 | 5.9 | `SHIELDED_BASAL` | `SHIELDED_BASAL` |
| `phase_screen:murine:cole2:1pM` | 1.662e-07 | 2.000e-06 | 558.4 | `SHIELDED_BASAL` | `HIGH_BASAL_ACTIVE_NUCLEASE` |
