# ADV-023 calibrated vitro operating point

Status: **selected and validation-read within the authorized 30-run bound**. This record is experiment evidence and pre-launch provenance only; it is not authorization to launch the Prophage Core v2 array.

## Selected operating point

| key | pinned value |
|---|---:|
| `carbon.boundary_conc` | `1.0e-2 mol/m^3` |
| `culture.dilution_rate` | `0.6 / 3600 = 1.6666666666666667e-4 s^-1` (`0.6 h^-1`) |
| `metabolism.yield_carbon` | `3.18` (locked physics pin) |
| calibration stress horizon | `86400 s` (`24 h`) |
| dysbiosis guard density | `1.0e10 cells/mL` |
| guard capacity in the `100 um` cube | `10000` agents |
| Batch target for replacement campaigns | `g5.2xlarge`, packed as two 8-vCPU/1-GPU jobs where capacity permits |

The selected point is named `feed10p0_dil0p6` in the calibration artifacts and `vitro_calibrated_locked_feed10_dil0p6` in `experiments/prophage_biocontainment/design.py`.

The 24 h horizon is the calibration stress test that reproduced the PR #540 censoring problem. It is **not** a silent endpoint change: the Prophage Core vitro assay retains its existing `21600 s` mechanistic endpoint, while using this feed/dilution operating point. Validating through 24 h is therefore conservative for the shorter core endpoint with respect to crowding censorship.

## Evidence and gates

Two bounded AWS Batch arrays were run and analyzed fail-closed:

| stage | array job | children | Batch result | seeds |
|---|---|---:|---|---|
| screen | `a063c39c-c691-4272-a947-9eef13148f90` | 18 | 18/18 `SUCCEEDED` | `20261201`, `20261202` |
| validation | `8dc2edcc-7cf0-4952-8c4a-2904254833cf` | 12 | 12/12 `SUCCEEDED` | `20261203` through `20261206` |

Total use was exactly the authorized cap: **30 runs**. Every output was analyzer-ok, had a complete summary series beginning at step 0, reached the 24 h horizon, and was analyzed in temporary storage without retaining or committing raw HDF5.

Combined evidence for the selected point is six paired seeds per toxin arm (two screen seeds plus four validation seeds):

| arm | rows reaching 24 h | dysbiosis guards | median final agents | median colicin kills | median prophage inductions | median Batch wall |
|---|---:|---:|---:|---:|---:|---:|
| `null` | 6/6 | 0 | 2364.0 | 0.0 | 124.5 | 282.8 s |
| `cole2` | 6/6 | 0 | 1308.0 | 649.5 | 123.5 | 252.1 s |
| `cole2_kill_null` | 6/6 | 0 | 2173.5 | 0.0 | 124.5 | 246.2 s |

Thus the selected point has zero observed guard terminations, a null median at 23.6% of guard capacity, positive active colicin killing only in the active `cole2` arm, and positive prophage inductions in every arm. The kill-null contrast behaves as intended for colicin mortality (zero), while induction differences are small and seed-variable; this calibration does not claim a statistically powered induction contrast.

## Why the other candidates were not selected

All three candidates satisfied the literal crowding/activity screen in the sense that every screen row reached 24 h, no dysbiosis guard fired, colicin killing was positive, and prophage inductions were positive. The analyzer additionally applied a conservative density-viability hard gate to avoid selecting an over-washed operating point: median final density in every toxin arm had to be at least 10% of guard capacity (`1000` agents), while the null median had to remain no more than 80% of guard capacity.

| candidate | feed `mol/m^3` | dilution `h^-1` | rows | guard rows | `cole2` median final agents | `cole2` median colicin kills | selected-gate result |
|---|---:|---:|---:|---:|---:|---:|---|
| `feed5p0_dil0p4` | `5.0e-3` | 0.4 | 6 | 0 | 968.0 | 395.5 | fails 10% density floor |
| `feed10p0_dil0p6` | `1.0e-2` | 0.6 | 18 | 0 | 1308.0 | 649.5 | **passes all gates** |
| `feed20p0_dil0p8` | `2.0e-2` | 0.8 | 6 | 0 | 858.0 | 467.0 | fails 10% density floor |

The density floor is intentionally stricter than the minimal user gate. It is retained because a positive but sparse-survivor colicin signal is not a robust operating point for the downstream factorial. The screen-only candidates were not advanced for extra validation because the 30-run cap was already allocated to four independent validation seeds at the passing point.

## Interpretation limits

- Zero guard rows in six paired seeds per arm is an observed frequency, not proof that the true guard probability is below 5%.
- Feed `5.0e-3` and `2.0e-2` were evaluated only on the two screen seeds; they were not independently validation replicated.
- The calibration used the locked physics pins and the prophage two-strain mechanistic context. It does not validate the separate Workstream 2A corrinoid bridge, which intentionally keeps its own unadjusted `5.0e-3 mol/m^3` feed.
- Raw HDF5 artifacts remain only in the immutable AWS output prefixes recorded in `VITRO_CALIBRATION_SCREEN_AWS_RECORD.json` and `VITRO_CALIBRATION_VALIDATION_AWS_RECORD.json`; committed artifacts are lightweight CSV/JSON/Markdown only.

## Machine-readable artifacts

- `VITRO_CALIBRATION_SUMMARY.csv`: one lightweight row per analyzed child.
- `VITRO_CALIBRATION_ANALYSIS.json`: gate evaluations, paired contrasts, array status, and runtime totals.
- `VITRO_CALIBRATION_RESULTS.md`: compact cross-candidate result table.
- `VITRO_CALIBRATION_VALIDATION_AWS_RECORD.json`: submitted validation provenance; no campaign launch authority.
