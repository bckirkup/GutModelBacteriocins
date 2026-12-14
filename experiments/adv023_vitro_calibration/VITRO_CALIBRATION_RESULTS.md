# ADV-023 vitro calibration results

Rows analyzed: 30 across stages: screen, validation.
Selected operating point: `feed10p0_dil0p6`.

| point | feed mol/m^3 | dilution /h | rows | guard rows | null median final agents | cole2 colicin kills | median inductions by arm (null/cole2/kill-null) | pass |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `feed10p0_dil0p6` | 0.01 | 0.6 | 18 | 0 | 2364 | 650 | 1.2e+02/1.2e+02/1.2e+02 | True |
| `feed20p0_dil0p8` | 0.02 | 0.8 | 6 | 0 | 2250 | 467 | 1.3e+02/66/1.2e+02 | False |
| `feed5p0_dil0p4` | 0.005 | 0.4 | 6 | 0 | 2222 | 396 | 1.2e+02/76/96 | False |

Hard gates are fail-closed: complete Batch success, complete HDF5 summary series from step 0,
24 h horizon reached in every selected-evidence row, zero observed dysbiosis guards at these
replication counts, median null density no more than 80% of the guard capacity, median density
at least 10% of guard capacity in every arm, positive median colicin mortality in `cole2`,
positive median prophage inductions in every arm, and zero false-zero/scope violations.

Raw HDF5 outputs were analyzed in temporary storage and were not committed.
