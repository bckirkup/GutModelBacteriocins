# Wave F1 T_unit_patch calibration diagnostics

Status: `REJECTED_GATE_FAILED`. This audit is offline-only and uses the already-downloaded Wave F1 HDF5 outputs; no new AWS runs were launched.

## Primary findings

- Calibration arms audited: 50; unusable in the committed refit: 28.
- The refit used default `producer_type_id=1` and `sensitive_type_id=2` for every arm because the calibration index does not override either field.
- In COL-01 the resolved configs place the sensitive resident in `type=1` and the ColE2 producer pulse in `type=2`; therefore the COL-01 orientation used by the committed refit is reversed in all 40 COL-01 arms.
- In HETERO60 the resolved configs place the ColE2 producer in `type=1` and sensitive cells in `type=2`; the default orientation matches all 10 HETERO60 arms.
- The committed refit used `t_start_s=null` and `t_end_s=null`, resolving to the full summary window (`t=0` through final time). For COL-01 this includes the 8 h pre-pulse period.
- COL-01 pulse injection is configured at simulation step 1920 (`8.0 h`). The HDF5 summary at exactly `28,800 s` is still pre-pulse; the first post-pulse summary in the audited files is `29,100 s` (`8.0833 h`).
- Correcting COL-01 orientation and using the strict post-pulse window does **not** rescue any zero-kill arm: the same 28 arms still have zero colicin kills.
- For the 12 COL-01 arms with positive kills, the committed extraction inflates `k_obs_per_h` by 159.6x–1826.8x (median 1120.8x) relative to the corrected orientation/post-pulse calculation.
- The per-arm `log10_residual` column reproduces the committed BtuB log RMSE exactly: 0.3172 over 12 positive-kill COL-01 arms.

## Contract audit

| benchmark | refit producer type | refit sensitive type | config producer type | config sensitive type | orientation mismatch arms | pulse h | arms including pre-pulse |
|---|---|---|---|---|---|---|---|
| COL-01 | 1 | 2 | 2 | 1 | 40 | 8.0 | 40 |
| HETERO60 | 1 | 2 | 1 | 2 | 0 | None | 0 |

## Unusable-arm stratification

| benchmark | B12 | unusable_reason | count |
|---|---|---|---|
| COL-01 | 1pM | zero_delta_colicin_kills | 6 |
| COL-01 | 1uM | zero_delta_colicin_kills | 10 |
| COL-01 | 3nM | zero_delta_colicin_kills | 6 |
| COL-01 | 44p3nM | zero_delta_colicin_kills | 6 |

## Generated artifacts

- `CALIBRATION_PER_ARM_TABLE.json` / `.csv`: requested all-50-arm table, plus exact extraction-window and corrected-orientation diagnostic fields.
- `CALIBRATION_UNUSABLE_STRATIFICATION.json` / `.csv`: counts stratified by benchmark, B12 label, and normalized unusable reason.
- `STRAIN_INDEX_WINDOW_AUDIT.json`: exact extraction contract, per-benchmark config mapping, and `n_by_type` array evidence at t=0, pulse summary, first post-pulse summary, and final time.
- `F1_BENCHMARK_RESULTS_AND_GROUPB_REPORT_SNAPSHOT.json`: full committed F1a/F1b evaluation JSON payloads plus the complete Group B population-stop report.

The canonical full evaluations remain `../F1A_EVALUATION.json`, `../F1B_EVALUATION.json`, and `../../GROUPB_POPULATION_STOP_REPORT_20261225.json`.
