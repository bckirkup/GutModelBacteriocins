# ADV-026 Group B prophage-release lock

## Verdict

- Strict native positive-control closure (ColIa and ColB at shipped burst `1e4`, native Kd, unified `1800 s` half-life): `FAIL`.
- Operating-regime closure (ColIa native plus at least one tested ColB Kd/burst regime): `PASS`.
- Audit completeness: `200/200` rows; failed `0`; non-horizon/dysbiosis terminations `0`.
- Verdicts are suppressed unless every planned paired job completes; no AWS Batch jobs were submitted.
- `PASS` means significant receptor-mediated killing plus significant Fur-dependent receptor unlocking. It does **not** claim a low-iron ecological killing advantage: the matched-lysis decomposition below shows no statistically significant positive low-minus-replete potency contrast in the passing regimes.

## Assay and confounding control

- Paired seeds `20261211..20261220` (n=10), horizon `6.00 h`, carbon `0.01 mol/m^3`, locked `yield_carbon=3.18`.
- Low iron `5e-05` vs iron-replete `0.0001 mol/m^3`. Every producer is an active inducible lysogen; the exogenous SOS probe is zero. `plasmid_hazard_inductions` must therefore be zero in all passing arms, so toxin release is attributable to explicit `FixProphage` lysis rather than the legacy independent plasmid-local clock.
- Run provenance recorded per row: git `1aa950b91c0f3792e87a189ffaf4f836fa9afe5a-dirty`, `gut_ibm` sha256 `252a47f5917e403dc31ad1519197fe67a4e0819dc4ac26ca46e708a7daafe01a`. The experiment binary predates test/report-only cleanup, a feature-combination guard, and clarification that explicit prophage ownership suppresses the legacy clock for every carrier. Every producer founder is an active lysogen and measured legacy events were zero; representative final-binary canaries are exact.
- The iron contrast is reported both raw and at matched cumulative lysis counts within each seed. Each matched count is evaluated 30 min after that count is reached (or at horizon if sooner remains unavailable), because toxin released at the instant of the triggering lysis cannot kill instantaneously; later lyses inside that lag are included in both cumulative kills and the `observed_lysis` denominator, so the statistic is a cumulative-potency diagnostic rather than an exact single-burst attribution. Matched-lysis `kills/lysis` is the least exposure-confounded potency readout; `kills/sensitive-hour` additionally normalizes exposure density. Final producer/sensitive cell-hours are reported as the residual population-confounding diagnostic.
- Kill-null controls carry the same plasmid and lysogeny but have receptor killing disabled; null controls are plasmid-free but remain lysogenized, so both control for prophage virion mortality while differing in plasmid carriage.

- Final-binary canary: exact equality for lysis, receptor kills, plasmid-hazard counter, final population compartments, and tail ratio in representative killing jobs (ColIa native low-iron seed 20261213; ColB Kd 2 nM burst 5e4 low-iron seed 20261213); details in `GROUPB_LOCK_FINAL_BINARY_CANARY.json`.
## Low-iron positive-control gate

| toxin | Kd nM | burst | lyses | kills | kill p vs kill-null | tail p | receptor | Fur p | matched-lysis pairs | gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| ColB | 2 | 1e+04 | 3.5 | 0 | nan | 0.539 | 2.7 | 0.000977 | 10 | no |
| ColB | 2 | 5e+04 | 4 | 1 | 0.0156 | 0.423 | 2.7 | 0.000977 | 10 | PASS |
| ColB | 20 | 1e+04 | 3.5 | 0 | nan | 0.539 | 2.7 | 0.000977 | 10 | no |
| ColB | 20 | 5e+04 | 3.5 | 0 | nan | 0.539 | 2.7 | 0.000977 | 10 | no |
| ColB | 185 | 1e+04 | 3.5 | 0 | nan | 0.539 | 2.7 | 0.000977 | 10 | no |
| ColB | 185 | 5e+04 | 3.5 | 0 | nan | 0.539 | 2.7 | 0.000977 | 10 | no |
| ColIa | 3 | 1e+04 | 4 | 2.5 | 0.00195 | 0.216 | 2.7 | 0.000977 | 10 | PASS |

Gate requirements: n=10 paired seeds, receptor-mediated mortality significantly greater than kill-null at one-sided p<0.05, explicit prophage inductions exercised, zero plasmid-local induction events, low-iron receptor expression significantly greater than iron-replete at p<0.05, and zero non-horizon/dysbiosis terminations.

## ColB sensitivity surface

| Kd nM | burst | iron | kills | kill p | tail sep dec | kills/lysis | Fur receptor low-replete | matched kills/lysis low vs replete | gate |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| 2 | 1e+04 | low | 0 | nan | -0.0292 | 0 | 0.79 | 0/0 | no |
| 2 | 5e+04 | low | 1 | 0.0156 | -0.0257 | 0.167 | 0.784 | 0.0833/0.125 | PASS |
| 20 | 1e+04 | low | 0 | nan | -0.0292 | 0 | 0.79 | 0/0 | no |
| 20 | 5e+04 | low | 0 | nan | -0.0292 | 0 | 0.79 | 0/0 | no |
| 185 | 1e+04 | low | 0 | nan | -0.0292 | 0 | 0.79 | 0/0 | no |
| 185 | 5e+04 | low | 0 | nan | -0.0292 | 0 | 0.79 | 0/0 | no |
| 2 | 1e+04 | replete | 0 | 0.125 | -0.0882 | 0 | 0.79 | 0/0 | n/a |
| 2 | 5e+04 | replete | 1.5 | 0.0156 | -0.0868 | 0.187 | 0.784 | 0.0833/0.125 | n/a |
| 20 | 1e+04 | replete | 0 | nan | -0.0995 | 0 | 0.79 | 0/0 | n/a |
| 20 | 5e+04 | replete | 0 | nan | -0.0995 | 0 | 0.79 | 0/0 | n/a |
| 185 | 1e+04 | replete | 0 | nan | -0.0995 | 0 | 0.79 | 0/0 | n/a |
| 185 | 5e+04 | replete | 0 | nan | -0.0995 | 0 | 0.79 | 0/0 | n/a |

## Matched-lysis iron decomposition

| toxin | Kd nM | burst | target lyses | receptor low/replete | receptor p | kills/lysis low/replete | killrate low/replete | producer-hours low/replete |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ColB | 2 | 1e+04 | 3.5 | 2.7/1.9 | 0.000977 | 0/0 | 0/0 | 6.1e+02/1.1e+03 |
| ColB | 2 | 5e+04 | 4 | 2.7/1.9 | 0.000977 | 0.0833/0.125 | 0.000738/0.00127 | 6.1e+02/1.1e+03 |
| ColB | 20 | 1e+04 | 3.5 | 2.7/1.9 | 0.000977 | 0/0 | 0/0 | 6.1e+02/1.1e+03 |
| ColB | 20 | 5e+04 | 3.5 | 2.7/1.9 | 0.000977 | 0/0 | 0/0 | 6.1e+02/1.1e+03 |
| ColB | 185 | 1e+04 | 3.5 | 2.7/1.9 | 0.000977 | 0/0 | 0/0 | 6.1e+02/1.1e+03 |
| ColB | 185 | 5e+04 | 3.5 | 2.7/1.9 | 0.000977 | 0/0 | 0/0 | 6.1e+02/1.1e+03 |
| ColIa | 3 | 1e+04 | 4 | 2.7/1.9 | 0.000977 | 0.55/0.5 | 0.00436/0.0044 | 6.1e+02/1.1e+03 |

## Structural release accounting

- Producer rows with explicit prophage induction: `140/140`.
- Total explicit prophage inductions: `803`; total legacy plasmid-local induction events: `0` (must be zero when explicit prophage ownership suppresses the legacy clock).
- Total receptor-mediated colicin deaths in producer rows: `86`; kill-null rows: `0`.

Lightweight outputs: `GROUPB_LOCK_ROWS.csv`, `GROUPB_LOCK_CONTRASTS.csv`, `GROUPB_LOCK_SENSITIVITY.csv`, and `GROUPB_LOCK_SUMMARY.json`. Raw HDF5 files are deleted immediately after per-step metric extraction.
