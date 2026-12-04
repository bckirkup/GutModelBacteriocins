# Host-transit sensitivity ledger

Measured Layer-3 sensitivity scenarios. These are diagnostic arms only; shipped defaults are unchanged. `human_fast_15h` scales the reference regional e-folding transit times proportionally to a 15 h sum inside the literature 14–20 h fast-human sensitivity band. `murine_provisional_4h` uses the 1/1.5/1.5 h scenario from the Cycle-2 review. The murine 1.5 g/day stool denominator is a provisional sensitivity assumption, not a literature-verified parameter claim; stool mass is only an observation denominator in the current implementation and does not alter dynamics.

| scenario | seed | final mean occ>=1 | patch cells | pool cells | luminal cells | stool cells/g | descending carbon mol/m3 | descending mean mu /s | reseeds | ledger |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| human_fast_15h_fixed | 20261201 | 0.995 | 2.5e+04 | 1.23e+05 | 6.01e+09 | 4.31e+07 | 2.19e-05 | 1.2e-06 | 4.18e+03 | closed |
| human_fast_15h_fixed | 20261202 | 0.987 | 2.01e+04 | 1.08e+05 | 6.01e+09 | 4.31e+07 | 2.19e-05 | 1.2e-06 | 3.56e+03 | closed |
| human_fast_15h_strong_exchange | 20261201 | 0.998 | 2.48e+04 | 1.48e+05 | 6.01e+09 | 4.3e+07 | 2.19e-05 | 1.2e-06 | 4.92e+03 | closed |
| human_fast_15h_strong_exchange | 20261202 | 0.99 | 2.12e+04 | 1.39e+05 | 6.01e+09 | 4.3e+07 | 2.19e-05 | 1.2e-06 | 4.43e+03 | closed |
| human_reference_30h_fixed | 20261201 | 0.993 | 2.05e+04 | 1.02e+05 | 6.17e+09 | 2.21e+07 | 2.87e-06 | 1.58e-07 | 4.5e+03 | closed |
| human_reference_30h_fixed | 20261202 | 0.973 | 1.88e+04 | 8.78e+04 | 6.17e+09 | 2.21e+07 | 2.87e-06 | 1.58e-07 | 2.75e+03 | closed |
| murine_provisional_4h_fixed | 20261201 | 0.235 | 4.36e+03 | 9.64e+03 | 3.18e+04 | 2.83e+05 | 0.008 | 0.000169 | 302 | closed |
| murine_provisional_4h_fixed | 20261202 | 0.235 | 2.18e+03 | 7.02e+03 | 2.85e+04 | 2.67e+05 | 0.008 | 0.000169 | 263 | closed |
| murine_provisional_4h_strong_exchange | 20261201 | 0.292 | 2.35e+03 | 7.02e+03 | 2.67e+04 | 2.72e+05 | 0.008 | 0.000169 | 273 | closed |
| murine_provisional_4h_strong_exchange | 20261202 | 0.293 | 1.15e+03 | 6.16e+03 | 2.58e+04 | 2.61e+05 | 0.008 | 0.000169 | 219 | closed |

## Paired readout

- seed 20261201: fixed-coupling luminal stock fast/human=0.974, murine/human=5.16e-06; mean occupancy fast/human=1, murine/human=0.237.
- seed 20261202: fixed-coupling luminal stock fast/human=0.973, murine/human=4.62e-06; mean occupancy fast/human=1.01, murine/human=0.241.

Interpretation boundary: these measurements compare first-order regional washout scenarios and mucosal exchange coupling. They do not validate host biology, do not resolve carbon molar basis/maintenance/pO2/SCFA questions, and do not authorize AWS Batch submission.

Harness wall time: 219.8 s. Raw configs, logs, timeseries, and provenance are reproducible local artifacts under `out/`; this markdown is the committed measured readout.
