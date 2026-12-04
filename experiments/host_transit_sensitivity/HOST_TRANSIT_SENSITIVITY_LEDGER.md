# Host-transit sensitivity ledger

Measured Layer-3 sensitivity scenarios. These are diagnostic arms only; shipped defaults are unchanged. `human_fast_15h` scales the reference regional e-folding transit times proportionally to a 15 h sum inside the literature 14–20 h fast-human sensitivity band. `murine_provisional_4h` uses the 1/1.5/1.5 h scenario from the Cycle-2 review. The murine 1.5 g/day stool denominator is a provisional sensitivity assumption, not a literature-verified parameter claim; stool mass is only an observation denominator in the current implementation and does not alter dynamics.

| scenario | seed | final mean occ>=1 | patch cells | pool cells | luminal cells | stool cells/g | descending carbon mol/m3 | descending mean mu /s | reseeds | ledger |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| human_fast_15h_fixed | 20261201 | 0.992 | 2.34e+04 | 1.25e+05 | 6.01e+09 | 4.32e+07 | 2.19e-05 | 1.2e-06 | 4.2e+03 | closed |
| human_fast_15h_fixed | 20261202 | 0.988 | 1.84e+04 | 1.08e+05 | 6.01e+09 | 4.31e+07 | 2.19e-05 | 1.2e-06 | 3.57e+03 | closed |
| human_fast_15h_strong_exchange | 20261201 | 0.995 | 2.39e+04 | 1.49e+05 | 6.01e+09 | 4.31e+07 | 2.19e-05 | 1.2e-06 | 4.92e+03 | closed |
| human_fast_15h_strong_exchange | 20261202 | 0.99 | 2.12e+04 | 1.4e+05 | 6.01e+09 | 4.31e+07 | 2.19e-05 | 1.2e-06 | 4.44e+03 | closed |
| human_reference_30h_fixed | 20261201 | 0.988 | 2e+04 | 1.03e+05 | 6.17e+09 | 2.21e+07 | 2.87e-06 | 1.58e-07 | 4.51e+03 | closed |
| human_reference_30h_fixed | 20261202 | 0.977 | 1.83e+04 | 8.81e+04 | 6.17e+09 | 2.21e+07 | 2.87e-06 | 1.58e-07 | 2.76e+03 | closed |
| murine_provisional_4h_fixed | 20261201 | 0.202 | 4.33e+03 | 9.74e+03 | 3.17e+04 | 2.83e+05 | 0.008 | 0.000169 | 304 | closed |
| murine_provisional_4h_fixed | 20261202 | 0.25 | 2.25e+03 | 6.95e+03 | 2.85e+04 | 2.67e+05 | 0.008 | 0.000169 | 263 | closed |
| murine_provisional_4h_strong_exchange | 20261201 | 0.275 | 2.15e+03 | 7.29e+03 | 2.66e+04 | 2.72e+05 | 0.008 | 0.000169 | 273 | closed |
| murine_provisional_4h_strong_exchange | 20261202 | 0.282 | 1.18e+03 | 6.07e+03 | 2.58e+04 | 2.6e+05 | 0.008 | 0.000169 | 220 | closed |

## Paired readout

- seed 20261201: fixed-coupling luminal stock fast/human=0.974, murine/human=5.14e-06; mean occupancy fast/human=1, murine/human=0.204.
- seed 20261202: fixed-coupling luminal stock fast/human=0.974, murine/human=4.61e-06; mean occupancy fast/human=1.01, murine/human=0.256.

Interpretation boundary: these measurements compare first-order regional washout scenarios and mucosal exchange coupling. They do not validate host biology, do not resolve carbon molar basis/maintenance/pO2/SCFA questions, and do not authorize AWS Batch submission.

Harness wall time is recorded only for executing runs. 
Raw configs, logs, timeseries, and provenance are reproducible local artifacts under `out/`; this markdown is the committed measured readout.
