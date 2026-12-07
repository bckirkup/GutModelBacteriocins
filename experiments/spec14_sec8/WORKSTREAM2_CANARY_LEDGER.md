# Workstream 2 canary ledger

Status: RUNNING — do not treat as a result yet.

Implementation measured by the local canary executable: `b80c5487565e531e2caa2453802d9e0580280af5` (verified from `/run_provenance/git_sha`; subsequent commits alter canary/analyzer robustness, CUDA receptor parity, tests, and quality-gate refactors, not the serial CPU mechanism being measured).

Canary cell:
- assay `vitro_chemostat`, dilution `0.4 h^-1`, carbon boundary `5e-3 mol/m^3`
- SOS preset `nutrient_hetero60` (60 min mean delay, CV 0.5, growth gate exponent 1)
- carriage cost `0.003` per BI locus
- bulk corrinoid `44.3e-6 mol/m^3`, free fraction `0.1`, target effective `[B12]_eff = 10e-6 mol/m^3`, derived analog Kd ratio `0.443`
- normal iron; treatments `producer`, `kill_null`, `null`
- seeds `20261201..20261220` (20 seeds per treatment, 60 total arms)
- local serial executable `build-serial/gut_ibm`; output root `/tmp/ws2canary`

Completion rule: analyze only finalized `output.h5` files, including guarded early terminations; do not submit AWS Batch.  Fill in measured aggregate outcomes here before handoff.
