# ADV-025 Conditional LHS Report (`reattach_p0` Fixed on Locked `origin/main`)

Measured on `origin/main` (`005325d2387b9891af5412f0be7768af959628b6`) via
`experiments/advisory_cycle1_phase3/run_conditional_lhs.py` (`12` LHS draws ×
`5` seeds = `60` Layer-3 72 h chain runs; seeds `41001..41005`; `layer3.reattach_p0`
held fixed at the locked `human_mri` preset default).

## Acceptance Gates

| Metric | Measured | Gate | Status |
| --- | ---: | --- | --- |
| Occupancy cross-seed Spearman rho (mean / min) | `0.9846` / `0.9650` | `>= 0.80` | PASS |
| Stool CFU/g cross-seed Spearman rho (mean / min) | `1.0000` / `1.0000` | `>= 0.80` | PASS |
| Occupancy cross-seed CV (mean / max) | `13.989%` / `19.151%` | `< 25%` | PASS |
| Stool CFU/g cross-seed CV (mean / max) | `0.010%` / `0.022%` | `< 25%` | PASS |
| Layer-3 mass/cell ledger closure | `60/60` closed | `100%` | PASS |
