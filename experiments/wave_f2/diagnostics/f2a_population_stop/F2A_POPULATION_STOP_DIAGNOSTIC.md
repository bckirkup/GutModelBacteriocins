# Wave F2a 24 h Population-Stop Diagnostic (Zero-AWS Local Exact-Image)

- **Generated (UTC):** `2026-12-26T19:38:08Z`
- **Archival image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` (exact digest verified: `True`)
- **Binary git SHA (from HDF5 `/run_provenance/git_sha`):** `['5cef4d3617f26aee4b050fcdf96b39324a9a55b6']`
- **Horizon / dt:** `86400 s` (24 h), `bio_dt = 60 s` (1440 steps), seed `20262001` (1 seed/cell)
- **Scope boundary:** Zero AWS spend; no AWS Batch submissions; no F2a config or launch-gate edits; raw `.h5` files kept outside the repository.

## Central Conclusion

Collapse is **systemic across the F2a grid**, NOT isolated to sub-critical `s0p25` (and unmodified `ExposedProximal` F2a configs additionally fail at C++ startup because `mucus_dualzone.lumen_top_carbon_robin=true` conflicts with default `carbon_z_gradient=true`). Across the 20 executable 40-founder cells (10 unmodified `Crypt` + 10 diagnostic-only `ExposedProximal` with `carbon_z_gradient=false`), `9/20` hit `population_stop`, including `5/16` cells with `supply_mult >= 0.5`. All removals are physical boundary/turnover washout (`outflow_boundary`); biological `total_death` and `IMPOSED` `outflow_washout` are identically `0` across every cell.

- **Unmodified `Crypt` (10 cells, `founders=40`):** `4/10` reached 24 h horizon, `6/10` terminated with `population_stop` (`2/2` at `s0p25`, `4/8` for `supply_mult >= 0.5`).
- **Unmodified `ExposedProximal` (10 cells, `founders=40`):** `10/10` failed at C++ startup (`rc=1`) with `Error: mucus_dualzone.lumen_top_carbon_robin cannot be combined with carbon_z_gradient=true`.
- **Diagnostic-only `ExposedProximal` with `carbon_z_gradient=false` (10 cells, `founders=40`):** `7/10` reached 24 h horizon, `3/10` terminated with `population_stop` (`2/2` at `s0p25`, `1/8` for `supply_mult >= 0.5`).
- **200-founder check (`Crypt / anoxic / s0p25`):** `horizon_reached` at `t=86400 s` (step `1440`), `initial_n=200`, `step1_n=173`, `final_n=17`, `divisions=43`, `washout=226`, `death=0`.

## Metric Definitions

- `initial_n`: `/summary/step_000000/n_total` (global live agents at `t = 0 s`).
- `step1_n`: `/summary/step_000001/n_total` (global live agents after step 1, `t = 60 s`).
- `final_n`: `/summary/step_<final>/n_total` at `termination_step`.
- `termination_cause`: `/run_provenance/termination_cause` (`horizon_reached`, `population_stop` when global live agents `<= 1`, or `startup_error` when C++ exits non-zero before HDF5 creation).
- `mu_avg`: arithmetic mean over all post-init summary steps (`step >= 1`, `n_total > 0`) of the live-agent weighted mean realized growth rate (`sum(n_by_type * mean_mu_by_type) / sum(n_by_type)`), in `s^-1`. `mu_step1` is the step-1 value; `mu_last6h` (in JSON) is the mean over `t >= 64800 s`.
- `washout` (`total_washout`): cumulative sum through `termination_step` of `events/cumulative_outflow_boundary` (luminal advection past `z >= domain_hi[2]` plus outer-mucus radial turnover for `z >= z_barrier`, non-crypt cells) + `events/cumulative_outflow_washout` (`IMPOSED` VADI trap removals; `0` under default `EMERGENT` mode) + `events/cumulative_outflow_dilution` (chemostat dilution; `0` here). Parenthetical `(step1)` is `step1_outflow_boundary`.
- `death` (`total_death`): cumulative sum through `termination_step` of biological killing counters `events/cumulative_mortality_colicin + cumulative_mortality_cdi + cumulative_mortality_lysis + cumulative_prophage_lytic_kills`.
- `divisions`: `events/cumulative_divisions` (exact conservation verified across all executed HDF5 runs: `max |initial_n + divisions - total_washout - total_death - final_n| == 0`).

## 1. Primary 20-Cell Matrix — Unmodified F2a Configs (`founders = 40`, seed `20262001`)

| Stratum | Oxygen Regime | `supply_mult` | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | 40 | 32 | 1 | `population_stop` | 27060 | `1.782e-05` | `3.919e-05` | 1 | 40 (8) | 0 |
| `Crypt` | `anoxic` | 0.50 | 40 | 32 | 1 | `population_stop` | 32700 | `3.661e-05` | `7.546e-05` | 11 | 50 (8) | 0 |
| `Crypt` | `anoxic` | 1.00 | 40 | 32 | 16 | `horizon_reached` | 86400 | `7.858e-05` | `1.257e-04` | 67 | 91 (8) | 0 |
| `Crypt` | `anoxic` | 2.00 | 40 | 32 | 5 | `horizon_reached` | 86400 | `1.050e-04` | `1.831e-04` | 160 | 195 (8) | 0 |
| `Crypt` | `anoxic` | 4.00 | 40 | 32 | 1600 | `horizon_reached` | 86400 | `1.619e-04` | `2.358e-04` | 6076 | 4516 (8) | 0 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | 40 | 32 | 1 | `population_stop` | 37380 | `1.736e-05` | `3.919e-05` | 2 | 41 (8) | 0 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.50 | 40 | 32 | 1 | `population_stop` | 31140 | `3.349e-05` | `7.546e-05` | 3 | 42 (8) | 0 |
| `Crypt` | `tissue_robin_healthy_dtn` | 1.00 | 40 | 32 | 1 | `population_stop` | 61380 | `6.503e-05` | `1.257e-04` | 28 | 67 (8) | 0 |
| `Crypt` | `tissue_robin_healthy_dtn` | 2.00 | 40 | 32 | 1 | `population_stop` | 41340 | `1.037e-04` | `1.831e-04` | 46 | 85 (8) | 0 |
| `Crypt` | `tissue_robin_healthy_dtn` | 4.00 | 40 | 32 | 907 | `horizon_reached` | 86400 | `1.559e-04` | `2.358e-04` | 4049 | 3182 (8) | 0 |
| `ExposedProximal` | `anoxic` | 0.25 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `anoxic` | 0.50 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `anoxic` | 1.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `anoxic` | 2.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `anoxic` | 4.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.50 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 1.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 2.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 4.00 | n/a | n/a | n/a | `startup_error` | n/a | `n/a` | `n/a` | n/a | n/a | n/a |

## 2. Diagnostic-Only `ExposedProximal` Companion (`carbon_z_gradient = false`, `founders = 40`, seed `20262001`)

Diagnostic-only override adding `"carbon_z_gradient": false` to unblock observation of `ExposedProximal` 24 h dynamics (no production F2a configs or gates were modified).

| Stratum | Oxygen Regime | `supply_mult` | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ExposedProximal` | `anoxic` | 0.25 | 40 | 39 | 1 | `population_stop` | 49440 | `5.270e-05` | `5.830e-05` | 11 | 50 (1) | 0 |
| `ExposedProximal` | `anoxic` | 0.50 | 40 | 39 | 4 | `horizon_reached` | 86400 | `9.498e-05` | `1.038e-04` | 78 | 114 (1) | 0 |
| `ExposedProximal` | `anoxic` | 1.00 | 40 | 39 | 150 | `horizon_reached` | 86400 | `1.512e-04` | `1.607e-04` | 591 | 481 (1) | 0 |
| `ExposedProximal` | `anoxic` | 2.00 | 40 | 39 | 722 | `horizon_reached` | 86400 | `2.108e-04` | `2.177e-04` | 3855 | 3173 (1) | 0 |
| `ExposedProximal` | `anoxic` | 4.00 | 40 | 39 | 10579 | `horizon_reached` | 86400 | `2.527e-04` | `2.632e-04` | 51090 | 40551 (1) | 0 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | 40 | 39 | 1 | `population_stop` | 36060 | `5.060e-05` | `5.830e-05` | 7 | 46 (1) | 0 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.50 | 40 | 39 | 1 | `population_stop` | 25860 | `8.998e-05` | `1.038e-04` | 24 | 63 (1) | 0 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 1.00 | 40 | 39 | 164 | `horizon_reached` | 86400 | `1.459e-04` | `1.607e-04` | 458 | 334 (1) | 0 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 2.00 | 40 | 39 | 1778 | `horizon_reached` | 86400 | `2.010e-04` | `2.177e-04` | 10359 | 8621 (1) | 0 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 4.00 | 40 | 39 | 3533 | `horizon_reached` | 86400 | `2.434e-04` | `2.632e-04` | 28217 | 24724 (1) | 0 |

## 3. 200-Founder Sensitivity Check (`Crypt / anoxic / s0p25`, seed `20262001`)

| Cell | `initial_n` | `step1_n` | `final_n` | `termination_cause` | `term_time_s` | `mu_avg (s^-1)` | `mu_step1 (s^-1)` | `divisions` | `washout` (`step1`) | `death` |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Crypt_anoxic_s0p25_f200` | 200 | 173 | 17 | `horizon_reached` | 86400 | `2.728e-05` | `3.564e-05` | 43 | 226 (27) | 0 |
