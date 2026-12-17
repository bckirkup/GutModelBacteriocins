# B4 48 h Layer-2 CPU Spot sweep results

Cells analyzed: 40 (20 paired seeds).
Run ID: `e97df29dfbdb` on `gutibm-cpu-spot`; execution source `2318c8fc708d9a34ffb36f04bf03cd8636a8c0c5`.
Runtime image revision `9f8fbbec3c8617e2624f590d2e5acd195c579e51` is binary-equivalent to the execution source: True.
Raw artifact prefix: `s3://gutibm-outputs-994254241749/layer2_48h_sweep/2318c8fc/e97df29dfbdb/artifacts`.
All Batch jobs succeeded: True.
All artifact/status/truncation checks passed: True.

| gate | value | pass |
|---|---:|---|
| BloomHalted max fraction | 0.0 | True |
| null false exclusions | 0 | True |
| paired treatment-null drift | -0.0205 | False |
| paired drift bootstrap 95% CI | [-0.058012, 0.0135] | — |
| null drift SD | 0.090372 | — |
| signal/null-SD ratio | 0.2268 | — |

| operational verification | value |
|---|---:|
| `horizon_reached` cells | 40/40 |
| `population_stop` cells | 0/40 |
| cells with every detected live slot initially populated | 40/40 |
| cells with final patch occupancy | 40/40 |
| cumulative division births | 145980 |
| carbon `Delivery infeasible` lines | 0 |
| closure-violation lines | 0 |
| dysbiosis lines | 0 |
| producer SOS-lysis deaths | 409 |
| producer toxin-kill deaths | 12 |
| producer biological deaths | 421 |
| byte-identical producer/null timeseries pairs | 0/20 |
| summed Batch instance-hours | 6.73 |
| Spot retry attempts | 0 |

Estimator scope: segment-wide paired drift only; no single-crypt demographic ratios.
Layer-2 live-audit runs produced no Simulation HDF5 output; no fake HDF5 was created.
The PR #531 first-step/horizon truncation checks were applied to the authoritative Layer-2 timeseries.
Run-log scan totals: 0 `Delivery infeasible` lines, 0 closure-violation lines, 0 dysbiosis lines.
Delivery-infeasible lines are reported as numerics provenance, not treated as a separate pass/fail gate;
nonzero exits and closure failures remain fail-closed through status/Batch checks.
Raw artifact bundles remain in immutable S3; committed outputs are lightweight CSV/JSON/Markdown only.
