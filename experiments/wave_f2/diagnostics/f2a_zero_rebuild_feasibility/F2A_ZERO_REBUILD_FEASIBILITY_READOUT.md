# F2a Zero-Rebuild PatchTableV2 Feasibility Readout

## Decision: NO-GO for a zero-C++-rebuild PatchTableV2

Within the physically bounded zero-rebuild lever classes screened here, the immutable `5cef4d36` binary does **not** produce a valid, stationary `PatchTableV2` across the C++-enforced five-knot grid `{0.25, 0.5, 1.0, 2.0, 4.0}`. This is a system-level negative result, not a claim that no isolated cell can reach 24 h: deep strong surface sensing does reach horizon at the low knot, but that same configuration violates `INV-A2` and continues positive high/mid-supply growth at densities entering the runaway-packing regime.

All work was diagnostic-only on the exact local archival image `release-v2.0.0-5cef4d36`: zero AWS spend, zero AWS Batch submissions, zero C++ rebuilds, zero production F2a config/gate edits, and zero raw `.h5`/`.h5.gz` files committed. Both mandatory PR #632 baseline fixes were applied to every candidate: `carbon_z_gradient=false` only on exposed strata and A5 anoxic metabolic-switch parity.

## Decisive measured evidence

| Evidence arm | Measured result | Feasibility implication |
|---|---|---|
| Mandatory baseline / shallow PR #632 surface settings | `M0`, `SS10_F25/F30/F35`, `SS15_F25/F35`, radial-turnover boundary, and VBF coupling alone population-stopped at `Crypt/anoxic(A5)/s0.25` (`40 -> 1` for M0). | Physically preferred shallow confinement does not survive the mandatory low knot. |
| Strong but shallow surface sensing | `SS15_F10` reached horizon at Crypt (`N=21`, K=221.76 cells/mm²) but terminal-window mean was below the positive-stationary threshold; exposed distal fell to `N=11`. | Near-plausible strong sensing remains subcritical. |
| Deep strong surface sensing `SS30_F10` | Low knot passed cell-level stationarity in Crypt (`N=31`, K=339.55, slope `-0.010/h`) and ExposedDistal (`N=27`, K=293.60, slope `+0.020/h`). | This is the best low-knot survivor, but exposed K is below crypt K, so `INV-A2` fails. Depth 30 µm/floor 0.10 is also a strong sensitivity bound, not an endorsed physiological calibration. |
| Same `SS30_F10` at high/mid supply | Positive growth persisted in aborted runaway witnesses: Crypt/healthy/s4 `N=9069` at 12.67 h with `mu=1.82e-4/s`; Crypt/anoxic/s4 `N=5407` at 23.03 h with `mu=1.22e-4/s`; ExposedProximal/healthy/s1 `N=3355` at 15.95 h with `mu=1.31e-4/s`; ExposedDistal/healthy/s4 `N=1011` at 6.30 h with `mu=2.46e-4/s`. | The low-knot survival lever does not create a stationary high-supply K. Crypt/healthy had already exceeded `1.0e5` cells/mm² while growth remained strongly positive. |
| Agent-density VBF coupling | At the documented upper sensitivity `1e-19`, low-knot final metrics were unchanged (Crypt K=339.55; ExposedDistal K=293.60), and high-supply growth remained positive (`Crypt/anoxic/s4` `N=4162` at 22 h, `mu=1.25e-4/s`). | The implemented density-coupled competition lever is ineffective in this boundary-dominated regime. |
| VBF carbon-sink sensitivity | Even 2x/4x `vbf_carbon_sink_vmax` sensitivity probes left high-supply carbon/growth effectively unchanged (4x Crypt/anoxic/s4: mean carbon about `0.00750 mol/m³` = 7.50 µM and `mu=1.23e-4/s` at `N=358`, comparable to baseline). These sink multipliers are sensitivity probes, not proposed locked physics. | Retuning the background sink is not a valid or effective zero-rebuild density brake. |
| Pinned acid inhibition | Low Crypt/anoxic/s0.25 fell to `N=12` (K=148.54 cells/mm²), while ExposedDistal/healthy/s4 grew `40 -> 357` by 6 h with `mu=2.12e-4/s`. | Acid inhibition over-suppresses the mandatory low knot without controlling high supply; it is also inconsistent with current F2b live physics. |
| Dynamic mucin drag | Crypt/anoxic/s0.25 population-stopped; ExposedDistal/anoxic/s0.25 reached only `N=4` at 24 h. | Default carbon-conserving mucin drag does not rescue low-knot survival. |

Rows labeled `startup_or_output_error` in the raw high-supply witness payloads are deliberate early aborts after sustained exponential expansion made 24 h completion computationally prohibitive; they are qualitative growth witnesses, not startup defects and not substitute stationary-K measurements. The distilled positive-growth measurements are committed in `F2A_ZERO_REBUILD_HIGH_CONTROL_EARLY_TERMINATION.json` and `F2A_ZERO_REBUILD_DENSITY_FEEDBACK_EXTRACT.json`.

## Structural reason the screen closes negatively

The confinement levers (`surface_sensing`, mucin drag, radial turnover, crypt migration, and EPS adhesion) change movement/loss, not division. EPS adhesion in this binary is pairwise cell-cell adhesion, not epithelial anchoring. There is no contact-inhibition or carrying-capacity control on division; `crypt_carrying_capacity` only limits stochastic crypt entry and does not prevent division of cells already inside the crypt.

Thus low-knot survival requires weakening already-small per-capita losses, but high-supply stationarity requires density feedback strong enough to reduce growth to that same small loss scale before packing. The quantitative tension is direct: in the best low-knot survivor, gross growth was only `1.95e-5/s` in Crypt and `2.66e-5/s` in ExposedDistal at `s=0.25`, already essentially balanced against shedding (`~2.0e-5` to `2.6e-5/s`). Any weaker confinement that raises loss above this narrow scale collapses the low knot; any stronger confinement that lowers loss further increases the density at which high-supply growth must be feedback-limited. The immutable binary does not provide that feedback in the required range:

- Direct carbon consumption exists, but measured high-supply carbon barely falls while thousands of cells accumulate. The documented carbon diffusion scale is approximately 77 µm in one 60 s step, comparable to or larger than the 60 µm patch depth, so boundary re-equilibration weakens voxel-level depletion feedback.
- `vbf.agent_carbon_coupling` at the documented upper sensitivity does not measurably brake growth.
- 2x/4x VBF sink sensitivity probes do not materially lower realized growth either and are not proposed as physically locked values.
- Acid inhibition is a direct growth multiplier, but the measured pinned form fails both low-knot survival and high-supply control; current F2b configs also explicitly disable acid inhibition.

A first-order extrapolation of the measured carbon-depletion trajectories, holding non-carbon factors fixed and using the low-knot per-capita shedding scale (`~2.2e-5` to `2.6e-5/s`), implies roughly `3.1e4` to `7.3e4` cells per patch before high/mid-supply growth could fall to that loss scale. That is approximately `3.4e5` to `8.1e5` cells/mm², far above the transparent `6.5e4` cells/mm² packing-warning triage threshold. This is an order-of-magnitude inference, not a calibration constant; it is used only to corroborate the measured positive-growth/runaway trajectories.

## Requested lever-specific determinations

- **Higher founder counts:** cannot create the missing density feedback. They only shift the transient: subcritical low-knot patches still decay per capita, while high-supply patches enter the positive-growth/packing regime sooner.
- **48–72 h horizons:** cannot rescue a positive exponential high-supply trajectory and only amplify decay/growth divergence. The decisive high-supply witnesses were still strongly positive at or near the packing-warning regime before 24 h.
- **Immigration/reseeding:** can prevent `population_stop` tautologically, but then K is no longer an endogenous patch carrying capacity and immigrant input biases both `K_micro` and `shed_rate_per_s`. It is also invalid for the required inheritance check because `MucusSegment::live_config_for` forcibly sets `live.immigration.enabled = false`.
- **Dynamic mucin drag:** measured failure at the low knot; it changes motility/carbon pathway but creates no density-dependent division brake.
- **Adhesion:** structurally not an epithelial/mucus anchoring mechanism in this binary; the implemented force is pairwise cell-cell only.

## Invariant verdicts

| Required invariant | Verdict | Evidence |
|---|---|---|
| 0% `population_stop` | **FAIL** | Baseline, shallow-surface, radial-turnover, coupling-only, and dynamic-mucin families population-stop or become subcritical at low supply. |
| Stationary positive `K_micro` | **FAIL** | Low-knot isolated passes do not generalize; high/mid-supply witnesses remain positive into runaway densities. |
| `INV-A2` (`Exposed >= Crypt`) | **FAIL** | Best low-knot survivor `SS30_F10`: ExposedDistal K=293.60 < Crypt K=339.55 cells/mm² at anoxic/s0.25. |
| F2b `live_physics_mode="inherit"` consistency | **FAIL** | Acid-dependent and immigration-dependent routes conflict with current F2b live configuration/contract; physically shareable confinement routes fail the population/stationarity gates. |
| C++ exact grid compatibility | **PASS as schema contract only** | Loader enforces `{0.25,0.5,1.0,2.0,4.0}` and `{0.35,0.71,1.41,2.83}` fail-closed. This confirms the required target but does not rescue feasibility. |

## Minimal alternative

There is **no schema-only alternative**: the Layer-1 binary does not generate stationary positive endogenous K values across the mandated grid, so no compliant table can be truthfully calibrated from it. The minimum scientifically coherent remediation requires a C++ rebuild with both:

1. a physically validated epithelial/mucus retention or adhesion mechanism shared with F2b (replacing unsupported deep-surface sensitivity bounds); and
2. an explicit local crowding/space-dependent division or mortality feedback, or an equivalently validated strong nutrient-feedback mechanism, producing stable K below packing while preserving low-knot survival.

That rebuilt mechanism must then be recalibrated and validated on the exact unchanged five-knot/four-midpoint `PatchTableV2` schema.

## Appendix: generated cell-level evidence

## Screen summary

| Candidate | Cells | PopStop | Horizon | Stationary | Packing warn | Pass cells | INV-A2 | Main failure modes |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `ACC20` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `M0_mandatory_only` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `MD_DEFAULT` | 6 | 1 | 1 | 0 | 0 | 0 | 0 viol / 7 uneval | population_stop:1, startup_or_output_error:4, subcritical_final_population:1 |
| `RT2H` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS10F30_ACC20` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS10F30_RT2H` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS10_F10` | 2 | 0 | 2 | 0 | 0 | 0 | 0 viol / 1 uneval | positive_terminal_growth:1, subcritical_final_population:1 |
| `SS10_F20` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | positive_terminal_growth:1 |
| `SS10_F25` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS10_F30` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS10_F35` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS15F10_ACC19` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | subcritical_terminal_window_mean:1 |
| `SS15F10_ACC20` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | subcritical_terminal_window_mean:1 |
| `SS15F10_ACC21` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | subcritical_terminal_window_mean:1 |
| `SS15F25_ACC20` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS15_F10` | 2 | 0 | 2 | 0 | 0 | 0 | 1 viol / 1 uneval | subcritical_final_population:1, subcritical_terminal_window_mean:1 |
| `SS15_F20` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | negative_terminal_decay:1 |
| `SS15_F25` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS15_F35` | 1 | 1 | 0 | 0 | 0 | 0 | 0 viol / 2 uneval | population_stop:1 |
| `SS30F10_ACC19` | 6 | 0 | 2 | 2 | 0 | 2 | 1 viol / 7 uneval | pass:2, startup_or_output_error:4 |
| `SS30F10_ACC20` | 5 | 0 | 1 | 1 | 0 | 1 | 0 viol / 8 uneval | pass:1, startup_or_output_error:4 |
| `SS30F10_AI` | 6 | 0 | 1 | 0 | 0 | 0 | 0 viol / 8 uneval | startup_or_output_error:5, subcritical_final_population:1 |
| `SS30F10_VSINK2X` | 6 | 0 | 2 | 2 | 0 | 0 | 1 viol / 7 uneval | invalid_candidate_physics:2, startup_or_output_error:4 |
| `SS30F10_VSINK4X` | 6 | 0 | 2 | 1 | 0 | 0 | 0 viol / 7 uneval | invalid_candidate_physics:1, positive_terminal_growth:1, startup_or_output_error:4 |
| `SS30_F10` | 6 | 0 | 2 | 2 | 0 | 2 | 1 viol / 7 uneval | pass:2, startup_or_output_error:4 |
| `SS30_F30` | 1 | 0 | 1 | 0 | 0 | 0 | 0 viol / 2 uneval | subcritical_final_population:1 |

## Cell-level screen evidence

| Candidate | Stratum | Regime | s | Seed | N0->N1->Nf | Cause | K_micro/mm2 | dlnN/dt /h | shed /s | z_um/crypt | Failure |
|---|---|---|---:|---:|---|---|---:|---:|---:|---|---|
| `M0_mandatory_only` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 60.000/1 | population_stop |
| `SS10_F25` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 3.259/1 | population_stop |
| `SS10_F30` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 47.027/0 | population_stop |
| `SS10_F35` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | 22.182 | -0.150 | 3.003e-05 | 4.989/1 | population_stop |
| `SS15_F25` | Crypt | anoxic | 0.25 | 20262001 | 40->33->1 | population_stop | 22.179 | -0.161 | 3.224e-05 | 56.159/0 | population_stop |
| `SS15_F35` | Crypt | anoxic | 0.25 | 20262001 | 40->33->1 | population_stop | 85.750 | -0.408 | 6.118e-05 | 17.225/0 | population_stop |
| `SS15_F10` | Crypt | anoxic | 0.25 | 20262001 | 40->33->21 | horizon_reached | 221.761 | 0.008 | 2.088e-05 | 8.711/11 | subcritical_terminal_window_mean |
| `SS30_F10` | Crypt | anoxic | 0.25 | 20262001 | 40->34->31 | horizon_reached | 339.551 | -0.010 | 2.272e-05 | 12.554/11 | pass |
| `SS30_F30` | Crypt | anoxic | 0.25 | 20262001 | 40->33->3 | horizon_reached | 42.536 | -0.048 | 3.628e-05 | 22.213/1 | subcritical_final_population |
| `RT2H` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 36.553/0 | population_stop |
| `SS10F30_RT2H` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 18.117/0 | population_stop |
| `ACC20` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 60.000/1 | population_stop |
| `SS10F30_ACC20` | Crypt | anoxic | 0.25 | 20262001 | 40->32->1 | population_stop | - | - | - | 47.027/0 | population_stop |
| `SS15F25_ACC20` | Crypt | anoxic | 0.25 | 20262001 | 40->33->1 | population_stop | 22.179 | -0.161 | 3.224e-05 | 56.159/0 | population_stop |
| `SS10_F10` | Crypt | anoxic | 0.25 | 20262001 | 40->32->12 | horizon_reached | 121.391 | -0.026 | 2.966e-05 | 11.324/3 | subcritical_final_population |
| `SS10_F10` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->15 | horizon_reached | 161.496 | 0.052 | 1.593e-05 | 5.707/0 | positive_terminal_growth |
| `SS15_F10` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->11 | horizon_reached | 121.791 | 0.033 | 2.112e-05 | 9.523/0 | subcritical_final_population |
| `SS30_F10` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->27 | horizon_reached | 293.598 | 0.020 | 2.628e-05 | 11.311/0 | pass |
| `SS10_F20` | Crypt | anoxic | 0.25 | 20262001 | 40->32->7 | horizon_reached | 52.385 | 0.093 | 0.000 | 10.800/3 | positive_terminal_growth |
| `SS15_F20` | Crypt | anoxic | 0.25 | 20262001 | 40->33->7 | horizon_reached | 99.077 | -0.075 | 3.115e-05 | 21.549/2 | negative_terminal_decay |
| `SS15F10_ACC21` | Crypt | anoxic | 0.25 | 20262001 | 40->33->21 | horizon_reached | 221.761 | 0.008 | 2.088e-05 | 8.711/11 | subcritical_terminal_window_mean |
| `SS15F10_ACC20` | Crypt | anoxic | 0.25 | 20262001 | 40->33->21 | horizon_reached | 221.761 | 0.008 | 2.088e-05 | 8.711/11 | subcritical_terminal_window_mean |
| `SS15F10_ACC19` | Crypt | anoxic | 0.25 | 20262001 | 40->33->21 | horizon_reached | 221.761 | 0.008 | 2.088e-05 | 8.711/11 | subcritical_terminal_window_mean |
| `SS30F10_ACC20` | Crypt | anoxic | 0.25 | 20262001 | 40->34->31 | horizon_reached | 339.551 | -0.010 | 2.272e-05 | 12.554/11 | pass |
| `SS30_F10` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 8.495/53 | startup_or_output_error |
| `SS30_F10` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 9.711/1102 | startup_or_output_error |
| `SS30_F10` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 23.092/0 | startup_or_output_error |
| `SS30_F10` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 28.709/0 | startup_or_output_error |
| `SS30F10_ACC20` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 11.088/58 | startup_or_output_error |
| `SS30F10_ACC20` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 14.628/512 | startup_or_output_error |
| `SS30F10_ACC20` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 12.743/0 | startup_or_output_error |
| `SS30F10_ACC20` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 30.743/0 | startup_or_output_error |
| `SS30F10_ACC19` | Crypt | anoxic | 0.25 | 20262001 | 40->34->31 | horizon_reached | 339.551 | -0.010 | 2.272e-05 | 12.554/11 | pass |
| `SS30F10_ACC19` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->27 | horizon_reached | 293.598 | 0.020 | 2.628e-05 | 11.311/0 | pass |
| `SS30F10_ACC19` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 8.292/50 | startup_or_output_error |
| `SS30F10_ACC19` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 13.988/555 | startup_or_output_error |
| `SS30F10_ACC19` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 38.060/0 | startup_or_output_error |
| `SS30F10_ACC19` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 14.895/0 | startup_or_output_error |
| `SS30F10_AI` | Crypt | anoxic | 0.25 | 20262001 | 40->34->12 | horizon_reached | 148.538 | -0.037 | 3.117e-05 | 8.415/3 | subcritical_final_population |
| `SS30F10_AI` | ExposedDistal | anoxic | 0.25 | 20262001 | None->None->None | startup_error | - | - | - | 8.046/0 | startup_or_output_error |
| `SS30F10_AI` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 13.018/63 | startup_or_output_error |
| `SS30F10_AI` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 8.658/15 | startup_or_output_error |
| `SS30F10_AI` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 15.880/0 | startup_or_output_error |
| `SS30F10_AI` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 25.640/0 | startup_or_output_error |
| `MD_DEFAULT` | Crypt | anoxic | 0.25 | 20262001 | 40->39->1 | population_stop | 22.093 | -0.489 | 9.861e-05 | 13.042/0 | population_stop |
| `MD_DEFAULT` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->40->4 | horizon_reached | 41.705 | 0.000 | 2.467e-05 | 4.506/0 | subcritical_final_population |
| `MD_DEFAULT` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 26.855/29 | startup_or_output_error |
| `MD_DEFAULT` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 24.127/17 | startup_or_output_error |
| `MD_DEFAULT` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 60.452/0 | startup_or_output_error |
| `MD_DEFAULT` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 73.832/0 | startup_or_output_error |
| `SS30F10_VSINK2X` | Crypt | anoxic | 0.25 | 20262001 | 40->34->37 | horizon_reached | 359.711 | 0.009 | 1.859e-05 | 12.521/14 | invalid_candidate_physics |
| `SS30F10_VSINK2X` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->29 | horizon_reached | 328.132 | 0.018 | 2.352e-05 | 13.643/0 | invalid_candidate_physics |
| `SS30F10_VSINK2X` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 11.856/64 | startup_or_output_error |
| `SS30F10_VSINK2X` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 16.227/229 | startup_or_output_error |
| `SS30F10_VSINK2X` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 24.895/0 | startup_or_output_error |
| `SS30F10_VSINK2X` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 29.696/0 | startup_or_output_error |
| `SS30F10_VSINK4X` | Crypt | anoxic | 0.25 | 20262001 | 40->34->36 | horizon_reached | 358.972 | 0.005 | 2.006e-05 | 10.879/12 | invalid_candidate_physics |
| `SS30F10_VSINK4X` | ExposedDistal | anoxic | 0.25 | 20262001 | 40->39->42 | horizon_reached | 433.395 | 0.056 | 1.662e-05 | 17.611/0 | positive_terminal_growth |
| `SS30F10_VSINK4X` | Crypt | anoxic | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 11.299/71 | startup_or_output_error |
| `SS30F10_VSINK4X` | Crypt | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 6.392/26 | startup_or_output_error |
| `SS30F10_VSINK4X` | ExposedProximal | healthy_dtn | 1.0 | 20262001 | None->None->None | startup_error | - | - | - | 12.997/0 | startup_or_output_error |
| `SS30F10_VSINK4X` | ExposedDistal | healthy_dtn | 4.0 | 20262001 | None->None->None | startup_error | - | - | - | 22.702/0 | startup_or_output_error |

## Static binary/schema contract audits

- `adhesion_is_pairwise_not_surface_anchor`: `True`
- `f2b_live_config_copies_top_level`: `True`
- `f2b_live_disables_immigration`: `True`
- `loader_exact_arrays_present`: `True`
- `loader_midpoint_knots`: `[0.35, 0.71, 1.41, 2.83]`
- `loader_supply_knots`: `[0.25, 0.5, 1.0, 2.0, 4.0]`
- `mucin_drag_requires_mucin_species`: `True`
- `mucin_enabled_forces_dynamic_mucin`: `True`

Packing warning threshold used for triage: `6.500e+04` cells/mm². This is a transparent screen heuristic, not a recalibrated production constant.
