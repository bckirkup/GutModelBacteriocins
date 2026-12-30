# Crypt-capacity / mucus-motility diagnostic pre-registration

Date: 2026-12-29
Status: pre-registered before candidate launch
Scope: diagnostic only — no L2/L3/L4 confirmation, no release-image promotion, and no production Wave F2a/F2b/F2c launch.

## Scientific question

After the unconditional crypt carrying-capacity/confinement fix, can one stratum-uniform Layer-1 physics parameterization produce positive Exposed-minus-Crypt `INV-A2` margins and a non-flat supply response across `s ∈ {0.25, 0.5, 4.0}` in both `anoxic` and `tissue_robin_healthy_dtn`, without giving up the post-motility-fix gains in variance, equilibration, population floor, packing, and O2/mass closure?

## Physics rationale and diagnostic bounds

The baseline `motility.swim_speed = 7.76e-6 m/s` is numerically the mean E. coli speed reported in mucus without exogenous lipids by Carlson et al. (2018, PLoS ONE, DOI `10.1371/journal.pone.0209151`; Results text around Fig. 3). The same paper reports a reduction to `5.63 µm/s` in fed-state medium. Thus `7.76 µm/s` is not treated here as a water-only value.

The strong-damping diagnostic uses `0.776 µm/s` as an effective-exploration sensitivity bound, not as a sourced instantaneous swimming-speed constant. Baillou's 2023 Sorbonne thesis reports that E. coli explores intestinal mucus approximately ten-fold more slowly than water and becomes transiently blocked; that is an exploration/trapping measurement (thesis abstract), not a direct calibration of mean instantaneous flagellar speed. Because effective diffusivity scales nonlinearly with speed, persistence, and trapping, the scan brackets undamped homogeneous swimming against this strong effective bound rather than adopting either endpoint as literature truth.

Surface sensing is a separate existing hook implemented relative to the lower epithelial boundary (`z - lo_z`): depth `30 µm`, floor `0.10`. This is deliberately a sensitivity bound informed by surface-confinement/trapping phenomenology, not an endorsed physiological coefficient. The two factors are crossed so the scan can distinguish direct effective-speed damping from near-epithelial retention and their interaction.

`mucin_drag` is not included in this first scan because enabling the current mucin species forces dynamic mucin coupling and therefore changes the endogenous carbon-liberation pathway as well as motility. Including it would confound motility damping with nutrient-source physics. It remains a follow-up candidate if direct speed/surface hooks cannot identify a passing regime.

## Scan design

All arms use the fixed post-PR #652 isotropic 3D motility implementation plus the new unconditional crypt-capacity/confinement fix. All parameterizations are stratum-uniform; there are no per-stratum hidden overrides.

Factors:

| Factor | Values |
|---|---|
| Motility | `SPD100_SURF0`, `SPD010_SURF0`, `SPD100_SURF30F10`, `SPD010_SURF30F10` |
| `c_site` | `1.0e13`, `1.7e13` sites/m³ |
| `theta_arrest` | `0.015`, `0.045` |
| Stratum | `Crypt`, `ExposedDistal`, `ExposedProximal` |
| Oxygen regime | `anoxic`, `tissue_robin_healthy_dtn` |
| Supply | `0.25`, `0.5`, `4.0` |
| Scientific seeds | `20262401..20262405` |

Totals: `4 × 2 × 2 × 3 × 2 × 3 × 5 = 1440` diagnostic arms, partitioned into 10 Batch arrays of at most 150 arms. Arm ordering cycles motility/coefficient combinations inside each supply/regime/stratum/seed block, so every 150-arm array is a balanced cross-section of all 16 physics combinations rather than a single-factor slice. Each arm runs 52 h simulated time with the primary evaluation horizon at 48 h and auxiliary windows at 24/36/48 h. AWS arms use 1 MPI rank and `OMP_NUM_THREADS=1` on the dedicated `c6i.large` CPU-Spot queue.

Operational canary: 20 disjoint seeds `20262501..20262520` at the most retentive corner (`SPD010_SURF30F10`, `c_site=1.7e13`, `theta=0.045`, `Crypt`, healthy oxygen, `s=0.25`). The canary validates image/Batch/artifact/closure execution only; it is not scientific evidence for or against a plateau.

## Pre-registered diagnostic screen gates

A combination is a diagnostic pass only when all of the following hold under that one stratum-uniform parameterization:

1. **Hard gates and stationarity:** in every one of the 18 stratum/regime/supply cells, all 5 replicate arms pass the amended hard gates and the seed-slope CI95 lies inside `[-0.05, +0.05] h⁻¹` over the terminal 6 h ending at 48 h.
2. **INV-A2:** for both `ExposedDistal-Crypt` and `ExposedProximal-Crypt`, in every oxygen/supply context (12 comparisons total), the paired seed mean difference in terminal `K_micro` has CI95 lower bound `> 0`.
3. **Supply dynamic range:** paired-seed `K(4.0)/K(0.25)` mean ratio is at least `1.5` in `ExposedDistal` and `ExposedProximal` in each oxygen regime. This is a diagnostic responsiveness screen, not a claim that supply response should be linear.
4. **Variance:** each cell's between-seed `K_micro` CV is at most `0.25`.
5. **Packing/closure/population floor/crypt capacity:** enforced per arm by the amended hard gates plus `max(n_in_crypt) <= crypt_carrying_capacity` (`50`), including `K_micro <= 6.5e4 cells/mm²`, final/terminal populations above the floor, zero population-stop/immigration, strict-zero reaction clipping, and positive terminal O2 where required.

No post-hoc gate relaxation is permitted. If no combination passes, the readout must recommend a further mechanistic refinement rather than selecting a near miss. If at least one combination passes, the readout may recommend that exact regime for a separately pre-registered L1/L2/L3/L4 verification campaign, but this diagnostic itself does not confirm or promote it.

## Prohibitions carried forward

- No modification or retagging of immutable archival `release-v2.0.0` (`sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`).
- No hard population cap, forced mortality, immigration, acid inhibition, per-stratum coefficient overrides, arbitrary nutrient-boundary rescaling, or legacy broken-physics toggles.
- Locked Wave F2/PatchTableV2 contracts remain unchanged: 3 strata × 4 canonical matched-DtN oxygen regimes, 5 primary supply knots, `yield_carbon=3.18`, `acid_inhibition_enabled=false`, `grid_dx=4.0e-6 m`, and `bio_dt=60 s`.
