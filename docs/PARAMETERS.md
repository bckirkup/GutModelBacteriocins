# Parameter Reference

All configurable parameters for the GutIBM simulation, with defaults and biological justification.

For **batch runner** manifests (multi-run sweeps), see [BATCH_RUNNER.md](BATCH_RUNNER.md).

---

## Time Control

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `total_time` | 86400 | s | Simulation duration (24 h) |
| `bio_dt` | 60 | s | Biological timestep |
| `output_interval` | 3600 | s | Console progress + in-memory lineage snapshot interval (not HDF5) |
| `seed` | 42 | — | Random number generator seed |
| `dysbiosis_threshold` | 1e8 | cells/mL | Spec 5 §4 bloom boundary: with the sampling controls below, halt only after a persistent above-boundary rise whose net window trend is positive and whose increment means do not decelerate. See [OPERATING_ENVELOPE.md](OPERATING_ENVELOPE.md). `0` disables the check |
| `dysbiosis_sampling_interval` | 300 | s | Simulated-time interval between global-density samples for the bloom guardrail |
| `dysbiosis_sample_count` | 7 | samples | Consecutive samples required: 7 samples span 30 minutes from first to last; all must be above the boundary, the net rise must be positive, and the mean increment in the second half must be at least the first half (both positive) |

**Guidance:** `bio_dt` should be ≤ 60 s for accurate growth dynamics. Larger values speed up simulation but may miss fast-timescale events (SOS induction, toxin killing).

### Adaptive Timestep

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `adaptive_dt_enabled` | false | — | Enable CFL-like adaptive timestep |
| `dt_min` | 1 | s | Minimum allowed timestep |
| `dt_max` | 300 | s | Maximum allowed timestep |
| `dt_safety` | 0.8 | — | Safety factor applied after constraint computation |
| `dt_growth_limit` | 0.1 | — | Maximum mu × dt product allowed |

When `adaptive_dt_enabled = true`, the simulation replaces the fixed `bio_dt` loop with a `while (time < total_time)` loop that recomputes `dt` each step based on three constraints:

1. **Growth rate**: `dt ≤ dt_growth_limit / max(|mu_realized|)` — prevents large fractional biomass changes per step.
2. **SOS cascade**: `dt ≤ 10 s` when >5 SOS-induced agents; `dt ≤ 2 s` when >20 — resolves lysis burst dynamics.
3. **Agent density**: `dt ≤ 10 s` when density exceeds 10^15 /m^3 — avoids numerical overlap in crowded regions.

After constraint evaluation, `dt` is multiplied by `dt_safety` and clamped to `[dt_min, dt_max]`.

When disabled (`adaptive_dt_enabled = false`), the fixed `bio_dt` is used as before.

## Initial population

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `initial_population.placement` | `legacy` | — | `legacy` preserves the historical `[domain.lo.z, 0.5 * domain.hi.z]` founder band; `z_slab` uses explicit bounds; `anatomic` uses anatomy-derived truncated-exponential depth |
| `initial_population.z_min`, `initial_population.z_max` | — | m | Inclusive lower and exclusive upper bounds for the founder `z_slab`; both must lie inside the domain and `z_min < z_max` |
| `initial_population.anatomic_exclusion_floor` | 20e-6 | m | Hard minimum founder depth for `anatomic`; no founder is placed below the epithelial exclusion zone |
| `initial_population.anatomic_exponential_scale` | 40e-6 | m | Exponential depth scale above the exclusion floor for `anatomic`; must be positive |
| `initial_population.anatomic_outer_extent` | 150e-6 | m | Exclusive outer truncation for `anatomic`; draws at or above this depth are rejected and resampled, and the extent must exceed the exclusion floor |

The placement policy is scenario-wide and applies to every entry in
`initial_strains`. With the default `legacy` policy, founder placement remains
derived from the domain height for backward compatibility. Use `z_slab` when
changing `domain_z` without moving founders, for example to keep them in the
mucus layer while extending the lumen. Use `anatomic` to apply the hard 20 µm
epithelial exclusion, a 40 µm exponential depth distribution, and 150 µm
outer truncation. The latter two values describe anatomy reported by
Swidsinski FISH observations and Duncan/Mondragón-Palomino outer-mucus
enrichment; they are not fitted to simulation trajectories. Anatomic founders
never enter crypts because healthy FISH observations constrain crypt absence.
x and y remain uniform. Immigration has separate placement handling and is not
changed by this policy.

## Immigration

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `immigration.enabled` | false | — | Enable propagule injection |
| `immigration.count` | 1 | cells/event | Cells injected per event |
| `immigration.strain_index` | 0 | index | Entry in `initial_strains` used to construct immigrants |
| `immigration.placement` | `uniform` | — | `uniform`, `at_distance`, or `z_slab` |
| `immigration.distance` | 0 | m | Target nearest-biomass/centroid distance |
| `immigration.distance_tolerance` | 0 | m | Maximum placement error |
| `immigration.distance_reference` | `nearest_agent` | — | Nearest live cell or global centroid |
| `immigration.z_min`, `immigration.z_max` | 0 | m | Bounds for `z_slab` placement |
| `immigration.schedule` | `pulse` | — | One pulse or Poisson `continuous` schedule |
| `immigration.step` | 0 | relative step | Pulse step relative to run start |
| `immigration.rate` | 0 | events/s | Continuous event rate |

`at_distance` proposes positions on shells around sampled live-biomass
anchors, then verifies each proposal using the true global minimum-image
distance to the nearest live, pre-existing agent. The centroid convention
anchors on the global centroid and is intended only for a single compact
cluster; it is not min-image-corrected across periodic wraps. If no proposal
meets `distance_tolerance` after the retry, the cell is skipped with a rank-0
warning rather than placed at the wrong distance.

---

## Domain

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `domain.lo` | {0,0,0} | m | Lower corner |
| `domain.hi` | {1e-3, 1e-3, 100e-6} | m | Upper corner (1mm × 1mm × 100um) |
| `domain.grid_dx` | 2e-6 | m | Fine chemistry grid spacing |
| `domain.chemistry_stride.x/y/z` | 1 | — | Integer chemistry-cell coarsening per axis; x/y probe lateral microgradient sensitivity while z remains fine for epithelial O2/mucin stratification |
| `domain.grid_halo_width` | 1 | cells | Slab-chemistry halo width; must cover `ceil(domain.ghost_width / domain.grid_dx)` and is not a tuning knob |
| `domain.hash_cell_size` | 10e-6 | m | Spatial hash bucket size |
| `domain.periodic` | {true, true, false} | — | Periodicity per axis |
| `domain.mpi_decomp_axis` | 0 | — | Axis for 1D slab decomposition (0=x) |
| `domain.ghost_width` | 10e-6 | m | Ghost layer thickness for cross-rank neighbor queries |

**Biological context:** The domain represents a patch of colonic mucus layer. x,y are periodic (infinite mucosa plane). z spans from epithelium (z=0) to luminal surface (z=h).

**MPI decomposition:** The domain is partitioned into cell-aligned slabs along `mpi_decomp_axis` (default: x, the distal flow direction). Each rank owns a contiguous half-open range of grid cells; physical slab widths can differ by at most one cell. `ghost_width` should be ≥ `hash_cell_size` to ensure correct neighbor queries across slab boundaries.

For `chemistry.decomposition=slab`, `domain.grid_halo_width` is the number of chemistry cells retained around each owned slab. It must be large enough to cover the physical `domain.ghost_width` at the chemistry spacing; configure it from those two values rather than treating it as a numerical tuning parameter.

---

## Advection

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `advection.radial_turnover` | 5400 | s | Mucus radial turnover (1.5 h) |
| `advection.mucus_thickness` | 100e-6 | m | Mucus layer depth |
| `washout.trap` | `emergent` | — | `emergent` removes only at the luminal boundary; `imposed` retains the explicit `mu_realized < washout_rate(z)` comparison variant |
| `advection.distal_transit_time` | 43200 | s | Peristaltic transit (12 h) |
| `advection.distal_length` | 1e-3 | m | Domain length for transit calc |
| `advection.profile_alpha` | 1.5 | — | Flow profile exponent |

**Velocity profile:** `v(z) = v_max * (z/h)^alpha`

- `alpha = 1.0`: linear shear (Couette-like)
- `alpha = 1.5`: intermediate (default)
- `alpha = 2.0`: parabolic (Poiseuille-like)

Taylor-Aris dispersion is not included; see the decision and measurements in
the Taylor-Aris entry of `docs/EXTERNAL_AUDIT_2026-08.md`.

### Peristaltic Mixing (VADI §77)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `advection.peristaltic_enabled` | false | — | Enable oscillatory flow modulation |
| `advection.peristaltic_period` | 20 | s | Slow-wave period (colonic: 15–30 s) |
| `advection.peristaltic_amplitude` | 0.5 | — | ±50% modulation of flow velocity |
| `advection.peristaltic_wavelength` | 0.0 | m | 0 = uniform, >0 = propagating contractile wave |

**Modulation:** When enabled, both radial and distal velocities are multiplied by:
```
peristaltic_factor = 1 + amplitude * sin(2π t/period − 2π x/wavelength)
```
With `wavelength = 0`, the spatial phase offset is omitted (uniform oscillation everywhere).

---

## Crypt Refugia

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `advection.crypts_enabled` | false | — | Enable crypt zero-flow zones |
| `advection.crypt_depth` | 10e-6 | m | Depth of crypt zone below epithelium (z < lo_z + depth) |
| `advection.crypt_exit_rate` | 1e-4 | 1/s | Per-second probability of agent exiting crypt |
| `advection.crypt_entry_rate` | 5e-5 | 1/s | Per-second probability of agent entering crypt |
| `advection.crypt_carrying_capacity` | 50 | — | Maximum agents in crypt region |

**Biological context:** Intestinal crypts and the firmly adherent inner mucus layer provide physical refugia where advective flow is effectively zero (γ_flow ≈ 0). Agents in this zone bypass the Washout Trap criterion (μ_realized < γ_flow), enabling colonization persistence even under metabolic stress (VADI §80, §98–99).

**Config file keys:** `crypts_enabled`, `crypt_depth`, `crypt_exit_rate`, `crypt_entry_rate`, `crypt_carrying_capacity`.

---

## Chemical Species – z-Dependent Gradient

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `ChemicalSpec.z_gradient_enabled` | false (true for carbon) | — | Enable exponential z-decay from epithelium |
| `ChemicalSpec.z_gradient_lambda` | 25e-6 | m | Characteristic decay length |
| `carbon_z_gradient` | true | — | Config file key for carbon gradient |
| `carbon_z_lambda` | 25e-6 | m | Config file key for carbon decay length |
| `carbon.boundary_conc` / `carbon_boundary_conc` | 5e-3 | mol/m³ | Epithelial carbon concentration; also sets the z-gradient reference amplitude by default |
| `carbon.initial_conc` / `carbon_initial_conc` | follows `carbon.boundary_conc` | mol/m³ | Optional explicit initial carbon concentration; also the initial bulk value in chemostat mode |
| `carbon.z_amplitude` / `carbon_z_amplitude` | unset (follows `carbon.boundary_conc`) | mol/m³ | Optional explicit z-gradient reference amplitude override; leaves the epithelial boundary concentration unchanged |
| `carbon.epithelial_boundary` / `carbon_epithelial_boundary` | `dirichlet` | — | Epithelial z=0 mode: fixed concentration, Robin delivery, or fixed flux |
| `carbon.epithelial_transfer_coeff` / `carbon_epithelial_transfer_coeff` | 0 | m/s | Robin mass-transfer coefficient `k` |
| `carbon.epithelial_flux` / `carbon_epithelial_flux` | 0 | mol/m²/s | Fixed epithelial delivery flux `J` |
| `uptake_limit` / `metabolism.uptake_limit` | `none` | — | Agent-side uptake limitation model: `none` (unfunded growth, default), `delivery` (prescribed mass integrated in implicit diffusion with positivity rationing; growth funded from realized removal), `sherwood` (per-agent diffusive delivery cap using the configured delivery concentration), or `voxel` (diagnostic-only voxel-content cap, not biology) |
| `delivery_far_field_radius` / `metabolism.delivery_far_field_radius` | `1.0e-5` | m | Shared delivery neighborhood radius, defaulting to a 10 µm physical support for both the volume-weighted Sherwood concentration read and prescribed delivery deposition. A single-cell depletion at 10 µm is approximately 0.008% of far-field concentration, so this radius is not doing biological work. Supports clipped by nonperiodic z boundaries are renormalized over included cells. Positive values are refused with slab chemistry; slab configurations must explicitly set this key to `0.0` to opt into the grid-dependent single-voxel model. |

When delivery-mode prescribed sinks would make an owned concentration
negative, rationing first acts locally: for up to four retries, prescribed
mass is halved in the physical `delivery_far_field_radius` neighbourhood of
every negative owned cell. The neighbourhood uses the delivery support
geometry (periodic x/y and clipped z), rather than a voxel-count radius. If more
than one quarter of owned cells are negative, the local pass is skipped
because dilation of a domain-wide deficit
covers the domain and would reproduce global rationing at higher cost. If the
local pass cannot change any affected prescribed value or does not restore
positivity, a uniform global factor is used only as a final guarantee. Its
largest feasible value is found by 12 bisection iterations and applied
uniformly. Feasibility decisions are collective under MPI.

`delivery_reduction` is the original owned prescribed mass minus the final
owned prescribed mass. Retry events include both local and bisection solves.
The emitted rationing factor is the minimum factor among owned cells in the
interval, not a mean. If non-delivery sources remain negative at global factor
zero, the run continues, emits a diagnostic, and increments the infeasible
counter. In replicated chemistry, delivery reduction is combined with
`MPI_MAX` because every rank holds the same global field; in slab chemistry,
owned-cell reductions use `MPI_SUM`. Collective retry and infeasible counters
use `MPI_MAX`, while rationing factors use `MPI_MIN`. These delivery counters
are reduced once per chemistry step.

This default changes shipped delivery-mode behavior: prescribed mass is now
deposited over a 10 µm support unless radius zero is selected explicitly.
Settled population-scale measurements (80 founders, ROS off, six hours) found
support-on final populations of 201/207/204 at 2/4/6 µm, with funded oxygen
fraction 0.988 at all three resolutions. The corresponding support-off values
were final populations 76/123/171 and funded fractions 0.620/0.901/0.948.
Previously reported supply-limited carrying capacities, including the carbon
ladder in #314, were measured under single-voxel deposition and move under
this default.

**Profile:** `C(z) = C_max * exp(-z_rel / lambda)` where `z_rel` is the distance from the epithelium (z=0).

**Biological basis:** Mucin-derived monosaccharides are liberated primarily at the epithelial surface where host goblet cells secrete mucin glycoproteins. The anaerobic background degrades mucin locally, so the concentration of free monosaccharides is highest near z=0 and decays exponentially into the lumen. A characteristic length of ~25 μm places most carbon within the inner mucus layer.

### Nutrient Diffusion (Spec 7)

Nutrients and small molecules use backward-Euler directional splitting in `ChemicalField::apply_diffusion`. Each x/y line is solved with periodic boundaries and the luminal z face has zero flux. The epithelial z=0 face defaults to fixed concentration (`dirichlet`); `robin` uses `J = k(C_epi - c0)` and `flux` uses a fixed `J`, with the bottom cell included as an unknown in both delivery modes. The solve is L-stable and concentrations are clamped nonnegative, so it runs once per biological timestep without explicit CFL substeps. Boundary exchange is recorded after the solve in mol. `z_gradient_enabled` is incompatible with Robin and flux modes because its pinned reference profile assumes a Dirichlet boundary.

| Species | Effective configuration | Diffusion enabled |
|---------|-------------------------|-------------------|
| Carbon | `D_free = 5e-10 m²/s` | yes |
| Iron | `D_free = 7e-10 m²/s` | yes |
| Corrinoid (B12) | `D_free = 5e-10 m²/s` | yes |
| Oxygen | `oxygen.D_free` (default `2.1e-9 m²/s`) | when oxygen is enabled |
| Acetate | `acetate.D_free` (default `1.2e-9 m²/s`) | yes |
| Ethanolamine | `D_free = 1e-9 m²/s` | yes |
| Siderophore | `siderophore.D_free` (default `1e-10 m²/s`) | when siderophore is enabled |
| Mucin | immobile polymer field | no |
| Bacteriocins | analytical QSSA Green's functions | no grid diffusion |

`ChemicalSpec.diffusion_enabled` is currently a programmatic species property rather than an input-file key. Reactions from rank-local agents are summed with `MPI_Allreduce` before the shared VBF coupling and diffusion solve. CUDA builds can execute the standard directional diffusion path on device; the host path is still used automatically for solver features without device coverage, including luminal Robin boundaries and the stiff-sink coupled oxygen solver. Concentration residency and host/device parity are covered by the `gpu_diffusion`, `gpu_chemical_field`, and residency-audit CTest targets.

When oxygen delivery and a stiff VBF sink are active, the oxygen z solve couples diffusion, epithelial boundary exchange, VBF sink, and implicit first-order agent demand in one nonnegative column solve instead of splitting those sinks across directional passes. This is an automatic solver path, not a user-facing mode; it preserves the legacy solver outside its activation envelope. See [`MULTISCALE_REDESIGN_TRACKS.md`](MULTISCALE_REDESIGN_TRACKS.md).

---

## Nutrient Cycle (Spec 6)

Spec 6 makes the **metabolism Fix the single canonical site for per-agent
nutrient uptake**, resolving a double-count in which carbon/iron/B12 were
consumed both by `FixMetabolism::grow_agent` (yield-based, `reac -= d_biomass *
yield_X / (cell_vol * dt)`) and again by `QSSASolver::solve_nutrient_depletion`
(stoichiometry-based). The QSSA carbon/iron/B12 terms and the GPU
`nutrient_depletion_kernel` have been removed; `solve_nutrient_depletion` now
applies **only** aerobic O₂ respiration (which has no counterpart in the
metabolism Fix).

| Nutrient | Uptake site | Field behavior |
|----------|-------------|----------------|
| Carbon | metabolism Fix (`yield_carbon`) | Sourced by VBF mucin liberation, bounded by the VBF Monod carbon sink (now active by default, ~1 mM equilibrium) |
| Iron | metabolism Fix (`yield_iron`) + siderophore coupling | VBF first-order sink; Fur-regulated receptor uptake |
| O₂ | `solve_nutrient_depletion` — Pirt respiration `(q_consumption × μ_realized + q_maintenance) / cell_vol` | Supplied at the epithelial boundary; per-agent respiration (growth-associated **+ density-coupled maintenance**) + first-order VBF background sink |
| Corrinoid (B12) | **not consumed** | Constant field pinned at 1 µM = `1e-3 mol/m³` (see below) |

**Corrinoid (B12) is a constant pool, not a depletable field (Spec 6 §3).** The
B12 species now represents the *total bioavailable corrinoid pool* (~1 µM,
`initial_conc = boundary_conc = 1e-3`), the great majority of which are
non-cobalamin analogs produced by the anaerobic majority at rates far exceeding
E. coli demand. It is neither produced nor consumed in the model, so the field
stays pinned at 1 µM. (This replaces the Spec 5 `vbf_b12_production` source,
which has been removed; `yield_b12` is retained in config for compatibility but
no longer removes corrinoid from the field.)

**Competitive binding & colicin E (Receptor Ligand Parameterization).** BtuB is
both the corrinoid importer and the colicin-E receptor, so ambient corrinoid
competitively blocks colicin E: `apparent_Kd = kd_colicinE_btuB × (1 + [corrinoid] / kd_corrinoid_btuB)`.
With genuine concentration units, the corrinoid field is `1e-3 mol/m³` and
`kd_corrinoid_btuB` is `1e-6 mol/m³`, giving a factor of 1001. Raising the
corrinoid field from 1 nM to 1 µM increases this competitive factor
by ~1000×, making colicin E markedly less potent — the single most consequential
downstream effect of the nutrient-cycle rework. `kd_corrinoid_btuB`
(alias of `kd_b12_btuB`, default `1e-6 mol/m³` = 1 nM) is flagged as the **key unknown**; a
sweep over `{1e-6 … 1e-3}` mol/m³ is recommended future work (out of scope for this
change).

---

## VBF (Viscoelastic Background Field)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `vbf.density` | 1e11 | #/m^3 | Anaerobic background density |
| `vbf.nutrient_sink` | 1e-4 | 1/s | First-order iron uptake rate constant (sink is `-nutrient_sink · [iron]`, concentration-dependent — **not** a zero-order mol/m³/s removal) |
| `vbf.mucin_liberation` | 5e-5 | mol/m^3/s | Peak monosaccharide release (at z=0) |
| `vbf.viscosity` | 0.01 | Pa·s | Effective viscosity (~10× water) |
| `vbf.mucin_z_gradient_enabled` | true | — | z-dependent mucin liberation rate |
| `vbf.mucin_z_gradient_lambda` | 25e-6 | m | Liberation decay length from epithelium |
| `vbf_carbon_sink_vmax` | 5.5e-5 | mol/m³/s | Monod carbon consumption by the anaerobic majority (Spec 5 §1 / Spec 6 §1). Activated by default: set just above the mucin liberation rate (5e-5) so bulk carbon settles to a ~1 mM equilibrium instead of accumulating without bound. `0` restores pre-Spec-6 unbounded accumulation |
| `vbf_carbon_sink_km` | 1e-4 | mol/m³ | Half-saturation for the VBF carbon sink |
| `vbf.agent_carbon_coupling` | 0.0 | mol/s/agent | Additional VBF carbon competition proportional to owned live-agent density; zero preserves the historical sink. For 2 µm cells (8 fL), use demand-anchored values such as 0, 1e-21, 1e-20, and 1e-19 mol/s/agent; values large enough to starve a voxel are expected to trigger the delivery closure gate. |

VBF mechanics is overdamped: agent translation comes from advection and
mechanics displacement, with no inertial velocity channel or carrying-capacity
mechanism.

**Mucin liberation profile:** When `mucin_z_gradient_enabled`, the spatial weight is `z_weight(z) = exp(-z_rel / mucin_z_gradient_lambda)` (otherwise `1.0`). In the static path (`use_dynamic_mucin = false`), the liberation rate is `rate(z) = mucin_liberation * z_weight(z)`. In the dynamic mucin path (`mucin.enabled = true` and `use_dynamic_mucin = true`), the same `z_weight(z)` scales the per-cell maximum degradation rate `vmax(z) = mucin.k_liberation * vbf.density * z_weight(z)` inside the exact implicit backward-Euler Monod depletion step (`vbf::implicit_mucin_liberation`), guaranteeing nonnegative `[mucin]` and exact 1:1 molar conservation between degraded mucin and liberated carbon on both CPU and CUDA GPU.

This ensures the carbon source term fed into the chemical field is strongest near the epithelium and decays toward the lumen, consistent with the chemical concentration gradient.

---

## QSSA Solver

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `qssa.toxin_cutoff` | 200e-6 | m | Green's function evaluation radius for toxins |
| `toxin.lumen_transfer_length` | inf (disabled) | m | Lumen unstirred-layer transfer length; infinity disables the Robin correction and preserves sealed boundaries |
| `toxin.lumen_transfer_basis` | effective | effective/free | Select `D_eff / δ` (default) or `D_free / δ` for the lumen transfer coefficient |
| `qssa.drift_envelope_policy` | `warn` | — | Policy for the wall-normal-flow sealed image-series envelope: `warn`, `error`, `allow`, or `auto` (`auto` dispatches high-`Pe_z` sources above `qssa.peclet_z_threshold` to the hybrid physical sealed kernel) |
| `qssa.peclet_z_threshold` | `0.05` | — | Dimensionless wall-normal Peclet threshold above which `warn`/`error` fire and `auto` selects the physical sealed kernel |
| `qssa.drift_correction` | `false` | — | Globally enable the hybrid Sturm-Liouville / Hankel physical sealed wall-law kernel on CPU and CUDA GPU (see [`NEUMANN_WALL_NORMAL_DRIFT.md`](NEUMANN_WALL_NORMAL_DRIFT.md)) |
| `qssa.low_screening_policy` | `warn` | — | Policy when the low-screening image-series truncation envelope is approached (`warn`, `error`, or `allow`) |
| `image_series_mode` | `corrected` | — | Neumann image-series summation mode: `corrected` (default) or `legacy` (pre-fix 3-shell reference) |
| `image_series_max_shells` | 512 | — | Maximum image shells summed in `corrected` mode (legacy mode maps the unchanged default to 3 shells) |
| `image_series_relative_tolerance` | 1e-10 | — | Relative convergence tolerance for adaptive image-series shell truncation |
| `chemistry.toxin_evaluation` | `grid` | — | Toxin exposure evaluation: `grid` samples each agent's chemistry cell center; `agents` evaluates the same Green's-function superposition at each agent position |
| `chemistry.toxin_lumping` | `per_receptor` | — | Scientific toxin spatial model: `per_receptor` keeps four target-specific fields; `lumped` puts all sources in one field read by every receptor |
| `qssa.nutrient_cutoff` | 50e-6 | m | Cutoff for nutrient depletion zones |
| `qssa.colicin_release_rate` | 1e-18 | mol/s | Burst release per lysed cell |
| `qssa.microcin_secretion` | 1e-20 | mol/s | Continuous secretion rate |

### Barnes-Hut Acceleration

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `qssa.use_fmm` | false | — | Enable FMM octree for far-field aggregation |
| `qssa.fmm_theta` | 0.5 | — | Opening angle parameter (0→exact, 1→fast/approximate) |
| `qssa.fmm_expansion_order` | 2 | — | Multipole order: 1=monopole, 2=dipole+quadrupole, 3=octupole |
| `qssa.fmm_near_cutoff` | unset (`qssa.toxin_cutoff`) | m | Exact near/far partition used only in FMM mode. Leave unset for legacy bit-reproducibility; set below the periodic patch width on small domains so FMM far-field aggregation is actually exercised. This does not shorten the toxin interaction model: interactions outside the near partition are still included through the far-field expansion. |

**Scaling note:** At 10^6 agents, naive O(N × M) evaluation is expensive. With `qssa.use_fmm=false`, `qssa.toxin_cutoff` is a physical truncation: each grid cell receives only sources inside it. With `qssa.use_fmm=true`, the near/far partition is numerical rather than a truncation: nearby sources are evaluated exactly and sources outside it are aggregated via the kernel-independent FMM with Cartesian multipole expansions (M2M, M2L, L2L), giving O(N+M) far-field cost after preprocessing. Leave `qssa.fmm_near_cutoff` unset for legacy bit-reproducibility; set it below the periodic patch width on small campaign domains instead of shortening `qssa.toxin_cutoff`. Do not shrink `qssa.toxin_cutoff` without enabling FMM unless truncating the interaction is an explicit modeling choice. The opening angle `fmm_theta` controls accuracy: smaller values are more accurate but slower. Increase `fmm_expansion_order` for tighter error bounds (~theta^p) without changing theta. Typical values: `fmm_theta` 0.3 (conservative), 0.5 (balanced), 0.7 (fast); `fmm_expansion_order` 2 (default). Legacy un-namespaced spellings (`use_fmm`, `fmm_theta`, `fmm_expansion_order`, `toxin_cutoff`, `nutrient_cutoff`, `colicin_release_rate`, `microcin_secretion`) remain accepted for existing configs; the `qssa.` spellings above are canonical.

`chemistry.toxin_evaluation` is a modelling variant, not a performance toggle.
`grid` is the default and preserves the existing behaviour and fingerprints.
`agents` uses the actual agent position, so it can change killing when a cell is
offset from its chemistry-cell centre. Scheduled grid output is still
materialised in agent mode, but `bacteriocin_max_*` summary values become maxima
over sampled agent positions rather than over every grid cell. GPU execution
currently rejects `agents` mode because sampling remains CPU-only.

`chemistry.toxin_lumping` is also a modelling position, not a performance flag.
`per_receptor` is the default and preserves the existing four-field behaviour:
each toxin threatens an agent through the receptor it targets. `lumped` carries
the superposition of all toxin sources in one `bacteriocin_lumped` field and
lets every receptor read that local burden, while receptor-specific binding
parameters, toxin affinities, and immunity remain unchanged in the killing
calculation. This deliberately asks whether receptor-specific spatial targeting
matters, rather than changing the per-colicin biology. Its modelling cost is
that a colicin to which an agent is immune can contribute to the exposure it
experiences through a different receptor. In lumped mode the four
`bacteriocin_max_*` summary keys remain present and are identical by
construction; grid output contains one bacteriocin dataset.

`chemistry.species_subset` is likewise a modelling position, not a
performance flag. `full` is today's complete species set. `nutrient_only`
removes all bacteriocin fields and turns off bacteriocin/QSSA and receptor
killing, isolating nutrient competition. `carbon_only` retains carbon alone
and turns off toxin/receptor chemistry, oxygen, acetate, ethanolamine, mucin,
siderophore, ferrichrome, quorum sensing, motility taxis terms that read
removed fields, Fur regulation, iron/B12/eut uptake terms, the VBF iron sink,
and dynamic mucin; it asks whether spatial carbon competition alone
reproduces retention and clustering. Setting the VBF iron sink to zero and
disabling dynamic mucin are intentional parts of this modelling position, not
hidden parameter overrides. The chosen subset and exhaustive
disabled-mechanism list are printed in the startup audit line. Required-species
validation is always on: if an enabled mechanism lacks a required species,
initialization throws a `ConfigError` naming the mechanism, species, and
specific configuration key to change. A missing species is not a silent
mechanism disable.

---

## Protease Degradation (Spec 1)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `protease.enabled` | true | — | Apply first-order protease decay to toxin QSSA sources |
| `protease.default_half_life` | 1800 | s | Default colicin half-life when not set on BI cluster |
| `protease.dilution_rate` | 1e-4 | 1/s | Fallback dilution for steady-state microcin decay |

Per-colicin `protease_half_life` is set on each `BICluster` in the plasmid library. Full-length colonic colicins ColE1, ColE2, ColB, and ColIa use the unified `1800 s` operating value; ColM remains `900 s` because it is a smaller 29.5 kDa murein inhibitor rather than a full-length pore-forming colicin; MccV remains `7200 s`. The unified 1800 s full-length-colicin value is a conservative finite-persistence modeling choice motivated by the intestinal-stability discussion in Bosak et al. 2018 (PMC6095899); it is not a claim that Bosak measured a universal molecular half-life for every colicin. Use `plasmid_overrides.<plasmid>.protease_half_life` for sensitivity analysis rather than editing the library.

---

## Oxygen (Spec 1)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `oxygen.enabled` | false | — | Enable oxygen chemical species and aerobic growth boost |
| `oxygen.epithelial_conc` | 55e-6 | mol/m³ | Dirichlet O₂ at epithelium (~0.042 mmHg); under Robin, the tissue-side reservoir concentration |
| `oxygen.epithelial_boundary` / `oxygen_epithelial_boundary` | `dirichlet` | — | Epithelial z=0 mode: fixed concentration, Robin delivery, or fixed flux |
| `oxygen.epithelial_transfer_coeff` / `oxygen_epithelial_transfer_coeff` | 0 | m/s | Robin mass-transfer coefficient `k`; must be positive for Robin. The sourced experiment value is `1.2e-6 m/s`, not a new default |
| `oxygen.epithelial_flux` / `oxygen_epithelial_flux` | 0 | mol/m²/s | Fixed epithelial delivery flux `J` for flux mode |
| `oxygen.z_gradient` / `oxygen_z_gradient` | true | — | Imposed exponential z-profile toggle; must be false for Robin or flux |
| `oxygen.delivery_uptake_enabled` / `oxygen_delivery_uptake_enabled` | false | bool | Route agent O₂ respiration through implicit delivery uptake; requires `metabolism.uptake_limit=delivery` |
| `oxygen.respiration_driver` | `ambient` | — | Fermentation-mode driver: `ambient` preserves concentration-based switching; `funded` uses realized growth-O₂ delivery and requires oxygen delivery uptake with `metabolism.uptake_limit=delivery` |
| `oxygen.ros_driver` | `ambient` | — | SOS ROS driver: `ambient` remains available as an explicit compatibility path but is inert by default because `oxygen.k_ROS` is `0.0`; `funded` uses funded respiratory oxygen flux and requires oxygen delivery uptake with `metabolism.uptake_limit=delivery` |
| `oxygen.D_free` | 2.1e-9 | m²/s | O₂ diffusion coefficient |
| `oxygen.Km` | 1e-6 | mol/m³ | Monod half-saturation for aerobic boost |
| `oxygen.boost_max` | 2.0 | — | Max growth multiplier above fermentation baseline |
| `oxygen.q_consumption` | 1e-14 | mol/cell | Growth-associated agent O₂ consumption (× μ_realized) |
| `oxygen.q_maintenance` | 1e-18 | mol/s/cell | Basal (density-coupled) agent O₂ respiration, applied per living cell regardless of growth so the field tracks agent density |
| `oxygen.vbf_sink` | 1e-3 | 1/s | VBF background O₂ uptake — **first-order** rate constant (`reac −= vbf_sink × [O₂]`), not a zero-order removal |
| `oxygen.k_ROS` | 0.0 | — | Opt-in ambient-path ROS induction coefficient. Its units are uncited; it multiplies ambient oxygen concentration and positive `mu_realized`. The shipped zero disables ambient ROS mortality by default. |
| `oxygen.k_ROS_respiratory` | 0.0 | kg/mol | Funded ROS-induction coefficient for specific respiratory oxygen flux (`respired_oxygen_rate / biomass`); mutually exclusive with `oxygen.k_ROS_funded` and required to be positive if that normalization is selected |
| `oxygen.k_ROS_funded` | 0.0 | mol⁻¹ | Funded ROS-induction coefficient for absolute respiratory oxygen flux (`respired_oxygen_rate`); mutually exclusive with `oxygen.k_ROS_respiratory` and required to be positive if that normalization is selected |

The shipped default `oxygen.k_ROS = 0.0` retires ambient ROS mortality by
default. The coefficient is an uncited term multiplying `[O₂]_ambient` —
oxygen no cell paid for — and `k_ROS = 1e2` accounted for 99.5% of cumulative
SOS hazard and every population loss in the oxygen series (#332). The ambient
code path remains available by setting a positive `oxygen.k_ROS` explicitly.
`oxygen.ros_driver` remains `ambient` and `metabolism.uptake_limit` remains
`none` by default; Route-B device delivery and CUDA delivery prepare/commit
have landed for replicated single-rank runs (PR #343, #490; host-forced
delivery fallback outside that scope, see [`CUDA_DELIVERY_PARITY.md`](CUDA_DELIVERY_PARITY.md)),
while switching the shipped defaults remains an open calibration/benchmark decision.

With `oxygen.ros_driver = funded`, exactly one of
`oxygen.k_ROS_respiratory` and `oxygen.k_ROS_funded` must be positive.
`k_ROS_funded` is the calibration normalization:

```
h = k_ROS_funded × Q_O2_funded_rate
P_lysis = 1 − exp(−k_ROS_funded × Q_O2_per_gen)
```

This is a phenomenological coefficient calibrated to **in-vitro** spontaneous
colicin lysis (1–8% expressing fraction and approximately 0.9% spontaneous
SOS-positive; Mulec et al., Šmid et al., Pennington & Rosenberg 2007), applied
out of domain to gut mucus where no direct per-cell spontaneous lysis
measurement exists. The campaign measurement
`Q_O2_per_gen = 1.63e-14 mol` was obtained on merged main at two founders with
10 µm delivery support and was grid-invariant to 0.4% across 2/4/6 µm.
The corresponding `k_ROS_funded` sweep is `6.2e11`, `1.24e12`, and `3.1e12`
mol⁻¹ for 1%, 2%, and 5% lysis per generation, respectively.

`Q_O2_per_gen` is defined only in the uncrowded regime: it rises to
`2.3e-14 mol` by 20 founders, and the delivery rationing factor halves at 80
founders. Funded oxygen splits approximately 50/50 between growth and
maintenance, so approximately half of `Q_O2_per_gen` is a per-generation
constant while the other half scales with generation time.

The default `oxygen.epithelial_conc = 55e-6 mol/m³` is approximately
`0.042 mmHg` dissolved oxygen, not the approximately `42 mmHg` stated by the
former comment. Choosing `oxygen.epithelial_conc` requires distinguishing two
physical boundary formulations at `z = 0` (validated presets in
`examples/oxygen_boundary_presets/`):

| Formulation | `oxygen.epithelial_boundary` | `oxygen.epithelial_conc` (`mol/m³`) | `oxygen.epithelial_transfer_coeff` (`m/s`) | `oxygen.z_gradient` | Physical Compartment Prior |
|---|---|---:|---:|---|---|
| Apical Dirichlet (human anoxic) | `dirichlet` | `5.5e-5` (`~0.042 mmHg`) | `0` | `false` (PDE) or `true` (imposed) | Post-colonocyte apical mucus base (`< 1 mmHg` steady state) |
| Apical Dirichlet (murine surface) | `dirichlet` | `1.3e-3–6.5e-3` (`1–5 mmHg`) | `0` | `false` | Murine distal colonic surface / crypt oxygenation (Konjar 2021; Albenberg 2014) |
| Tissue-reservoir Robin (homeostatic) | `robin` | `5.0e-2–5.5e-2` (`38–42 mmHg`) | `1.2e-6` | `false` (required) | Vascularized lamina propria coupled across intact mucosal permeability |
| Tissue-reservoir Robin (inflamed) | `robin` | `5.5e-2` (`42 mmHg`) | `3.6e-6` (with lower `oxygen.vbf_sink`) | `false` (required) | Hyperemic / leaky epithelium with depleted strict-anaerobe O₂ scavenging |

Neither the tissue-reservoir concentration nor `k = 1.2e-6 m/s` replaces the
shipped default (`55e-6 mol/m³`, `dirichlet`), preserving default-off trajectory
invariance.

The healthy Robin preset's `vbf_sink = 1.0e-1 /s` is an effective first-order
aggregate for epithelial/mucosal oxygen consumption selected to satisfy the
canonical radial attenuation criterion (`<1 mmHg` by 200–500 µm while keeping
the 100 µm patch mean microaerophilic). It is not an independently measured
whole-mucosal respiration constant and must not be cited as one; perturbation
experiments should vary it explicitly.

---

## Dynamic Acetate (Spec 1)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `acetate.enabled` | false | — | Enable dynamic acetate production/consumption (static 80 mM when false) |
| `acetate.D_free` | 1.2e-9 | m²/s | Acetate diffusion coefficient |
| `acetate.vbf_production` | 1e-3 | mol/m³/s | VBF fermentation acetate source |
| `acetate.vbf_consumption` | 2e-4 | mol/m³/s | VBF cross-feeding sink |
| `acetate.overflow_threshold` | 3e-4 | 1/s | Growth rate above which agents overflow acetate |
| `acetate.overflow_rate` | 1e-15 | mol/s/cell | Overflow secretion per agent |
| `acetate.scavenge_rate` | 1e-15 | mol/s/cell | Max acetate scavenging per agent |
| `acetate.scavenge_Km` | 5.0 | mol/m³ | Half-saturation for scavenging |
| `acetate.epithelial_uptake` | 5e-4 | mol/m³/s | Colonocyte uptake at z=0 |

---

## Dynamic Mucin (Spec 1)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `mucin.enabled` | false | — | Track mucin polymer field and dynamic liberation |
| `mucin.initial_conc` | 1e-2 | mol/m³ | Initial mucin concentration |
| `mucin.secretion_rate` | 1e-4 | mol/m³/s | Goblet cell secretion at epithelium |
| `mucin.Km_degradation` | 1e-3 | mol/m³ | Half-saturation for VBF mucin degradation |
| `mucin.k_liberation` | 5e-16 | mol/(cell·s) | Per-cell specific mucin → monosaccharide liberation rate |

When `mucin.enabled = true` (which sets `vbf.use_dynamic_mucin = true` during `InputParser::finalize_config`), mucin-to-carbon liberation is integrated implicitly over `dt` via the shared host/device helper `gutibm::vbf::implicit_mucin_liberation` (`src/fields/vbf_mucin_liberation.h`) with depth-weighted maximum rate `vmax(z) = mucin.k_liberation * vbf.density * z_weight(z)` (`z_weight(z) = exp(-z_rel / vbf_mucin_z_lambda)` when `vbf_mucin_z_gradient = true`, else `1.0`). The exact backward-Euler Monod root guarantees `0 <= liberation * dt <= max(0, [mucin])` unconditionally, so mucin degradation produces zero `reaction_clip` events and deposits strictly equal-and-opposite molar rates into `reac[mucin]` and `reac[carbon]`. Under flux/non-Dirichlet epithelial boundaries, `mucin.secretion_rate` replenishes the basal epithelial layer (`iz == 0`); immobile mucin is excluded from the legacy luminal top-layer mirror so depth-weighted depletion remains mass-conserving at `iz == nz - 1`.

---

## Metabolism

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `metabolism.division_threshold` | 2.0 | — | Biomass ratio for division |
| `metabolism.plasmid_cost_per_locus` | 0.02 | — | Fractional growth cost per carried BI locus before amelioration; shipped default preserves legacy carriage cost |
| `metabolism.plasmid_cost_cap` | 0.10 | — | Cap on total fractional plasmid-carriage growth cost |
| `metabolism.b12_growth_essential` | true | bool | When `true` (legacy default), exogenous B12 limits growth via `monod_b12 = [B12] / (Km_b12 + [B12])`; when `false` (cobalamin-independent MetE prototroph), `monod_b12 = 1.0` while BtuB-downregulated strains (`expr_btuB < 0.5`) retain their `metE_penalty` + `eut` cost |
| `metabolism.metE_penalty` | 0.05 | — | MetE pathway base cost (BtuB loss) |
| `metabolism.metE_acetate_km` | 40.0 | mol/m³ | Half-saturation for acetate inhibition of MetE |
| `metabolism.metE_acetate_max_factor` | 2.5 | — | Max scaling factor at saturating acetate |
| `metabolism.eut_km` | 0.1e-3 | mol/m³ | Ethanolamine half-saturation for eut utilization penalty |
| `metabolism.eut_max_penalty` | 0.10 | — | Max eut penalty when ethanolamine abundant |
| `metabolism.maintenance_rate` | 1e-5 | 1/s | Maintenance energy |
| `metabolism.carbon_maintenance_rate` | 0.0 | mol C/(s·kg biomass) | Non-growth-associated carbon substrate consumption; independent of `maintenance_rate` |
| `oxygen.metabolic_switch_enabled` | false | bool | Replace legacy oxygen boost with respiratory, overflow, and fermentative metabolism |
| `oxygen.mu_crit` | 9.7e-5 | 1/s | Respiratory capacity threshold; with `resp_capacity = f_O2 * mu_crit / max(mu, mu_crit)`, this 0.35 h⁻¹ onset keeps the growth-rate/overflow axis active for example strains with `mu_max = 5.5e-4 /s` |
| `oxygen.aerobic_mu_factor` | 1.0 | multiplier | Growth factor at zero fermentation |
| `oxygen.anaerobic_mu_factor` | 0.55 | multiplier | Growth factor at full fermentation |
| `oxygen.aerobic_carbon_cost_factor` | 1.0 | multiplier | Multiplier on substrate-per-biomass carbon cost |
| `oxygen.anaerobic_carbon_cost_factor` | 4.1 | multiplier | Fermentative multiplier on substrate-per-biomass carbon cost |
| `oxygen.tau_metabolic_switch` | 3600 | s | Realized metabolic-state time constant |
| `oxygen.ferm_acid_yield` | 1.0 | mol acetate / mol hexose (C6) | Literal acetate yield from fermentative consumption of C6 modeled carbon |
| `oxygen.anaerobic_maintenance_factor` | 15.0 | multiplier | Maintenance factor at full fermentation |
| `acid_inhibition_enabled` | false | bool | Enable undissociated-acetate growth inhibition |
| `acid_inhibition_max` | 0.8 | fraction | Maximum acid inhibition |
| `acid_inhibition_Ki` | 2.0 | mol/m³ | Half-inhibition concentration of undissociated acetate (Phase 3 locked; configurable across 1.0–2.5 mM) |
| `acetate_pKa` | 4.76 | pH units | Acetate dissociation pKa |
| `metabolism.km_iron_primary` | 10e-6 | mol/m³ | FepA iron Km (10 nM) |
| `metabolism.km_iron_iroN` | 50e-6 | mol/m³ | IroN salmochelin Km (50 nM) |
| `metabolism.km_iron_iutA` | 100e-6 | mol/m³ | IutA aerobactin Km (100 nM) |
| `metabolism.km_iron_fiu` | 200e-6 | mol/m³ | Fiu catecholate Km (200 nM) |

**Graded iron uptake:** Iron acquisition uses multiple receptor systems in parallel. FepA is primary (highest affinity), with IroN, IutA, and Fiu as secondary fallbacks. When FepA is downregulated (e.g. to resist colicin B), cells switch to these secondary pathways rather than experiencing complete iron starvation. The effective iron Monod term sums contributions from all receptors weighted by expression level, then normalizes to preserve wild-type growth at full expression.

**MetE pathway:** When BtuB expression < 0.5, cells must synthesize methionine via the MetE pathway instead of the B12-dependent MetH pathway. MetE requires ~5% of the proteome.

**Ethanolamine utilization loss:** The eut operon is B12-dependent. When BtuB is downregulated the penalty is proportional to local [ethanolamine] via Monod kinetics: `eut_effect = eut_max_penalty * [EA] / (eut_km + [EA])`. In inflamed gut (high ethanolamine) the cost is much larger than at homeostatic levels.

**Acetate inhibition of MetE (VADI §87):** Colonic acetate (60–100 mM) severely inhibits the MetE enzyme. The effective penalty is scaled by local acetate concentration via Michaelis-Menten kinetics:
```
metE_eff = metE_penalty * (1 + (max_factor - 1) * [acetate] / (Km + [acetate]))
```
At physiological colonic acetate (80 mM, Km = 40 mol/m³), the effective penalty rises from 5% to ~10%. At saturating acetate the penalty approaches 12.5% (`base × max_factor`). This strengthens the Combinatorial Washout Trap by increasing the metabolic cost of BtuB downregulation in acetate-rich environments.

`maintenance_rate` is a growth-rate tax. It is distinct from
`carbon_maintenance_rate`, which removes carbon substrate at
`rate × biomass × dt` even when realized growth is zero or negative. The
default carbon rate is exactly zero for backward compatibility.

The non-growth-associated maintenance anchors are:

- Pirt's maintenance coefficient is approximately `0.04 g glucose/gDW/h`,
  or `0.22 mmol glucose/gDW/h`.
- Varma & Palsson's independent W3110 NGAM cross-check is
  `7.6 mmol ATP/gDW/h`; at approximately `30 ATP/glucose` aerobically this is
  approximately `0.25 mmol glucose/gDW/h`. The two estimates agree within
  approximately `15%`.
- With `30%` dry fraction, `CELL_DENSITY_DEFAULT = 1100 kg/m³`, and glucose
  molecular weight `180 g/mol`, the aerobic anchor is approximately
  `2.1e-5 mol/(s·kg biomass)`, or `1.7e-20 mol/s` for the `8.14e-16 kg`
  Sherwood-campaign agent.
- At approximately `2 ATP/glucose` fermentatively, the idealized ATP-ratio
  ceiling is approximately `15×` higher (`oxygen.anaerobic_maintenance_factor = 15.0`
  default, inert while `carbon_maintenance_rate = 0.0`): `3.2e-4 mol/(s·kg)`, or
  `2.6e-19 mol/s/cell`, comparable to the agent's full-growth carbon demand of
  `2.0e-19 mol/s`. Empirical chemostat and metabolic-flux comparisons place
  realized anaerobic-to-aerobic specific maintenance ratios lower, at **`3.4×–8.0×`**
  (`Boecker et al. 2021`; `Carlson et al. 2026` conditional scenarios; `5.5×`
  midpoint in `examples/oxygen_boundary_presets/`).

When `oxygen.metabolic_switch_enabled` is enabled, carbon maintenance
interpolates between these aerobic and anaerobic anchors using the realized
fermentation fraction. With the switch disabled, the configured maintenance
rate is unchanged.

Fermentative secretion currently writes literal acetate. Canonical mixed-acid
fermentation is approximately `1 acetate + 1 ethanol + 2 formate per glucose`;
a lumped total-acid model would therefore be near three acid equivalents and
would require a lower effective pKa. This implementation deliberately models
acetate only. The implemented `agent_carbon_coupling` parameter adds a
per-owned-agent VBF carbon sink; see
[`SPEC12_DENSITY_LIMITATION.md`](SPEC12_DENSITY_LIMITATION.md) for sizing and
closure-gate interactions.
the measured carbon maintenance sink is the model's density-coupled substrate
draw.
Finally, the modeled carbon species across GutIBM uses a **C6 (mol hexose-equivalent)**
molar basis: `km_carbon = 5e-3 mol/m³` (`5 µM` glucose), `carbon_maintenance_rate = 2.1e-5 mol hexose/(s·kg wet)`,
and `oxygen.ferm_acid_yield = 1.0 mol acetate / mol hexose` (consistent with canonical
mixed-acid fermentation of ~1 mol acetate + 1 mol ethanol + 2 mol formate per mol glucose;
a C1 carbon-atom basis would violate carbon conservation at `1.0 mol C2-acetate / C-mol`
and would require rescaling `[carbon]`, `km_carbon`, `yield_carbon`, and `carbon_maintenance_rate`
by `6×` while dividing `ferm_acid_yield` by `6×`). Under this C6 basis, Varma & Palsson's
`0.524 gDW/g glucose` (1993 max yield; `0.356 gDW/g` in 1994 batch) with `30%` dry fraction
and `180.16 g/mol` implies `~3.18 mol hexose/kg wet biomass` (`3.33` at `0.50 gDW/g`, `4.68`
at `0.356 gDW/g`). **Phase 3 locked default (bckirkup sign-off 2026-12-10):**
`yield_carbon = 3.18 mol hexose/kg wet` is now shipped and synchronized across
`MetabolismConfig` (`FixMetabolism`) and `LumenPhysio` (`LumenCompartment`).

For how patch-type carbon supply multipliers and regional luminal profiles
parameterize these quantities at segment and colonic-chain scales, see
[`SPEC13_MULTISCALE.md`](SPEC13_MULTISCALE.md) and
[`SPEC13_IMPLEMENTATION_REVIEW.md`](SPEC13_IMPLEMENTATION_REVIEW.md).

The acid-inhibition `Ki` above is expressed in undissociated acetate units
(**Phase 3 locked default `2.0 mol/m³` undissociated**, configurable across
`1.0–2.5 mM` in both `FixMetabolism` and `LumenPhysio`). At colonic pH (`6.25`,
`pKa = 4.76`), `3.13%` of acetate is undissociated, matching empirical *E. coli* /
*Enterobacteriaceae* inhibition by acetate and propionate at pH `6.0–6.5`
(Roe et al. 2002; Jacobson et al. 2018; Sorbara et al. 2019; Zhang et al. 2020).
See `experiments/advisory_cycle1_phase3/PHASE3_LEDGER.md` for the quantified acetate vs
propionate-class sensitivity sweep.

### In-vitro culture and secondary-substrate controls (Track D)

These controls emulate chemostat/plate assay conditions. They are opt-in assay
surfaces and are not physiological defaults; see
[`MULTISCALE_REDESIGN_TRACKS.md`](MULTISCALE_REDESIGN_TRACKS.md) for the full
implementation/validation boundary.

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `carbon.bulk_chemostat_mode` / `carbon_bulk_chemostat_mode` | `false` | bool | Replace the spatial carbon PDE with an implicit well-mixed bulk carbon ODE using `carbon.boundary_conc` as feed and optional `carbon.initial_conc` as initial bulk. Incompatible with carbon z-gradients and spatial `metabolism.uptake_limit` modes `voxel`/`sherwood` |
| `carbon.initial_conc` / `carbon_initial_conc` | follows `carbon.boundary_conc` | mol/m³ | Optional explicit initial carbon concentration in both spatial and bulk modes |
| `culture.dilution_rate` / `culture_dilution_rate` / `chemostat.dilution_rate` / `chemostat_dilution_rate` | `0.0` | 1/s | Well-mixed culture dilution/removal hazard; zero preserves closed-batch behavior |
| `culture.mix_positions_each_step` / `culture_mix_positions_each_step` | `false` | bool | Randomize live owned-agent positions once per biological step using a deterministic stream derived from simulation seed, rank, and step; MPI runs redistribute agents across ranks |
| `initial_population.async_cell_cycle` | `false` | bool | Initialize founder biomass from the steady-state exponential age/mass distribution instead of a synchronized founder mass |
| `initial_strains[].growth_rate_multiplier` | `1.0` | multiplier | Positive per-strain multiplier applied to founder `mu_max` |
| `carbon2.enabled` | `false` | bool | Register a secondary private carbon substrate (for example sorbitol in a COL-01 Part B assay) |
| `carbon2.boundary_conc` | `0.0` | mol/m³ | Secondary-substrate feed/boundary concentration |
| `carbon2.initial_conc` | follows `carbon2.boundary_conc` | mol/m³ | Optional independent initial bulk concentration |
| `carbon2.Km` | `5.0e-3` | mol/m³ | Secondary-substrate Monod half-saturation |
| `carbon2.diffusivity` | `5.0e-10` | m²/s | Secondary-substrate diffusivity in spatial mode; must be positive outside bulk chemostat mode |
| `carbon2.epithelial_boundary` | `dirichlet` | — | Secondary-substrate z=0 boundary mode (`dirichlet`/`robin`/`flux`) |
| `carbon2.epithelial_transfer_coeff` | `0.0` | m/s | Secondary-substrate Robin transfer coefficient |
| `carbon2.epithelial_flux` | `0.0` | mol/m²/s | Secondary-substrate fixed epithelial flux |
| `initial_strains[].can_utilize_carbon2` | `0.0` | fraction/capability in `[0,1]` | Per-strain secondary-substrate utilization capability |

Combined carbon limitation is capped additive Monod,
`min(1, f_C1 + u2 * f_C2)`, and uptake is split between substrates in proportion
to their Monod contributions while sharing the locked `yield_carbon` carbon
basis. Bulk two-substrate mode uses a coupled implicit solver; spatial mode uses
the standard delivery/sherwood uptake accounting; registering CARBON2 disables
the GPU chemistry pipeline and uses the host chemistry implementation.

### Phase 3 Locked Multiscale Defaults & Presets (2026-12-10)

| ID | Parameter / Preset | Shipped Default | Notes |
|----|--------------------|-----------------|-------|
| **P3-1** | `layer3.reattach_p0` | `5.0e-4` | Baseline mucosa-lumen reattachment probability |
| **P3-2** | `layer2.bloom_factor` | `100.0` (`0.0` disables relative halt) | Raised from `10.0` so normal crypt incubation stays unhalted (`<5% BloomHalted`); absolute spatial capacity / `max_cells` remains active |
| **P3-3** | `yield_carbon` | `3.18` mol hexose/kg wet | Varma & Palsson 1993 C6 basis, synchronized across `FixMetabolism` and `LumenPhysio` |
| **P3-4** | `acid_inhibition_Ki`, regional VBF SCFA, luminal maintenance | `2.0 mM` undissociated; `125 / 100 / 80 mM` C/T/D; `lumen_carbon_maintenance_rate = 2.1e-5 mol glc/(s·kg)`, `lumen_anaerobic_maintenance_factor = 5.5` | `acid_inhibition_Ki` remains configurable across `1.0–2.5 mM`; regional VBF background SCFA (`layer3.<region>_background_scfa_mol_m3`) adds to luminal SCFA in `LumenCompartment` |
| **P3-5** | `layer3.host_preset` | `"human_mri"` | Named multi-host presets enforced by `host_scale_consistency` (`host_scale_warning = false` on all shipped presets):<br>• `human_mri` (default): `12/8/10 h` (30 h), `0.203/0.198/0.160 L` (0.561 L Pritchard MRI), `0.30 m²` split `0.087/0.098/0.115 m²` (29.1%/32.7%/38.3%), `128 g/d` stool.<br>• `murine_consistent`: `1.5/2.0/2.0 h` (5.5 h), `0.5/0.25/0.25 mL` (1.0 mL), `12.5 cm²` (`5.4/3.5/3.6 cm²`), `1.0 g/d` stool, axial mucus accessibility `0.90/0.70/0.05`, streptomycin-SPF cohort background SCFA `15.8/12/10 mM`, and `scale_pool_exit_by_area_fraction = true` (`1/area_fraction` scaling on `pool_exit_sink -> lumen.add_cells`).<br>• `rat_consistent`: `9.5/3.5/2.5 h` (15.5 h total; total resting transit measured by carmine red in Enck et al. 1989, *Gut*, DOI `10.1136/gut.30.4.455`), `2.8/0.7/0.7 mL` (4.2 mL), `81.0 cm²` (`34.5/22.5/24.0 cm²`), `12.0 g/d` stool, hydraulic/stool ratio `0.560`, axial mucus accessibility `0.90/0.70/0.05`, conventional-rodent cohort background SCFA `63.3/50/40 mM`, and `scale_pool_exit_by_area_fraction = true`; the volume partition and chow-diet stool scale are literature-supported below, while the exact regional area split remains the locked ADV-013 specification.<br>• `porcine_consistent`: `10/8/10 h` (28 h), `1.2/1.0/0.8 L` (3.0 L), `0.60 m²` (`0.20/0.20/0.20`), `1200 g/d` stool, neutral mucus accessibility `0.5` pending direct porcine evidence.<br>Registry (`layer3_host_presets()`) is extensible for additional sourced presets. Host geometry/consistency tuples are separate from microbial-cohort SCFA assumptions. |
| **P3-6** | `layer2.live_oxygen_preset` / `oxygen.preset` | `"tissue_robin_healthy"` (Layer-2 live baseline) | Canonical Layer-2 crypt pO₂ baseline = `tissue_robin_healthy` (`55 µM`, `k = 1.2e-6 m/s`, `vbf_sink = 1.0e-1 /s`, Robin, funded delivery). Retains `tissue_robin_inflamed` (`k = 3.6e-6 m/s`, `vbf_sink = 2.0e-4 /s`) and `anoxic` / `o2_off` as named perturbation/null presets; retires `3.93 µM` Dirichlet as default. |

Rat morphology evidence note: the Enck 1989 `15.5 h` transit anchor was measured in smaller female Wistar rats near `196 g`, so the adult 400 g male preset is a composite scaling rather than one direct adult-male measurement. Snipes & Kriete 1991 (*Zeitschrift für
Säugetierkunde*, DOI `10.5281/zenodo.13662562`, Table 1, three 298 g
*Rattus norvegicus*) reports cecum+colon basal area `63.8 cm²` and
surface-enlarged total area `78.0 cm²`, with calculated anatomical volumes
`8.9 mL` cecum, `2.7 mL` colon, and `11.6 mL` large intestine. This supports
the order of the locked `81.0 cm²` rat area only if that value is interpreted
as a surface-enlarged rather than basal/gross area; it does not independently
verify the `34.5/22.5/24.0 cm²` regional area split, which remains an
ADV-013 specification value rather than a directly retrieved table value.
The locked `4.2 mL` lumen volume is directly supported in order and regional
partition by Tan et al. 2017 (*Food & Nutrition Research*, DOI
`10.1080/16546628.2017.1308118`, Table 4): control-diet young-adult male
Sprague-Dawley rats carried `0.69 ± 0.06` and `0.35 ± 0.04` g fresh digesta
per 100 g body weight in cecum and colon, respectively, which scales to
`2.76 mL` cecum plus `1.40 mL` colon (`4.16 mL` total, assuming water-like
density) at 400 g. The equal subdivision of that colonic volume into
`0.7/0.7 mL` transverse/descending remains part of the locked specification.
The `12.0 g/d` stool mass is
diet-dependent but physiologically plausible for chow-fed adult rats: Chen et
al. 2019 (*Journal of Food and Drug Analysis*, DOI
`10.1016/j.jfda.2019.06.005`, Results/Table 3) reports `14.4 g/day` fecal
weight in the chow control group at final mean body weights of approximately
`419–431 g`, versus `2.5 g/day` on purified AIN-93 diet.

The host presets also carry the SPAT-10/SPAT-09 axial inner-mucus accessibility
profile: `0.90/0.70/0.05` for cecum/transverse/descending in `human_mri`,
`murine_consistent`, and `rat_consistent`. `porcine_consistent` remains at the
neutral legacy `0.5` because retrieved porcine measurements report mucus
thickness, not bacterial/bead penetrability: Varum et al. 2012 (*Journal of
Pharmacy and Pharmacology*, DOI `10.1111/j.2042-7158.2011.01399.x`, pig
cryosections as transcribed in Ginoski et al. 2025, DOI
`10.3390/ani15192852`) report cecum `37.2`, ascending `68.1`, transverse
`83.6`, descending `76.3`, and rectum `58.8 µm`. Thickness alone does not
identify the sterile inner-mucus organization measured by SPAT-09/SPAT-10.
Accessibility is an internal host-preset field copied into each
regional Layer-2 segment, not a fitted per-campaign input. `0.5` is the
neutral legacy point. Above `0.5` it couples penetrable mucus to bounded
exposed-patch retention, local-pool residence, reattachment, and
establishment; below `0.5` it restricts access to the protected
Crypt/inner-mucus refuge while leaving exposed outer-mucus patches
anatomically accessible. At full accessibility the implementation caps
contraction-entrainment and local-pool export at 5% of baseline,
reattachment amplification at 15x, and single-cell establishment
amplification at 3x.

The measured direction is proximal-penetrable versus distal-barrier inner
mucus: proximal murine inner mucus is partly penetrable while distal inner
mucus is largely bacteria-impenetrable (Ermund et al. 2013, *AJP-GI*, DOI
`10.1152/ajpgi.00046.2013`; Jakobsson et al. 2014, *EMBO Reports*, DOI
`10.15252/embr.201439263`; Johansson et al. 2013, *Gut*, DOI
`10.1136/gutjnl-2012-303207`). Kamphuis et al. 2017 (*Scientific Reports*,
DOI `10.1038/s41598-017-08938-3`, Results/Figs. 1, 7, 8) directly reports no
separating mucus layer between bacteria and epithelium in rodent proximal
colon but a sterile distal mucus barrier of about `35 µm` in rat and `20 µm`
in mouse. No retrieved study reports a dimensionless transfer coefficient or
species-specific coefficient for this kernel, so the numeric `0–1` profile,
its extension to human proximal mucus, and the bounded retention coefficients
remain Grade-C structural priors. The `15x` reattachment cap is the bounded
structural value calibrated against the joint ADV-024 mixing-decoupling and
ADV-015 demographic-null acceptance envelope in the locked CPU harness, not a
literature measurement.

Microbial-cohort SCFA backgrounds are applied separately from host geometry.
Garner et al. 2009 (*Infection and Immunity*, DOI `10.1128/iai.01570-08`,
Results/Fig. 4) reports streptomycin-SPF mouse cecal medians acetate `9.4`,
propionate `5.4`, and butyrate `1.0 mM` (`15.8 mM` total), versus untreated
conventional medians `42.0`, `8.5`, and `12.8 mM` (`63.3 mM` total). The
murine preset therefore uses `15.8/12/10 mM` C/T/D and the rat preset uses
the conventional-rodent `63.3/50/40 mM` analog. The rat cecal scale is also
consistent with direct rat measurements in Jakobsdottir et al. 2013 (*PLoS
ONE*, DOI `10.1371/journal.pone.0080476`, Tables 2 and 5): the fibre-free
low-fat control caecal pool was `90 µmol` in `1.4 g` content, about `64
µmol/g`. The transverse/descending attenuation is declared, not measured
regionally. Human and porcine presets keep the Cummings-style `125/100/80
mM` regional fallback.

This is explicitly a reduced representation: SPEC13's viable-cell niche is
the outer mucus, whereas SPAT-09/SPAT-10 are inner-mucus penetration
measurements. The implementation uses that measured inner-mucus contrast as
an axial boundary condition on protected-niche access, establishment, and
local retention; it does not assert that the simulated outer-mucus population
physically occupies the inner layer, and it deliberately does not sterilize
exposed outer-mucus patches behind the distal inner barrier.

---

## Fur-Regulated Receptors (Spec 3)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `fur.enabled` | true | — | Enable Fur-regulated dynamic receptor expression |
| `fur.Km` | 1e-5 | mol/m³ | Iron concentration for half-max Fur repression |
| `fur.upregulation_max` | 10.0 | — | Max fold-upregulation under iron starvation (Spec 6 §4.2; raised 4→10, still conservative vs measured 35–56× Fur-regulon induction; capped by `receptor_max`) |
| `fur.receptor_max` | 5.0 | — | Cap on effective receptor expression |

When enabled, iron-uptake receptors (FepA, FhuA, IroN, IutA, Fiu, CirA) are upregulated under low local iron, increasing colicin susceptibility (Vulnerability Paradox). Mutations modify `receptor_expr_base`; Fur scales effective `receptor_expr` each metabolism step. Fur receptor modulation and per-agent acetate coupling run in the device metabolism path when GPU metabolism is active; per-cell siderophore field chemistry remains host-side.

---

## Contact-Dependent Inhibition (Spec 3)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `cdi.enabled` | true | — | Enable CDI contact killing |
| `cdi.kill_rate` | 5e-4 | 1/s | Killing rate per contact pair |
| `cdi.contact_radius` | 1e-6 | m | Max CDI delivery distance |
| `cdi.corpse_persistence` | 300 | s | Dead-cell obstacle lifetime |

Per-strain JSON keys: `cdi_type`, `cdi_immunity` on `initial_strains` entries. CDI kills set `death_time` for delayed corpse removal; other death paths remove agents immediately.

---

## Active Motility (Spec 3 / Spec 10v2)

Run-and-reorient swimming with area-uniform isotropic 3D tumbling and modular behavioral modes. Directional taxis
(aerotaxis, carbon chemotaxis) modulate **run duration** via Weber–Fechner
fractional sensing (`ΔC/(C·dt)`). Energy taxis, surface sensing, and mucin
drag modulate **swim speed** multiplicatively.

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `motility.enabled` | true | — | Enable active swimming |
| `motility.swim_speed` | 7.76e-6 | m/s | Mean swimming speed in mucus |
| `motility.run_mean_duration` | 1.0 | s | Mean run duration |
| `motility.stop_probability` | 0.3 | — | P(stop) per reorientation |
| `motility.stop_duration` | 0.5 | s | Mean stop duration |
| `motility.chemotaxis_enabled` | false | — | Enable carbon (Tar/Tsr) chemotaxis |
| `motility.chi_carbon` | 2.0 | — | Weber–Fechner carbon sensitivity |
| `motility.chemotaxis_threshold` | 1e-6 | mol/m³ | Floor for fractional sensing |
| `motility.aerotaxis_enabled` | true | — | Enable Aer-mediated aerotaxis on O₂ |
| `motility.aerotaxis_sensitivity` | 4.0 | — | Weber–Fechner O₂ sensitivity (primary cue) |
| `motility.energy_taxis_enabled` | true | — | Reduce speed under metabolic stress |
| `motility.energy_taxis_floor` | 0.1 | — | Speed fraction at `mu_realized = 0` |
| `motility.surface_sensing_enabled` | false | — | Reduce speed near epithelium |
| `motility.surface_sensing_depth` | 10e-6 | m | Depth of surface-sensing zone |
| `motility.surface_sensing_floor` | 0.3 | — | Speed fraction at z = epithelium |
| `motility.mucin_drag_enabled` | false | — | Viscosity drag from mucin field |
| `motility.mucin_drag_reference` | 1e-2 | mol/m³ | Mucin conc at half-speed |
| `motility.cluster_suppress_radius` | 10e-6 | m | Cluster detection radius |
| `motility.cluster_suppress_threshold` | 5 | — | Neighbors to suppress tumbling |
| `motility.cluster_tumble_factor` | 0.2 | — | Tumble rate multiplier in cluster center |

`motility.chi_oxygen` was removed in Spec 10v2; use `motility.aerotaxis_sensitivity`.

---

## AI-2 Quorum Sensing (Spec 11)

Opt-in autoinducer-2 field with LuxS production, Lsr import, and optional
Weber–Fechner chemotaxis (via `fix_motility`).

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `quorum_sensing.enabled` | false | — | Master switch; registers `ai2` species |
| `quorum_sensing.ai2_basal_rate` | 1e-20 | mol/s/cell | Constitutive LuxS production |
| `quorum_sensing.ai2_growth_coupled` | 1e-16 | mol/cell | Growth-associated production (`× mu_realized`) |
| `quorum_sensing.lsr_vmax` | 1e-18 | mol/s/cell | Max Lsr import rate |
| `quorum_sensing.lsr_km` | 1e-7 | mol/m³ | Lsr half-saturation (~100 nM) |
| `quorum_sensing.ai2_D_free` | 5e-10 | m²/s | AI-2 free diffusion coefficient |
| `quorum_sensing.ai2_decay_rate` | 1e-4 | 1/s | Background first-order decay |
| `quorum_sensing.ai2_chemotaxis` | false | — | Enable AI-2 run-length bias in motility |
| `quorum_sensing.chi_ai2` | 3.0 | — | Weber–Fechner AI-2 sensitivity |

---

## Receptor Binding

| Parameter | Config key | Default | Units | Description |
|-----------|------------|---------|-------|-------------|
| `receptor.kd_b12_btuB` | `kd_b12_btuB` / `kd_corrinoid_btuB` | 1e-6 | mol/m^3 | BtuB affinity for the dominant corrinoid analog (1 nM; Spec 6 / Receptor Ligand Parameterization). **Key unknown**: with the corrinoid pool at ~1 µM this Kd governs how strongly corrinoid competitively blocks colicin E at BtuB (see note below). `kd_corrinoid_btuB` is an alias for the same field |
| `receptor.kd_colicinE_btuB` | `kd_colicinE_btuB` | 5e-7 | mol/m^3 | Colicin E affinity for BtuB (0.5 nM) |
| `receptor.kd_enterobactin` | `kd_enterobactin` | 1e-6 | mol/m^3 | FepA affinity for ferric enterobactin (1 nM; Spec 6 §4.1) |
| `receptor.kd_colicinB_fepA` | `kd_colicinB_fepA` | 2e-6 | mol/m^3 | Colicin B affinity for FepA (2 nM) |
| `receptor.kd_lin_enterobactin` | `kd_lin_enterobactin` | 7.3e-3 | mol/m^3 | Linearized enterobactin FeEnt* competition at CirA (7.3 µM). Yang et al. 2024, *Frontiers in Microbiology* (PMC11005823), Table 2: EcoCir KD `7.3 ± 0.4 µM`; replaces the former 50 nM value that overstated CirA competition by ~146x |
| `receptor.kd_colicinIa_cirA` | `kd_colicinIa_cirA` | 3e-6 | mol/m^3 | Colicin Ia affinity for CirA (3 nM) |
| `receptor.kd_colicinM_fhuA` | `kd_colicinM_fhuA` | 2.5e-6 | mol/m^3 | Colicin M affinity for FhuA (2.5 nM) |
| `receptor.kd_ferrichrome` | `kd_ferrichrome` | 1e-5 | mol/m^3 | Ferrichrome affinity for FhuA (10 nM) |
| `receptor.kill_rate_colicin` | `kill_rate_colicin` | 1e-3 | 1/s | Single-hit colicin kill rate |
| `receptor.kill_rate_microcin` | `kill_rate_microcin` | 5e-4 | 1/s | Microcin kill rate (slower) |
| `receptor.cirA_linearized_fraction` | `cirA_linearized_fraction` | 0.3 | — | Fraction of ferric enterobactin represented as the CirA linearized ligand |
| `receptor.btub_competitor_conc` | `receptor.btub_competitor_conc`, `btub_competitor_conc`, `receptor.btuB_competitor_conc`, `btuB_competitor_conc`, `receptor.btuB_free_corrinoid_conc`, `btuB_free_corrinoid_conc` | -1.0 | mol/m³ | Explicit free competing corrinoid/analogue concentration at BtuB when `>= 0.0`, decoupling BtuB shielding from the growth-substrate `[B12]` field; `-1.0` uses `b12_free_fraction * [B12]` |
| `receptor.b12_free_fraction` | `receptor.b12_free_fraction`, `b12_free_fraction` | 1.0 | — | Fraction (`[0, 1]`) of the local `[B12]` field that competes at BtuB when `btub_competitor_conc < 0.0` |
| `receptor.corrinoid_analog_kd_ratio` | `receptor.corrinoid_analog_kd_ratio`, `corrinoid_analog_kd_ratio` | 1.0 | — | Kd(analog corrinoid)/Kd(Cbl); the BtuB competitor term is `b12_free_fraction * [B12] / ratio`, so `total*f_free/ratio` is the Cbl-equivalent effective concentration |
| `chemical.iron_initial_conc` | `iron.initial_conc`, `iron_initial_conc` | 1e-4 | mol/m³ | Initial iron concentration; independently configurable from boundary for low-iron Fur-derepression controls |
| `chemical.iron_boundary_conc` | `iron.boundary_conc`, `iron_boundary_conc` | 1e-4 | mol/m³ | Boundary iron concentration; `iron.conc`/`iron_conc` sets initial and boundary together |
| `chemical.b12_initial_conc` | `b12.initial_conc`, `b12_initial_conc`, `corrinoid.initial_conc`, `corrinoid_initial_conc` | 1e-3 | mol/m³ | Uniform initial and boundary concentration of the corrinoid/B12 pool |

---

## Bacteriocin

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `bacteriocin.sos_lysis_prob` | 0.01 | — | Per-division probability `p in [0, 1]` that `>= 1` SOS induction event occurs across the post-division daughter pair when non-division hazards are zero (`post_division_rate = -0.5 * log1p(-p) / bio_dt` per daughter; `p_daughter = 1 - sqrt(1 - p)`) |
| `bacteriocin.sos_basal_rate` | 1e-6 | 1/s | Spontaneous SOS rate |
| `bacteriocin.sos_cross_induction_rate` | 1e3 | 1/s per mol/m³ | Nuclease provoker rate, applied to per-agent exposure sampled from nuclease BI sources |
| `bacteriocin.D_free_colicin` | 4e-11 | m^2/s | Reference free diffusion coefficient for a ~50 kDa colicin; propagates to bacteriocin chemical fields, QSSA fallback, and the Layer-2/3 molecular-weight scaling model unless `plasmid_overrides.<name>.diff_coeff` explicitly overrides it |
| `bacteriocin.burst_release_tau` | 300 | s | Exponential release timescale; total delivered dose is tau-invariant, while tau sets peak versus duration |
| `bacteriocin.microcin_mu_penalty` | 0.03 | — | Growth cost of microcin secretion |
| `bacteriocin.sos_lysis_delay_mean_s` | 300 | s | Mean SOS-to-lysis delay; shipped default preserves the legacy synchronous timer |
| `bacteriocin.sos_lysis_delay_cv` | 0.0 | — | Lognormal coefficient of variation for per-cell cea/cel timing heterogeneity; zero preserves legacy synchronous timing |
| `bacteriocin.sos_growth_gate_exponent` | 0.0 | — | Opt-in nutrient/growth-conditional SOS hazard exponent multiplying basal, post-division, cross-induction, and ROS hazards by `(mu_realized/mu_max)^exponent`; zero disables gating |
| `bacteriocin.couple_dilution_washout` | `false` | bool | Opt-in coupling of positive `culture.dilution_rate` into soluble bacteriocin clearance; bursts add it to proteolytic decay, while continuous secretion uses it as the culture-scale washout floor without changing burst inventory conservation |
| `bacteriocin.exogenous_conc.<toxin>` | `0.0` | mol/m³ | Initial uniform cell-free bacteriocin filtrate background for a compiled plasmid name (`ColE1`, `ColE2`, `ColB`, `ColIa`, `ColM`, `MccV`); active even with zero producers |
| `bacteriocin.exogenous_decay_rate` | `0.0` | 1/s | First-order decay of the exogenous filtrate background; positive `culture.dilution_rate` is added when dilution-washout coupling is enabled |
| `bacteriocin.mucin_charge.r_min` | 1.2 | — | Minimum bacteriocin retardation in the legacy Layer-1 charge law |
| `bacteriocin.mucin_charge.amplitude` | 60.0 | — | Maximum charge-driven retardation excess in the legacy Layer-1 charge law |
| `bacteriocin.mucin_charge.dz_half` | 1.35 | pI − pH | Half-transition net-charge offset |
| `bacteriocin.mucin_charge.width` | 1.0 | pI − pH | Sigmoid width in net-charge units |
| `bacteriocin.mucin_charge.ph` | 7.0 | pH | Reference local mucus pH |

For each library cluster in the legacy Layer-1 path, retardation is resolved
from pI and local pH as:

`R(pI) = r_min + amplitude / (1 + 10^((dz_half - (pI - pH)) / width))`

The resolved value is serialized with the BI cluster and is therefore preserved
through MPI transfer and checkpoint restore. Per-plasmid retardation overrides
remain authoritative. Per-plasmid defaults in `PlasmidLibrary` also include
`release_mode`, `is_nuclease`, `diff_coeff`, `burst_size`,
`protease_half_life`, and `phage_induction_rate` (ColB/ColIa/ColM: 1e-4 /generation). Optional overrides use:

```json
"plasmid_overrides": {
  "ColE1": {
    "retardation": 25.0,
    "diff_coeff": 8.0e-11,
    "burst_size": 200000.0,
    "protease_half_life": 1800.0
  }
}
```

Names resolve through `PlasmidLibrary::find()`, so existing aliases such as
`colicin_E1` remain accepted and are emitted canonically. The removed global
`retardation_basic`, `retardation_acidic`, and `retardation_neutral` keys are
not used; per-plasmid retardation is authoritative. Unknown keys are hard
configuration errors by default. Set `GUTIBM_STRICT_CONFIG=0` explicitly to
retain the exploratory warning-and-ignore behavior.

Layer-2/3 mucus segments and chains apply a bounded molecular-weight/charge
transport correction after founder-genotype initialization and when preparing
live-patch configurations:

`D_free(MW) = 4.0e-11 m²/s × (50000 Da / MW)^0.35`

`R_mucin(pI, pH) = 1 + 2 / (1 + 10^(pH - pI))`, bounded to `[1, 3]`

At pH `7.0`, this gives `R ≈ 1.02` for an acidic pI-5 bacteriocin and
`R ≈ 2.98` for a cationic pI-9 bacteriocin, capturing the requested ~3×
cationic retardation without the legacy 50× extrapolation. Explicit
`plasmid_overrides` still win over both values. The molecular-weight exponent
uses the measured folded-globular-protein radius scaling `MW^0.35`
(Whitehead et al. 2022, *Protein Science*, DOI `10.1002/pro.4321`) with
Stokes-Einstein inverse-radius scaling. Human cervical mucus measurements show
that many 15–650 kDa globular proteins diffuse nearly as rapidly as in saline
while large/interacting species are retarded (Olmsted et al. 2001, *Biophysical
Journal*, DOI `10.1016/s0006-3495(01)75844-4`), so the size term is a modest
free-solution correction rather than a hard mucus pore cutoff. The charge
direction is measured in gastrointestinal mucus and mucin peptide assays:
anionic particles diffuse much faster than cationic particles (Crater &
Carrier 2010, *Macromolecular Bioscience*, DOI `10.1002/mabi.201000137`;
particle magnitudes are not directly transferable to colicins), and positively
charged Lys-containing peptides diffuse more slowly through mucin (Elballa et
al. 2025, DOI `10.1186/s41120-025-00123-5`). The exact `3×` cap is therefore a
Grade-C bounded structural translation, not a directly measured colicin
retardation coefficient. The legacy explicit global `D_free_colicin` remains
authoritative only for non-continuous burst-release colicins; continuously
secreted microcins keep the MW-scaled coefficient unless a per-plasmid override
is explicit. In Layer-2/3 live patches, an experiment-scoped per-plasmid
`release_mode` override is part of that effective release contract before the
diffusivity correction is injected.


### Group B release-mode coupling and affinity sensitivity ranges

`ReleaseMode::PHAGE_LYSIS` has two explicitly separated implementations. The independent plasmid-local `phage_induction_rate` remains available only for configurations that do **not** enable the explicit temperate-prophage module. When both `FixProphage` and the bacteriocin fix are enabled, lysogeny is represented explicitly: the independent plasmid-local clock is suppressed for every carrier, and only active inducible lysogens can release through explicit induction/lytic death. That pathway invokes the same finite-inventory bacteriocin burst path for every carried `PHAGE_LYSIS` cluster while avoiding a second induction process or duplicated mortality accounting. Spriewald et al. 2020 (*mBio*, PMC7374059) is the structural motivation for coupling native prophage lysis to colicin release. ColB and ColIa use `phage_induction_rate = 1e-4`/generation as the non-explicit fallback. ColM is also classified as `PHAGE_LYSIS` with the same fallback rate because Thumm et al. 1988 (PMID 2853881) reports that pColBM-Cl139 encodes ColB and ColM without homologous colicin lysis genes; its burst size is conservatively aligned to `1e4` rather than the former SOS-style `2e5`.

ColB uses the measured isoelectric point `pI = 4.5` (Pressler et al. 1986, PMID 2419320, Abstract: purified colicin B isoelectric point), replacing the former `5.4`; this remains in the acidic/LETHAL_HALO transport class but changes pI-derived mucin retardation. ColB and ColIa protease half-lives are unified at `1800 s` as documented above.

Literature sensitivity ranges to sweep rather than treat as exact central constants:

- ColB–FepA toxin Kd: `2–185 nM` (`2e-6–1.85e-4 mol/m^3` in model units). Payne et al. 1997 (*JBC*, DOI `10.1074/jbc.272.35.21950`) reports the live-cell/in-vivo FepA value `185 ± 45 nM` in Results; the lower `2 nM` end is the shipped high-affinity parameterization and is retained as a sensitivity lower bound rather than as a verified Payne measurement, so the positive-control gate spans both regimes.
- ColIa–CirA affinity: no direct `<155 nM` ColIa measurement was verified. Maurakis et al. 2025 (*Communications Biology*, DOI `10.1038/s42003-025-08846-7`) reports `KD = 155 ± 30 nM` by BLI for **MccV–Cir** (Results/Fig. 5B, purified proteins) (not ColIa–Cir), with additional steady-state/AUC estimates in the mid-nanomolar to low-micromolar range. Treat `<155 nM` as a comparator-informed upper-bound sensitivity scenario for a Cir-targeting colicin, not as a measured ColIa constant.
- In-vivo prophage induction: De Paepe et al. 2016 (*PLoS Genetics*, DOI `10.1371/journal.pgen.1005861`) estimates `1.6%` of λ lysogens induced per bacterial generation in monoxenic mouse intestine (Results/Table 1; confidence interval `0.6–3.6%`), versus approximately `3e-4` in vitro. This is a lysogen-generation fraction, not directly a fixed per-second hazard.

QSSA maintains four receptor-specific toxin fields (`bacteriocin_BtuB`, `bacteriocin_FepA`, `bacteriocin_CirA`, `bacteriocin_FhuA`) by default. With `chemistry.toxin_lumping = "lumped"`, it instead maintains one `bacteriocin_lumped` field containing all sources, and all receptors read that field. Nuclease colicin bursts continue to use the BtuB cross-induction path in the default mode; lumped mode makes that path read total toxin burden as well. The lumped approximation means a colicin an agent is immune to can contribute to exposure through another receptor, and can also contribute to SOS/ROS cross-induction; these are intentional scientific costs of removing receptor-specific spatial targeting.

---

## Siderophore (Spec 4)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `siderophore.enabled` | true | — | Register `siderophore` species and secretion/chelation in metabolism; enabled by default because iron-limited *E. coli* commonly produces enterobactin |
| `siderophore.secretion_rate` | 1e-5 | mol/(s·kg) | Constrained estimate for enterobactin secretion, scaled by Fur activity |
| `siderophore.D_free` | 1e-10 | m²/s | Free siderophore diffusion |
| `siderophore.chelation_rate` | 1e3 | m³/mol/s | Iron–siderophore chelation sink |
| `siderophore.Km_reimport` | 1e-6 | mol/m³ | FepA-mediated ferric-enterobactin reimport; converted from the erroneous `1e-9` default |
| `siderophore.Vmax_reimport` | 1e-5 | mol/(s·kg) | FepA ferric-enterobactin transport capacity, grounded in FepA copy number and TonB-limited turnover |

Siderophore chemistry is enabled by default because enterobactin production is
near-universal among iron-limited *E. coli*. Enabling it does not restore
meaningful FepA competition for an isolated cell: diffusion carries apo
enterobactin away faster than local chelation, so the realized
`ferric_enterobactin` concentration remains far below
`receptor.kd_enterobactin`. In a maintained-background single-cell assay
(`grid_dx = 5 µm`), the local source-cell FeEnt concentration immediately
after the reaction update was `1e-11 mol/m³` at `1e-4 mol/m³` iron and
`6e-15 mol/m³` at `1e-8 mol/m³` iron. The previously reported `8e-16 mol/m³`
was the post-diffusion field average; diffusion spreads the reaction-stage
source pulse across the grid before the next biological step.

The corrected chemistry was measured with 1, 4, 16, and 64 agents co-located
in one grid cell while maintaining the local apo-enterobactin background.
Reaction-stage FeEnt decreased with occupancy:

| Iron condition | N=1 | N=4 | N=16 | N=64 |
|---|---:|---:|---:|---:|
| `1e-4 mol/m³`, apo `4e-9 mol/m³` | `5e-12` | `1e-12` | `3e-13` | `7e-14` |
| `1e-8 mol/m³`, apo `3e-8 mol/m³` | `1e-15` | `3e-16` | `8e-17` | `2e-17` |

Values are in `mol/m³`. Chelation is a solution-phase reaction and is now
applied in every grid cell containing apo-enterobactin and iron, independent
of occupancy. Secretion and FepA reimport remain biomass-weighted and are
confined to occupied cells. Increasing local biomass therefore increases the
aggregate FepA sink without multiplying the solution-phase chelation term,
driving local FeEnt down rather than up. Diffusive escape further removes apo
and FeEnt from the source cell. In the EARI/VADI run, diffusion and
solution-phase chelation produce a domain-wide background with mean FeEnt
`6.37e-8 mol/m³` and maximum `1.07e-7 mol/m³` at the final saved step.
Relative to `kd_enterobactin = 1e-6 mol/m³`, that is a mean competition factor
of approximately `1.064` and a maximum of approximately `1.107`.
The competition is therefore a spatially flat background effect rather than
local co-location-driven protection: increasing occupancy decreases the local
source-cell FeEnt, so it cannot create spatial structure in colicin B
susceptibility. It is a global parameter shift wearing the costume of a
spatial mechanism.

This differs from the colicin result: bacteriocin dose scales with co-located
producers because lysing producers are not also a sink for the toxin. The
microcolony threshold identified for colicin in #213 is therefore a real
density effect, whereas FeEnt competition here is a domain-wide detuning and
local co-location-driven competition remains unreachable.

Chelation consumes apo-enterobactin (`siderophore`) and free iron and produces
`ferric_enterobactin`. FepA reimport consumes ferric enterobactin and returns
iron; both secretion and reimport are specific rates in mol/(s·kg), multiplied
by biomass density. The secretion value is a constrained estimate rather than
a direct measurement. The reimport value uses approximately 35,000 FepA per
iron-starved cell and approximately five transport cycles per minute per FepA
(Smallwood et al. 2016; Newton et al. 2010), converted using the default cell
mass from `CELL_RADIUS_DEFAULT` and `CELL_DENSITY_DEFAULT`. The selected
`1e-5 mol/(s·kg)` is a rounded capacity; the exact default-cell-mass
conversion of the cited estimate is `8.33e-6 mol/(s·kg)`.

## Ferrichrome ambient field

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `ferrichrome.enabled` | false | — | Register the ambient ferrichrome field |
| `ferrichrome.initial_conc` | 0 | mol/m³ | Initial bulk ferrichrome concentration |
| `ferrichrome.boundary_conc` | 0 | mol/m³ | Boundary ferrichrome concentration |

Ferrichrome is an exogenous ligand: *E. coli* does not synthesize it, so it is
not a secretion product. The default is deliberately disabled because no
defensible gut ferrichrome concentration is currently available.

`receptor.cirA_linearized_fraction` (default 0.3) scales ferric-enterobactin
concentration as the CirA linearized ligand when siderophore chemistry is enabled.

---

## Mechanics (Cell-Cell Contact)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `mechanics.hertz_k` | 1e-6 | N/m^1.5 | Hertzian spring constant |
| `mechanics.hertzian_enabled` | true | — | Use Hertzian (F∝δ^1.5) vs linear (F∝δ) |
| `mechanics.adhesion_enabled` | false | — | Enable EPS-mediated adhesion |
| `mechanics.adhesion_strength` | 1e-12 | N | Maximum adhesion force |
| `mechanics.adhesion_range` | 0.5e-6 | m | Range beyond contact for adhesion |

**Hertzian contact model:** `F = hertz_k * overlap^(3/2)` where `overlap = r_i + r_j - d`. Calibrated from AFM measurements of bacterial elastic modulus (~0.1–1 MPa). Only applies when cells physically overlap (`overlap > 0`).

Mechanical mobility uses the existing `vbf_viscosity` value, so that
parameter also sets the Stokes drag scale for contact and adhesion relaxation.
The mechanics summary writes `mechanics/displacement_clamps` and
`mechanics/cumulative_displacement_clamps` to expose use of the per-step
displacement safety cap.

`fixes.metabolism.bacteriostasis_threshold` is the threshold used to classify
the instantaneous `bacteriostatic_live_agents` stock. Its default of `1e-6 /s`
identifies a viable non-reproducing state on the model's simulation horizons.
It does not kill cells or cause starvation mortality.
Each agent's accumulated mechanics displacement is capped at `0.1 * radius`
per biological step.

**EPS adhesion:** When enabled, cells within `adhesion_range` of contact experience an attractive force that decays linearly with gap distance. Models extracellular polymeric substance (EPS) bridging for biofilm-like clustering.

---

## Conjugation

| Parameter | Config key | Default | Units | Description |
|-----------|------------|---------|-------|-------------|
| `conjugation.pili_length` | `pili_length` | 4e-6 | m | Max F-pilus reach (heterogeneity off) |
| `conjugation.base_transfer_rate` | `base_transfer_rate` | 1e-4 | 1/s | Conjugation events per s per pair |
| `conjugation.shear_critical` | `shear_critical` | 10.0 | 1/s | Critical shear for MPS |
| `conjugation.plasmid_copy_cost` | `plasmid_copy_cost` | 0.02 | — | Metabolic cost per transferred plasmid |
| `conjugation.pili_heterogeneity` | `pili_heterogeneity` | false | — | Enable per-event F-pilus length sampling |
| `conjugation.pili_length_min` | `pili_length_min` | 1e-6 | m | Min F-pilus length (uniform lower bound) |
| `conjugation.pili_length_max` | `pili_length_max` | 4e-6 | m | Max F-pilus length (uniform upper bound) |

**Pili heterogeneity (VADI §55):** In vivo F-pili are 1–4 μm with significant length heterogeneity. When `pili_heterogeneity = true`, each conjugation attempt samples its effective contact radius from `uniform(pili_length_min, pili_length_max)` instead of using the fixed `pili_length`. The expected mean reach is 2.5 μm.

---

## Mutation

| Parameter | Config key | Default | Units | Description |
|-----------|------------|---------|-------|-------------|
| `mutation.bi_duplication_rate` | `bi_duplication_rate` | 1e-5 | per division | BI locus duplication |
| `mutation.bi_recombination_rate` | `bi_recombination_rate` | 5e-6 | per division | BI locus recombination |
| `mutation.receptor_mutation_rate` | `receptor_mutation_rate` | 1e-7 | per division | Receptor downregulation |
| `mutation.super_killer_rate` | `super_killer_rate` | 1e-8 | per division | Novel toxin variant |
| `mutation.compensatory_rate` | `compensatory_rate` | 1e-6 | per division | Plasmid cost amelioration |
| `mutation.receptor_reduction` | `receptor_reduction` | 0.1 | — | Expression drop per mutation |
| `mutation.partial_resistance_rate` | `partial_resistance_rate` | 5e-7 | per division | Extracellular loop missense mutation |
| `mutation.compensatory_reduction` | `compensatory_reduction` | 0.005 | — | Per-locus cost reduction |
| `mutation.max_bi_loci` | `max_bi_loci` | 8 | — | Maximum BI clusters per genome |
| `mutation.immunity_escape_prob` | `immunity_escape_prob` | 0.5 | — | Fraction of super-killers with immunity escape |
| `mutation.escape_affinity_lo` | `escape_affinity_lo` | 0.01 | — | Lower bound of reduced binding affinity |
| `mutation.escape_affinity_hi` | `escape_affinity_hi` | 0.3 | — | Upper bound of reduced binding affinity |

---

## OpenMP Threading

| Parameter | Default | Description |
|-----------|---------|-------------|
| `GUTIBM_USE_OPENMP` | `OFF` | CMake option to enable OpenMP parallelism |

**Build with OpenMP:**
```bash
cmake -B build -DGUTIBM_USE_OPENMP=ON
cmake --build build -j$(nproc)
```

**Thread control (runtime):**
```bash
export OMP_NUM_THREADS=8     # limit thread count
export OMP_SCHEDULE=dynamic  # override schedule policy
```

**Parallelized regions:**
- Green's function superposition (`superpose_to_grid`): thread-local accumulation with dynamic scheduling
- QSSA per-receptor bacteriocin field deposition (`bacteriocin_BtuB/FepA/CirA/FhuA`): static schedule over grid cells
- QSSA nutrient depletion: dynamic schedule over agents with atomic grid updates
- Agent metabolism (growth rate + biomass): static schedule, atomic nutrient consumption
- Receptor kill probability: static schedule (precomputed in parallel, applied serially)
- Agent advection and physics: static schedule over agents
- Chemical field reaction application: static schedule over grid cells
- Grid coupling update: static schedule over agents

**Thread safety:** Shared chemical field updates use `#pragma omp atomic` to prevent
race conditions when multiple agents occupy the same grid cell. The mechanical repulsion
loop (pairwise neighbor interactions) remains serial due to cross-agent writes.

---

## GPU Acceleration

| Parameter | Default | Description |
|-----------|---------|-------------|
| `GUTIBM_USE_CUDA` | `OFF` | CMake option to compile CUDA kernels |
| `gpu_enabled` | `false` | Runtime toggle (input file); requires CUDA build |
| `gpu_device_id` | `-1` | CUDA device index; `-1` = `MPI_rank % num_devices` |
| `profile_steps` | `false` | Per-step wall-clock profiling on rank 0 (see `docs/SCALING.md`) |

**Build with CUDA:**
```bash
cmake -B build -DGUTIBM_USE_MPI=ON -DGUTIBM_USE_HDF5=ON -DGUTIBM_USE_CUDA=ON
cmake --build build -j$(nproc)
```

**Example input file:**
```
gpu_enabled true
gpu_device_id 0
```

**Memory:** Default domain (~12.5M cells × 6 species × 2 arrays) uses ~1.2 GB VRAM for the chemical field mirror alone. Plan for ≥4 GB VRAM for typical agent counts.

**Parity:** GPU results use relaxed floating-point tolerance vs CPU (see `tests/test_gpu_smoke.cpp`). Bit-identical reproducibility is not guaranteed.

---

## HDF5 Output (Spec 4 layered schema)

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `hdf5.filename` / `hdf5_file` | `gut_ibm_output.h5` | — | Output file path |
| `hdf5.enabled` | true | — | Master switch (also off when all schedule intervals are 0) |
| `hdf5.schedule.summary` | 1 | steps | Per-step summary stats + globally reduced interval and cumulative event counters, including `mortality_lysis`, `divisions`, and `divisions_by_type` / `cumulative_divisions_by_type` (length-8 mother-division counts by `identity.type`), plus instantaneous `stocks/` and `mechanics/` groups; the latter contains `displacement_clamps` and `cumulative_displacement_clamps` |
| `hdf5.schedule.agents` | 5 | steps | Lightweight agent arrays |
| `hdf5.schedule.grid` | 0 | steps | 3D chemical grids (0 = disabled) |
| `hdf5.schedule.lineage` | 100 | steps | Lineage tracker arrays |
| `hdf5.schedule.genome` | 100 | steps | Full genome / BI locus tables |
| `hdf5.schedule.provenance` | 0 | steps | Per-kill provenance records (0 = disabled) |
| `hdf5.compression` | `gzip` | — | Grid compression: `none` or `gzip` |
| `hdf5.compression_level` | 4 | — | gzip level (0–9) when compression is `gzip` |
| `hdf5.parallel` | false | — | MPI-parallel agent gather on rank 0 |

### Closed midstream restarts (Tier 2)

Separate from the live analysis trail. When enabled, Simulation writes
`{directory}/step_NNNNNN.h5` (create → agents/lineage/genome/grid/summary → close)
every `interval_steps`, plus a final file on exit. AWS `entry.sh` uploads these
immutably and points `latest.json` at the newest.

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `restart.enabled` | false | — | Master switch for closed restart writes |
| `restart.directory` | `restart` | — | Local directory for `step_*.h5` files |
| `restart.interval_steps` | 0 | steps | Cadence (0 = off even if enabled) |
| `checkpoint_file` | — | — | Path to an existing restart/analysis HDF5 to resume |
| `checkpoint_step` | — | — | Optional step group; empty = latest |

Nested JSON example:

```json
"restart": {
  "enabled": true,
  "directory": "restart",
  "interval_steps": 60
}
```

HDF5 nested JSON example:

```json
"hdf5": {
  "file": "output.h5",
  "compression": "gzip",
  "schedule": {
    "summary": 1,
    "agents": 5,
    "grid": 0,
    "lineage": 100,
    "genome": 100,
    "provenance": 0
  }
}
```

File layout: `/summary/step_NNNNNN/`, `/agents/step_NNNNNN/`, `/grid/step_NNNNNN/` (3D, optional gzip), `/lineage/`, `/genome/`. File attributes include `gutibm_version=4`, `nx`, `ny`, `nz`, and `grid_dx_x`, `grid_dx_y`, `grid_dx_z`; legacy `grid_dx` remains readable.

Every HDF5 file also contains a root-level `/run_provenance/` record written
once when the file is first populated. `resolved_config` is the complete
post-default, post-override configuration in parser-compatible JSON, so it
can be saved and fed back to `gut_ibm` to reproduce or fork the run.
`git_sha`, `version`, compile-time feature flags, and `mpi_rank_count` identify
the binary and execution shape. `container_image_digest` and `job_id` are
included only when supplied through `GUTIBM_IMAGE_DIGEST` and
`AWS_BATCH_JOB_ID`; absent optional datasets are not fabricated.
After termination, the same group records `termination_reason_code`,
`termination_step`, and `termination_time`. A dysbiosis halt has
`termination_reason_code=1` and additionally records
`halt_reason_code=1`, `halt_density_cells_per_mL`, `halt_step`, and
`halt_time`. A run that reaches `total_time` records
`completed_total_time=1` and `termination_reason_code=0`; this makes a
guard-censored artifact distinct from a complete-horizon artifact.
The complete termination-code enumeration is `0` for reaching `total_time`,
`1` for a dysbiosis guard halt, and `2` for another early exit such as the
population-stop path.

`/run_provenance/` is deliberately separate from `/provenance/`. The latter
remains the per-kill mechanism record controlled by
`hdf5.schedule.provenance`; it is not run identity or configuration metadata.
The same run-provenance record is present in normal output files and closed
midstream restart/checkpoint files.

---

## Fix Plugins

Optional `fixes` array in the input JSON selects which Fix modules run and in what order.
When omitted, all registered defaults are used in registry order:

`metabolism` → `quorum_sensing` → `bacteriocin` → `receptor` → `prophage` → `motility` → `conjugation` → `cdi` → `mutation` → `mechanics`

| Config key | Maps to | Description |
|------------|---------|-------------|
| `fixes` | `SimulationConfig::enabled_fixes` | JSON string array of Fix names |

Example (growth + mechanics only):

```json
"fixes": ["metabolism", "mechanics"]
```

Unknown Fix names log a warning and are skipped. Register new Fix modules in
`src/fixes/fix_registry.cpp` without editing `simulation.cpp`.

---

## Input Config Format

Simulation configs are strict JSON. Unknown keys and invalid known values abort
by default; set `GUTIBM_STRICT_CONFIG=0` for exploratory warning-and-continue
parsing. Use `"_comment"` (string or array) for human-readable notes — see
[CONFIG_FORMAT.md](CONFIG_FORMAT.md).

## Initial Population

Each strain in `initial_strains` has:

| Field | Default | Description |
|-------|---------|-------------|
| `type` | — | Integer strain identifier |
| `count` | — | Number of initial agents |
| `mu_max` | `5e-4` | Maximum specific growth rate (1/s) for the strain's agents. This is the **only** place the max growth rate is configured — it is a per-strain property (`Agent::mu_max`), scaled each step by the Monod terms in `FixMetabolism` (`mu = mu_max · monod_carbon · monod_iron · monod_b12`). There is no global `metabolism` default growth rate. |
| `plasmids` | `[]` | List of plasmid names (from `PlasmidLibrary`) |
| `conjugative` | `false` | Whether the strain can initiate conjugation (HGT) |
| `cdi_type` | `0` | CDI system identifier delivered by this strain (`0` = none); see [Contact-Dependent Inhibition](#contact-dependent-inhibition-spec-3) |
| `cdi_immunity` | `0` | CDI immunity identifier this strain carries (`0` = none) |
| `receptor_expression` | `{}` | Map of receptor names (`BtuB`, `FepA`, `Tsx`, `FhuA`, `IroN`, `Fiu`, `CirA`, `IutA`) to expression levels in `[0, 1]`; values below `0.2` make the founder resistant |

Example:
```json
{
  "type": 1,
  "count": 1000,
  "mu_max": 5e-4,
  "plasmids": ["ColE1"],
  "conjugative": false
}
```

Delivery-mode chemistry first retries a negative solve with local reductions in
the affected cells. If local reductions cannot restore positivity, it bisects
a single global prescribed-mass factor for 12 iterations and applies the
largest feasible factor. MPI feasibility decisions are collective.
`delivery_reduction_*` remains the original owned prescribed mass minus the
final owned prescribed mass; retry counters include local and bisection solves.
The nutrient-flux summary also emits the minimum rationing factor over the
interval and run, plus an infeasible-step counter for negativity that remains
at factor zero. Delivery uptake is supported with `gpu_enabled=true`:
replicated single-rank runs within the Route-B device delivery line limit
(≤ 512) run device delivery and CUDA delivery prepare/commit
(`device_delivery`), while configurations outside that scope fall back cleanly
to host-forced delivery (`host_forced_delivery`) recorded in
`/run_provenance/chemistry_placement` (see [`CUDA_DELIVERY_PARITY.md`](CUDA_DELIVERY_PARITY.md)).

---

## Closure & Memory Guards

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `closure.enforce_delivery_realization` | `true` | bool | Terminate with `closure_violation` if delivery demand produces zero realized removal past the grace window |
| `closure.zero_realization_grace_steps` | `5` | steps | Consecutive zero-realization delivery steps tolerated before halting |
| `closure.enforce_reaction_clip` | `false` | bool | Halt when interval reaction clipping exceeds `reaction_clip_tolerance_fraction` |
| `closure.reaction_clip_tolerance_fraction` | `0.0` | fraction | Maximum tolerated clipped reaction fraction when `closure.enforce_reaction_clip` is enabled |
| `memory.max_host_chemical_gb` | `0.0` | GiB | Maximum node-total host RAM allowed for `ChemicalField` allocations across local MPI ranks (`0.0` uses 90% of `/proc/meminfo` `MemAvailable`) |
| `memory.replicated_oom_policy` | `"error"` | — | Action when `replicated` `ChemicalField` exceeds the host budget: `"error"` (fail before allocating), `"auto_slab"` (switch to `slab` when compatible), or `"warn"` |

---

## Multiscale Layer 2 & Layer 3 (Spec 13)

Key Layer-2 live-patch and audit controls (full Layer-2/Layer-3 schema in [`SPEC13_MULTISCALE.md`](SPEC13_MULTISCALE.md)):

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `layer2.audit.patch_index` | `-1` | index | Single live Layer-1 audit patch slot (`-1` disables) |
| `layer2.audit.patch_indices` | `[]` | index[] | Multi-slot live Layer-1 patch indices (`0..N`) |
| `layer2.live_physics_mode` | `"ladder_compat"` | — | Live-slot physics preset: `"ladder_compat"`, `"ladder_delivery"`, or `"inherit"` |
| `layer2.live_crypt_flow_for_crypt_patches` | `false` | bool | Enable crypt flow refugia on live `Crypt` patches (auto-enabled by `"inherit"`) |
| `layer2.live_crypt_contraction_shelter_scale` | `0.0` | fraction | Contraction shelter scaling `[0, 1]` to avoid double-counting crypt shelter |
| `layer2.live_inherit_oxygen` | `false` | bool | Inherit outer `oxygen` and `k_ROS_*` settings into live slots (auto-enabled by `"inherit"`) |
| `layer2.live_align_patch_table_delivery` | `false` | bool | Align live-slot `uptake_limit="delivery"` with `PatchTable` (auto-enabled by `"ladder_delivery"`) |
| `layer3.<region>_mucosal_area_m2` | `0.10` before host-preset application | m² | Gross mucosal surface of a Layer-3 region (`cecum`, `transverse`, `descending`); scales luminal reattachment attempts by simulated patch area / region area. Applying `human_mri` replaces the generic flat-key construction default with `0.087 / 0.098 / 0.115` m² C/T/D (29.1%/32.7%/38.3% of 0.30 m²). Helander & Fändriks 2014 (DOI 10.3109/00365521.2014.898326): ~2 m² large-intestine mucosa at ~6.5× microvillar amplification → ~0.3 m² gross, Grade B for the colonic total. MRI/electromagnetic-capsule studies validate segment-resolved length measurement (Mark 2017, DOI 10.1111/codi.13810; Alqarni 2025, DOI 10.1111/nmo.70215), but the exact split is the locked ADV-018 specification (Grade C), not a directly retrieved table value |
| `layer3.<region>_scalar_mix_h` | `0.0` | h | Optional scalar-transport mixing e-folding time for luminal carbon/acetate replenishment (`cecum`, `transverse`, `descending`); `0.0` (default) couples scalar mixing identically to cell washout (`mix = washout`, `tau_mix = transit_h`). Positive values decouple solute replenishment from cellular washout |
| `mucus_dualzone.enabled` | `false` | bool | Opt-in 150 µm inner/outer mucus steric barrier (Track A PR-A1) |
| `mucus_dualzone.inner_thickness_m` | `100e-6` | m | Inner dense-mucus/barrier thickness; effective total mucus depth must exceed it |
| `mucus_dualzone.inner_penetration` | `0.05` | fraction | Steric penetration into the inner layer in `[0,1]` |
| `mucus_dualzone.outer_radial_turnover_per_s` | `0.0` | 1/s | Outer-layer washout rate |
| `mucus_dualzone.lumen_top_carbon_robin` | `false` | bool | Luminal z=Lz Robin carbon reservoir; rejected when carbon z-gradient is enabled |
| `mucus_dualzone.lumen_top_carbon_conc_mol_m3` | `1e-2` | mol/m³ | Luminal carbon reservoir concentration |
| `mucus_dualzone.lumen_top_carbon_transfer_m_per_s` | `2e-6` | m/s | Luminal carbon Robin transfer coefficient |
| `layer2.inner_penetration` | `-1.0` sentinel | fraction | Smooth steric inner-mucus penetration in `[0,1]`; omission preserves the internal `-1.0` sentinel and legacy `mucus_accessibility` behavior; if supplied, values must be in `[0,1]` |
| `layer2.outer_retention` | `-1.0` sentinel | fraction | Smooth outer-mucus gel retention in `[0,1]`; omission preserves the internal `-1.0` sentinel and legacy `mucus_accessibility` behavior; if supplied, values must be in `[0,1]` |
| `layer2.lattice_enabled` | `false` | bool | Opt-in 2D Layer-2 patch lattice with Moore-neighborhood dispersal |
| `layer2.lattice_nx` / `layer2.lattice_ny` | `10` / `10` | count | Lattice dimensions; product must equal `layer2.n_patches` |
| `layer2.patch_spacing_um` | `75.0` | µm | Inter-patch lattice pitch |
| `layer2.lattice_p_local` | `0.90` | fraction | Fraction of lattice migration routed to the local 8-neighbor ring |
| `layer2.lattice_periodic_bc` | `true` | bool | Periodic lattice boundary; `false` clamps neighbor indices at the bounded lattice edge |
| `layer2.use_patch_table_v2` | `false` | bool | Use external PatchTableV2 surrogate; requires `layer2.patch_table_v2_path` unless the explicit reference/test escape is enabled |
| `layer2.patch_table_v2_path` | empty | path | External validated PatchTableV2 JSON artifact |
| `layer2.allow_reference_patch_table_v2` | `false` | bool | Explicit escape allowing the embedded reference table for tests/probes; not a production calibration claim |
| `layer2.genotype_aware_tabulated` | `false` | bool | Enable genotype/role-resolved dual-stratum tabulated ecology |
| `Layer2Config::strain_colicin_roles` | `[]` | programmatic vector | Optional per-strain roles (`neutral`, `producer`, `sensitive`, `resistant`); currently no input-parser key. When empty, genotype-aware mode infers roles from strain plasmids/receptor state |
| `layer2.colicin_receptor` | `BtuB` | receptor | Reduced-kernel colicin receptor (`BtuB`, `FepA`, `CirA`, or `FhuA`) |
| `layer2.colicin_ligand_conc_mol_m3` | `1e-9` | mol/m³ | Competitive ligand concentration for the reduced colicin kernel |
| `layer2.sos_basal_lysis_rate_per_s` | `1e-5` | 1/s | Basal producer lysis hazard in the reduced genotype-aware kernel |
| `layer2.use_dualzone_150um_stratum` | `false` | bool | Use 100/50 µm inner/outer stratum accounting in Option-B patches |
| `layer3.use_patch_table_v2` / `layer3.patch_table_v2_path` | `false` / empty | bool/path | Propagate PatchTableV2 selection to every regional Layer-2 segment; same fail-closed external-artifact rule as Layer 2 |
| `layer3.use_dualzone_150um_stratum` | `false` | bool | Propagate the 150 µm dual-zone stratum contract to regional segments |
| `layer3.deposit_stratum` / `layer3.<region>_deposit_stratum` | `outer` | enum | Luminal deposit target; `inner_direct` is parsed as a reserved invasive test mode but currently fails closed as unsupported in `ColonicChain` |
| `layer3.inner_penetration` / `layer3.<region>_inner_penetration` | `-1.0` sentinel | fraction | Global or regional smooth inner-barrier override; omit to preserve Layer-2 inheritance, and supply only `[0,1]` values |
| `layer3.outer_retention` / `layer3.<region>_outer_retention` | `-1.0` sentinel | fraction | Global or regional smooth outer-retention override; omit to preserve Layer-2 inheritance, and supply only `[0,1]` values |
| `layer3.ligand_b12_mol_m3` / `layer3.<region>_ligand_b12_mol_m3` | `1e-9` | mol/m³ | BtuB ligand concentration propagated into the reduced receptor-competitive colicin kernel |
| `layer3.ligand_iron_mol_m3` / `layer3.<region>_ligand_iron_mol_m3` | `5e-5` | mol/m³ | Iron-receptor ligand concentration propagated into the reduced receptor-competitive kernel |
| `layer2.pulses` | `[]` | object[] | Scheduled Layer-2 perturbation pulses (JSON array; see [`SPEC13_MULTISCALE.md`](SPEC13_MULTISCALE.md)) |

---

## Temperate Prophage (Spec 14)

Default-off temperate prophage carriage, Hill DNA-damage induction, virion diffusion/adsorption, and superinfection immunity (`FixProphage`, registered as `"prophage"`). Full mathematical specification and empirical presets (`examples/prophage_presets/`) are in [`SPEC14_PROPHAGE_MODULE.md`](SPEC14_PROPHAGE_MODULE.md).

| Parameter | Default | Units | Description |
|-----------|---------|-------|-------------|
| `prophage.enabled` | `false` | bool | Enable `FixProphage` and register the continuum `virion` field |
| `prophage.lysogen_prevalence_init` | `0.0` | fraction | Initial founder genomic prophage carriage fraction in `[0, 1]` (confers `has_prophage_immunity`; overridable per strain via `initial_strains[].lysogen_prevalence`) |
| `prophage.active_inducible_fraction` | `1.0` | fraction | Conditional fraction of prophage carriers with excision/lysis-competent prophage (`has_inducible_prophage`; overridable per strain) |
| `prophage.k_spont` | `1.2e-7` | 1/s | Basal spontaneous prophage induction hazard per active lysogen |
| `prophage.k_max_damage` | `5.0e-4` | 1/s | Maximum DNA-damage-stimulated Hill induction hazard |
| `prophage.K_damage` | `1.0e-7` | driver units | Half-saturation constant for the DNA-damage Hill induction response |
| `prophage.hill_n` | `2.0` | — | Cooperativity exponent for DNA-damage Hill induction |
| `prophage.burst_size` | `50.0` | virions/lysis | Free virions released upon lytic induction or lytic superinfection |
| `prophage.D_virion` | `4.0e-12` | m²/s | Mucus virion diffusion coefficient (with optional `prophage.virion_retardation >= 1.0`) |
| `prophage.k_adsorb` | `2.0e-16` | m³/s | Per-cell virion adsorption rate constant |
| `prophage.lysogeny_prob` | `0.20` | fraction | Probability that productive adsorption on a non-immune cell converts it to a lysogen rather than lysing it |
