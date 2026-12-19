# Multiscale Redesign Tracks and In-Vitro Assay Surfaces

**Status date:** 2026-12-19. This is the canonical implementation map for the
Track A (multiscale Option B) and Track D (in-vitro assay control) work merged
in PRs #555-#567 and related corrective PRs through #590. It separates shipped
mechanisms, measured readouts, and still-open boundaries; do not treat the
presence of a parser key as evidence that a campaign has been validated.

## Quick status matrix

| Surface | Shipped state on `main` | Validation state |
|---|---|---|
| Stiff-sink coupled oxygen solver | Automatic only when oxygen delivery, no oxygen z-gradient, and a stiff VBF sink meet the activation test; otherwise the legacy directional solver is unchanged. Luminal Robin and stiff oxygen force a host fallback for GPU diffusion. | `layer1_o2_positivity`, `nutrient_diffusion`, MPI/slab regressions. The pre-PR-A1 negative-O2 measurements below are historical evidence for the fix, not a current claim. |
| 150 µm dual-zone mucus | Opt-in Layer-1/Layer-2 geometry and steric barrier. `lumen_top_carbon_robin` fails closed with an enabled carbon z-gradient; dual-zone mucus requires positive outer-layer depth. | Parser and inventory-closure regressions; no production campaign calibration claim. |
| PatchTableV2 | Schema, loader/interpolator, calibration-campaign generator/reducer, and genotype-aware ecology are shipped. **No calibrated production PatchTableV2 artifact is committed under `data/`**; `use_patch_table_v2` requires an external table path unless the explicit test/reference escape is enabled. | Unit/schema/reducer tests plus calibration harness self-checks. The 180-job calibration campaign is machinery, not a completed validated table. |
| Layer-2 lattice / genotype-aware ecology | Opt-in 2D Moore-neighborhood patch lattice, smooth decoupled inner/outer mucus barrier, dual-stratum genotype census, colicin role bookkeeping, and order-invariant continuous ledger. | `patch_table_v2`, `layer2_lattice_colicin`, checkpoint/lattice regressions. Ecological parameterization remains campaign-dependent. |
| Microscopy forward operators | Typed microscopy presets, outer/inner ratios, Moran's I, lean snapshot schema, and scoring bridge are in `python/gut_ibm_tools/forward_ops/`. | Synthetic operator tests; not a calibrated microscope/probe model. |
| Lean microscopy HDF5 snapshots | C++ writer emits `/snapshots/step_*/agents`, `z_profiles`, and `lattice_summary` in the Python packed-schema contract. | `segment_microscopy_io` round-trip/layout tests. |
| Live-slot checkpointing | `MucusSegment` checkpoints persist live audit slots under `/live_slots/`; Layer-3 chain checkpoints embed each regional segment checkpoint tree atomically. ADV-013's older statement that live-slot checkpointing is impossible is obsolete. | Layer-2/3 checkpoint tests and ADV-014 exact daily restart chains. |
| Layer-3 interface contract | Region-level inner/outer stratum observables, patch-table versioning, ligand propagation, and outer-stratum luminal deposits are shipped opt-in; `inner_direct` is parsed but currently fails closed as unsupported. | `layer3_interface_contract`; the chain timeseries still has region aggregate columns, not a full per-strain longitudinal census. |
| Track D assay controls | Opt-in bacteriocin dilution washout, well-mixed bulk carbon/carbon2 chemostat, asynchronous founder cell cycle, global position mixing, per-strain growth multiplier, and exogenous bacteriocin filtrate. | Unit/integration coverage for each control; ADV-013 protocol is still held pending operating-envelope/protocol audit. |

## Track A — multiscale Option B implementation surface

### PR-A1: oxygen positivity and dual-zone mucus

The stiff oxygen path is not a global solver replacement. It activates only for
oxygen when delivery uptake participates, no oxygen z-gradient is enabled, and
`max(vbf_sink_rate) * dt / 3 >= 0.5`. In that regime lateral diffusion is kept
separate while the z solve carries diffusion, epithelial boundary exchange, VBF
sink, and first-order agent demand in one nonnegative implicit column solve.
The solver reconciles realized uptake/VBF mass after the solve and exposes
`negative_o2_excursions` as a counter; the intended stiff-path value is zero.
Outside that activation envelope the historical solver path is retained.

`mucus_dualzone` is an opt-in 150 µm inner/outer mucus representation:

| Key | Default | Meaning |
|---|---:|---|
| `mucus_dualzone.enabled` | `false` | Enable inner dense/outer loose mucus geometry |
| `mucus_dualzone.inner_thickness_m` | `100e-6` | Inner barrier thickness in m |
| `mucus_dualzone.inner_penetration` | `0.05` | Steric entry probability/fraction in `[0,1]` |
| `mucus_dualzone.outer_radial_turnover_per_s` | `0.0` | Outer-layer washout rate in `1/s` |
| `mucus_dualzone.lumen_top_carbon_robin` | `false` | Add a Robin carbon reservoir at luminal `z=Lz` |
| `mucus_dualzone.lumen_top_carbon_conc_mol_m3` | `1e-2` | Luminal carbon reservoir |
| `mucus_dualzone.lumen_top_carbon_transfer_m_per_s` | `2e-6` | Luminal transfer coefficient |

The parser rejects a luminal top-carbon Robin boundary combined with an enabled
carbon z-gradient, because the gradient overwrite would otherwise erase the
Robin layer. It also rejects dual-zone configurations whose effective mucus
depth does not exceed the inner thickness. In Layer-2 live patches the effective
depth is `layer2.patch_depth_m`; standalone Layer-1 uses the domain z depth.

### PR-A2: PatchTableV2 surrogate tensor

`src/layer2/patch_table_v2.*` loads a strict JSON-schema locked-physics
surrogate tensor keyed by supply, oxygen regime, and geometry stratum. The schema
requires at least the baseline 30 grid entries (5 supply levels x 3 oxygen regimes
x 2 geometry strata) and permits additional supply-axis entries. It stores areal
carrying capacities (`K_inner_per_mm2`, `K_outer_per_mm2`) and scales by patch
basal area, not volume. `data/patch_table_v2_schema.json` and
`scripts/generate_patch_table_v2_campaign.py` define the schema and calibration
harness.

Operational rule: `use_patch_table_v2=true` is intentionally fail-closed without
`patch_table_v2_path`. `allow_reference_patch_table_v2=true` is for tests and
reference probes, not evidence of a calibrated production table.

### PR-A3: smooth barrier, patch lattice, genotype-aware tabulated ecology

Opt-in Layer-2 keys:

| Key | Default | Meaning |
|---|---:|---|
| `layer2.inner_penetration` / `outer_retention` | `-1.0` sentinel | Decoupled smooth mucus barrier; omission preserves the internal `-1.0` sentinel and legacy `mucus_accessibility` behavior; if supplied, values must be in `[0,1]` |
| `layer2.lattice_enabled` | `false` | Enable a 2D patch lattice |
| `layer2.lattice_nx` / `lattice_ny` | `10` / `10` | Lattice dimensions; product must equal `n_patches` |
| `layer2.patch_spacing_um` | `75.0` | Inter-patch pitch in µm |
| `layer2.lattice_p_local` | `0.90` | Fraction routed to the 8-neighbor Moore ring |
| `layer2.lattice_periodic_bc` | `true` | Periodic lattice wrapping; false clamps neighbor indices at the bounded lattice edge |
| `layer2.use_patch_table_v2` / `patch_table_v2_path` | `false` / empty | External surrogate table selection |
| `layer2.genotype_aware_tabulated` | `false` | Track strain/role-resolved inner, outer, and pool populations |
| `Layer2Config::strain_colicin_roles` | empty | Optional programmatic per-strain role vector; there is no input-parser key as of 2026-12-19. When empty, roles are inferred from founder plasmids/receptor state |
| `layer2.colicin_receptor` | `BtuB` | Receptor used by the tabulated colicin kernel |
| `layer2.colicin_ligand_conc_mol_m3` | `1e-9` | Competitive ligand concentration for that receptor |
| `layer2.sos_basal_lysis_rate_per_s` | `1e-5` | Basal producer lysis hazard in the reduced kernel |
| `layer2.use_dualzone_150um_stratum` | `false` | Use the 100/50 µm inner/outer stratum contract |

The reduced genotype-aware kernel is a tabulated ecological approximation. It is
not the Layer-1 `FixBacteriocin -> QSSA -> FixReceptor` mechanism chain. Explicit
mechanism-dynamics keys are still rejected as dead knobs in a purely tabulated
segment/chain; use live audit patches when the campaign question depends on the
full mechanism chain.

### PR-A4a/PR-A4b: microscopy operators and lean snapshots

Python `forward_ops` is the canonical assay boundary. It includes:

- `DUNCAN_2021_150UM_CONFIG` for 150 µm outer/inner microscopy comparisons;
- `MONDRAGON_2022_75UM_CONFIG` for crypt-lattice-scale fields of view;
- finite outer/deep intensity ratios, log2 fold change, and 2D periodic Moore
  Moran's I;
- typed lean snapshot readers/writers whose byte layout matches the C++ writer.

The C++ `segment_microscopy_io` writer emits compressed HDF5 groups
`/snapshots/step_<NNNNNN>/agents`, `z_profiles`, `z_bins_um`, and
`lattice_summary`. Use these lean snapshots for z-resolved microscopy scoring;
the aggregate chain timeseries does not carry z coordinates.

### PR-A5: Layer-2 -> Layer-3 interface contract

Layer 3 propagates patch-table selection, dual-zone stratum use, ligand
concentrations, deposit stratum, and smooth barrier parameters into each regional
`MucusSegment`. `DepositStratum::Outer` is the physical default. `InnerDirect` is a reserved
barrier-bypassing invasive test mode but currently fails closed as unsupported
in `ColonicChain`; it is not executable evidence.
Region micro-ecology exports expose inner/outer cell counts, pool cells,
patch-table version, and genotype/guild vectors at the C++ interface. Provenance
JSON includes region inner/outer occupancy and table version; the CSV timeseries
remains an aggregate region ledger and is not a per-strain census.

## Track D — in-vitro assay controls

All controls default off/neutral and are intended for assay emulation, not as
new physiological defaults.

| Control | Keys | Behavior |
|---|---|---|
| Bacteriocin dilution washout (PR-D1) | `culture.dilution_rate`, `bacteriocin.couple_dilution_washout` | When enabled and `D>0`, burst decay uses proteolytic decay plus `D`; continuous secretion uses `D` as the culture-scale washout floor in `max(local advective washout, D)`, replacing the legacy arbitrary fallback rather than double-counting it. Burst release mass remains tau-invariant; washout does not discard unreleased burst inventory. |
| Well-mixed bulk carbon (PR-D2) | `carbon.bulk_chemostat_mode`, `carbon.boundary_conc`, optional `carbon.initial_conc`, `culture.dilution_rate` | Replaces the spatial carbon PDE with an implicit well-mixed bulk ODE, including VBF and maintenance terms. Rejects spatial carbon z-gradients and spatial `metabolism.uptake_limit` modes `voxel`/`sherwood`. |
| Asynchronous founders (PR-D2) | `initial_population.async_cell_cycle` | Draws founder biomass from the steady-state exponential age/mass distribution rather than synchronizing all founders at one mass. |
| Secondary private carbon (PR-D3) | `carbon2.*`, `initial_strains[].can_utilize_carbon2` | Adds a second substrate with additive capped Monod carbon limitation and exact stoichiometric uptake splitting. Works in bulk-chemostat mode and in spatial delivery/sherwood modes; registering CARBON2 disables the GPU chemistry pipeline and uses the host chemistry implementation. |
| Exogenous filtrate (PR-D4) | `bacteriocin.exogenous_conc.<toxin>`, `bacteriocin.exogenous_decay_rate` | Adds a uniform cell-free bacteriocin background even with zero producers. With dilution coupling enabled, dilution increases the effective exponential decay rate. |
| Global mixing (PR-D4) | `culture.mix_positions_each_step` | Randomizes live agent positions once per biological step using a deterministic stream derived from simulation seed, rank, and step, with MPI redistribution when parallel. |
| Per-strain growth cost (PR-D4) | `initial_strains[].growth_rate_multiplier` | Positive multiplier on founder `mu_max`, inherited through the existing agent state. |

Important chemistry boundary: bulk chemostat mode is a carbon/carbon2 bulk
assay approximation. It is not a general statement that every species is
well mixed, and it deliberately bypasses spatial carbon diffusion and epithelial
carbon boundary overwrite.

## Measured readouts and what they do not mean

### Multiscale diagnostics (pre-PR-A1 engine)

`experiments/multiscale_diagnostics/MULTISCALE_DIAGNOSTICS_READOUT.md` measured
the pre-PR-A1 engine at `ba69b126`:

- compiled PatchTable capacity rows overshot replicated locked-physics peaks at
  2x supply by roughly 4.4-5.8x; this motivated PatchTableV2 recalibration but
  is not evidence that a calibrated V2 table already exists;
- oxygen negative excursions in that engine were associated with the stiff VBF
  sink and disappeared in matched sink-off probes; PR-A1 is the corrective
  solver work, so do not cite those counts as current behavior without rerunning;
- the selected chemostat cells persisted below guard for 72 h but remained
  slowly drifting/oscillatory rather than confirmed practical equilibria;
- JSON-only regional `mucus_accessibility` perturbations were parser-blocked at
  that SHA. That blocker has since been relaxed through host presets and Option
  B keys, so current sensitivity claims need new measurements.

### ADV-013 host-colicin protocol

`experiments/adv013_host_colicin_selection/ADV013_HOST_COLICIN_READOUT.md` is a
frozen pre-audit boundary document. Its batch campaign was intentionally not
launched. Its statements about live-slot checkpoint impossibility predate
PR-A4b/PR-A5 and are obsolete. Still-current cautions are narrower:

- balanced TR-12 turnover analogs are executable at intermediate/high dilution,
  but the frozen design did not validate a sub-guard resident-equilibrium rare
  invader state;
- the low-dilution human-transit endpoint was guard-censored in the measured
  smoke;
- a full 540-cell campaign has no credible cost margin under the frozen founder
  design;
- no biological benchmark verdict is claimed.

Before using ADV-013, reread the current Layer-2/3 implementation rather than
copying its whole capability table.

### ADV-014 longitudinal Layer-3

`experiments/adv014_longitudinal_layer3/LONGITUDINAL_LAYER3_READOUT.md` shows
that exact daily Layer-3 checkpoint restart chains are now practical: the 365-day
single-chain performance probe completed in 53.72 s wall time, while the full
20-seed ensemble took 810.78 s using two local workers; maximum ledger closure
error across accepted daily chunks was 2.51e-11. The scientific result
is mostly a scope/limitation result: longitudinal persistence is deterministic-
reservoir persistence in a closed genotype axis, stool is a boundary flux rather
than a lineage-resolved compartment, multi-species rows are focal-genotype
proxies, and no host immigration or de novo mutation path was executable in that
configuration.

### ADV-015 held-out locked scoring

`experiments/adv015_held_out_scoring/HELD_OUT_LOCKED_READOUT.md` is the current
held-out cautionary baseline. COL-04 is partial and protocol-capped; MUC-QPCR-02
is partial inside the broad empirical interval; most mucosal abundance and
spatial-enrichment targets fail. In particular:

- focal *E. coli* is not an Enterobacteriaceae-family or Proteobacteria census;
- a flat depth-blind ratio is a structural absence of z resolution, not evidence
  of biological mixing;
- SPAT-08's committed direct live-patch proxy terminated early in every seed
  and had no focal cells in both strata, so its nominal optical ratio is not a
  measurable enrichment;
- non-live Layer-3 applies luminal acid inhibition unconditionally even when
  the parsed Layer-1 metabolism key says disabled.

### Prophage Core v2 partial campaign

`experiments/prophage_biocontainment/PROPHAGE_CORE_V2_PARTIAL_188_READOUT.md`
covers exactly 188 completed `vivo_core` arms before cancellation. It is not a
completed-campaign readout. Measured facts include complete target/commensal
extirpation under active ColE1 in susceptible human 1 pM arms, a narrower ColE2
target effect, no positive carbon/oxygen reaction clipping in completed files,
and 56.21 GPU-h in completed outputs. Coverage is deliberately indexed by exact
array cell because Batch completion order is sparse and non-contiguous.

## Operating rules for future work

1. **State the layer executing the mechanism.** Tabulated Layer-2/3 ecology,
   live-patch Layer-1 physics, and Python forward operators are different
   layers. Do not interpret a tabulated kill counter as the full QSSA/receptor
   mechanism or a microscopy score as a physical agent count.
2. **Fail closed on missing artifacts.** PatchTableV2 without a validated table,
   a campaign manifest without digest/S3 identity, or an HDF5 file without the
   needed datasets is missing evidence, not a zero measurement.
3. **Use common time windows.** Dysbiosis and population-stop truncation make
   endpoint-to-endpoint contrasts invalid when arms end at different times.
4. **Do not copy stale capability claims.** Several December readouts were
   written before later Track A PRs. Verify the current tree before repeating a
   checkpoint, parser, or observability limitation.
5. **Keep assay controls opt-in.** Track D keys are controlled in-vitro assay
   surfaces; they must not silently become physiological defaults.
6. **Report measured/inferred/hypothesis separately.** A single seed or a
   structurally depth-blind proxy is hypothesis-generating, not validation.
