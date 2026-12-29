# GutIBM Input Config Format

GutIBM simulation configs are **strict JSON objects**. They validate with standard
JSON tools (`python -m json.tool`, `jq`, IDE parsers) and are loaded by
`InputParser::parse()` via the built-in JSON document parser.

For **batch parameter scans** (multiple runs from one manifest), see
[BATCH_RUNNER.md](BATCH_RUNNER.md) — a separate JSON schema from simulation input.

## Comment convention

JSON does not support `//` or `/* */` comments. Use a metadata field instead:

```json
{
  "_comment": [
    "Human-readable notes about this scenario.",
    "Second line is fine — string or array of strings."
  ],
  "total_time": 86400
}
```

Keys starting with `_` are ignored by the parser (except as documentation).

## Top-level structure

| Key | Type | Description |
|-----|------|-------------|
| `_comment` | string or string[] | Documentation only (ignored) |
| `total_time`, `bio_dt`, … | number | Scalar parameters — see [PARAMETERS.md](PARAMETERS.md) |
| `initial_strains` | array | Strain objects with `type`, `count`, `plasmids`, `receptor_expression`, … |
| `fixes` | string[] | Fix plugin names in execution order (empty = all registered) |
| `oxygen.enabled`, `acetate.enabled`, … | bool | Nested toggles via dot keys |
| `plasmid_overrides` | object | Per-plasmid overrides (`retardation`, `diff_coeff`, `burst_size`, …) |
| `carbon` / `carbon2` | object / dot keys | Primary carbon delivery/boundary controls and opt-in secondary private substrate |
| `culture` | object / dot keys | In-vitro dilution and spatial-mixing assay controls |
| `mucus_dualzone` | object / dot keys | Opt-in 150 µm inner/outer mucus steric-barrier controls |
| `layer2` / `layer3` | object / dot keys | Spec 13 multiscale segment and colon-chain configuration, including PatchTableV2/lattice/interface-contract keys |
| `prophage` | object / dot keys | Spec 14 temperate prophage carriage, Hill induction, and virion parameters |
| `qssa` | object / dot keys | QSSA toxin evaluation and FMM near/far partitioning |
| `memory` | object / dot keys | Host chemical-field RAM budget and replicated multi-rank OOM policy |
| `checkpoint_file` | string | HDF5 checkpoint for restart |
| `checkpoint_step` | string | Optional step group name to restore |
| `restart` | object | Closed midstream restart writer (`enabled`, `directory`, `interval_steps`) |

## Fix selection

Registered Fix plugins (default execution order when `fixes` is omitted):

```
metabolism → quorum_sensing → bacteriocin → receptor → prophage → motility → conjugation → cdi → mutation → mechanics
```

Override with a `fixes` array:

```json
{
  "fixes": ["metabolism", "bacteriocin", "receptor", "conjugation", "mutation"]
}
```

## Feature toggles (Spec 1 & 3)

Many subsystems use **dot-key toggles** in flat JSON:

| Key | Default | Subsystem |
|-----|---------|-----------|
| `oxygen.enabled` | false | Epithelial O₂ gradient, aerobic boost, ROS→SOS |
| `acetate.enabled` | false | Dynamic acetate production/scavenging |
| `mucin.enabled` | false | Mucin glycoprotein field + liberation |
| `protease.enabled` | true | Toxin protease decay in QSSA |
| `fur.enabled` | false | Fur-regulated iron receptor expression |
| `cdi.enabled` | false | Contact-dependent inhibition |
| `motility.enabled` | true | Run-and-reorient swimming with isotropic 3D tumbling (Spec 10v2 behavioral modes) |
| `quorum_sensing.enabled` | false | AI-2 production / Lsr import / chemotaxis (Spec 11) |
| `prophage.enabled` | false | Temperate prophage carriage, SOS/damage induction, and virion field (Spec 14) |
| `crypts_enabled` | false | Crypt refugia (zero-flow zones) |
| `adaptive_dt_enabled` | false | CFL-like adaptive biological timestep |
| `qssa.use_fmm` | false | Barnes–Hut FMM far-field acceleration (legacy `use_fmm` accepted) |
| `qssa.fmm_near_cutoff` | unset (legacy `toxin_cutoff`) | Exact FMM near/far partition; set below the periodic patch width on small campaign domains |
| `chemistry.toxin_evaluation` | `"grid"` | Toxin exposure mode: `"grid"` or `"agents"` |
| `chemistry.toxin_lumping` | `"per_receptor"` | Toxin spatial model: receptor-specific fields or one all-source field |
| `chemistry.species_subset` | `"full"` | Scientific species set: `"full"`, `"nutrient_only"`, or `"carbon_only"` |
| `gpu_enabled` | false | CUDA GPU path (CUDA build required) |

Full parameter lists: [PARAMETERS.md](PARAMETERS.md).

Strict JSON does **not** accept a nested top-level `"oxygen": { ... }` object.
Emit scalar dotted keys instead (for example `"oxygen.preset"` followed by
explicit `"oxygen.*"` overrides); preset/override application is order-sensitive.

`chemistry.species_subset` is a modelling position, not a performance switch.
`full` preserves the historical species set. `nutrient_only` removes
bacteriocin fields and disables bacteriocin production/QSSA and receptor
killing. `carbon_only` retains only carbon and additionally disables oxygen,
acetate, ethanolamine, mucin, siderophore, ferrichrome, quorum sensing, and
motility taxis terms that read removed fields, Fur regulation, iron/B12/eut
uptake terms, the VBF iron sink, and dynamic mucin. Zeroing the VBF iron sink
and disabling dynamic mucin are intentional parts of the subset, not hidden
parameter overrides. The selected subset and exhaustive disabled mechanisms
are printed at startup. An enabled mechanism whose required species is absent
is a `ConfigError` naming the mechanism, species, and enabling configuration
key; absence is never interpreted as an intentional disable.

## Per-strain fields

`initial_strains[]` objects support simulation-specific overrides:

```json
{
  "type": 1,
  "count": 120,
  "mu_max": 5.5e-4,
  "growth_rate_multiplier": 1.0,
  "can_utilize_carbon2": 0.0,
  "plasmids": ["ColE1", "ColB"],
  "conjugative": true,
  "receptor_expression": {"BtuB": 1.0, "FepA": 1.0},
  "cdi_type": 1,
  "cdi_immunity": 1
}
```

## Assay and multiscale surfaces

Track D assay controls are opt-in and default off/neutral:

```json
{
  "culture": {
    "dilution_rate": 1.111e-4,
    "mix_positions_each_step": false
  },
  "initial_population": {"async_cell_cycle": true},
  "carbon": {
    "bulk_chemostat_mode": true,
    "boundary_conc": 5.0e-3,
    "initial_conc": 5.0e-6
  },
  "carbon2": {
    "enabled": true,
    "boundary_conc": 5.0e-3,
    "Km": 5.0e-3,
    "diffusivity": 5.0e-10
  },
  "bacteriocin.exogenous_conc.ColE1": 1.0e-6,
  "bacteriocin.exogenous_decay_rate": 0.0,
  "bacteriocin.couple_dilution_washout": true
}
```

`carbon2` is meaningful only when at least one strain has positive
`can_utilize_carbon2`. `growth_rate_multiplier` must be finite and positive.
Bulk-chemostat carbon mode is incompatible with carbon z-gradient forcing and
spatial `metabolism.uptake_limit` modes `voxel`/`sherwood`;
invalid combinations are `ConfigError`s.

Track A multiscale keys are likewise opt-in:

```json
{
  "mucus_dualzone": {
    "enabled": true,
    "inner_thickness_m": 100e-6,
    "inner_penetration": 0.05,
    "lumen_top_carbon_robin": true
  },
  "layer2": {
    "enabled": true,
    "n_patches": 100,
    "lattice_enabled": true,
    "lattice_nx": 10,
    "lattice_ny": 10,
    "inner_penetration": 0.05,
    "outer_retention": 0.8,
    "use_patch_table_v2": true,
    "patch_table_v2_path": "calibrated_patch_table_v2.json",
    "genotype_aware_tabulated": true,
    "use_dualzone_150um_stratum": true
  },
  "layer3": {
    "enabled": true,
    "use_patch_table_v2": true,
    "patch_table_v2_path": "calibrated_patch_table_v2.json",
    "deposit_stratum": "outer",
    "ligand_b12_mol_m3": 1.0e-9,
    "ligand_iron_mol_m3": 5.0e-5
  }
}
```

`use_patch_table_v2` is fail-closed without a validated external table path.
`allow_reference_patch_table_v2=true` exists for tests/reference probes only.
See [`MULTISCALE_REDESIGN_TRACKS.md`](MULTISCALE_REDESIGN_TRACKS.md) before
using these keys in a campaign.

## Example (minimal)

```json
{
  "_comment": "Resident colony with colicin production",

  "total_time": 86400,
  "bio_dt": 60,
  "seed": 42,

  "domain_x": 0.001,
  "domain_y": 0.001,
  "domain_z": 0.0001,
  "grid_dx": 2e-6,
  "domain": {
    "chemistry_stride": {"x": 1, "y": 1, "z": 1},
    "grid_halo_width": 1
  },

  "initial_strains": [
    {
      "type": 1,
      "count": 500,
      "mu_max": 5.5e-4,
      "plasmids": ["ColE1", "ColB"],
      "conjugative": true
    }
  ],

  "hdf5_file": "output.h5",
  "hdf5": {
    "schedule": {
      "summary": 60,
      "agents": 60,
      "grid": 0,
      "lineage": 100,
      "genome": 100,
      "provenance": 0
    }
  }
}
```

## Checkpoint restart

```json
{
  "checkpoint_file": "checkpoint.h5",
  "checkpoint_step": "step_000100",
  "total_time": 172800
}
```

Same-seed, same-rank-count restarts restore serialized per-rank simulation and
immigration RNG state for bitwise continuation (`hdf5_rng_replay`); changing
`seed` or MPI rank count reseeds the RNG for a population-state fork.

## Validation

From the repo root:

```bash
bash scripts/validate_config_json.sh
```

CI runs this on every push to ensure examples and parser fixtures remain valid JSON.

## Legacy line-oriented format

If a file does not begin with `{`, `InputParser` falls back to the legacy
line-oriented `key: value` parser. New configs should use strict JSON.

## Related documents

| Document | Content |
|----------|---------|
| [PARAMETERS.md](PARAMETERS.md) | All keys, defaults, units |
| [MECHANISMS.md](MECHANISMS.md) | Biological basis per Fix |
| [BATCH_RUNNER.md](BATCH_RUNNER.md) | Multi-run sweep manifests |
| [MULTISCALE_REDESIGN_TRACKS.md](MULTISCALE_REDESIGN_TRACKS.md) | Track A/D implementation state, validation boundaries, and measured readouts |
