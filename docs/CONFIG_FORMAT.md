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
| `layer2` / `layer3` | object / dot keys | Spec 13 multiscale segment and colon-chain configuration |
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
| `motility.enabled` | true | Run-and-reverse swimming (Spec 10v2 behavioral modes) |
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
  "plasmids": ["ColE1", "ColB"],
  "conjugative": true,
  "receptor_expression": {"BtuB": 1.0, "FepA": 1.0},
  "cdi_type": 1,
  "cdi_immunity": 1
}
```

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
