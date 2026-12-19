# Scaling Benchmarks and Profiling

GutIBM targets **10⁶–10⁷** discrete *Enterobacteriaceae* agents. This document
records how to measure performance, interpret results, and choose runtime
parameters for large runs.

## Quick start

```bash
# CI-scale smoke (500 / 1.5k / 3k agents, 1 step, brute-force QSSA)
cd build && ctest -R scaling_benchmark --output-on-failure

# Manual sweep (configurable agent counts and MPI ranks)
bash scripts/run_scaling_benchmark.sh

# Single large run with hotspot profiling
cd build
mpirun -np 4 ./gut_ibm ../examples/scaling_benchmark/input_1e6.json
```

Example configs live in `examples/scaling_benchmark/` (`input_1e5.json`,
`input_1e6.json`).

## Benchmark tooling

| Artifact | Purpose |
|----------|---------|
| `tests/test_scaling_benchmark.cpp` | Fast smoke test; prints `BENCHMARK ...` lines |
| `scripts/run_scaling_benchmark.sh` | Sweeps agent counts × MPI ranks → CSV |
| `profile_steps true` | Per-step hotspot breakdown in `gut_ibm` stdout |

### Environment variables (`run_scaling_benchmark.sh`)

| Variable | Default | Meaning |
|----------|---------|---------|
| `AGENT_COUNTS` | `10000 50000 100000 500000` | Space-separated population sizes |
| `MPI_RANKS` | `1 2 4` | MPI process counts |
| `STEPS` | `5` | Biological steps per run |
| `USE_FMM_THRESHOLD` | `50000` | Enable Barnes-Hut FMM at or above this count |
| `OUT_DIR` | `benchmark_results/` | CSV and log output directory |

Results CSV columns: `timestamp, agents, ranks, use_fmm, wall_s, step_ms,
chemistry_ms, biology_ms, hash_ms, rss_mb`.

### Profiling output

When `profile_steps` is enabled, rank 0 prints mean wall time per phase after
`run()` completes:

This flag also enables Green's-function kernel-evaluation counting. Counting is
disabled otherwise, so unprofiled runs do not perform per-evaluation counter
updates; the resulting total is stored in
`run_provenance/green_function_kernel_evaluations`.

```
Step profile (mean wall time per step, s):
  ghost_exchange=...
  spatial_hash=...
  biology=...
  chemistry=...
  physics=...
  mpi_migrate=...
  cleanup=...
PROFILE_CSV steps=... ghost_s=... hash_s=... biology_s=... chemistry_s=...
```

**Typical hotspots by scale:**

| Scale | Dominant cost | Mitigation |
|-------|---------------|------------|
| &lt; 10⁵ agents | Biology (Fix compute, mechanics) | Reduce enabled fixes; coarser `grid_dx` |
| 10⁵–10⁶ | QSSA chemistry (Green's superposition) | `use_fmm true`, widen `toxin_cutoff` carefully |
| 10⁶+ | Chemistry + MPI ghost exchange | Barnes-Hut FMM + ≥4 MPI ranks; disable HDF5 during tuning |
| Multi-rank | `mpi_migrate`, ghost exchange | Cell-aligned 1D slab along x; keep agents well mixed in x |

## Memory budget

### Chemical grid (fixed per domain)

Default domain 1 mm × 1 mm × 100 µm at `grid_dx = 2 µm`:

```
nx = 500, ny = 500, nz = 50  →  12.5 × 10⁶ cells
```

The finalized default configuration has 11 chemical species (including
siderophore and ferric-enterobactin; 12 when `prophage.enabled = true` or `carbon2.enabled = true`, and 13 when both are enabled). Eleven species × (`conc` + `reac`) ×
8 bytes ≈ **2.2 GB** host memory at `500x500x50` (`~8.20 GiB / rank` at `1000x1000x50` with lazy delivery-vector allocation), independent of agent count. In `replicated` mode each MPI rank holds the full grid, so `Simulation::init()` checks `ChemicalField::evaluate_memory_guard()` (`memory.max_host_chemical_gb`, `memory.replicated_oom_policy`) before allocating and recommends `"chemistry_decomposition": "slab"` for multi-rank campaigns (PR #493). The older
six-species estimate was ≈1.2 GB and is no longer the shipped default.
Doubling domain linearly increases grid memory.

### HDF5 storage model

The storage figures below are raw serialized payloads derived from
`hdf5_storage_model.json`. They exclude HDF5 object metadata and filesystem
allocation. The campaign-domain examples
(`examples/diversity_paradox/input.json` and
`examples/scaling_benchmark/input_1e6.json`) use 2 mm × 2 mm × 100 µm at
`dx = 2 µm`, or 50 million cells.

| Layer | Payload |
|-------|---------|
| Agents | 152 bytes per serialized live agent |
| Lineage | 24 bytes per serialized live agent |
| Genome | 224 bytes per live agent + 56 bytes per BI locus |
| Grid | 8 bytes per cell per selected species |
| Summary | 424 bytes per dump |

Grid output is independent of agent count. At the campaign domain, a full
11-species grid dump is 4.4 GB raw before HDF5 metadata. For a fixed physical
domain, grid output scales as `dx⁻³`; halving `dx` increases cells and grid
payload eightfold. `grid_species = ["all"]` selects every configured species,
while a named list writes only those species.

The default HDF5 compression is gzip level 4, matching the closed-restart
writer. `"none"` remains available for explicitly requested uncompressed
output. The discoverable `examples/fork_profile/input.json` uses gzip and
named species for short branch-from-checkpoint runs.

The fork profile assumes 500 µm × 500 µm × 100 µm at `dx = 5 µm`, or 200,000
cells. A full 11-species grid dump is 17.6 MB raw, independent of agent count.
At 60-second biology steps over two hours (120 steps), grid output every five
steps produces 25 dumps including step zero, or 440 MB (0.44 GB) raw before
compression and metadata. The fork profile selects named species rather than
all 11, so its actual grid payload is lower.

### Per-agent host memory (AoS layout)

Agents are stored as an **array of structs** (`std::vector<Agent>`). Each
`Agent` holds scalars inline; `Genome::bi_loci` is a heap-allocated
`std::vector` (typically 1–2 BI clusters per resident strain).

| Component | Approximate size |
|-----------|------------------|
| `Agent` scalars + `Genome` fixed fields | ~400–500 B |
| Per BI locus (`BICluster`) | ~80 B |
| Vector / allocator overhead | ~50–100 B per agent |

**Rule of thumb:** ~0.5–1.5 KB per agent with default plasmids (`ColE1`+`ColB`).
At 10⁷ agents expect **5–15 GB** for the agent pool alone, before spatial hash,
lineage tracker, and MPI buffers.

Measure on your machine:

```bash
# VmRSS after init, from benchmark test output:
BENCHMARK ... rss_mb=... bytes_per_agent=...
```

### GPU memory (SoA layout)

When CUDA is enabled (`gpu_enabled true`), scalar agent fields and the chemical
grid are mirrored in **structure-of-arrays** device buffers for coalesced kernel
access. See `src/gpu/README.md`.

| Layout | Where | Strength | Weakness |
|--------|-------|----------|----------|
| **AoS** (host) | `AgentPool` | Simple Fix logic; variable `bi_loci` | Poor GPU coalescing; pointer chasing |
| **SoA** (device) | `AgentPoolGpu` | Fast metabolism / GF kernels | Genome still on host; sync each step |

Genomes (`bi_loci`, mutation state) remain on the host by design — full SoA for
variable-length genomes would require indirection tables or a fixed-capacity
locus array. The hybrid approach keeps HGT/mutation on CPU while offloading
Monod growth and QSSA field updates.

**VRAM estimate:** default 11-species grid (~2.2 GB; older 6-species ~1.2 GB) + agent SoA (~32 B × N scalars) + hash buffers.
At 10⁶ agents, plan for **≥ 3 GB** device memory with the default grid.

## GPU numerical parity and reproducibility

The standalone `gpu_reproducibility` diagnostic measured a deterministic
CPU-vs-GPU total-biomass offset of
`rel_diff=4.1241258415305931e-07` with siderophore chemistry disabled, where
GPU metabolism is active. The siderophore-enabled fallback comparison measured
approximately `7e-07`. These are stable numerical offsets associated with the
different CPU and GPU diffusion solves, not evidence of run-to-run
nondeterminism. The diagnostic uses a `1e-5` relative bound, leaving an order
of headroom while remaining much tighter than the `gpu_smoke` 5% bound.

On one Tesla T4, the same siderophore-enabled GPU fixture produced identical
total biomass over two repeats:
`abs_diff=0 rel_diff=0`. This is evidence for that fixture, device, and
two-repeat comparison only; total biomass was the compared output, and GPU
atomic accumulation could still vary with larger populations or more occupied
cells.

The `gpu_reproducibility` CTest runs only five biological steps; longer
host/device interchangeability (including a 1440-step agent-dense science arm)
was subsequently characterized in
[`GPU_PRECISION_CAMPAIGN_2026-09.md`](GPU_PRECISION_CAMPAIGN_2026-09.md). Seven-day
(10,080-step) CPU/GPU interchangeability has not been separately validated.

## Recommended parameters by target scale

| Target agents | `use_fmm` | `fmm_theta` | `toxin_cutoff` | MPI ranks | Notes |
|---------------|-----------|-------------|----------------|-----------|-------|
| ≤ 10⁴ | `false` | — | 200 µm | 1 | Brute-force QSSA is fine |
| 10⁵ | `true` | 0.5 | 200 µm | 1–2 | Enable FMM before chemistry dominates |
| 10⁶ | `true` | 0.5 | 200 µm | 4–8 | Disable HDF5 (`hdf5.enabled: false`) while tuning |
| 10⁷ | `true` | 0.3–0.5 | 150–200 µm | 16+ | May need coarser `grid_dx` or smaller domain |

Additional tuning:

- Set `hdf5.enabled: false` or all `hdf5.schedule.*` intervals to 0 during performance runs.
- `adaptive_dt_enabled false` gives stable step times for benchmarking.
- `profile_steps true` for hotspot identification and kernel-count provenance;
  measure its small instrumentation overhead when comparing wall times.
- Barnes-Hut FMM is the supported far-field path; true higher-order FMM (#29) is
  not required for these benchmarks.
- On patches smaller than the legacy 200 µm `toxin_cutoff`, set
  `qssa.fmm_near_cutoff` below the periodic patch width instead of reducing
  `toxin_cutoff`; the former only changes the exact/aggregated numerical
  partition, while far-field interactions remain in the model.

## Strong vs weak scaling

**Strong scaling:** fixed global agent count, increase MPI ranks. Expect diminishing
returns once ghost layers and migration exceed compute — the 1D x-slab decomposition
limits surface-to-volume improvement.

**Weak scaling:** grow agent count proportionally with ranks (each rank holds
≈ N/P agents). Ideal chemistry time stays flat if FMM + spatial hash remain O(N).

The benchmark script records both dimensions in CSV form for offline plotting.

## MPI validation (#154 / #156)

| Artifact | Purpose |
|----------|---------|
| `tests/test_mpi_four_rank.cpp` | 4-rank slab decomposition, reaction sum, migration, short `run()` |
| `tests/test_cuda_aware_mpi_reaction.cpp` | Env gating + device `MPI_Allreduce` parity when CUDA-aware MPI is available |
| `scripts/run_mpi_scaling_smoke.sh` | Local/HPC smoke for 2- and 4-rank MPI (+ optional GPU MPI test) |

```bash
cd build
ctest -R 'mpi_four_rank|cuda_aware_mpi_reaction' --output-on-failure
bash scripts/run_mpi_scaling_smoke.sh
```

On CUDA-aware clusters (Open MPI with `--with-cuda`, MVAPICH2-GDR, etc.):

```bash
export GUTIBM_CUDA_AWARE_MPI=1
mpirun -np 4 --oversubscribe ./gut_ibm examples/scaling_benchmark/input_1e5.json
```

If auto-detection fails but buffers are known CUDA-aware, set `GUTIBM_CUDA_AWARE_MPI_FORCE=1`.

## CI integration

- **Pull requests:** `scaling_benchmark` CTest (label `benchmark;slow`) runs 500 /
  1.5k / 3k agents (brute-force QSSA) on a compact domain. Barnes-Hut FMM sweeps
  are exercised on demand via `run_scaling_benchmark.sh`.
- **On demand:** `run_scaling_benchmark.sh` and
  `run_gpu_scaling_benchmark.sh` remain available for manual or HPC runs. The
  nightly workflow was removed because the `1000x1000x50` benchmark grid was
  OOM-killing its runner during the two-rank case. Chemical-field storage is
  confirmed by code and a local OOM measurement that the default `replicated`
  chemistry layout uses the global grid on each rank; with the current 11
  default species and concentration/reaction arrays, two ranks require
  approximately 16 GiB before other allocations (PR #480/#493). Use
  `"chemistry_decomposition": "slab"` or the memory guard's `auto_slab` policy
  for memory-bound multi-rank configurations.

## Known limits (v0.1.0)

- All CTest MPI targets cover `nprocs=2` and `nprocs=4`; larger scaling uses
  `run_scaling_benchmark.sh`, `run_mpi_scaling_smoke.sh`, or manual `mpirun`.
- Issue #159 is closed: GPU FMM far-field accumulation is device-resident in
  both modes — dense-local expansion plus residual U-list when locals are ready,
  and direct stack-based octree multipole traversal when they are not — across
  replicated and slab chemical layouts (`fmm_far_kernel.cu`).
- Agent memory includes per-agent heap allocations; pool allocators (#future) could
  reduce `bytes_per_agent` by ~30%.
- Grid memory is the floor cost; shrinking `domain_x/y` reduces grid cells linearly.

## References

- `docs/PARAMETERS.md` — QSSA / FMM parameters
- `src/gpu/README.md` — SoA GPU buffers and VRAM
- `examples/diversity_paradox/input.json` — production-scale FMM example
- Issue [#55](https://github.com/bckirkup/GutModelBacteriocins/issues/55)
