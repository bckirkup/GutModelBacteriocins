# GutIBM Project Board

Living kanban for open work on [GutModelBacteriocins](https://github.com/bckirkup/GutModelBacteriocins).

**Last updated:** 2026-12-19

## One-click setup (local)

With `gh` authenticated and `project` scope:

```bash
./scripts/setup_project_board.sh
```

This creates GitHub labels, milestones, a Projects v2 board, and links open issues. See [scripts/setup_project_board.sh](../scripts/setup_project_board.sh).

**Manual UI:** Repository → **Projects** → **New project** → **Board** → name it `GutIBM Roadmap`, then drag issues from the tables below.

---

## Board columns

| Column | Meaning |
|--------|---------|
| **Done** | Merged to `main`; close the issue |
| **Backlog** | Scoped but not started; no active branch |
| **Ready** | PR bundle defined; pick up next |
| **In Progress** | Branch open / agent or human working |
| **In Review** | PR open, awaiting merge |

---

## Current board state (Dec 2026 — multiscale/in-vitro redesign wave)

**Last board refresh:** 2026-12-19. The Dec 2026 implementation wave is merged
through PR #590. The current canonical implementation/validation boundary is
[`MULTISCALE_REDESIGN_TRACKS.md`](MULTISCALE_REDESIGN_TRACKS.md); older readouts
may describe pre-fix or pre-interface engine states and must not be copied as
current capability claims without checking the tree.

### Open Issues (3 open as of 2026-12-19)

| Issue | Track | Priority | Scope |
| :--- | :--- | :--- | :--- |
| #446 | Campaign Ops | maintenance | Campaign storage index (automated S3 collector) |
| #579 | Sonar / Maintainability | important | Triage complexity findings introduced in PRs #559, #561, and #562 |
| #580 | Process / Quality Gate | important | Harden the Sonar quality gate against new-code smell accumulation |

### Done (Dec 2026 waves)

| PR range | Track | Scope |
| :--- | :--- | :--- |
| #527–#539 | Cycle 3 / prophage-core and Layer-3 remediation | Hygiene gates, prophage factorial/restart-output integrity, matched reruns/partial readouts, Layer-3 advisory/physiology corrections, ADV-023/ADV-026 interception, CirA audit, and validation-closure work |
| #540–#555 | Assay/campaign validation and redesign groundwork | ADV-023 canary evidence, in-vitro/prophage coupling, forward operators, human-vivo/WS2A collection, Prophage Core v2 launch preparation, ADV-014/ADV-015 readouts, ADV-013 protocol packaging, and PatchTableV2 schema/calibration machinery |
| #556–#567 | Track A Option B + Track D | Dual-zone mucus/stiff O2 positivity, PatchTableV2 loader, lattice and genotype-aware Layer 2, microscopy lean snapshots, live-slot checkpointing, Layer-3 interface contract, bulk chemostat/carbon2, exogenous filtrate, global mixing, growth multipliers, and immediate review fixes |
| #581–#588 | Corrective hardening | CUDA/slab boundary hardening, dual-zone configuration validation, stiff-oxygen wall VBF realization, exogenous toxin residency coverage, and Sonar reliability/maintainability debt |
| #590 | Campaign readout | Prophage Core v2 partial 188-arm readout with exact provenance/coverage accounting |

### Done (Nov 2026 Cycle 2 wave — reference)

| PRs | Scope |
|-----|-------|
| #484–#495 | Closed the `#464–#483` Cycle 2 queue: observation/LOD estimators, multi-slot live patches, BtuB/B12 and SOS corrections, perturbation pulses, checkpoint/RNG hardening, wall-normal Peclet kernels, replicated-memory/device-resident GPU hardening, and the default-off temperate-prophage module |

### In Review

_None_

### Ready (recommended next bundles)

| Item | Track | Priority | Gate |
|-------|-------|----------|------|
| #579/#580 Sonar complexity and quality-gate hardening | maintenance | high | Focused remediation PR; no behavior change except where complexity fixes expose a bug |
| PatchTableV2 calibration/validation artifact | multiscale | high | Generate/reduce the 180-job table, validate schema and provenance, and document paired-seed capacity accuracy before any production `use_patch_table_v2` campaign |
| ADV-013 operating-envelope/protocol re-audit | host-colicin selection | high | Re-read current post-PR-A4b/A5 tree; local smoke/canary evidence only, no Batch submission without explicit authorization |
| TR-12 chemostat benchmark using Track D controls | in-vitro assay | high | Paired-seed local benchmark of bulk carbon/carbon2/washout/mixing before any campaign use |
| Layer-3 longitudinal observability follow-up | multiscale | medium | Address depth-blind, per-strain-census, immigration/mutation, and acid-inhibition control limitations rather than treating ADV-014 structural proxies as empirical validation |

### Backlog

| Item | Track | Priority |
|-------|-------|----------|
| #446 campaign storage index collector | campaign ops | medium |
| Prophage Core v2 continuation/completion decision | prophage campaign | high scientifically, blocked on explicit operations decision |
| AWS Batch Spot/CUDA expansion and full-matrix T4 wall-clock remeasurement | infra/GPU | medium |
| MPI/HPC validation `mpirun -np 8+` | mpi | low/manual HPC |
| Tissue-realistic microscopy optics and assay conversion operators | forward ops | medium |

### Historical Jul/Aug 2026 summary

The Jul/Aug 2026 implementation wave (#256–#306, with #303 superseded before
merge) is **closed**. It completed the MPI ownership and ledger work, the
physical-T4 GPU gate and the device defects it exposed, provenance and halt
reason output, finite-rate epithelial delivery, carbon accounting, the RPS
configuration surface, pI-driven transport, and the Pirt/metabolic-mode
maintenance mechanisms.

### Historical In Review (Jul/Aug 2026; closed)

_None_

### Historical Ready (Jul/Aug 2026; superseded)

| Issue | Title | Track | Priority |
|-------|-------|-------|----------|
| — | Delivery re-bracket after the maintenance-budget fix; see [density-limitation README §6](../experiments/density_limitation/README.md#6-next-experiment) | `track:campaign` | high |

### Historical Backlog (Jul/Aug 2026; superseded)

| Issue | Title | Track | Priority |
|-------|-------|-------|----------|
| — | AWS Batch Spot + CUDA (`us-east-1`): smoke on `g4dn.xlarge` then Stage 3 ([docs/AWS_BATCH.md](AWS_BATCH.md)) | `track:infra` | high (practice CUDA smoke first) |
| — | MPI/HPC validation `mpirun -np 8+` | `track:mpi` | low (manual HPC) |
| — | GPU FMM octree traversal on device | `track:gpu` | low |

### Done (Jul 2026 wave)

| Issue | Title | PR |
|-------|-------|-----|
| #152 | GPU ROI (profiling, QSSA, Fur/O₂, FMM far-field, receptor CSR) | #152 |
| #155 | Python integration pytest in CI | #162 |
| #158 | GPU CPU/GPU parity CI | #162 |
| #154 | MPI four-rank validation | #163 |
| #156 | CUDA-aware MPI reaction reduce | #163 |
| #157 | GPU mechanics force kernel | #164 |
| #159 | Sub-quadratic FMM M2L | #164 |
| #160 | Metabolic washout trap long-horizon regression | #167 |
| #161 | OpenMP stochastic toxin-kill parity | #168 |

### Done (Aug 2026 wave)

| Issue | Title | PR |
|-------|-------|-----|
| #256 | Remove nightly benchmark | #256 |
| #257 | Boundary-flux accounting | #257 |
| #258 | Implicit carbon sink and reaction-clip accounting | #258 |
| #259 | Remove trajectory goldens | #259 |
| #260–#268 | Chemistry decomposition, cross-rank toxin sources, slab invariants/storage, shared MPI paths, and per-axis chemistry stride | #260–#268 |
| #269–#273 | GPU slab chemistry, agent-sampled QSSA, toxin lumping/species subset, and grid-halo configuration | #269–#273 |
| #274–#282 | Nested batch overrides, MPI event counters, process-group smoke, counted lysis, founder placement, population stocks, overdamped mechanics, and population-ledger semantics | #274–#282 |
| #283 | Reachable bacteriostasis threshold | #283 |
| #284–#287 | Runtime entrypoint packaging, run provenance, AWS quota/log reads, and noise-tolerant dysbiosis guard | #284–#287 |
| #288–#290 | GPU toxin-burst parity, halt provenance, and host reaction-loss accounting | #288–#290 |
| #291–#294 | Direct GPU kernel tests, device diagnostics, GPU Fur metabolism, and the physical T4 device gate | #291–#294 |
| #295–#298 | Finite-rate epithelial boundaries, Sonar cleanup, transport-limited uptake, and ECR image retention | #295–#298 |
| #299 | Nuclease-only SOS induction and immunity | #299 |
| #300 | RPS strain and plasmid configuration surface | #300 |
| #301 | pI-derived mucin retardation | #301 |
| #302 | Pirt carbon maintenance sink | #302 |
| #304–#305 | Oxygen-dependent metabolic modes, acid inhibition, CUDA signatures, and negative-growth host/device parity | #304–#305 |
| #306 | Maintenance routing through uptake limits and corrected carbon-ledger semantics | #306 |

### Done (Jun 2026 wave — reference)

| Issue | Title | Notes |
|-------|-------|-------|
| #40–#43 | Washout, MPI transfer, plasmids, multi-rank tests | |
| #44, #52, #59, #80, #81 | HDF5 checkpoint + parallel I/O | |
| #56 | EARI/VADI CI validation | |
| #55 | Scaling benchmark smoke + driver | |
| #25 | HCR-FISH / DNA-FISH models | |
| #29 | Higher-order FMM (CPU) | |
| #33 | GPU acceleration (phase 1) | Extended by #152 |
| #75–#79, #76 | MPI/parser/config/docs hygiene | |

---

## Merge order (remaining)

_No open P6 merge queue._

---

## What not to bundle

| Don't combine | Reason |
|---------------|--------|
| Functional PRs + doc-only sweeps | Keep review scope narrow |

---

## Milestones

| Milestone | Issues |
|-----------|--------|
| P6 — HPC & GPU phase 2 | #154–#161 (done) |

Create via `./scripts/setup_project_board.sh`.

---

## Maintaining this board

After each merged PR:

1. Move issue(s) to **Done** and close on GitHub
2. Update the tables above
3. Link new PRs in the **In Review** row

When opening a new PR, reference the issue (`#160`) in the title or body.
