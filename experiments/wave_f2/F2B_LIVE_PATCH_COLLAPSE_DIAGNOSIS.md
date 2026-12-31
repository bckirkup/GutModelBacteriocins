# F2b live-audit-patch collapse — diagnosis (2026-12-31)

Measured in docker against the release binary `40da7e09` (the exact production
image), using the production F2b arm config `f2b_spat08_09_healthy_proximal_seed20262501`
shortened to a 2 h horizon with dense (10-step) lean snapshots. Seven single-variable
variants, each with n=80 (20 founders × 4 audit patches) unless noted. All population
counts are live agents in the lean snapshots at steps 30/60/120.

## Verdict

Two independent defects, both structural:

### Defect 1 (primary, proven): one-way attrition valve

Contraction fragment harvesting removes ~30% of unsheltered live agents per
disruption event (exposed proximal: `disruption_prob=0.5` per contraction at
0.5 contractions/min → expected disruption every ~4 min), while effective
re-entry is zero: pool→live-patch establishment machinery EXISTS
(`insert_pool_packet` injects into the live sim) but the lattice-calibrated
rates (`reattach_prob_per_transit=0.05` × `establish_prob_single=0.01` → ~5e-4
per 4 h transit timescale) make it inert. Measured: `reseeds_cum=0` over the
entire run despite pool cells accumulating 120→398.

| variant (all agent_loss_fraction=0 unless noted) | n@30 | n@60 | n@120 | mu@60 |
|---|---|---|---|---|
| baseline (production config) | 47 | 15 | **0** | 6.4e-6 |
| **attrition off** | 80 | 80 | 63 | 8.0e-6 |
| anoxic oxygen preset | 47 | 15 | 0 | — |
| carbon boundary ×10 | 47 | 15 | 0 | — |
| motility off | 80 | 80 | 65 | 9.4e-6 |
| energy taxis off | 79 | 77 | 63 | 8.8e-6 |
| adhesion off | 80 | 80 | 58 | 5.4e-6 |
| 5 founders/patch (sparse) | 20/20 | 20/20 | 20/20 | 1.5e-5 |
| crowding off | 80 | 80 | 63 | 7.6e-6 |
| carbon ×10 + attrition off | 80 | 80 | 62 | -2.7e-7 |

Attrition off → population persists in every variant. Attrition on → drains to
zero in ~2 h regardless of any other knob. The loss rate cannot be outpaced by
any physically available growth: even the locked table's own ExposedProximal/
healthy mucosal rates (7.0e-5/s at supply 1.0 → doubling 2.8 h) lose against a
~1-2 h attrition half-life.

### Defect 2 (bounded, benign): growth is mucosal-regime, not broken

Realized mu settles at ~1e-5/s within the first step interval in every variant —
invariant to oxygen regime, carbon boundary concentration (×10), founder density
(×4), motility, energy taxis, adhesion, crowding, acid inhibition. This is 50×
below `mu_max` but within a factor 2–5 of the locked table's own mucosal rates
(3–8e-5/s). The small-patch carbon arithmetic supports flux-limited slow growth
as correct physics: one cell division requires ~10× the entire patch volume's
carbon inventory, so growth is boundary-flux-bound by construction. No wiring
defect found after exhaustive exclusion; the residual gap vs the table (×2–5)
is consistent with low-density transients and delivery numerics.

## Consequences for F2b

- No combination of config keys can produce a sustained live-patch community
  under the locked lattice contraction ecology: the re-entry flux is structurally
  ~zero. The 24 h production horizon would image a seeding-transient decay, not
  a community.
- Verification-era F2b arms were empty for the same reason; the L4 gate only
  checked completion. ADV-015 documented the same failure mode.
- SPAT-08/09/03 as scored require populated patches; late-time snapshots are
  empty by construction.

## Options (not mutually exclusive)

- **A. Scoped re-entry repair (C++)**: make pool→live-patch establishment
  effective for live audit patches only (never touching tabulated-patch rates,
  which are lattice-calibrated). Requires rebuild + focused re-verification +
  re-promotion. The honest fix; cost is the full image pipeline again.
- **B. Transient-window scoring (no code)**: score SPAT metrics in the first
  ~1-2 h. Weak: a decaying seeding transient, not an established community.
- **C. Descope/reframe F2b**: treat live-patch microscopy as measuring
  recruitment/transient dynamics rather than established-community structure.

Diagnosis artifacts: `/tmp/f2b_smoke` and `/tmp/f2b_var_*` on the session VM
(ephemeral); the per-variant numbers above are the durable record.

## Repair (user-selected option A, 2026-12-31): continuous luminal inoculation of live audit patches

Pool-arithmetic proof (this document, Defect 1): lattice-calibrated re-entry
amplification can never carry the needed flux (transit clock ~5 h, pool
inventory too small — even perfect reattach/establish probabilities fall an
order of magnitude below the ~64 cells/h system-wide attrition loss). The
scoped repair therefore uses the Layer-1 immigration engine as the physically
honest channel: continuous luminal inoculation of LIVE audit patches only,
mirroring the real-gut picture in which the mucosal community is sustained by
continuous seeding from the flowing luminal contents.

Implementation (this branch):

- New Layer-2 keys `live_immigration_rate_per_s` (default `0.0` — disabled,
  legacy behavior bit-identical) and `live_immigration_z_slab_fraction`
  (default `0.25`), wired in `MucusSegment::live_config_for` into the native
  Layer-1 `immigration` engine (`schedule = continuous`, Poisson event count
  per step, one cell per event, z-slab placement in the luminal top fraction
  of the patch depth). Parser validates rate finite >= 0 and slab fraction in
  (0, 1]; unknown/malformed values fail closed.
- Scope guard: the wiring touches ONLY live audit slots — tabulated lattice
  patches, the coupled chain, and all Layer-1-only arms are structurally
  unaffected (the immigration block is emitted only inside the live-patch
  config path, and only when the rate is positive).
- Disclosed as a Grade-C structural prior in provenance: a free boundary
  flux parameter, not a hidden override — condition-invariant and identical
  across strata/oxygens, with zero circularity against the lattice-calibrated
  re-entry rates it replaces for the live surface.

### Calibration evidence (native binary at this branch, production F2b config
### shape, healthy_proximal — the hardest oxygenated case, 4 h horizon)

| rate (cells/s/patch) | terminal population | verdict |
|---|---|---|
| 0.005 | 8-13 agents, decaying | insufficient — attrition still dominates |
| 0.02 | 48-66 agents, quasi-steady from ~2 h | PASS |

At 0.02 cells/s the step-240 (4 h) snapshot shows a balanced quasi-steady
community across all four audit patches (per-patch counts 18/12/13/23 at
patches 7/10/25/28; mid-run step-120 counts 14/17/17/9 — stationary, not a
monotonic transient), with real spatial structure: a dominant surface
accumulation (z 120-150 um, the inoculation/adhesion zone) plus a deep
penetrating contingent (z 5-70 um), and mass up to 1032 fg vs the 576 fg
founder mass — local growth and division occur inside the patch. Mean realized
mu is slightly negative (~-5e-6/s): consistent with the flux-limited
mucosal-regime physics of Defect 2, i.e. the community is immigration-
maintained — which is exactly the physical picture the repair encodes
(luminal seeding sustaining the mucosal community), not a self-sustaining
mucosal ecosystem. Production F2b runs at 24 h are ~6x the time needed to
reach quasi-steady.

**Selected production value: `live_immigration_rate_per_s = 0.02`,
`live_immigration_z_slab_fraction = 0.25` (default).** Rate plausibility:
0.02 cells/s over a 200x200 um patch mouth = ~1800 cells/mm^2/h against
luminal concentrations of order 1e8-1e11 cells/mL — a small fraction of any
reasonable luminal impingement flux, i.e. physically conservative.

### Re-verification scope argument

The change is inert unless `live_immigration_rate_per_s > 0`, which only F2b
microscopy configs set: F2a demographic arms are pure Layer-1 (no live audit
slots), the locked patch table and takeover validation are lattice-level, and
at the default `0.0` the code path is byte-for-byte the legacy behavior.
Re-verification therefore scopes to: full CTest at the release SHA, the L0
fixture harness (bit-parity expectation on legacy paths), and the calibration
smokes above as new-path evidence — no re-run of the 1428-arm AWS campaign is
scientifically indicated, since no arm in it exercised live audit slots with
immigration.
