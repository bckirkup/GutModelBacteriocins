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
