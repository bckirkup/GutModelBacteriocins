# F2c Seed-Class Deduplication Remediation Proposal

**Status:** proposal only — no implementation, image rebuild, AWS submission, or campaign rerun authorized by this document.

## 1. Decision problem

The `release-v2.1.3-d02a3492` canary failed exactly the pre-registered ADV-047 uniqueness gate it was designed to enforce. This was not a Batch, receipt, image, or PatchTableV2 failure. Seeds `20263009` and `20263016` realized the same pure-tabulated initialization class, so their trajectories were not independent replicate evidence.

The remediation must therefore make the replicate design unique **before launch** without relaxing the `1e-12` guard, repairing identical jobs, or selecting seeds by endpoint outcome.

## 2. Measured root cause

For the current pure-tabulated F2c design (`n_patches = 100`, `lattice_enabled = false`), patch initialization is the only seed-dependent ecological stochasticity. After initialization, `step_genotype_tabulated()` is deterministic. Exposed patches are always initially accessible; only Crypt patches use the `inner_penetration = 0.40` Bernoulli draw.

The relevant initialization class is:

```text
(n_crypt_seeded, n_crypt_empty, n_exposed_proximal, n_exposed_distal)
```

A first-order multinomial approximation uses per-patch probabilities:

```text
Crypt seeded   = 0.10 * 0.40 = 0.04
Crypt empty    = 0.10 * 0.60 = 0.06
ExposedProximal = 0.45
ExposedDistal   = 0.45
```

Measured in the canary: both `20263009` and `20263016` realized `(4, 5, 46, 45)`, and their Layer-2 timeseries were bit-identical within each treatment. A PRNG-mirror replay reproduced that same tuple for both seeds. This confirms the structural count-tuple collision mechanism documented in `experiments/wave_f2/diagnostics/ADV047_SEED_COLLISION_AUDIT.md`; it is not evidence of a PRNG collision.

A Monte Carlo estimate over the multinomial initialization-class distribution gives pairwise duplicate probability approximately `1.22e-3` (MC standard error about `1.1e-4`). Across the `C(20,2)=190` seed pairs in one canary, that is about `0.232` expected duplicate pairs, or roughly a 21% Poisson approximation for at least one collision. As an implementation-level cross-check, exact PRNG-mirror replay over 100 disjoint consecutive 20-seed blocks found one duplicate class in 18 blocks. These are design-risk estimates, not biological measurements.

## 3. Recommended amendment: `initialization_class_unique_v1`

Use outcome-blind, deterministic seed-class deduplication in the F2c manifest generator.

### Selection rule

```text
seen = empty set
kept = empty list
s = base_seed
while len(kept) < 20:
    cls = replayed_f2c_initialization_class(seed=s)
    if cls not in seen:
        kept.append(s)
        seen.add(cls)
    else:
        disclose s as a dropped duplicate seed
    s += 1
```

Rules:

1. Scan upward once from the declared base seed.
2. Keep the first seed realizing each initialization class.
3. Drop later duplicate seeds regardless of their outcomes.
4. Serialize the policy name, base seed, kept seeds, dropped seeds, and initialization classes into the manifest.
5. Keep the same seed for the paired `cole2_producer` and `kill_null` arms. Deduplication applies across independent replicate seeds, never within a treatment pair.
6. Leave the pairwise evaluator and `1e-12` tolerance unchanged.

For `base_seed = 20263001`, deterministic replay gives:

```text
kept:  20263001..20263015, 20263017..20263021
dropped: 20263016
added:   20263021
```

This is not post-hoc endpoint cherry-picking: the rule uses only pre-simulation initialization structure, keeps the lower seed in a colliding pair, and is fixed before any amended run. The amendment should nevertheless disclose that the original collision is already known; the rule is a prospective mechanical correction, not a claim that the original canary can be reinterpreted as passing.

### Why this is the smallest scientifically valid repair

- It preserves the locked PatchTableV2 and the original well-mixed pure-tabulated F2c estimand.
- It removes zero-information duplicate realizations instead of manufacturing stochastic jitter.
- It preserves exact producer/null pairing.
- It requires harness/manifest validation changes only; no C++ physics or RNG semantics change.
- It leaves the fail-closed uniqueness guard active as a downstream check rather than replacing it.

## 4. Required implementation controls

Before any regenerated canary:

1. Add a tested initialization-class replay utility shared by manifest generation and prelaunch validation.
   - Golden-test it against the measured collision seeds (`20263009`, `20263016`) and the current deterministic C++ initialization semantics.
   - Treat the replay as fragile provenance-critical code: if C++ patch typing or founder-access draws change, the test must fail loudly.
2. Serialize `initialization_class_unique_v1`, `base_seed`, kept seeds, dropped duplicate seeds, and per-seed class tuples in the sub-wave manifest and arm metadata.
3. Make `validate-prelaunch` fail if any selected pair shares a class.
4. Keep the existing evaluator unchanged; do not add a waiver or tolerance exception.
5. Do not reuse the failed canary as a passing replicate. The amended canary is a fresh 40-arm experiment.

Because even a harness-only amendment advances the execution SHA/provenance chain, any future campaign should rebuild and repin the release image/job definition from the amended clean `main` SHA even if the compiled physics binary is otherwise unchanged.

## 5. Rejected alternatives

| Alternative | Decision | Reason |
| --- | --- | --- |
| Relax the `1e-12` uniqueness tolerance | Reject | Converts a pre-registered integrity gate into a post-hoc pass and hides pseudoreplication. |
| Repair/resubmit the same two seed jobs | Reject | Pure-tabulated dynamics are deterministic after initialization; identical configs reproduce the same duplicate realization. |
| Drop or swap seeds manually after seeing endpoint outcomes | Reject | Outcome-dependent seed selection invalidates the replicate design. |
| Add small arbitrary parameter jitter solely to pass uniqueness | Reject | Manufactures numerical separation without independent demographic evidence. |
| Use paired PatchTableV2 Monte Carlo replicates as the primary fix | Not recommended | This changes the locked-table estimand into a calibration-uncertainty mixture; useful as sensitivity evidence, not as a minimal repair. |
| Enable the spatial lattice solely to avoid the collision | Not as the primary repair | This is a different spatial ecological model/estimand and needs its own validation, even though it may be a scientifically valuable follow-up arm. |
| Introduce stochastic continuous demographic noise | Not now | Potentially principled, but it is a model-development project requiring derivation, validation, and uncertainty quantification rather than a bounded campaign remediation. |

## 6. Optional follow-up, not part of the minimal repair

A separately versioned spatial F2c variant (`lattice_enabled = true`, explicit lattice geometry and `lattice_p_local`) could test whether local neighbor exchange changes the producer advantage. That variant would make patch layout causally relevant and would further reduce exact-layout collision risk, but it is a new scientific question. It should not be smuggled into the minimal seed-class repair or used merely because it makes the uniqueness gate easier to pass.

## 7. Proposed prelaunch gate sequence for any amended rerun

1. Unit/golden tests for initialization-class replay and deduplicated seed selection pass locally in CI.
2. Production manifests regenerate exactly 40 F2c arms and serialize the dedup policy.
3. Live-ECR `validate-prelaunch` passes and independently rejects duplicate initialization classes.
4. The amended 40-arm canary is submitted on `gutibm-cpu-spot` only after explicit owner approval of the amendment.
5. The original conjunctive canary gates remain unchanged: 40/40 valid completion receipts, pairwise uniqueness `> 1e-12`, and the non-collapsed upscaled mucosal-floor check.
6. The remaining 738 arms are submitted only after all canary gates pass.
