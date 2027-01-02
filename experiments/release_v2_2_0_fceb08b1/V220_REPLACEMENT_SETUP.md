# Release v2.2.0 Replacement Wave F3/F3d Setup Ledger

State: **20-arm canary passed; 588-arm main package submitted and running**. This ledger is the durable handoff for the replacement post-PR-674 campaign line.

## Release image and PatchTableV2 pins

| Item | Value |
|---|---|
| Execution SHA | `fceb08b1b818569da6914d32d70d4367e1845837` |
| Release tag | `release-v2.2.0-fceb08b1` |
| Wrapper digest | `sha256:f2f43cf547f724aab2558fcf3723876fa20693fc6eb4bd8b028b354806d964b7` |
| Canonical image | `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:f2f43cf547f724aab2558fcf3723876fa20693fc6eb4bd8b028b354806d964b7` |
| Base digest | `sha256:7a36f231a5d3f1abf632c333a4ab480d1ff45381f636224a445c107fee9af6b9` |
| Binary SHA-256 | `56a424289cfaaecb9292c2100151f1a5d40d842ddfa11d8c0c6c2f104e05c0e8` |
| Job definition | `gutibm-release-cpu-fceb08b1:1` |
| Timeout / retries | 21,600 s / 3 attempts |
| PatchTableV2 URI | `s3://gutibm-inputs-994254241749/release-v2.2.0-fceb08b1/patch_table_v2_locked.json` |
| PatchTableV2 SHA-256 | `efc610cfe61a3a3e7cfc778c67b29eb2c091d7ea8a276eec34cc0cf38902386d` |

The archival `release-v2.0.0-5cef4d36` digest remains untouched; the promotion log shows only its original archival tag.

## Validation already passed

- Clean-image build: binary embeds the exact clean merge SHA, not `-dirty` (`work_campaign/build_candidate.log`, `work_campaign/candidate_receipt.json`).
- Digest-preserving promotion: post-tag ECR digest parity verified for wrapper and base (`work_campaign/promote_release.log`, `work_campaign/release_receipt.json`).
- Focused Branch-C local wrapper smoke passed (`work_campaign/V220_WRAPPER_SMOKE.json`): real locked PatchTableV2, `patch_table_v2_coupled_ecology_v2` provenance, exact execution/binary/image/table bindings, complete artifact-manifest accounting, and valid completion receipt.
- Live-ECR production manifest generation succeeded for 608 arms (`work_campaign/generate_stdout.json`, `work_campaign/wave_f3_index.json`).
- All seven split-package prelaunch validations passed with `branch_c_compatible=true` (`work_campaign/prelaunch_validation/`).
- Geometry/seed gate passed (`work_campaign/GEOMETRY_SEED_GATE.json`): 608 unique arm IDs and config hashes, exact F3a canary/remainder union, exact F3d 20-unique-seed cell census, 64 valid paired single-host F3c MC-replicate draws and 18 COL-07 coupling draws, and uniform production geometry (`ecology_v2`, v2 interfaces, 400 patches/region, `lumen_seed_cells=1e8`).
- Batch dry-runs passed with receipt-required digest-pinned release job definition: 20-arm canary and 588-arm main package (`work_campaign/f3_canary_launch_record.dryrun.json`, `work_campaign/f3_main_launch_record.dryrun.json`).

## Launch package shape

The generated production design remains 608 Wave F3/F3d arms. The only operational split is F3a:

| Package | Arms | Contents |
|---|---:|---|
| Canary | 20 | complete `LONG-01` human longitudinal mechanistic cohort, seeds `830100`–`830119` |
| Main after canary pass | 588 | remaining 71 F3a arms + 131 F3b null/purge + 20 F3b purge controls + 146 F3c + 140 F3d human + 80 F3d murine |

Canonical manifest SHA-256 bindings:

| Manifest | Arms | SHA-256 |
|---|---:|---|
| Full generated `F3a_primary_heldout` source | 91 | `99dfa9b2afc7f6e7bffc27128d3828a1aae051c741103e2a9fea0f7b9eabbf40` |
| `manifest_f3a_primary_heldout_canary20.json` | 20 | `b3d7904c0782fee6e9b17dcb9d355b754785c8651bd567e8d3cb137abc523afb` |
| `manifest_f3a_primary_heldout_remainder71.json` | 71 | `eac6b894140eb242a5b84b78901fc2367d8406039bb7da110c30a9b0dc4800b4` |
| `manifest_f3b_null_and_purge.json` | 131 | `a67532a8513e8a066bc9bc88773b4823d733072c5c51bc61c33daef65404050a` |
| `manifest_f3b_purge_controls.json` | 20 | `c8a738301a9b132b7bb0e1fc8e9d790f41f07e05a6d70c3ab62ca162e05fd508` |
| `manifest_f3c_global_sensitivity.json` | 146 | `945967af6e75bf69902b1568e58cbb8ce663ec31e0a3b2c8294f0fdf53c5c76c` |
| `manifest_f3d_human_lysogen.json` | 140 | `f35c8a3daf2b97e9f8f1a70a62a0c274592877139fec121c8924168a64aa2922` |
| `manifest_f3d_murine_lysogen.json` | 80 | `9f39e840963afb93a84565688b97794380ecd2927c7fa9fe169b0aaeaaa03a81` |

## Regeneration boundary

Generated config JSONs and generated manifest JSON bodies are intentionally **not committed** to avoid another large generated-manifest PR. They are deterministic outputs of commit `fceb08b1b818569da6914d32d70d4367e1845837` plus the pinned Wave F1c/F4a/F4b/PatchTableV2 artifacts. The committed dry-run records contain every input SHA-256, arm ID, seed, canonical manifest SHA-256, queue, job definition, image digest, and S3 prefix needed for fail-closed regeneration comparison. `work_campaign/regenerate_v220_launch_package.sh` records and executes the exact generation, split, geometry/seed-gate, and prelaunch-validation sequence. Once real submission occurs, the exact submitted input payloads and manifests are immutably stored in the recorded S3 input prefixes.

## Canary execution and readout

The explicitly authorized 20-arm `LONG-01` canary was submitted as Batch array parent `a271be72-9ede-4cf0-b1dc-20a9e656c518` under launch `release-v2.2.0-fceb08b1-canary` (`work_campaign/f3_canary_launch_record.json`). Batch execution completed **20/20 SUCCEEDED with zero terminal failures**.

Strict collection passed **20/20 valid completion receipts, zero recovery candidates, zero collection failures** with the disclosed release-chain base-image override `gutibm-candidate-successor:fceb08b1` (`work_canary_collection/CYCLE8_COLLECTION.json`). The Branch-C operational readout passed **20/20 checks with zero arm-level failures** (`work_canary_collection/V220_F3A_CANARY_READOUT.md`, `work_canary_collection/V220_F3A_CANARY_READOUT.json`). It validated independent jobs/inputs/seeds/artifact hashes, exact execution SHA/binary/image/table provenance, structured `patch_table_v2_coupled_ecology_v2` wiring with measured-knot `t_unit`, correct v2 host/ecology/400-patch configuration, full 180-day horizon completion, ledger closure, finite nonnegative timeseries, and nonzero terminal mucosal/luminal populations. Aggregate terminal total mucosa ranged from 1,571,442 to 1,720,725 cells across the 20 seeds; no host-scale warnings were present.

## Submission gate

Following explicit user authorization, the 588-arm main package was submitted under launch `release-v2.2.0-fceb08b1` across six bounded arrays: F3a remainder 71 parent `85ad17c4-1cdf-479d-94df-90ef203c6c3c`, F3b null/purge 131 parent `29e79906-fc3d-4f57-b6f9-11b21e66928a`, F3b purge controls 20 parent `299670d1-7a7f-4221-a25e-33124c11623a`, F3c 146 parent `ee08afef-bf38-47a9-8a55-3cb508f7cab1`, F3d human 140 parent `4231d493-2754-4d16-90c5-116a502878e3`, and F3d murine 80 parent `515c961b-8766-46f4-8b6a-e95cfd6c58ab`. Initial scan: all 588 arms `RUNNABLE`, zero failures (`work_campaign/f3_main_scan_initial.json`). The next operational step is scan/repair/collect to completion-receipt parity; no additional launch widening is authorized.

Canceled v2.1.3 F3/F3d outputs remain quarantined and must not be used as replacement-campaign evidence.
