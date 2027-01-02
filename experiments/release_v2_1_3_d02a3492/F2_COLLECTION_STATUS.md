# Release v2.1.3 Wave F2 Collection Status

Measured at commit `cef4c2bf` campaign state; collection ledgers are the source of truth.

| Sub-wave | Arms | Strict collection result | Recovery candidates | Ledger |
|---|---:|---|---:|---|
| `F2c_b4_v2_paired` canary | 40 | 40/40 readout-valid | 0 | `work_canary_recollect/CYCLE8_COLLECTION.json` |
| `F2a_colicin_robustness_90` | 90 | 90/90 readout-valid | 0 | `work_campaign/collection_f2a/CYCLE8_COLLECTION.json` |
| `F2b_uniform_z_control` | 40 | 40/40 readout-valid | 0 | `work_campaign/collection_f2b_verified/CYCLE8_COLLECTION.json` |

Total unaffected Wave F2 evidence: **170/170 valid completion-receipt/readout arms**.

## F2b initial collection failure classification

The first F2b collection invocation incorrectly omitted the documented release-chain `--expected-base-image` override. All 40 Batch children had succeeded and all artifacts/receipts were present; the sole failure was that execution metadata recorded the promoted base reference as `gutibm-release-v2.1.3-d02a3492-base:local` rather than a digest-only ECR URI. This is the expected consequence of digest-preserving release retagging and is the same provenance handling used for the validated F2c canary. The corrected collection explicitly discloses:

```json
{
  "expected_base_image": "gutibm-release-v2.1.3-d02a3492-base:local",
  "expected_binary_sha256": "1ad3007188e8fb64e74ddb24ac617cf594d1543f290d651c69c0deee3a3868ef"
}
```

No F2b repair, rerun, or output mutation was required.

## Scope boundary

The canceled v2.1.3 Wave F3/F3d launch remains invalid for the post-PR-674 campaign. Its S3 outputs are quarantined as superseded evidence only; they are not inputs to Wave F3/F3d evaluation.
