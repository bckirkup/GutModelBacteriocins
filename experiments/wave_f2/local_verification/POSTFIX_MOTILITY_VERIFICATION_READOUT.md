# Post-fix motility Wave F2 verification readout — GO/NO-GO

**Verdict: NO-GO under the pre-registered post-fix verification gates.** The clean `main` candidate is receipt-verified, deterministic/restart-consistent in bounded L0, operationally clean on AWS CPU-Spot, and mass/oxygen-closed in the scan. The NO-GO is scientific, not infrastructural: the post-fix `3 x 3` `(c_site, theta_arrest)` scan has no passing coefficient plateau because tight-supply `s=4.0` Crypt populations reach the projected-packing dense state while ExposedDistal remains much smaller, producing large negative ExposedDistal-Crypt INV-A2 margins.

Per the pre-registered stop condition, the 652-arm L2/L3/L4 confirmation campaign was **not launched**. Consequently there is no valid post-fix L2 breadth confirmation and no production-grade Wave F2a `PatchTableV2` replicate-sizing decision. Scan-cell variance measurements are reported below as diagnostics only; they are not a substitute for the unrun L2 sizing evidence. Production Wave F2a/F2b/F2c remains unapproved and was not launched.

## 1. Evidence identity and provenance

- **Candidate source:** clean `main` SHA `c7fc536ab1b2d0f1b9718b51af80180c819d7d0d`.
- **Candidate binary SHA-256:** `90802e6436818d458e1abfb2de0cdb8145131a824cd4cffdb1d2fbed6e4092e8`; embedded clean git SHA verified.
- **Candidate base image:** `sha256:26964dea28fd244f3deb9e9b213beeb2ed3855bc7511a94adec475dbd4adae8c`.
- **Canonical candidate wrapper image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:3aa269f42d7997034a66d5b1305b7aacb0aae0a2d4c9c07ddf0c94eb9bbaf78d`.
- **Batch job definition:** `gutibm-successor-cpu-c7fc536a:1`, digest-pinned to the canonical wrapper image.
- **Reference PatchTableV2:** SHA-256 `42b8642893ee88434359e7d3776d71729f62ff02792510ac4c8a791330d34dd2`, used only for schema/smoke inputs; no production table was calibrated.
- **Immutable archival oracle:** `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`, image digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`, untouched and never retagged.
- **Committed evidence:** `ledgers/postfix/candidate_receipt_c7fc536a.json`, `candidate_receipt_verification_c7fc536a.json`, `l0_exact_state_c7fc536a.json`, `canary_launch_record_v1.json`, `canary_collection_ledger_v1.json`, `l1_launch_record_v1.json`, `l1_collection_ledger_v1.json`, `l1_mechanism_diagnostics_v1.json`, and `postfix_aws_execution_ledger_v1.json`.

## 2. Gate scorecard

| Gate | Pre-registered criterion | Measured result | Verdict |
|---|---|---|---|
| Candidate receipt | 100% parity against actual artifacts | 6/6 receipt checks pass; embedded SHA, binary hash, image digests, jobdef image match | **PASS** |
| L0 exact-state/sanity | determinism, restart parity, non-interference, F2b/F2c sanity | 20/20 rows pass | **PASS** |
| Operational canary | AWS/Batch/artifact validation before scan | 20/20 Batch success; closure telemetry clean; 18/20 scientific hard arms, ensemble stationarity pass | **OPERATIONAL PASS / scientific warning** |
| L1 coefficient plateau | at least 3 passing pairs plus edge-adjacent selected-pair support | 0/9 coefficient pairs pass; the gate requires at least 3 passing pairs plus edge-adjacent support. No selected pair exists. | **FAIL** |
| Empirical horizon | shortest sustained horizon on selected passing pair | no selected pair exists; horizon diagnostics are non-gating | **NOT REACHED / FAIL BY STOP CONDITION** |
| L2/L3/L4 confirmation | launch only after L1 plateau and sustained horizon pass | not launched, as required | **NOT RUN** |
| Wave F2a sizing decision | L2 primary-cell replicate sizing at selected pair/horizon | no valid L2 sizing evidence exists | **UNDECIDED** |

## 3. L1 scan — measured results

### 3.1 Pair gate matrix

| `c_site` (sites/m³) | `theta_arrest` | hard+stationary cells | positive low-supply INV-A2 | positive tight-supply INV-A2 | tight margin mean (anoxic / healthy) | pair gate |
|---:|---:|---:|---:|---:|---:|---|
| 1.00e13 | 0.030 | 6/8 | 2/2 | 0/2 | -8.86k / -8.11k cells/mm² | **FAIL** |
| 1.00e13 | 0.045 | 7/8 | 2/2 | 0/2 | -14.25k / -12.90k cells/mm² | **FAIL** |
| 1.00e13 | 0.060 | 7/8 | 2/2 | 0/2 | -19.37k / -17.53k cells/mm² | **FAIL** |
| 1.35e13 | 0.030 | 8/8 | 2/2 | 0/2 | -8.23k / -7.51k cells/mm² | **FAIL** |
| 1.35e13 | 0.045 | 8/8 | 2/2 | 0/2 | -13.59k / -12.41k cells/mm² | **FAIL** |
| 1.35e13 | 0.060 | 8/8 | 2/2 | 0/2 | -18.66k / -16.58k cells/mm² | **FAIL** |
| 1.70e13 | 0.030 | 8/8 | 2/2 | 0/2 | -7.70k / -6.74k cells/mm² | **FAIL** |
| 1.70e13 | 0.045 | 8/8 | 2/2 | 0/2 | -13.02k / -11.61k cells/mm² | **FAIL** |
| 1.70e13 | 0.060 | 8/8 | 2/2 | 0/2 | -18.26k / -16.16k cells/mm² | **FAIL** |

Margins are paired ExposedDistal-Crypt mean `K_micro`; the order is anoxic then healthy DtN.

### 3.2 Measured structure of the failure

- Low-supply INV-A2 is not the failure. ExposedDistal-Crypt margins at `s=0.25` are positive across matched seeds, with mean margins increasing from roughly `+1.18k` cells/mm² at `c_site=1.0e13` to `+1.97k` at `c_site=1.7e13`.
- Tight-supply `s=4.0` is the failure. Crypt mean `K_micro` scales with `theta_arrest` at approximately `10k`, `15k-16k`, and `19k-21k` cells/mm² for theta `0.030/0.045/0.060`; ExposedDistal is nearly theta-insensitive and remains only about `1.6k-2.8k` even at the strongest scanned adhesion.
- For every completed `c_site >= 1.35e13` pair, all eight hard/stationarity cells pass, yet both tight-supply INV-A2 comparisons fail with 0/10 positive paired seeds. Thus the NO-GO is cleanly isolated to the tight-supply density ordering, not population-floor, completion, closure, or slope noise.
- In these scan cells, low-supply Crypt CVs are roughly `0.08-0.15`, versus `0.60-0.78` branchy CVs in the pre-fix amended low-supply Crypt evidence. This measured contrast is consistent with fixed motility removing the branchy survivor distribution, but it is not a controlled single-mechanism attribution and remains a scan-cell diagnostic only.
- Final carbon-grid diagnostics make a nutrient-enrichment explanation unlikely: in anoxic `s=4.0` arms, mean final carbon is about `0.00754 mol/m³` in Crypt versus `0.0194 mol/m³` in ExposedDistal. Crypt does not win because it has more carbon.

### 3.3 Horizon diagnostics — non-gating

| `c_site` | `theta` | 24 h cells passing | 48 h | 72 h | 92 h |
|---:|---:|---:|---:|---:|---:|
| 1.00e13 | 0.030 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.00e13 | 0.045 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.00e13 | 0.060 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.35e13 | 0.030 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.35e13 | 0.045 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.35e13 | 0.060 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.70e13 | 0.030 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.70e13 | 0.045 | 6/8 | 8/8 | 8/8 | 8/8 |
| 1.70e13 | 0.060 | 6/8 | 8/8 | 8/8 | 8/8 |

Across the complete scan, 72/72 cell ensembles pass at 48 h and remain passing at 72 h (72/72) and 92 h (72/72); only 54/72 pass at 24 h. The early failures are the small-N low-supply Crypt cells, so the measured equilibration evidence favors 48 h over 24 h. This does not constitute horizon selection because there is no passing coefficient pair.

Because no coefficient pair passes the INV-A2/plateau gate, these horizon measurements do **not** select a horizon and do not rescue the campaign. They are reported only because the scan was designed to measure equilibration rather than assume the old 96 h horizon.

## 4. Execution, artifact, oxygen, and mass closure — measured

All 720/720 scan outputs were present and evaluated; AWS Batch child failures were 0. 716/720 arms pass every hard gate. The only hard-gate failures are low-supply Crypt near-floor realizations: `1.00e13/0.030/Crypt/anoxic/s=0.25` (1 arm); `1.00e13/0.030/Crypt/tissue_robin_healthy_dtn/s=0.25` (1 arm); `1.00e13/0.045/Crypt/tissue_robin_healthy_dtn/s=0.25` (1 arm); `1.00e13/0.060/Crypt/anoxic/s=0.25` (1 arm). Failure-token counts are {"final_population_below_20": 3, "terminal_window_mean_below_20": 2}.

Oxygenated arms (360) all have final end-of-step oxygen grids present and positive; minimum final grid value is `0.000799731 mol/m³`. Zero-oxygen anoxic controls omit oxygen by design and are graded through the mandatory species-table/all-species closure clauses. Across all 720 arms: delivery-infeasible nonzero arms `0`, strict-zero clip-violation arms `0`, maximum all-species clip-to-flux ratio `0`, internal negative-O2 diagnostic nonzero arms `0` (total events `0`). There are zero mass-closure, species-table, immigration, population-stop, packing, invalid-rate, or completion failures.

## 5. Mechanistic interpretation — inference, not gate evidence

Measured facts first:

1. `theta_arrest` is implemented as the occupancy level at which the growth multiplier reaches zero (`1 - occupied/theta`), so increasing theta permits higher carrying density. The observed Crypt density increase with theta is the expected direction of the implemented mechanism, not evidence of a sign bug.
2. High-supply Crypt populations are mostly inside crypts at terminal time (about 860 in-crypt cells out of 962 total at `c_site=1.0e13`, theta `0.030`) and therefore are largely outside the mucosal-adhesion attachment state.
3. ExposedDistal attached-cell counts closely track the computed binding-site capacity: about 87 attached at `c_site=1.0e13` and 117 at `1.35e13` in the anoxic tight-supply diagnostic, consistent with near-saturated sites. Stronger adhesion therefore gives an approximately incremental, not transformative, ExposedDistal rescue.

Inference: fixed 3D motility makes crypt occupancy/protection dynamically accessible without the pre-fix horizontal-survivor artifact. At tight supply the Crypt patch can reach the projected-packing cap, while ExposedDistal remains turnover/washout limited even when adhesion sites are increasingly saturated. Within the scanned grid, `c_site` improves low-supply persistence and modestly increases ExposedDistal density, but it cannot close the large tight-supply density gap; increasing theta moves in the wrong direction by design.

Hypothesis for any follow-up campaign, not a verified recommendation: a successful INV-A2 parameter region likely requires substantially lower `theta_arrest` than the scanned minimum `0.030`, or a mechanism change that increases exposed-surface retention/residence nonlinearly or limits crypt-protected accumulation. Purely arithmetic extrapolation of the measured near-linear tight-supply Crypt theta response suggests crossover around theta roughly `0.005-0.008`, but that range is untested and the linear relation is not established below `0.030`. The present scan measures neither that parameter region nor any mechanism change.

## 6. Wave F2a replicate-sizing status

| scan population class | CV range | approximate seeds for 15% CI half-width |
|---|---:|---:|
| Crypt / s=0.25 | 0.078–0.152 | 2–4 |
| Crypt / s=4 | 0.015–0.038 | 1–1 |
| ExposedDistal / s=0.25 | 0.019–0.040 | 1–1 |
| ExposedDistal / s=4 | 0.010–0.027 | 1–1 |

These are diagnostics over the scan's extreme `s=0.25/4.0` cells only. The largest approximate scan-cell requirement is `n=4`, far below the branchy pre-fix low-supply Crypt estimates, showing that fixed motility sharply reduces between-seed carrying-capacity variance in these cells. However, the confirmation grid never ran: `s=0.5`, the intermediate knots, ExposedProximal, antibiotic/inflamed regimes, midpoints, and the selected-pair production geometry were not measured. The previously failing `s=0.5` knot therefore remains unresolved under fixed motility, and the tight `s=4.0` scan result is a failure of INV-A2 rather than validated sizing evidence.

No production sizing decision is made. In particular, these scan diagnostics cannot validate the existing `n=10` base / `n=15` maximum escalation policy, cannot validate any larger escalation, and do not authorize generation of a production `PatchTableV2`.

## 7. AWS execution ledger

| launch / array | arms | statuses | attempts | retried arms | interrupted attempts | instance-hours |
|---|---:|---|---:|---:|---:|---:|
| PF_CANARY | 20 | SUCCEEDED=20 | 20 | 0 | 0 | 1.378 |
| PF_L1_B1 | 144 | SUCCEEDED=144 | 146 | 2 | 2 | 19.442 |
| PF_L1_B2 | 144 | SUCCEEDED=144 | 144 | 0 | 0 | 20.512 |
| PF_L1_B3 | 144 | SUCCEEDED=144 | 144 | 0 | 0 | 21.168 |
| PF_L1_B4 | 144 | SUCCEEDED=144 | 146 | 2 | 2 | 21.263 |
| PF_L1_B5 | 144 | SUCCEEDED=144 | 145 | 1 | 1 | 22.752 |

Measured total across canary plus scan: 740 arms, 740 succeeded, 0 failed, 745 attempts, 5 retried arms, 5 Spot/host-interrupted attempts, 106.515 instance-hours and 213.029 vCPU-hours.

Exact AWS dollar cost is not asserted because same-day Cost Explorer allocation is not final; the committed execution ledger records measured instance-hours and vCPU-hours.

## 8. Transparency, deviations, and boundaries

1. **Ordering deviation.** The operational canary and L1 arrays were submitted while the bounded L0 suite was still executing, contrary to the strict “L0 before first AWS array” ordering in the pre-registration. L0 subsequently completed cleanly with 20/20 passing rows, so there was no artifact or scientific consequence, but the deviation is recorded rather than hidden.
2. **Canary interpretation.** The 20-seed canary was an operational validation, not a coefficient gate. Its 18/20 hard-arm result was an early scientific warning in the same low-supply Crypt population floor later measured in the scan.
3. **Archival F2c parity boundary.** Bitwise archival-loader parity for aligned PatchTableV2 provenance is not applicable because the immutable archival binary rejects the aligned schema with rc=2. F2c sanity therefore grades candidate execution, restart, clean smoke, and dead-key rejection, exactly as pre-registered.
4. **Exact-state conditions.** L0 exact comparisons used serialized containers with `OMP_NUM_THREADS=1` and whole-run-root Docker mounts so sibling restart checkpoints were visible. These are execution-contract details, not gate relaxations.
5. **Additive diagnostics only.** The carbon/attachment diagnostic ledger extracts already recorded final-grid and summary telemetry; it does not alter any gate, row pass/fail status, or pre-registered measurement.
6. **No confirmation or production.** No L2/L3/L4 confirmation array was submitted, no `v2.1.0` image was promoted, no production Wave F2a/F2b/F2c campaign was launched, and the immutable archival image was not modified or retagged.

## 9. Bottom line

The clean post-fix candidate is technically sound enough to execute the verification campaign, but the fixed motility physics does **not** reproduce the required successor INV-A2 plateau anywhere in the pre-registered coefficient scan. The campaign therefore stops at the pre-registered L1 stop condition with a clean measured **NO-GO**.

The next scientific decision is not production sizing; it is whether to design and pre-register a new mechanism/parameter scan aimed at the tight-supply crypt-protection inversion. Any such scan is a new campaign and was not launched here.
