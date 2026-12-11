# Spec 14 prophage factorial, stress sensitivity, and biocontainment guardrails

Experiment-only harness for the Workstream 2 prophage/biocontainment half. It does not change shipped C++ defaults and does not authorize AWS Batch submission.

## Modular pieces

| File | Role |
|---|---|
| `design.py` | factor definitions, literature-bound constants, config builders, containment metadata |
| `prepare.py` | factorial/stress config generator and manifest |
| `analyze.py` | HDF5 extraction, per-arm `summary.csv` + `provenance.json`, aggregate `summary_by_arm.csv`, false-zero invariant |
| `run_local_diagnostics.py` | tiny-domain bounded local diagnostic slice and committed markdown ledger |
| `validate_manifest.py` | pre-campaign geometry/seed-pairing/containment metadata gate |

## Factorial design

Default mechanistic factorial:

- hazard/community context: `human_commensal`, `murine_monoxenic`
- physical regime: `vitro`, `vivo`
- effective free B12/corrinoid shielding: `1pM`, `1uM`
- producer carriage/control state: `susceptible`, `inducible_lysogen`, `cryptic_only`, `phage_immune_control`; the focal sensitive population always starts without prophage immunity
- toxin/control arm: `null`, `cole2`, `cole2_kill_null`, `cole1`, `cole1_kill_null`, `colia`, `colia_kill_null`, `colb`, `colb_kill_null`; `cole2_sublethal_dnase` is available as a targeted optional probe but is deliberately outside the 288-cell core factorial

This fills the previously missing `1 pM vivo human_commensal` and `1 uM vivo murine_monoxenic` cells. B12 is explicit effective free receptor-accessible ligand (`receptor.btub_competitor_conc`) with `metabolism.b12_growth_essential=false`, so the 1 pM cell isolates receptor shielding rather than confounding it with growth arrest.

The default target seed count is 10 paired seeds (`20261211..20261220`). Generate with:

```bash
python/.venv311/bin/python experiments/prophage_biocontainment/prepare.py --output-dir experiments/prophage_biocontainment/generated
```

Stress probes are separate effective acute-SOS hazard arms, not ecological regimes:

```bash
python/.venv311/bin/python experiments/prophage_biocontainment/prepare.py \
  --output-dir experiments/prophage_biocontainment/stress_generated \
  --communities human_commensal --physical-regimes vitro --b12-levels 1pM \
  --producer-states inducible_lysogen --toxin-arms null --seeds 20261211 \
  --stress-probes depaepe_mouse_low depaepe_mouse_high mitc_exvivo_low mitc_exvivo_high
```

## Evidence classification

- Lopez et al. 2025 (`0.001–0.01` events/bacterium/day) is a human community contextual baseline only; it is never a hard ceiling on acute SOS stress or monoxenic mouse regimes.
- De Paepe et al. 2016 (`1.70e-6–4.44e-6 /s`) is a monoxenic mouse lysogen hazard sensitivity band.
- Frazão et al. 2022 (`1.03e-4–1.92e-4 /s`) is an ex vivo MitC assay bound, not an in vivo rate.
- Hu et al. 2023 (`2.13x` vitro / `11x` vivo recovered phage DNA) is an abundance multiplier sensitivity only, not a direct microscopic hazard multiplier.
- Majeed et al. 2010 supports sublethal DNase cross-induction and structured mutual exclusion qualitatively. The local diagnostic includes forced-release ColE2/null/kill-null mechanism probes in vitro and in vivo; they exercise cross-induced prophage activation but are not ecological SOS-rate estimates. In this harness `cole2_kill_null` is a true carriage-matched damage-negative control: it zeroes receptor mortality, bacteriocin SOS cross-induction, and prophage nuclease damage. The former sublethal-damage behavior is retained only in the distinctly named `cole2_sublethal_dnase` probe. Exact ColE2/ColE7 reciprocity is blocked because ColE7 is absent from the plasmid library; this harness does not fake it.
- Henrot 2026 is unreviewed observational context only and is never a hard falsification gate.
- Bosák et al. 2018 distinguishes streptomycin-opened niche expansion from normal flora. Those mouse regimes carry separate `host_regime_class` / `mouse_niche_regime` metadata and must not be merged with germ-free/dixenic mechanistic rows. The germ-free/monoxenic template removes complex background VBF; conventional/streptomycin-SPF templates use explicitly labelled unvalidated high/reduced VBF niche-density proxies rather than claiming quantitative Bosák calibration.

## Structural honesty / containment

`phage_immune_control` is currently a producer-side phenocopy of cryptic superinfection immunity. The engine has no independent non-prophage phage-immunity bit. Any phage-immune ColE2 arm is paired with `containment_axis=orthogonal_kill_switch_required`, marked `metadata_only_no_dynamic_kill_switch_in_engine`; it must not be framed as a standalone uncontained immune producer design.

All prophage-enabled runs are stamped with `prophage_scope_conjugation=0` and `prophage_scope_transduction="unmodeled"` in `/run_provenance` and summary event output. Lysogenic conversion is modelled as infection of susceptible cells; host-cargo transduction is outside scope.

## Campaign gate

No full array is authorized. Before any AWS Batch submission:

1. geometry/seed validation (`CANARY_READINESS.json`: 288 matched cells x 10 paired seeds, all 8 B12 community/regime cells present, Batch still unauthorized),
2. local smoke,
3. a canary of at least 20 paired seeds at one factorial cell,
4. stop and report for user review.

## Authorized two-cell canary package

`prepare_canary.py` packages exactly two operational canary cells. Cell 1 is the unjammed chemostat `murine_monoxenic` + `vitro` + `1pM` + `inducible_lysogen` contrast with paired `null`, `cole2`, true `cole2_kill_null`, and `cole2_sublethal_dnase` arms at 20 seeds (80 array children). Cell 2 is the representative `murine_monoxenic` + `vivo` + `1pM` + `inducible_lysogen` contrast with paired `null`, `cole2`, and true `cole2_kill_null` arms at the same 20 seeds (60 array children), for 140 total. This is a Batch/geometry/rate-integration/runtime canary, not a full factorial or ecological effect-size readout. Generate it with:

```bash
python/.venv311/bin/python experiments/prophage_biocontainment/prepare_canary.py \
  --output-dir experiments/prophage_biocontainment/canary_package
```

`collect_canary.py` downloads the numbered Batch outputs with boto3, reconstructs per-arm metadata, runs the standard analyzer, and writes `CANARY_LEDGER.md`/`CANARY_SUMMARY.json`. It never submits jobs. Install the optional AWS dependency with `(cd python && pip install -e ".[aws]")` or `pip install boto3` before collection, and run it with the intended AWS profile in the environment (for Devin, `AWS_PROFILE=gutibm AWS_REGION=us-east-1`). Raw `canary_run/` HDF5 payloads are transient and ignored; the collector analyzes one downloaded arm at a time and deletes each local raw HDF5 immediately after extraction so long-horizon vivo outputs cannot fill the VM. The committed `canary_snapshot/` tree retains only lightweight metadata, per-arm `summary.csv`/`provenance.json`, and aggregate analysis outputs. Long-horizon per-arm time series are evenly downsampled to at most 500 rows with the final row always retained; full time series remain in the raw S3 HDF5 objects. The collector also measures per-arm Batch GPU wall-clock runtime and checkpoint-prefix object/byte inventory, reports cost scaling at the declared canonical g5.2xlarge Spot table price, and compares the 288-cell x 10-seed breadth projection with a prioritized >=20-seed core factorial. The full factorial remains unauthorized after the canary until explicit user review.
## Bounded vivo verification package

After the first two-cell canary exposed vivo-only storage, ecology, and colicin-runtime blockers, `prepare_canary.py --small-vivo-verification` packages the bounded re-canary only: `murine_monoxenic` + `vivo` + `1pM` + `inducible_lysogen`, three toxin arms (`null`, `cole2`, `cole2_kill_null`), and the first five default paired seeds (15 array children). It refuses non-vivo physical regimes and more than five seeds. This package is an operational gate, not a full factorial and not an ecological effect-size claim.

```bash
python/.venv311/bin/python experiments/prophage_biocontainment/prepare_canary.py \
  --small-vivo-verification \
  --output-dir experiments/prophage_biocontainment/canary_package
```

Collect it into distinct vivo-verification artifacts rather than overwriting the two-cell canary readout. When the collection has no vitro arms, pass the settled prior two-cell canary vitro median explicitly so the prioritized 20-seed projection does not silently omit that regime:

```bash
AWS_PROFILE=gutibm AWS_REGION=us-east-1 \
python/.venv311/bin/python experiments/prophage_biocontainment/collect_canary.py \
  --s3-output-prefix <output-prefix-from-VIVO_VERIFICATION_AWS_RECORD.json> \
  --run-root experiments/prophage_biocontainment/vivo_verification_run \
  --snapshot-dir experiments/prophage_biocontainment/vivo_verification_snapshot \
  --ledger experiments/prophage_biocontainment/VIVO_VERIFICATION_LEDGER.md \
  --summary-json experiments/prophage_biocontainment/VIVO_VERIFICATION_SUMMARY.json \
  --aws-record experiments/prophage_biocontainment/VIVO_VERIFICATION_AWS_RECORD.json \
  --reference-runtime-hours vitro=0.015571666666666666
```

The reference value is the measured Batch wall-clock median from the completed two-cell canary snapshot, not a newly assumed simulation constant.

## Investigator-authorized prioritized 20-seed core package

`prepare_core_factorial.py` packages the prioritized core only, not the full 288-cell x 20-seed factorial: 2,880 vitro-core arms, 80 acute-SOS probes, 1,200 reduced vivo-core arms, and 40 targeted `cole2_sublethal_dnase` vivo arms (4,200 total) at exactly 20 paired seeds. The vivo core omits redundant `cryptic_only` and uses only `null`, `cole2`, `cole2_kill_null`, `cole1`, and `cole1_kill_null`. Generate and validate with:

```bash
python/.venv311/bin/python experiments/prophage_biocontainment/prepare_core_factorial.py \
  --output-dir experiments/prophage_biocontainment/core_factorial_package
python/.venv311/bin/python experiments/prophage_biocontainment/validate_core_manifest.py \
  experiments/prophage_biocontainment/core_factorial_package/manifest.json
```

`submit_core_factorial.py` verifies a clean execution SHA and an immutable ECR digest whose image revision exactly equals that SHA, uploads the shard-local array inputs, submits separate Batch arrays for `vivo_core`, `vivo_targeted_sublethal`, `vitro_core`, and `acute_sos_probes`, and writes `CORE_FACTORIAL_AWS_RECORD.json`. It preserves `prophage_scope_conjugation=0`, `prophage_scope_transduction="unmodeled"`, 60-step restart injection, 300 s checkpoint scans, archive interval 1440, and newest-two checkpoint pruning.

`collect_core_factorial.py` downloads each numbered output once, analyzes it, deletes the local raw HDF5 immediately, and commits only lightweight readouts: `CORE_FACTORIAL_AWS_RECORD.json`, `CORE_FACTORIAL_RUNTIME_COST.json`, `CORE_FACTORIAL_LEDGER.md`, `CORE_FACTORIAL_SUMMARY.json`, and `core_factorial_snapshot/` (`summary_by_arm.csv`, bounded checks, seed-level paired common-window contrasts, Batch/download/checkpoint rows, and `SNAPSHOT.txt`). Raw HDF5 files remain in S3. Batch can mark a Spot-retried child `SUCCEEDED` even when restart output reconstruction leaves only a post-restart suffix (or no summary rows); the analyzer marks nonzero-first-step series `output_series_status=truncated_restart_output` while retaining checkpoint-restored cumulative final metrics, and paired common-window readouts use only rows that actually cover the common horizon. The collector still writes those readouts when arms are missing or integrity checks fail, then exits nonzero so automation does not mistake a compromised campaign for a clean one.

