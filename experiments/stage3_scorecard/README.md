# Stage 3 Held-Out Scorecard Hygiene & Prospective v2.1 Templates

Self-contained Cycle 9 Stage 3 preparation package anchored cleanly at `origin/main @ 0201dd88`.
Zero C++ edits, zero AWS compute spend, and 100% file-disjoint from Wave F1-F4 execution harnesses.

## Package Layout

| Module / File | Purpose |
| :--- | :--- |
| `data/scorecard_hygiene_patch_spec_v2.json` | Versioned, self-contained 32-target reconciliation spec enforcing the honest 20/32 (62.5%) Evaluable ceiling, 12/32 Protocol-Capped demotions, and explicit `calibration_set` (4) vs `held_out_falsification` (28) partition. |
| `data/held_out_falsification_scorecard_v2_pre_campaign.csv` | Deterministically generated 32-target v2.1 pre-campaign scorecard synced to `capability_summary.json` plus Stage-3 Protocol-Capped demotions (20/32 Evaluable, 12/32 Protocol-Capped) and `HELD_OUT_LOCKED_SCORES.csv` (8 PR #552 baselines). |
| `data/held_out_falsification_scorecard_v2_pre_campaign.json` | Strict-JSON companion payload with portfolio summaries, `validation_role` breakdown, biosafety and AMR/DURC stewardship boundaries, and fail-closed validation audit. |
| `hygiene_validator.py` | Fail-closed validator (`validate_scorecard_v2`) rejecting stale and retired pre-Stage-0 PR anchors, duplicated text corruption, miswired CZI operators, excluded literature or controls, quarantined calibration constants, capability-ceiling drift, invalid `calibration_set` vs `held_out_falsification` partition, missing provenance, and LaTeX dollar-delimited (U+0024) math in Markdown tables. |
| `regenerate_scorecard_v2.py` | Deterministic generator (`regenerate`), standalone validator (`validate`), and post-campaign ingestion CLI (`ingest-cycle8-readouts`) accepting confirmatory Wave F2b, F2c, F3, mapped F4b (`target_updates`), or canonical target JSON readouts without manual CSV editing (Tier 1 exploratory Wave F4a reports and Protocol-Capped scoring are rejected fail-closed). |
| `prospective_predictions.py` | Structured JSON schema, fail-closed validator, and deterministic Markdown renderer for v2.1 purely computational ASM *mSystems* prospective falsifiable predictions (`adv001` and `adv016`). |
| `templates/` | Rendered and validated `adv001` and `adv016` v2.1 JSON and Markdown pre-campaign templates holding explicit `PENDING_CYCLE8_LOCKED_RUNS` placeholders, BtuB-matched pore-forming ColE1 comparator semantics, host-reconciled murine vs human prophage baselines, PR #645 Holm-Bonferroni Poisson gate, and explicit AMR/DURC stewardship boundaries. |

## Reconciled Hygiene Summary (32 Targets)

- **Honest Evaluable ceiling (`origin/main @ 0201dd88` + Cycle 6 demotions):** `20/32` (`62.5%`) Evaluable, `12/32` Protocol-Capped (`SPAT-02`, `SPAT-04`, `SPAT-05`, `SPAT-DS-01`, `SPAT-DS-02`, `MUC-QPCR-01`, `MUC-16S-03`, `HOST-ECO-02`, `COL-01`, `COL-05`, `COL-06`, `LONG-05`), `0` miswired CZI operators.
- **Explicit `validation_role` partition:** `4/32` `calibration_set` (`LONG-04`, `LONG-06`, `LONG-07`, `COL-07`; all 4 Evaluable) vs `28/32` `held_out_falsification` (`16` Evaluable, `12` Protocol-Capped).
- **Stale readiness references replaced:** `29/32` targets updated from superseded pre-Stage-0 readiness tags to `origin/main @ 0201dd88` / Wave F1-F4 status; retired pre-Stage-0 PR anchors purged from `adv016`.
- **Corrupted duplicate strings deduplicated:** `2/32` targets (`KIN-COL-09`, `KIN-COL-11`).
- **Miswired confocal `.czi` operators unwired:** `2/32` targets (`SPAT-DS-01`, `SPAT-DS-02`), preserving the Zenodo `3458641` vs. `3458642` DOI note on `SPAT-DS-02`.
- **Source-depth upgrades:** `2/32` targets upgraded to Full-Text (`SPAT-05`: Mondragon-Palomino et al. 2022, `10.1073/pnas.2118483119`, 468 crypts / 5 SPF mice, Wilcoxon `P < 0.001`; `TR-12`: Barnes, Sidhu & Gordon 2007, *Microbiology* `153(Pt 9):2823-2827`, `10.1099/mic.0.2007/007120-0`, Table 1 `N = 497`, 21%/41%/42%, `F = 5.05`, `tau = 3.96 h`).
- **Honest paywalled tagging:** `5/32` targets (`COL-06`, `COL-07`, `KIN-COL-10`, `LONG-01`, `LONG-02`) tagged `Abstract-Only (Paywalled)`.
- **Companion DOIs and cohort caveats preserved:** `MUC-QPCR-01` preserves Earley et al. 2019 companion primary DOI `10.1038/s41598-019-51878-3` while demoted to `Protocol-Capped`; `LONG-01` preserves Barua et al. 2025 (`10.1371/journal.pone.0328147`) cohort caveat (`74%` IBD / `26%` normal, `3.5` vs. `2.5` strains/person).
- **Pre-redesign PR #552 baselines synced:** `8/32` targets (`2 partial`: `COL-04`, `MUC-QPCR-02`; `6 fail`: `MUC-QPCR-01`, `MUC-QPCR-03`, `MUC-16S-01`, `MUC-16S-03`, `MUC-16S-05`, `SPAT-08`) isolated in `pre_redesign_pr552_*` columns, cleanly separated from `post_cycle8_locked_verdict = "PENDING_CYCLE8_WAVES"`.

## CLI Usage

```bash
# Regenerate and fail-closed validate the v2.1 pre-campaign scorecard
python3 experiments/stage3_scorecard/regenerate_scorecard_v2.py regenerate

# Validate an existing scorecard CSV or JSON
python3 experiments/stage3_scorecard/regenerate_scorecard_v2.py validate \
  --input experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_pre_campaign.csv

# Ingest live Wave F2/F3/F4 JSON readouts once Cycle 8 AWS campaigns complete
python3 experiments/stage3_scorecard/regenerate_scorecard_v2.py ingest-cycle8-readouts \
  --readout path/to/wave_f2b_summary.json \
  --readout path/to/wave_f2c_summary.json \
  --readout path/to/wave_f3_summary.json \
  --readout path/to/wave_f4b_target_updates.json \
  --provenance-sha <execution_git_sha> \
  --output-csv experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_post_campaign.csv \
  --output-json experiments/stage3_scorecard/data/held_out_falsification_scorecard_v2_post_campaign.json

# Regenerate and validate the v2.1 purely computational ADV-001 and ADV-016 templates
python3 experiments/stage3_scorecard/prospective_predictions.py
```
