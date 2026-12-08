# Spec 14 Workstream 2 gates: unjammed competition, corrinoid speciation, and controls

Workstream 2 adds opt-in configuration surfaces without changing shipped C++ defaults.  The campaign generator is `experiments/spec14_sec8/prepare_workstream2.py`; lightweight readouts are emitted by `analyze_workstream2.py`, and `run_workstream2_canary.sh` is the local pre-Batch gate harness.

## Mechanism surfaces

- **Unjammed in vitro assay:** `vitro_chemostat` uses `culture.dilution_rate = 0.4/3600 s^-1` plus a configurable carbon boundary/feed (`5e-3 mol/m^3` generator default; the adjusted pre-Batch canary uses `1e-2 mol/m^3`).  Dilution is a per-step Poisson removal hazard recorded as `outflow_dilution`; density guards remain enabled.  The original six-hour batch assay remains available as a rate diagnostic but is not the clean exclusion assay because it jams near the `1e10 cells/mL` halt.
- **SOS/lysis gating:** `bacteriocin.sos_lysis_delay_mean_s`, `sos_lysis_delay_cv`, and `sos_growth_gate_exponent` expose synchronized 60-minute, heterogeneous 60-minute, and nutrient/growth-conditional heterogeneous presets through `--sos-mode legacy|sync60|hetero60|nutrient_hetero60`.  Shipped defaults remain mean 300 s, CV 0, exponent 0.
- **Corrinoid speciation bridge:** the BtuB competitor term is `f_free * [corrinoid] / Kd_ratio`; the generator targets an effective Cbl-equivalent concentration by deriving `Kd_ratio = total*f_free/[B12]_eff`.  Thus total fecal/MacFarlane corrinoid, free fraction, and analog affinity are explicit rather than folded into an untracked bulk concentration.
- **Low-iron receptor controls:** `iron.initial_conc` and `iron.boundary_conc` can be set to `<=1e-8 mol/m^3` for Fur-derepressed ColIa/ColB positive controls.  `--receptor-kd-scale` scales the active colicin's receptor Kd for sensitivity cells.
- **Carriage-matched controls:** `metabolism.plasmid_cost_per_locus` and `plasmid_cost_cap` are configurable on host and CUDA metabolism paths.  `kill_null` arms carry the same plasmid with toxin killing and cross-induction disabled; sweep `0.003` for gut-attenuated carriage and `0.01-0.03` for LB-like costs.
- **Fail-closed numerics:** `validate_campaign_config` in `prepare.py` requires `drift_envelope_policy in {auto,error}`, `enforce_reaction_clip=true`, `use_fmm=true`, and `fmm_near_cutoff` below the domain diagonal.  It is called by both `prepare.py` and `prepare_corrinoid.py` before writing an arm.

## Output contract

Each completed arm gets a small `summary.json`; the cell-level `summary.csv`/`canary_summary.csv` contains final type counts, wave-aware log-ratio estimators, late slope, termination provenance, and cumulative killing/lysis/dilution/washout counters.  Raw HDF5 files are local run artifacts, not campaign payload.

## Canary gate

Before any AWS Batch submission, run:

```bash
experiments/spec14_sec8/run_workstream2_canary.sh build-serial/gut_ibm
```

This runs the adjusted representative cell serially at 20 seeds (`[B12]_eff=3 nM`, carbon feed `1e-2 mol/m^3`, nutrient-heterogeneous SOS), emits `canary_summary.csv`, and stops. Environment overrides `EFFECTIVE_B12`, `CARBON_FEED`, and `SOS_MODE` can select another corner.  The readout must distinguish measured values (commit SHA and seeds) from inferred mechanisms; one seed or one trace is only a hypothesis.
