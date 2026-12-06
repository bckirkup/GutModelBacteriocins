# ADV-012 post-fix rerun handoff

## Purpose

`run_adv012_checks.py` is the pre-fix ADV-012 measurement matrix. Its committed
baseline readout is `ADV012_PREFIX_BASELINE_LEDGER.md` in this directory. After the
crypt-harvest, area-scaled reattach, and bloom-overflow changes land, rerun the
same harness without editing scenario values, then compare like-for-like by
scenario and seed.

## Settled inputs for the successor session

- The host-transit scenarios build on merged PR #507; do not recreate that harness.
- The murine `1.5 g/day` stool denominator is a provisional sensitivity denominator,
  not a verified murine parameter.
- Layer-3 scalar transport currently uses `mix = washout`; there is no independent
  pre-fix scalar mixing control. Treat the transit arms as consequence measurements,
  not validation of host transit biology.
- Layer-3 lumen growth is growth-associated only in the pre-fix structure. The
  `maintenance_irrelevance_counterfactual` arm is a structural control, not evidence
  that maintenance is biologically negligible.
- Patch arms intentionally disable VBF coupling and washout. They measure parameter
  sensitivity under controlled boundary conditions, not intact mucosal ecology.
- The SCFA patch stress arms use fixed `80 mol/m^3` acetate at `pH 5.5` to exercise
  inhibition. That is a sensitivity condition, not a physiological concentration claim.

## Rerun protocol

1. Build the serial executable with the post-fix checkout:
   `CC=gcc-13 CXX=g++-13 cmake -S . -B build-serial -DCMAKE_BUILD_TYPE=Release -DGUTIBM_USE_MPI=OFF -DGUTIBM_USE_HDF5=ON -DGUTIBM_USE_OPENMP=OFF -DHDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/serial -DHDF5_PREFER_PARALLEL=OFF && cmake --build build-serial -j2 --target gut_ibm`
2. Run `python/.venv311/bin/python experiments/adv012_checks/run_adv012_checks.py --jobs 5 --ledger experiments/adv012_checks/ADV012_POSTFIX_LEDGER.md`.
3. Do not reuse pre-fix HDF5/CSV outputs as post-fix measurements. The script writes a
   fresh `experiments/adv012_checks/out/` tree on each run.
4. Compare the new ledger against the pre-fix ledger by scenario and seed. At minimum:
   - patch: final N, divisions, cumulative carbon uptake, cumulative carbon maintenance,
     maintenance shortfall, mean fermentation, oxygen reaction clip;
   - chain: endpoint occupancy, patch/pool/luminal stocks, stool cells/g, descending
     carbon/acetate/mu, and ledger closure.
5. Commit the post-fix ledger under a distinct filename or clearly marked post-fix
   section. Do not overwrite the pre-fix baseline ledger.

## Decision use

A post-fix rerun is a sensitivity measurement, not campaign authorization. Any AWS
Batch use still requires the campaign gate: geometry/seed validation, local smoke,
then a canary of at least 20 seeds at one cell and a stop for user review.
