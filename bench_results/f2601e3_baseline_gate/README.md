# f2601e3 baseline gate evidence

Preserved GitHub Actions transcripts for the exact `f2601e3f54fdb180472917de09f79de2351b8f15` baseline, downloaded on 2026-12-04 before relying on GitHub log retention.

| transcript | source run | uncompressed bytes | uncompressed SHA-256 | measured result |
|---|---|---:|---|---|
| `gpu_device_tests_run46552368571.log.gz` | [GPU device tests run 46552368571](https://github.com/bckirkup/GutModelBacteriocins/actions/runs/46552368571) | 325145 | `1e69e30f48f3fd7a16ae000c19eb5d247983ef7b1c27c7bb460eaa6bb2630468` | AWS Batch T4 job `SUCCEEDED`; 25/25 GPU-labelled tests passed, including `mpi_gpu_multi_rank` and `cuda_aware_mpi_reaction` |
| `main_ci_run45694000284.log.gz` | [CI run 45694000284](https://github.com/bckirkup/GutModelBacteriocins/actions/runs/45694000284) | 1451747 | `08a23d689cec2fafdc27a817803244dc271c999e6c833ea937b3291cec358ad9` | all CI jobs passed; integration transcript records MPI multi/four-rank and parallel HDF5 tests passing, 29/29 in the integration/slow/benchmark shard |

These are GitHub Actions transcripts. The T4 transcript includes the fetched AWS Batch/CloudWatch test output inline. PR #499 preserves future fetched CloudWatch logs as separate workflow artifacts; this directory freezes the exact pre-#499 baseline evidence.
