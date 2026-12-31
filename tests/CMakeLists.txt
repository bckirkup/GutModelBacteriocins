file(GLOB_RECURSE LIB_SOURCES
  ${CMAKE_SOURCE_DIR}/src/core/*.cpp
  ${CMAKE_SOURCE_DIR}/src/fields/*.cpp
  ${CMAKE_SOURCE_DIR}/src/diffusion/*.cpp
  ${CMAKE_SOURCE_DIR}/src/fixes/*.cpp
  ${CMAKE_SOURCE_DIR}/src/genome/*.cpp
  ${CMAKE_SOURCE_DIR}/src/io/*.cpp
  ${CMAKE_SOURCE_DIR}/src/gpu/*.cpp
  ${CMAKE_SOURCE_DIR}/src/layer2/*.cpp
  ${CMAKE_SOURCE_DIR}/src/layer3/*.cpp
)

set(LIB_CUDA_SOURCES "")
if(GUTIBM_USE_CUDA)
  file(GLOB LIB_CUDA_SOURCES ${CMAKE_SOURCE_DIR}/src/gpu/*.cu)
endif()

set(TEST_INCLUDE_DIRS
  ${CMAKE_SOURCE_DIR}/tests
  ${CMAKE_SOURCE_DIR}/src
  ${CMAKE_SOURCE_DIR}/src/core
  ${CMAKE_SOURCE_DIR}/src/fields
  ${CMAKE_SOURCE_DIR}/src/diffusion
  ${CMAKE_SOURCE_DIR}/src/fixes
  ${CMAKE_SOURCE_DIR}/src/genome
  ${CMAKE_SOURCE_DIR}/src/io
  ${CMAKE_SOURCE_DIR}/src/gpu
  ${CMAKE_SOURCE_DIR}/src/layer2
  ${CMAKE_SOURCE_DIR}/src/layer3
)

# Shared static library — compile core once instead of per-test executable.
add_library(gutibm STATIC ${LIB_SOURCES} ${LIB_CUDA_SOURCES})
add_dependencies(gutibm gutibm_git_sha)
target_include_directories(gutibm PUBLIC ${TEST_INCLUDE_DIRS})
target_include_directories(gutibm PUBLIC ${CMAKE_BINARY_DIR}/generated)

function(gutibm_enable_test_assertions target)
  if(MSVC)
    set(cxx_undefine_ndebug /UNDEBUG)
  else()
    set(cxx_undefine_ndebug -UNDEBUG)
  endif()
  target_compile_options(${target} PRIVATE
    $<$<COMPILE_LANGUAGE:CXX>:${cxx_undefine_ndebug}>
    $<$<COMPILE_LANGUAGE:CUDA>:-UNDEBUG>
  )
endfunction()

gutibm_enable_test_assertions(gutibm)

if(GUTIBM_USE_MPI)
  target_link_libraries(gutibm PUBLIC MPI::MPI_CXX)
endif()
if(GUTIBM_USE_HDF5)
  target_include_directories(gutibm PUBLIC ${HDF5_INCLUDE_DIRS})
  target_link_libraries(gutibm PUBLIC ${HDF5_LIBRARIES})
endif()
if(GUTIBM_USE_OPENMP)
  target_link_libraries(gutibm PUBLIC OpenMP::OpenMP_CXX)
endif()
if(GUTIBM_USE_CUDA)
  target_link_libraries(gutibm PUBLIC CUDA::cudart)
  target_compile_definitions(gutibm PUBLIC GUTIBM_CUDA)
  set_target_properties(gutibm PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
endif()
target_link_libraries(gutibm PUBLIC ${MATH_LIB})

# Spec 13 post-merge empirical diagnostic harness. The smoke CTest validates
# the executable and JSON schema path only; campaign-length measurements are
# launched explicitly by experiments/multiscale_diagnostics/run_harness.py.
add_executable(multiscale_diagnostics
  ${CMAKE_SOURCE_DIR}/experiments/multiscale_diagnostics/multiscale_diagnostics.cpp)
target_link_libraries(multiscale_diagnostics PRIVATE gutibm)
add_test(NAME multiscale_diagnostics_smoke
  COMMAND multiscale_diagnostics --seed 20261201
          --out ${CMAKE_CURRENT_BINARY_DIR}/multiscale_diagnostics_smoke.json
          --smoke)
set_tests_properties(multiscale_diagnostics_smoke PROPERTIES
  LABELS "diagnostic;slow")

# Advisory Board Cycle 1 Phase-1 diagnostics (live null pairs, reattach_p0).
add_executable(advisory_phase1
  ${CMAKE_SOURCE_DIR}/experiments/advisory_cycle1_phase1/advisory_phase1.cpp)
target_link_libraries(advisory_phase1 PRIVATE gutibm)

function(gutibm_add_test name source)
  cmake_parse_arguments(ARG "" "" "LABELS;COMPILE_DEFINITIONS;SHARDS" ${ARGN})
  set(exe test_${name})
  add_executable(${exe} ${source})
  gutibm_enable_test_assertions(${exe})
  target_link_libraries(${exe} PRIVATE gutibm)
  if(ARG_COMPILE_DEFINITIONS)
    target_compile_definitions(${exe} PRIVATE ${ARG_COMPILE_DEFINITIONS})
  endif()
  if(ARG_SHARDS)
    set(test_names "")
    foreach(shard IN LISTS ARG_SHARDS)
      add_test(NAME ${name}_${shard} COMMAND ${exe} ${shard})
      list(APPEND test_names ${name}_${shard})
    endforeach()
  else()
    add_test(NAME ${name} COMMAND ${exe})
    set(test_names ${name})
  endif()
  if(ARG_LABELS)
    foreach(test_name IN LISTS test_names)
      if("gpu" IN_LIST ARG_LABELS)
        set_tests_properties(${test_name} PROPERTIES
          LABELS "${ARG_LABELS}"
          SKIP_RETURN_CODE 77
        )
      else()
        set_tests_properties(${test_name} PROPERTIES LABELS "${ARG_LABELS}")
      endif()
    endforeach()
  endif()
endfunction()

gutibm_add_test(metabolic_mode test_metabolic_mode.cpp LABELS "unit;metabolism")
gutibm_add_test(metabolism test_metabolism.cpp LABELS "unit;metabolism")
gutibm_add_test(bulk_chemostat test_bulk_chemostat.cpp LABELS "unit;metabolism")
gutibm_add_test(secondary_carbon test_secondary_carbon.cpp LABELS "unit;metabolism")

# ── Fast unit tests (default CI gate) ────────────────────────────────────
gutibm_add_test(assertions_enabled test_assertions_enabled.cpp LABELS "unit")
gutibm_add_test(progress_report test_progress_report.cpp LABELS "unit")
gutibm_add_test(dysbiosis_guardrail test_dysbiosis_guardrail.cpp LABELS "unit")
gutibm_add_test(spatial_hash test_spatial_hash.cpp LABELS "unit")
gutibm_add_test(space_retention test_space_retention.cpp LABELS "unit;layer1")
gutibm_add_test(crypt_capacity test_crypt_capacity.cpp LABELS "unit;layer1")
gutibm_add_test(greens_function test_greens_function.cpp LABELS "unit")
gutibm_add_test(neumann_image_series test_neumann_image_series.cpp LABELS "unit")
gutibm_add_test(neumann_wall_normal_drift test_neumann_wall_normal_drift.cpp LABELS "unit"
  SHARDS
    zero_wall_normal_flow_is_exact
    wall_normal_flow_sweep
    reflected_flow_reversal
    wall_parallel_flow_is_exact
    drift_classifier
    drift_envelope_policy
    runtime_plasmid_basis
    physical_wall_law_composition
    zero_drift_correction_invariance
    physical_sealed_interpolation
    correction_improves_with_wall_normal_flow
    robin_composition
    default_off_identity)
gutibm_add_test(wall_normal_peclet test_wall_normal_peclet.cpp LABELS "unit")
# Sharded: the eviction exercise alone builds 60+ Robin tables; one CTest
# entry per sub-test lets --parallel keep the job's wall clock near the
# longest shard instead of the whole binary.
gutibm_add_test(robin_lumen_bc test_robin_lumen_bc.cpp LABELS "unit"
  SHARDS launch_local_table_mapping robin_fallback_preflight
         disabled_default_is_inert enabled_boundary_impact flux_residual
         table_against_direct_modes sealed_limit robin_mode_residuals
         colE1_pole_regression sink_limit cross_language_anchors
         shipped_screening_sealed_series shipped_flow_direct_boundary
         shipped_flow_reconstruction shipped_flow_interpolated_wall_guard
         basis_and_cache run_scoped_identity_and_eviction
         peristaltic_mean_profile)
gutibm_add_test(agent test_agent.cpp LABELS "unit")
gutibm_add_test(iron_fallback test_iron_fallback.cpp LABELS "unit")
gutibm_add_test(octree test_octree.cpp LABELS "unit")
gutibm_add_test(fmm test_fmm.cpp LABELS "unit"
  SHARDS
    coefficient_count
    build_and_moments
    degenerate_clusters_match_direct_field
    accuracy_order2_vs_exact
    higher_order_vs_monopole
    local_expansion_nonnegative
    kernel_derivative_accuracy
    large_tree_locals_ready
    config_defaults
    periodic_cross_seam_accuracy
    small_campaign_domain_voxelbox_partition
    campaign_near_cutoff_accuracy
    near_burst_strength_scaling
    near_cutoff_solver_partition_parity
    subquadratic_m2l_scaling
    benchmark_100k_sources)
set_tests_properties(fmm_benchmark_100k_sources PROPERTIES LABELS "benchmark;slow")
gutibm_add_test(qssa_stoichiometry test_qssa_stoichiometry.cpp LABELS "unit")
gutibm_add_test(qssa_transient_bounds test_qssa_transient_bounds.cpp LABELS "unit;science")
gutibm_add_test(chemical_field_reaction_residency
  test_chemical_field_reaction_residency.cpp LABELS "unit")
gutibm_add_test(chemical_field_memory_guard
  test_chemical_field_memory_guard.cpp LABELS "unit")
gutibm_add_test(conjugation test_conjugation.cpp LABELS "unit")
gutibm_add_test(z_gradient test_z_gradient.cpp LABELS "unit")
gutibm_add_test(nutrient_diffusion test_nutrient_diffusion.cpp LABELS "unit")
gutibm_add_test(domain_decomp test_domain_decomp.cpp LABELS "unit")
gutibm_add_test(chemical_field_residency
  test_chemical_field_residency.cpp LABELS "unit")
gutibm_add_test(acetate_mete test_acetate_mete.cpp LABELS "unit")
gutibm_add_test(protease_decay test_protease_decay.cpp LABELS "unit")
gutibm_add_test(oxygen_gradient test_oxygen_gradient.cpp LABELS "unit")
gutibm_add_test(layer1_o2_positivity test_layer1_o2_positivity.cpp LABELS "unit")
gutibm_add_test(O2_growth_boost test_O2_growth_boost.cpp LABELS "unit")
gutibm_add_test(mucin_liberation test_mucin_liberation.cpp LABELS "unit")
gutibm_add_test(vbf_velocity_channel test_vbf_velocity_channel.cpp LABELS "unit")
gutibm_add_test(mucin_liberation_units test_mucin_liberation_units.cpp LABELS "unit")
gutibm_add_test(vbf_mucin_stoichiometry test_vbf_mucin_stoichiometry.cpp LABELS "unit")
gutibm_add_test(mechanism_wiring test_mechanism_wiring.cpp LABELS "integration")
gutibm_add_test(advection_peristaltic test_advection_peristaltic.cpp LABELS "unit")
gutibm_add_test(ethanolamine test_ethanolamine.cpp LABELS "unit")
gutibm_add_test(adaptive_dt test_adaptive_dt.cpp LABELS "unit")
gutibm_add_test(agent_transfer test_agent_transfer.cpp LABELS "unit")
gutibm_add_test(gpu_receptor_layout test_gpu_receptor_layout.cpp LABELS "unit")
gutibm_add_test(gpu_transfer_site_profile
  test_gpu_transfer_site_profile.cpp LABELS "unit")
gutibm_add_test(fix_registry test_fix_registry.cpp LABELS "unit")
gutibm_add_test(path_utils test_path_utils.cpp LABELS "unit")
gutibm_add_test(input_parser test_input_parser.cpp
  LABELS "unit"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(config_ingestion test_config_ingestion.cpp
  LABELS "unit"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(kill_provenance test_kill_provenance.cpp LABELS "unit")
gutibm_add_test(layer2_segment test_layer2_segment.cpp
  LABELS "unit"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(patch_table_v2 test_patch_table_v2.cpp LABELS "unit")
gutibm_add_test(mucus_c1_weights test_mucus_c1_weights.cpp LABELS "unit")
gutibm_add_test(layer2_lattice_colicin test_layer2_lattice_colicin.cpp LABELS "unit")
gutibm_add_test(segment_microscopy_io test_segment_microscopy_io.cpp LABELS "unit")
gutibm_add_test(layer2_reentry test_layer2_reentry.cpp LABELS "unit"
  SHARDS eligibility boundary_witness rejected_boundary)
gutibm_add_test(layer2_live_immigration test_layer2_live_immigration.cpp LABELS "unit")
gutibm_add_test(layer3_chain test_layer3_chain.cpp
  LABELS "unit"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(layer3_interface_contract test_layer3_interface_contract.cpp LABELS "unit")
gutibm_add_test(layer3_interfaces_v2 test_layer3_interfaces_v2.cpp LABELS "unit")
gutibm_add_test(layer3_murine_presets test_layer3_murine_presets.cpp LABELS "unit")
gutibm_add_test(layer3_handshake_equivalence test_layer3_handshake_equivalence.cpp LABELS "unit")
gutibm_add_test(layer3_ecology_v2 test_layer3_ecology_v2.cpp LABELS "unit")
gutibm_add_test(layer3_capability_whitelist test_layer3_capability_whitelist.cpp LABELS "unit")
gutibm_add_test(layer3_strain_census_export test_layer3_strain_census_export.cpp LABELS "unit")
gutibm_add_test(layer3_cohousing_cage test_layer3_cohousing_cage.cpp LABELS "unit")
gutibm_add_test(counter_resume test_counter_resume.cpp LABELS "unit")
gutibm_add_test(divisions_by_type test_divisions_by_type.cpp LABELS "unit;hdf5")
gutibm_add_test(vbf_accounting test_vbf_accounting.cpp LABELS "unit")
gutibm_add_test(data_defaults test_data_defaults.cpp LABELS "unit")
gutibm_add_test(bacteriocin test_bacteriocin.cpp LABELS "unit")
gutibm_add_test(bacteriocin_dilution_washout test_bacteriocin_dilution_washout.cpp LABELS "unit")
gutibm_add_test(layer1_col05_col06 test_layer1_col05_col06.cpp LABELS "unit")
gutibm_add_test(per_receptor_toxin test_per_receptor_toxin.cpp LABELS "unit")
gutibm_add_test(toxin_lumping test_toxin_lumping.cpp LABELS "unit")
gutibm_add_test(species_subset test_species_subset.cpp LABELS "unit")
gutibm_add_test(agent_toxin_sampling test_agent_toxin_sampling.cpp LABELS "unit")
gutibm_add_test(siderophore_depletion test_siderophore_depletion.cpp LABELS "unit")
gutibm_add_test(receptor test_receptor.cpp LABELS "unit")
gutibm_add_test(mutation test_mutation.cpp LABELS "unit")
gutibm_add_test(fur test_fur.cpp LABELS "unit")
gutibm_add_test(uptake_limit test_uptake_limit.cpp LABELS "unit")
gutibm_add_test(delivery_support_cache_race test_delivery_support_cache_race.cpp
  LABELS "unit;openmp")
gutibm_add_test(uptake_limit_population_resolution test_uptake_limit.cpp
  LABELS "integration;slow"
  COMPILE_DEFINITIONS GUTIBM_POPULATION_RESOLUTION_ONLY)
gutibm_add_test(maintenance_carbon test_maintenance_carbon.cpp LABELS "unit;integration")
gutibm_add_test(cdi test_cdi.cpp LABELS "unit")
gutibm_add_test(motility test_motility.cpp LABELS "unit")
gutibm_add_test(quorum_sensing test_quorum_sensing.cpp LABELS "unit")
gutibm_add_test(prophage test_prophage.cpp
  LABELS "unit;integration"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(fix_prophage_btub_shielding test_fix_prophage_btub_shielding.cpp
  LABELS "unit")
gutibm_add_test(immigration test_immigration.cpp LABELS "unit")

# Scaling benchmark smoke (issue #55) — modest agent counts for CI.
gutibm_add_test(scaling_benchmark test_scaling_benchmark.cpp LABELS "benchmark;slow")

# Slower physics tests — still unit scope but excluded from fast CI shard.
gutibm_add_test(mechanics test_mechanics.cpp LABELS "unit;slow")
gutibm_add_test(mechanics_participation test_mechanics_participation.cpp
  LABELS "unit")
gutibm_add_test(immunity_escape test_immunity_escape.cpp LABELS "unit;slow")

# ── Integration tests (simulation / I/O; separate CI job) ────────────────
gutibm_add_test(smoke test_smoke.cpp LABELS "integration")
gutibm_add_test(toxin_sentinel test_toxin_sentinel.cpp LABELS "integration;science")
gutibm_add_test(washout_trap test_washout_trap.cpp LABELS "integration;slow;science")
gutibm_add_test(feature_combinations test_feature_combinations.cpp LABELS "integration")
gutibm_add_test(config_diversity test_config_diversity.cpp
  LABELS "integration"
  COMPILE_DEFINITIONS GUTIBM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
gutibm_add_test(hdf5_fail_closed test_hdf5_fail_closed.cpp LABELS "unit")
gutibm_add_test(openmp_parity test_openmp_parity.cpp LABELS "openmp")

if(GUTIBM_USE_HDF5)
  add_executable(exact_hdf5_digest exact_hdf5_digest.cpp)
  target_link_libraries(exact_hdf5_digest PRIVATE gutibm)

  gutibm_add_test(hdf5_roundtrip test_hdf5_roundtrip.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_checkpoint test_hdf5_checkpoint.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_restart test_hdf5_restart.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_rng_replay test_hdf5_rng_replay.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_schedule test_hdf5_schedule.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_compression test_hdf5_compression.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_live_agents test_hdf5_live_agents.cpp LABELS "integration;hdf5")
  gutibm_add_test(summary_events test_summary_events.cpp LABELS "integration;hdf5")
  gutibm_add_test(hdf5_graceful_shutdown test_hdf5_graceful_shutdown.cpp LABELS "integration;hdf5")
  gutibm_add_test(layer3_checkpoint_v4_stool test_layer3_checkpoint_v4_stool.cpp LABELS "integration;hdf5")
  gutibm_add_test(wave_f3_e2e_smoke test_wave_f3_e2e_smoke.cpp LABELS "integration;hdf5")
  gutibm_add_test(f0_2_deterministic_restart test_f0_2_deterministic_restart.cpp LABELS "integration;hdf5")
  gutibm_add_test(layer2_lean_snapshot_e2e test_layer2_lean_snapshot_e2e.cpp LABELS "integration;hdf5")

  if(GUTIBM_USE_MPI)
    set(fork_checkpoint_path "${CMAKE_CURRENT_BINARY_DIR}/cross_rank_fork.h5")
    add_test(NAME hdf5_rng_fork_checkpoint
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_hdf5_rng_replay> ${MPIEXEC_POSTFLAGS}
              --write-cross-rank-checkpoint "${fork_checkpoint_path}")
    set_tests_properties(hdf5_rng_fork_checkpoint PROPERTIES
      FIXTURES_SETUP hdf5_rng_fork LABELS "integration;mpi;hdf5" TIMEOUT 60)
    foreach(ranks IN ITEMS 1 2)
      add_test(NAME hdf5_rng_fork_${ranks}_rank
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_hdf5_rng_replay> ${MPIEXEC_POSTFLAGS}
                --test-cross-rank-fork "${fork_checkpoint_path}" ${ranks})
      set_tests_properties(hdf5_rng_fork_${ranks}_rank PROPERTIES
        FIXTURES_REQUIRED hdf5_rng_fork LABELS "integration;mpi;hdf5"
        TIMEOUT 60 RESOURCE_LOCK mpi)
    endforeach()
    add_test(
      NAME hdf5_roundtrip_parallel
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_hdf5_roundtrip> ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(hdf5_roundtrip_parallel PROPERTIES
      LABELS "integration;mpi;hdf5"
      PASS_REGULAR_EXPRESSION "All HDF5 round-trip tests passed"
      TIMEOUT 300
      RESOURCE_LOCK mpi
    )
    add_test(
      NAME hdf5_checkpoint_parallel
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_hdf5_checkpoint> ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(hdf5_checkpoint_parallel PROPERTIES
      LABELS "integration;mpi;hdf5"
      PASS_REGULAR_EXPRESSION "All HDF5 checkpoint tests passed"
      TIMEOUT 300
      RESOURCE_LOCK mpi
    )
  endif()
endif()

if(GUTIBM_USE_MPI)
  add_executable(test_mpi_multi_rank test_mpi_multi_rank.cpp)
  gutibm_enable_test_assertions(test_mpi_multi_rank)
  target_link_libraries(test_mpi_multi_rank PRIVATE gutibm)
  add_test(
    NAME mpi_multi_rank
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_multi_rank> ${MPIEXEC_POSTFLAGS}
  )
  set_tests_properties(mpi_multi_rank PROPERTIES
    LABELS "integration;mpi"
    PASS_REGULAR_EXPRESSION "All MPI multi-rank tests passed"
    RESOURCE_LOCK mpi
  )

  add_test(
    NAME vbf_mucin_stoichiometry_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_vbf_mucin_stoichiometry> ${MPIEXEC_POSTFLAGS}
  )
  set_tests_properties(vbf_mucin_stoichiometry_mpi PROPERTIES
    LABELS "integration;mpi"
    PASS_REGULAR_EXPRESSION "All dynamic mucin stoichiometry tests passed"
    RESOURCE_LOCK mpi
  )

  add_executable(test_vbf_density_mpi test_vbf_density_mpi.cpp)
  gutibm_enable_test_assertions(test_vbf_density_mpi)
  target_link_libraries(test_vbf_density_mpi PRIVATE gutibm)
  add_test(
    NAME vbf_density_replicated_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_vbf_density_mpi>
            mpi ${CMAKE_CURRENT_BINARY_DIR}/vbf_density_mpi_result.txt
            ${MPIEXEC_POSTFLAGS}
  )
  set_tests_properties(vbf_density_replicated_mpi PROPERTIES
    LABELS "integration;mpi"
    PASS_REGULAR_EXPRESSION "replicated MPI field consistency"
    RESOURCE_LOCK mpi
  )
  add_test(
    NAME vbf_density_replicated_serial
    COMMAND $<TARGET_FILE:test_vbf_density_mpi>
            serial ${CMAKE_CURRENT_BINARY_DIR}/vbf_density_mpi_result.txt
  )
  set_tests_properties(vbf_density_replicated_serial PROPERTIES
    LABELS "integration;mpi"
    PASS_REGULAR_EXPRESSION "serial agreement"
    DEPENDS vbf_density_replicated_mpi
    RESOURCE_LOCK mpi
  )

  add_executable(test_mpi_four_rank test_mpi_four_rank.cpp)
  gutibm_enable_test_assertions(test_mpi_four_rank)
  target_link_libraries(test_mpi_four_rank PRIVATE gutibm)
  add_test(
    NAME mpi_four_rank
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
            --oversubscribe
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_four_rank> ${MPIEXEC_POSTFLAGS}
  )
  set_tests_properties(mpi_four_rank PROPERTIES
    LABELS "integration;mpi"
    PASS_REGULAR_EXPRESSION "All MPI four-rank tests passed"
    RESOURCE_LOCK mpi
  )

  add_executable(test_mpi_gpu_multi_rank test_mpi_gpu_multi_rank.cpp)
  gutibm_enable_test_assertions(test_mpi_gpu_multi_rank)
  target_link_libraries(test_mpi_gpu_multi_rank PRIVATE gutibm)
  if(GUTIBM_USE_CUDA)
    set(mpi_gpu_multi_rank_command
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
      ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_gpu_multi_rank> ${MPIEXEC_POSTFLAGS})
  else()
    set(mpi_gpu_multi_rank_command $<TARGET_FILE:test_mpi_gpu_multi_rank>)
  endif()
  add_test(NAME mpi_gpu_multi_rank COMMAND ${mpi_gpu_multi_rank_command})
  set_tests_properties(mpi_gpu_multi_rank PROPERTIES
    LABELS "integration;mpi;gpu"
    SKIP_RETURN_CODE 77
    PASS_REGULAR_EXPRESSION "All MPI GPU multi-rank tests passed"
    RESOURCE_LOCK mpi
  )

  add_executable(test_cuda_aware_mpi_reaction test_cuda_aware_mpi_reaction.cpp)
  gutibm_enable_test_assertions(test_cuda_aware_mpi_reaction)
  target_link_libraries(test_cuda_aware_mpi_reaction PRIVATE gutibm)
  if(GUTIBM_USE_CUDA)
    set(cuda_aware_mpi_reaction_command
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
      --oversubscribe
      ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_cuda_aware_mpi_reaction> ${MPIEXEC_POSTFLAGS})
  else()
    set(cuda_aware_mpi_reaction_command $<TARGET_FILE:test_cuda_aware_mpi_reaction>)
  endif()
  add_test(NAME cuda_aware_mpi_reaction COMMAND ${cuda_aware_mpi_reaction_command})
  set_tests_properties(cuda_aware_mpi_reaction PROPERTIES
    LABELS "integration;mpi;gpu"
    SKIP_RETURN_CODE 77
    PASS_REGULAR_EXPRESSION "All CUDA-aware MPI reaction tests passed"
    RESOURCE_LOCK mpi
  )
endif()

# ── GPU tests (CUDA CI job only) ─────────────────────────────────────────
gutibm_add_test(greens_function_gpu test_greens_function_gpu.cpp LABELS "gpu")
gutibm_add_test(gpu_diffusion test_gpu_diffusion.cpp LABELS "gpu")
gutibm_add_test(gpu_diffusion_species_mask
  test_gpu_diffusion_species_mask.cpp LABELS "unit")
gutibm_add_test(gpu_chemical_field test_gpu_chemical_field.cpp LABELS "gpu")
gutibm_add_test(gpu_residency_audit test_gpu_residency_audit.cpp LABELS "gpu")
gutibm_add_test(gpu_reaction_residency test_gpu_reaction_residency.cpp
  LABELS "gpu")
gutibm_add_test(gpu_feature_combinations test_gpu_feature_combinations.cpp LABELS "gpu;integration")
gutibm_add_test(gpu_production_path test_gpu_production_path.cpp LABELS "gpu;integration")
gutibm_add_test(gpu_smoke test_gpu_smoke.cpp LABELS "gpu")
gutibm_add_test(gpu_reproducibility test_gpu_reproducibility.cpp LABELS "gpu;integration")
gutibm_add_test(gpu_scaling_benchmark test_gpu_scaling_benchmark.cpp LABELS "gpu;benchmark")
gutibm_add_test(qssa_gpu_parity test_qssa_gpu_parity.cpp LABELS "gpu")
gutibm_add_test(neumann_image_series_gpu test_neumann_image_series_gpu.cpp
  LABELS "gpu")
gutibm_add_test(robin_lumen_gpu test_robin_lumen_gpu.cpp LABELS "gpu")
gutibm_add_test(gpu_toxin_burst_parity test_gpu_toxin_burst_parity.cpp LABELS "gpu;integration")
set_tests_properties(gpu_toxin_burst_parity PROPERTIES
  ENVIRONMENT "GUTIBM_GPU_CONC_RESIDENCY=1")
add_executable(test_gpu_toxin_burst_parity_no_conc_residency
  test_gpu_toxin_burst_parity.cpp)
gutibm_enable_test_assertions(test_gpu_toxin_burst_parity_no_conc_residency)
target_link_libraries(test_gpu_toxin_burst_parity_no_conc_residency PRIVATE gutibm)
add_test(NAME gpu_toxin_burst_parity_no_conc_residency
         COMMAND test_gpu_toxin_burst_parity_no_conc_residency exogenous-slab)
set_tests_properties(gpu_toxin_burst_parity_no_conc_residency PROPERTIES
  LABELS "gpu;integration"
  SKIP_RETURN_CODE 77
  ENVIRONMENT "GUTIBM_GPU_CONC_RESIDENCY=0")
gutibm_add_test(gpu_toxin_source_clearing
  test_gpu_toxin_source_clearing.cpp LABELS "gpu")
gutibm_add_test(gpu_nutrient_feedback test_gpu_nutrient_feedback.cpp LABELS "gpu;integration")
gutibm_add_test(gpu_metabolism_fur test_gpu_metabolism_fur.cpp LABELS "gpu;integration")
gutibm_add_test(gpu_uptake_limit test_gpu_uptake_limit.cpp LABELS "gpu;integration")
gutibm_add_test(spatial_hash_gpu_csr test_spatial_hash_gpu_csr.cpp LABELS "gpu")
gutibm_add_test(mechanics_gpu_parity test_mechanics_gpu_parity.cpp LABELS "gpu")
gutibm_add_test(gpu_kernel_units test_gpu_kernel_units.cpp LABELS "gpu")
gutibm_add_test(gpu_prophage_parity test_gpu_prophage_parity.cpp LABELS "gpu")
gutibm_add_test(gpu_fmm_parity test_gpu_fmm_parity.cpp LABELS "gpu")

add_test(
  NAME gpu_target_manifest
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_target_manifest.sh"
)
set_tests_properties(gpu_target_manifest PROPERTIES LABELS "unit")

add_test(
  NAME rebuild_and_run_script
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_rebuild_and_run_script.sh"
)
set_tests_properties(rebuild_and_run_script PROPERTIES LABELS "unit")

add_test(
  NAME aws_capacity_script
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_aws_capacity_script.sh"
)
set_tests_properties(aws_capacity_script PROPERTIES LABELS "unit")

add_test(
  NAME checkpoint_retention
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_checkpoint_retention.sh"
)
set_tests_properties(checkpoint_retention PROPERTIES LABELS "unit")

add_test(
  NAME aws_job_timeouts
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_aws_job_timeouts.sh"
)
set_tests_properties(aws_job_timeouts PROPERTIES LABELS "unit")

add_test(
  NAME aws_entrypoint_runtime_files
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_aws_entrypoint_runtime_files.sh"
)
set_tests_properties(aws_entrypoint_runtime_files PROPERTIES LABELS "unit")

add_test(
  NAME process_group_signal
  COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/test_process_group_signal.sh"
)
set_tests_properties(process_group_signal PROPERTIES
  LABELS "unit"
  TIMEOUT 30
)
