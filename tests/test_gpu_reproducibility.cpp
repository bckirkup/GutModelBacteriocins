#include "device.h"
#include "input_parser.h"
#include "simulation.h"
#include "gpu_diagnostic_format.h"
#include "gpu_test_support.h"

#include <cassert>
#include <array>
#include <charconv>
#include <cmath>
#include <iostream>
#include <limits>
#if defined(GUTIBM_CUDA) && defined(GUTIBM_HDF5)
#include "hdf5_writer.h"
#include "path_utils.h"
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>
#endif

using namespace gutibm;
using gutibm::gpu_diagnostic::format_real;

namespace {

#ifdef GUTIBM_CUDA
SimulationConfig make_reproducibility_config(bool siderophore_enabled) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = 3004;
  cfg.time.total_time = 300.0;
  cfg.time.bio_dt = 60.0;
  cfg.time.output_interval = 300.0;
  cfg.hdf5.enabled = false;
  cfg.profile_steps = false;
  cfg.chem_env.siderophore.enabled = siderophore_enabled;
  cfg.domain.lo = {0, 0, 0};
  cfg.domain.hi = {80e-6, 80e-6, 50e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.domain.hash_cell_size = 10e-6;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain resident;
  resident.type = 1;
  resident.count = 20;
  resident.mu_max = 5.5e-4;
  resident.plasmids = {"ColE1", "ColB"};
  resident.conjugative = true;
  cfg.initial_strains.push_back(resident);

  SimulationConfig::InitialStrain immigrant;
  immigrant.type = 2;
  immigrant.count = 10;
  immigrant.mu_max = 5.0e-4;
  immigrant.plasmids = {};
  immigrant.conjugative = false;
  cfg.initial_strains.push_back(immigrant);
  return cfg;
}

Simulation run_case(const SimulationConfig& cfg, bool gpu_enabled) {
  SimulationConfig run_cfg = cfg;
  run_cfg.gpu.enabled = gpu_enabled;
  run_cfg.gpu.device_id = 0;
  Simulation sim;
  sim.init(run_cfg);
  if (gpu_enabled) {
    assert(sim.gpu_active());
  }
  sim.run();
  return sim;
}

struct BiomassSummary {
  Int live = 0;
  Real total_biomass = 0.0;
};

BiomassSummary summarize(const Simulation& sim) {
  BiomassSummary summary;
  for (const Agent& agent : sim.agents()) {
    if (agent.state == PhenoState::DEAD) continue;
    ++summary.live;
    assert(std::isfinite(agent.biomass));
    assert(agent.biomass > 0.0);
    summary.total_biomass += agent.biomass;
  }
  assert(summary.live > 0);
  assert(summary.total_biomass > 0.0);
  return summary;
}

void print_difference(const char* label,
                      const BiomassSummary& first,
                      const BiomassSummary& second) {
  const Real absolute_difference =
      std::abs(first.total_biomass - second.total_biomass);
  const Real relative_difference =
      absolute_difference / first.total_biomass;
  auto format_real = [](Real value) {
    std::array<char, 64> buffer{};
    const auto result = std::to_chars(
        buffer.data(), buffer.data() + buffer.size(), value,
        std::chars_format::general,
        std::numeric_limits<Real>::max_digits10);
    assert(result.ec == std::errc{});
    return std::string(buffer.data(), result.ptr);
  };
  std::cout << "  " << label
            << ": live_a=" << first.live
            << " live_b=" << second.live
            << " biomass_a=" << format_real(first.total_biomass)
            << " biomass_b=" << format_real(second.total_biomass)
            << " abs_diff=" << format_real(absolute_difference)
            << " rel_diff=" << format_real(relative_difference) << "\n";
}

#ifdef GUTIBM_HDF5
struct GpuTempDirGuard {
  std::filesystem::path path;
  explicit GpuTempDirGuard(const std::string& prefix)
      : path(secure_temp_dir(prefix)) {}
  ~GpuTempDirGuard() {
    std::error_code ec;
    std::filesystem::remove_all(path, ec);
  }
  GpuTempDirGuard(const GpuTempDirGuard&) = delete;
  GpuTempDirGuard& operator=(const GpuTempDirGuard&) = delete;
};

void require_gpu_restart(bool cond, const std::string& msg) {
  if (!cond) {
    throw std::runtime_error(msg);
  }
}

Real gpu_vec_rel_l2(const std::vector<Real>& ref,
                    const std::vector<Real>& test) {
  if (ref.size() != test.size()) return 1.0;
  Real num_sq = 0.0;
  Real den_sq = 0.0;
  for (size_t i = 0; i < ref.size(); ++i) {
    const Real d = test[i] - ref[i];
    num_sq += d * d;
    den_sq += ref[i] * ref[i];
  }
  const Real num = std::sqrt(num_sq);
  const Real den = std::sqrt(den_sq);
  return den > 0.0 ? (num / den) : num;
}

Real gpu_scalar_rel(Real ref, Real test) {
  const Real diff = std::abs(test - ref);
  const Real denom = std::abs(ref);
  return denom > 0.0 ? (diff / denom) : diff;
}

void run_gpu_delivery_rationing_restart_diagnostic() {
  constexpr Real kBioDt = 60.0;
  constexpr Int kHalfSteps = 12;
  constexpr Int kTotalSteps = 24;

  GpuTempDirGuard tmp("gutibm_gpu_f0_2_restart_");
  const std::filesystem::path cfg_path = tmp.path / "gpu_f0_2.json";
  {
    std::ofstream out(cfg_path);
    require_gpu_restart(out.is_open(), "failed to write GPU F0-2 config JSON");
    out << "{\n"
        << "  \"seed\": 20261201,\n"
        << "  \"gpu_enabled\": true,\n"
        << "  \"domain_x\": 6e-05,\n"
        << "  \"domain_y\": 6e-05,\n"
        << "  \"domain_z\": 0.00015,\n"
        << "  \"mucus_thickness\": 0.00015,\n"
        << "  \"grid_dx\": 5e-06,\n"
        << "  \"bio_dt\": 60.0,\n"
        << "  \"total_time\": 1440.0,\n"
        << "  \"output_interval\": 3600.0,\n"
        << "  \"distal_transit\": 43200,\n"
        << "  \"radial_turnover\": 5400,\n"
        << "  \"crypts_enabled\": true,\n"
        << "  \"peristaltic_enabled\": true,\n"
        << "  \"peristaltic_amplitude\": 0.5,\n"
        << "  \"peristaltic_period\": 20.0,\n"
        << "  \"peristaltic_wavelength\": 0.001,\n"
        << "  \"motility.enabled\": true,\n"
        << "  \"dysbiosis_threshold\": 10000000000.0,\n"
        << "  \"b12_initial_conc\": 0.001,\n"
        << "  \"receptor.btuB_competitor_conc\": 0.001,\n"
        << "  \"carbon.initial_conc\": 5e-05,\n"
        << "  \"carbon.boundary_conc\": 0.0005,\n"
        << "  \"carbon.epithelial_boundary\": \"robin\",\n"
        << "  \"carbon.epithelial_transfer_coeff\": 8.55102e-07,\n"
        << "  \"carbon_z_gradient\": false,\n"
        << "  \"metabolism.uptake_limit\": \"delivery\",\n"
        << "  \"metabolism.yield_carbon\": 3.18,\n"
        << "  \"metabolism.b12_growth_essential\": false,\n"
        << "  \"metabolism.acid_inhibition_enabled\": false,\n"
        << "  \"oxygen.preset\": \"tissue_robin_healthy_dtn\",\n"
        << "  \"oxygen.luminal_robin_enabled\": true,\n"
        << "  \"oxygen.luminal_dtn_auto\": true,\n"
        << "  \"oxygen.robin_face_extrapolated\": true,\n"
        << "  \"oxygen.k_ROS\": 0.0,\n"
        << "  \"siderophore.enabled\": true,\n"
        << "  \"vbf_density\": 100000000000.0,\n"
        << "  \"vbf_carbon_sink_vmax\": 5.5e-05,\n"
        << "  \"vbf_mucin_liberation\": 2e-06,\n"
        << "  \"vbf_viscosity\": 0.01,\n"
        << "  \"closure.enforce_reaction_clip\": true,\n"
        << "  \"closure.reaction_clip_tolerance_fraction\": 0.0,\n"
        << "  \"closure.all_species_clip_to_flux_max\": 0.0001,\n"
        << "  \"qssa.use_fmm\": true,\n"
        << "  \"qssa.fmm_expansion_order\": 2,\n"
        << "  \"qssa.fmm_near_cutoff\": 2e-05,\n"
        << "  \"qssa.fmm_theta\": 0.3,\n"
        << "  \"qssa.drift_envelope_policy\": \"auto\",\n"
        << "  \"fixes\": [\"metabolism\", \"bacteriocin\", \"receptor\", \"prophage\", \"mechanics\"],\n"
        << "  \"prophage\": {\"enabled\": true, \"lysogen_prevalence_init\": 0.8, \"active_inducible_fraction\": 0.375},\n"
        << "  \"initial_population.placement\": \"z_slab\",\n"
        << "  \"initial_population.z_min\": 0.0,\n"
        << "  \"initial_population.z_max\": 1e-05,\n"
        << "  \"initial_strains\": [\n"
        << "    {\"type\": 1, \"count\": 300, \"mu_max\": 0.00055, \"plasmids\": [\"ColE2\"], \"conjugative\": false},\n"
        << "    {\"type\": 2, \"count\": 300, \"mu_max\": 0.00055, \"plasmids\": [], \"conjugative\": false},\n"
        << "    {\"type\": 3, \"count\": 300, \"mu_max\": 0.0005, \"plasmids\": [], \"conjugative\": false, \"lysogen_prevalence\": 0.8, \"active_inducible_fraction\": 0.375}\n"
        << "  ],\n"
        << "  \"hdf5\": {\"enabled\": false},\n"
        << "  \"restart\": {\"enabled\": false, \"interval_steps\": 0}\n"
        << "}\n";
  }

  SimulationConfig cfg = InputParser::parse(cfg_path.string());
  cfg.gpu.enabled = true;
  cfg.gpu.device_id = 0;

  Simulation ctrl;
  ctrl.init(cfg);
  require_gpu_restart(ctrl.gpu_active(), "GPU control simulation did not activate GPU");

  Simulation phase1;
  phase1.init(cfg);
  require_gpu_restart(phase1.gpu_active(), "GPU phase1 simulation did not activate GPU");

  for (Int s = 1; s <= kHalfSteps; ++s) {
    ctrl.step(kBioDt);
    phase1.step(kBioDt);
  }

  const std::filesystem::path ckpt_path = tmp.path / "gpu_f0_2_step12.h5";
  const bool wrote = HDF5Writer::write_closed_restart(
      phase1, ckpt_path.string(), kHalfSteps, phase1.time(), kBioDt,
      true, 1ULL << 20);
  require_gpu_restart(wrote, "GPU F0-2 write_closed_restart failed");

  ctrl.prepare_step_events_for_summary();
  ctrl.commit_step_events_after_summary(kHalfSteps, ctrl.time());
  ctrl.chemical_field().flux_accounting().close_interval();

  Simulation resumed;
  resumed.init_from_checkpoint(cfg, ckpt_path.string(), "");
  require_gpu_restart(resumed.gpu_active(), "GPU resumed simulation did not activate GPU");

  for (Int s = kHalfSteps + 1; s <= kTotalSteps; ++s) {
    ctrl.step(kBioDt);
    resumed.step(kBioDt);
  }

  const Int carbon_idx = ctrl.chemical_field().find("carbon");
  require_gpu_restart(carbon_idx >= 0, "carbon species missing in GPU F0-2 diagnostic");
  const auto cidx = static_cast<size_t>(carbon_idx);
  const auto& cf = ctrl.chemical_field().flux_accounting();
  const auto& rf = resumed.chemical_field().flux_accounting();

  const Real min_rationing = std::min(
      cf.delivery_rationing_factor_cumulative[cidx],
      cf.delivery_rationing_factor_interval[cidx]);
  const Real post_retries = cf.delivery_retry_events_interval[cidx];
  const Real ctrl_uptake_lim =
      cf.uptake_limited_cumulative[cidx] + cf.uptake_limited_interval[cidx];
  const Real res_uptake_lim =
      rf.uptake_limited_cumulative[cidx] + rf.uptake_limited_interval[cidx];
  const Real ctrl_uptake =
      cf.agent_uptake_cumulative[cidx] + cf.agent_uptake_interval[cidx];
  const Real res_uptake =
      rf.agent_uptake_cumulative[cidx] + rf.agent_uptake_interval[cidx];

  const Real carbon_grid_rel = gpu_vec_rel_l2(
      ctrl.chemical_field().raw_species_concentration(carbon_idx),
      resumed.chemical_field().raw_species_concentration(carbon_idx));
  const Real uptake_rel = gpu_scalar_rel(ctrl_uptake, res_uptake);
  const Real uptake_lim_rel = gpu_scalar_rel(ctrl_uptake_lim, res_uptake_lim);
  const Int agent_diff = static_cast<Int>(ctrl.agents().size())
      - static_cast<Int>(resumed.agents().size());

  std::cout << "  gpu_f0_2_delivery_restart: min_rationing="
            << format_real(min_rationing)
            << " post_retries=" << format_real(post_retries)
            << " carbon_grid_rel_l2=" << format_real(carbon_grid_rel)
            << " agent_uptake_rel=" << format_real(uptake_rel)
            << " uptake_limited_rel=" << format_real(uptake_lim_rel)
            << " agent_count_diff=" << agent_diff << "\n";

  require_gpu_restart(min_rationing < 1.0 && post_retries > 0.0,
                      "GPU F0-2 diagnostic did not trigger post-restart carbon rationing");
  require_gpu_restart(ctrl_uptake_lim > 0.0,
                      "GPU F0-2 diagnostic did not exercise uptake_limited_agents");
  require_gpu_restart(agent_diff == 0,
                      "GPU F0-2 restart agent count diverged");
  // Non-associative GPU atomicAdd accumulation can shift a borderline voxel
  // across the 12-iteration bisection threshold (2^-12 = 2.44e-4). With the
  // PR-S0-7a epsilon fix, continuous fields stay within 1e-3 and
  // uptake_limited_agents stays well below the pre-fix 4.5e-2 amplification.
  require_gpu_restart(carbon_grid_rel <= 1.0e-3,
                      "GPU F0-2 carbon grid rel_l2 exceeded 1e-3");
  require_gpu_restart(uptake_rel <= 1.0e-3,
                      "GPU F0-2 agent_uptake rel diff exceeded 1e-3");
  require_gpu_restart(uptake_lim_rel <= 5.0e-3,
                      "GPU F0-2 uptake_limited_agents rel diff exceeded 5e-3");
}
#endif
#endif

}  // namespace

int main() {
  std::cout << "=== GPU Reproducibility Diagnostic ===\n";
  if (const int gpu_status = test::require_gpu("gpu_reproducibility");
      gpu_status != 0) {
    return gpu_status;
  }

#ifndef GUTIBM_CUDA
  std::cout << "  SKIPPED (CUDA not compiled in)\n";
  return 0;
#else
  const SimulationConfig fallback_cfg = make_reproducibility_config(true);
  const BiomassSummary fallback_gpu_a =
      summarize(run_case(fallback_cfg, true));
  const BiomassSummary fallback_gpu_b =
      summarize(run_case(fallback_cfg, true));
  print_difference("siderophore_on_gpu_repeat",
                   fallback_gpu_a, fallback_gpu_b);
  // Exact equality is the load-bearing reproducibility guard. This was
  // demonstrated on one T4 fixture over two repeats and does not guarantee
  // reproducibility for larger populations or more atomic contention.
  assert(fallback_gpu_a.live == fallback_gpu_b.live);
  assert(fallback_gpu_a.total_biomass == fallback_gpu_b.total_biomass);

  const BiomassSummary fallback_cpu_a =
      summarize(run_case(fallback_cfg, false));
  const BiomassSummary fallback_cpu_b =
      summarize(run_case(fallback_cfg, false));
  print_difference("siderophore_on_cpu_repeat",
                   fallback_cpu_a, fallback_cpu_b);
  assert(fallback_cpu_a.live == fallback_cpu_b.live);
  assert(fallback_cpu_a.total_biomass == fallback_cpu_b.total_biomass);

  const SimulationConfig metabolism_cfg =
      make_reproducibility_config(false);
  Simulation metabolism_cpu_sim = run_case(metabolism_cfg, false);
  Simulation metabolism_gpu_sim = run_case(metabolism_cfg, true);
  const BiomassSummary metabolism_cpu =
      summarize(metabolism_cpu_sim);
  const BiomassSummary metabolism_gpu =
      summarize(metabolism_gpu_sim);
  print_difference("siderophore_off_cpu_vs_gpu",
                   metabolism_cpu, metabolism_gpu);
  const Real cpu_gpu_absolute_difference =
      std::abs(metabolism_cpu.total_biomass - metabolism_gpu.total_biomass);
  const Real cpu_gpu_relative_difference =
      cpu_gpu_absolute_difference / metabolism_cpu.total_biomass;
  // This is a deterministic CPU-vs-GPU numerical offset from the different
  // diffusion solves, not nondeterminism. The 1e-5 bound leaves headroom over
  // the measured 4e-7--7e-7 offsets; repeated-GPU equality is checked above.
  constexpr Real kCpuGpuRelativeTolerance = 1.0e-5;
  if (!(cpu_gpu_relative_difference <= kCpuGpuRelativeTolerance)) {
    std::cerr << "[gpu_diag][gpu_reproducibility]"
              << " cpu_biomass=" << format_real(metabolism_cpu.total_biomass)
              << " gpu_biomass=" << format_real(metabolism_gpu.total_biomass)
              << " abs_diff=" << format_real(cpu_gpu_absolute_difference)
              << " rel_diff=" << format_real(cpu_gpu_relative_difference)
              << " tolerance=" << format_real(kCpuGpuRelativeTolerance)
              << "\n";
    gutibm::gpu_diagnostic::print_concentration_diagnostics(
        "gpu_reproducibility", "siderophore_off_cpu_vs_gpu",
        metabolism_cpu_sim.chemical_field(), metabolism_gpu_sim.chemical_field());
  }
  assert(cpu_gpu_relative_difference <= kCpuGpuRelativeTolerance);

#ifdef GUTIBM_HDF5
  run_gpu_delivery_rationing_restart_diagnostic();
#endif
  std::cout << "GPU reproducibility diagnostic complete.\n";
  return 0;
#endif
}
