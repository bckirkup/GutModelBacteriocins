/* -----------------------------------------------------------------------
   GutIBM – deterministic GPU parity for toxin bursts

   The burst source is injected through Simulation::add_toxin_burst(), so
   these checks do not consume stochastic SOS or receptor RNG draws.
   ----------------------------------------------------------------------- */

#include "device.h"
#include "input_parser.h"
#include "simulation.h"
#include "species_names.h"
#include "gpu_test_support.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

struct BurstRun {
  std::vector<Real> field;
  Real maximum = 0.0;
  Real minimum = std::numeric_limits<Real>::max();
  Real mean = 0.0;
  Int colicin_kills = 0;
};

#ifdef GUTIBM_CUDA
void print_kill_diagnostic(const char* label,
                           const std::vector<Real>& doses,
                           const std::vector<Int>& cpu_kills,
                           const std::vector<Int>& gpu_kills,
                           Int target_count,
                           Int measured) {
  std::cerr << "[gpu_diag][gpu_toxin_burst_parity][" << label
            << "] target_count=" << target_count << " doses=[";
  for (size_t i = 0; i < doses.size(); ++i) {
    if (i != 0) std::cerr << ", ";
    std::cerr << doses[i];
  }
  std::cerr << "] cpu_kills=[";
  for (size_t i = 0; i < cpu_kills.size(); ++i) {
    if (i != 0) std::cerr << ", ";
    std::cerr << cpu_kills[i];
  }
  std::cerr << "] gpu_kills=[";
  for (size_t i = 0; i < gpu_kills.size(); ++i) {
    if (i != 0) std::cerr << ", ";
    std::cerr << gpu_kills[i];
  }
  const Real absolute_difference =
      std::abs(static_cast<Real>(measured - target_count));
  std::cerr << "] measured=" << measured
            << " reference=" << target_count
            << " abs_diff=" << absolute_difference
            << " rel_diff=" << absolute_difference
            << " tolerance=0\n";
}
#endif

SimulationConfig make_config(bool gpu_enabled,
                             const char* lumping = "per_receptor",
                             const char* decomposition = "replicated",
                             Real exogenous_conc = 0.0) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.hi = {100.0e-6, 100.0e-6, 50.0e-6};
  cfg.domain.grid_dx = 5.0e-6;
  cfg.domain.hash_cell_size = 10.0e-6;
  cfg.time.total_time = 60.0;
  cfg.time.bio_dt = 60.0;
  cfg.time.output_interval = 60.0;
  cfg.seed = 4701;
  cfg.hdf5.enabled = false;
  cfg.gpu.enabled = gpu_enabled;
  cfg.gpu.device_id = 0;
  cfg.qssa.toxin_cutoff = 200.0e-6;
  cfg.qssa.use_fmm = false;
  cfg.qssa.toxin_lumping = lumping;
  cfg.chemistry_decomposition = decomposition;
  if (cfg.chemistry_decomposition == "slab") {
    cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
    cfg.domain.grid_halo_width = static_cast<Int>(
        std::ceil(cfg.domain.ghost_width / cfg.domain.grid_dx));
  }
  cfg.chem_env.siderophore.enabled = false;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == species::B12) {
      chemical.initial_conc = 0.0;
    }
  }
  cfg.fixes.bacteriocin.sos_basal_rate = 0.0;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.0;
  if (exogenous_conc > 0.0) {
    cfg.fixes.bacteriocin.exogenous_conc["ColE1"] = exogenous_conc;
  }
  cfg.fixes.receptor.kill_rate_colicin = 1.0e6;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain target;
  target.type = 2;
  target.count = 32;
  target.mu_max = 0.0;
  target.plasmids = {};
  target.conjugative = false;
  cfg.initial_strains.push_back(target);
  return cfg;
}

void add_burst(Simulation& sim, Real strength) {
  ToxinBurstSource burst;
  burst.pos = {
      0.5 * (sim.domain().lo()[0] + sim.domain().hi()[0]),
      0.5 * (sim.domain().lo()[1] + sim.domain().hi()[1]),
      0.5 * (sim.domain().lo()[2] + sim.domain().hi()[2])};
  burst.params.diff_coeff = 4.0e-11;
  burst.params.retardation = 1.0;
  burst.params.pI = 9.0;
  burst.params.source_rate = strength / burst.release_tau;
  burst.params.decay_rate = 0.0;
  burst.creation_time = 0.0;
  burst.target = ReceptorType::BtuB;
  sim.add_toxin_burst(burst);
}

bool owned_storage_cell(const ChemicalField& chem, Int cell) {
  const Int ix = cell % chem.storage_nx();
  return ix >= chem.owned_storage_x_begin()
      && ix < chem.owned_storage_x_end();
}

BurstRun run_case(bool gpu_enabled, Real strength,
                  Real b12_conc = 0.0, Real btuB_competitor_conc = -1.0,
                  const char* lumping = "per_receptor",
                  const char* decomposition = "replicated",
                  Real exogenous_conc = 0.0) {
  Simulation sim;
  SimulationConfig cfg = make_config(
      gpu_enabled, lumping, decomposition, exogenous_conc);
  cfg.b12_initial_conc = b12_conc;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == species::B12) {
      chemical.initial_conc = b12_conc;
      chemical.boundary_conc = b12_conc;
    }
  }
  cfg.fixes.receptor.btuB_competitor_conc = btuB_competitor_conc;
  sim.init(cfg);
  add_burst(sim, strength);
  sim.step(cfg.time.bio_dt);

  const bool lumped = std::string(lumping) == "lumped";
  const Int toxin = sim.chemical_field().find(
      lumped ? species::BACTERIOCIN_LUMPED : species::BACTERIOCIN_BTUB);
  assert(toxin >= 0);
  BurstRun result;
  result.field.reserve(static_cast<size_t>(
      sim.chemical_field().owned_ncells()));
  for (Int cell = 0; cell < sim.chemical_field().ncells(); ++cell) {
    if (!owned_storage_cell(sim.chemical_field(), cell)) continue;
    const Real value = sim.chemical_field().conc(toxin, cell);
    assert(std::isfinite(value));
    assert(value >= 0.0);
    result.field.push_back(value);
    result.maximum = std::max(result.maximum, value);
    result.minimum = std::min(result.minimum, value);
    result.mean += value;
  }
  result.mean /= static_cast<Real>(result.field.size());
  result.colicin_kills = sim.step_events().mortality_colicin;
  return result;
}

#ifdef GUTIBM_CUDA
void compare_fields(const BurstRun& cpu, const BurstRun& gpu) {
  assert(cpu.field.size() == gpu.field.size());
  const Real max_scale = std::max(cpu.maximum, 1.0e-30);
  const Real mean_scale = std::max(cpu.mean, 1.0e-30);
  assert(std::abs(cpu.maximum - gpu.maximum) / max_scale < 1.0e-10);
  assert(std::abs(cpu.mean - gpu.mean) / mean_scale < 1.0e-10);

  Real max_relative = 0.0;
  for (size_t cell = 0; cell < cpu.field.size(); ++cell) {
    const Real scale = std::max(std::abs(cpu.field[cell]), 1.0e-30);
    max_relative = std::max(max_relative,
                            std::abs(cpu.field[cell] - gpu.field[cell]) / scale);
  }
  assert(max_relative < 1.0e-10);
  std::cout << "  field parity: max=" << cpu.maximum
            << " mean=" << cpu.mean
            << " max_relative=" << max_relative << "\n";
}

void compare_exogenous_lumped_slab(Real strength) {
  constexpr Real exogenous = 1.0e-6;
  const BurstRun cpu = run_case(false, strength, 0.0, -1.0,
                                "lumped", "slab", exogenous);
  const BurstRun gpu = run_case(true, strength, 0.0, -1.0,
                                "lumped", "slab", exogenous);
  compare_fields(cpu, gpu);
  assert(cpu.minimum >= exogenous);
  assert(gpu.minimum >= exogenous);
  std::cout << "  exogenous lumped slab parity: min=" << gpu.minimum
            << " max=" << gpu.maximum << "\n";
}
#endif

}  // namespace

int main(int argc, char** argv) {
  std::cout << "=== GPU Toxin Burst Parity ===\n";
  const bool exogenous_residency_probe = argc > 1
      && std::string(argv[1]) == "exogenous-slab";
  const Real strength = 1.0e-18;
  const BurstRun cpu = run_case(false, strength);
  const BurstRun cpu_slab = run_case(false, strength, 0.0, -1.0,
                                     "per_receptor", "slab");
  const BurstRun cpu_lumped_slab = run_case(false, strength, 0.0, -1.0,
                                            "lumped", "slab");
  assert(cpu.maximum > 0.0);
  assert(cpu_slab.maximum > 0.0);
  assert(cpu_lumped_slab.maximum > 0.0);
  std::cout << "  CPU reference: max=" << cpu.maximum
            << " kills=" << cpu.colicin_kills << "\n";
  std::cout << "  CPU slab reference: max=" << cpu_slab.maximum
            << " lumped_max=" << cpu_lumped_slab.maximum << "\n";

  if (const int gpu_status = test::require_gpu("gpu_toxin_burst_parity");
      gpu_status != 0) {
    return gpu_status;
  }

#ifndef GUTIBM_CUDA
  std::cout << "  SKIPPED (CUDA not compiled in)\n";
  return 0;
#else
  if (exogenous_residency_probe) {
    compare_exogenous_lumped_slab(strength);
    std::cout << "Exogenous slab residency probe passed.\n";
    return 0;
  }

  const BurstRun gpu = run_case(true, strength);
  compare_fields(cpu, gpu);

  const std::vector strengths{0.0, 0.1 * strength, strength, 10.0 * strength};
  std::vector<Int> cpu_kills;
  std::vector<Int> gpu_kills;
  for (const Real dose : strengths) {
    cpu_kills.push_back(run_case(false, dose).colicin_kills);
    gpu_kills.push_back(run_case(true, dose).colicin_kills);
  }
  assert(std::is_sorted(cpu_kills.begin(), cpu_kills.end()));
  assert(std::is_sorted(gpu_kills.begin(), gpu_kills.end()));
  constexpr Int target_count = 32;
  assert(cpu_kills.front() == 0);
  if (gpu_kills.front() != 0) {
    print_kill_diagnostic("gpu_zero_dose", strengths, cpu_kills, gpu_kills,
                          target_count, gpu_kills.front());
  }
  assert(gpu_kills.front() == 0);
  assert(cpu_kills.back() == target_count);
  if (gpu_kills.back() != target_count) {
    print_kill_diagnostic("gpu_max_dose", strengths, cpu_kills, gpu_kills,
                          target_count, gpu_kills.back());
  }
  assert(gpu_kills.back() == target_count);
  for (size_t i = 1; i + 1 < cpu_kills.size(); ++i) {
    // ULP-level reduction-order differences can flip one borderline stochastic
    // kill, so intermediate CPU/GPU counts need not match exactly.
    assert(std::abs(cpu_kills[i] - gpu_kills[i]) <= 1);
  }
  const BurstRun gpu_slab = run_case(true, strength, 0.0, -1.0,
                                     "per_receptor", "slab");
  compare_fields(cpu_slab, gpu_slab);
  assert(gpu_slab.maximum > 0.0);
  assert(gpu_slab.colicin_kills > 0);

  const BurstRun gpu_lumped_slab = run_case(true, strength, 0.0, -1.0,
                                            "lumped", "slab");
  compare_fields(cpu_lumped_slab, gpu_lumped_slab);
  assert(cpu_lumped_slab.maximum > 0.0);
  assert(gpu_lumped_slab.maximum > 0.0);
  assert(gpu_lumped_slab.colicin_kills > 0);
  compare_exogenous_lumped_slab(strength);

  const BurstRun cpu_decoupled = run_case(false, 10.0 * strength, 1.0e-3, 0.0);
  const BurstRun gpu_decoupled = run_case(true, 10.0 * strength, 1.0e-3, 0.0);
  assert(cpu_decoupled.colicin_kills == target_count);
  assert(gpu_decoupled.colicin_kills == target_count);
  std::cout << "  deterministic kill parity: " << cpu_kills[0] << ", "
            << cpu_kills[1] << ", " << cpu_kills[2] << ", " << cpu_kills[3]
            << "\n";
  std::cout << "All GPU toxin burst parity tests passed.\n";
  return 0;
#endif
}
