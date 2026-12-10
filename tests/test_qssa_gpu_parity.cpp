/* -----------------------------------------------------------------------
   QSSA near-field CPU vs GPU parity test
   ----------------------------------------------------------------------- */

#include "qssa_solver.h"
#include "greens_function_gpu.h"
#include "dispatch.h"
#include "input_parser.h"
#include "simulation.h"
#include "species_names.h"
#include "gpu_test_support.h"
#include "advection.h"
#include "domain.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <ranges>
#include <vector>

using namespace gutibm;

#ifdef GUTIBM_CUDA
static Simulation make_qssa_sim(bool gpu_enabled, Real microcin_secretion,
                                uint64_t seed = 77) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.gpu.enabled = gpu_enabled;
  cfg.domain.hi = {120.0e-6, 120.0e-6, 60.0e-6};
  cfg.domain.grid_dx = 5.0e-6;
  cfg.qssa.toxin_cutoff = 60.0e-6;
  cfg.qssa.use_fmm = false;
  cfg.qssa.microcin_secretion = microcin_secretion;
  cfg.fixes.bacteriocin.sos_basal_rate = 0.0;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.0;
  cfg.seed = seed;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 12;
  strain.mu_max = 5.5e-4;
  strain.plasmids = {"ColE1", "MccV"};
  strain.conjugative = true;
  cfg.initial_strains.push_back(strain);

  Simulation sim;
  sim.init(cfg);
  return sim;
}

static bool has_continuous_cira_source(const Simulation& sim) {
  if (sim.agents().size() == 0) return false;
  return std::ranges::any_of(sim.agents()[0].genome.bi_loci, [](const auto& locus) {
    return locus.target == ReceptorType::CirA
        && locus.release_mode == ReleaseMode::CONTINUOUS;
  });
}

static bool point_sampling_matches_cpu() {
  DomainConfig dcfg;
  dcfg.hi = {120.0e-6, 120.0e-6, 60.0e-6};
  dcfg.grid_dx = 5.0e-6;
  Domain domain;
  domain.init(dcfg);

  AdvectionConfig acfg;
  acfg.mucus_thickness = 60.0e-6;
  acfg.radial_turnover = 1800.0;
  acfg.distal_transit_time = 43200.0;
  acfg.distal_length = 120.0e-6;
  AdvectionField adv;
  adv.init(acfg, domain);

  QSSAConfig qcfg;
  qcfg.toxin_cutoff = 60.0e-6;
  qcfg.low_screening_policy = "allow";
  qcfg.drift_envelope_policy = "allow";
  QSSASolver solver;
  solver.init(qcfg, domain, adv);

  const std::vector<Vec3> sources = {
      {20.0e-6, 30.0e-6, 12.0e-6},
      {55.0e-6, 45.0e-6, 32.0e-6},
      {90.0e-6, 70.0e-6, 48.0e-6},
  };
  std::vector<GreensFunctionParams> params(3);
  for (size_t i = 0; i < params.size(); ++i) {
    params[i].diff_coeff = 2.0e-11;
    params[i].retardation = 1.0;
    params[i].source_rate = 1.0e-18 * static_cast<Real>(i + 1);
    params[i].decay_rate = 5.0e-5;
    params[i].drift_correction = true;
  }
  const std::vector<Real> strengths = {1.0, 2.0, 0.5};
  const std::vector<Vec3> targets = {
      {18.0e-6, 32.0e-6, 15.0e-6},
      {40.0e-6, 42.0e-6, 25.0e-6},
      {62.0e-6, 48.0e-6, 34.0e-6},
      {88.0e-6, 69.0e-6, 45.0e-6},
      {100.0e-6, 100.0e-6, 55.0e-6},
  };

  std::vector<Real> gpu_values;
  if (!gpu_sample_sources_at_points(domain, adv, sources, params, strengths,
                                    targets, gpu_values)) {
    std::cout << "  FAIL: GPU point sampler refused a sealed drift case\n";
    return false;
  }
  if (gpu_values.size() != targets.size()) {
    std::cout << "  FAIL: GPU point sampler returned wrong sample count\n";
    return false;
  }

  double max_rel = 0.0;
  for (size_t i = 0; i < targets.size(); ++i) {
    // The device point sampler implements the exact FMM-path far field, so
    // compare it with the untruncated Green sum rather than the legacy direct
    // toxin_cutoff oracle.
    Real cpu_value = 0.0;
    for (size_t s = 0; s < sources.size(); ++s) {
      GreensFunctionParams exact_params = params[s];
      exact_params.source_rate *= strengths[s];
      cpu_value += solver.gf().concentration_bounded(
          sources[s], targets[i], exact_params);
    }
    if (!(cpu_value > 0.0) || !std::isfinite(cpu_value)
        || !std::isfinite(gpu_values[i])) {
      std::cout << "  FAIL: nonphysical point sample at target " << i << "\n";
      return false;
    }
    const double rel = std::abs(gpu_values[i] - cpu_value)
        / std::max(std::abs(cpu_value), 1.0e-30);
    max_rel = std::max(max_rel, rel);
  }
  if (max_rel > 1.0e-8) {
    std::cout << "  FAIL: GPU point sampling max_rel=" << max_rel << "\n";
    return false;
  }
  std::cout << "  exact point sampling parity: PASSED (max_rel=" << max_rel
            << ")\n";
  return true;
}

static bool capture_cpu_field(Real microcin_secretion,
                              std::vector<Real>& values,
                              Real& total) {
  Simulation sim = make_qssa_sim(false, microcin_secretion, 77);
  if (!has_continuous_cira_source(sim)) return false;
  const Int idx = sim.chemical_field().find(species::BACTERIOCIN_CIRA);
  if (idx < 0) return false;

  sim.step(sim.config().time.bio_dt);
  const auto& chem = sim.chemical_field();
  values.resize(static_cast<size_t>(chem.ncells()));
  total = 0.0;
  for (Int c = 0; c < chem.ncells(); ++c) {
    const Real concentration = chem.conc(idx, c);
    values[static_cast<size_t>(c)] = concentration;
    total += concentration;
  }
  return std::isfinite(total) && total > 0.0;
}
#endif

int main() {
  std::cout << "=== QSSA GPU Near-Field Parity ===\n";
  if (const int gpu_status = test::require_gpu("qssa_gpu_parity");
      gpu_status != 0) {
    return gpu_status;
  }

#ifndef GUTIBM_CUDA
  std::cout << "  SKIPPED (CUDA not compiled in)\n";
  return 0;
#else
  GpuConfig gcfg;
  gcfg.enabled = true;
  gcfg.device_id = 0;
  gpu_set_config(gcfg);

  if (!gpu_init_for_rank(0, 1)) return 1;
  if (!point_sampling_matches_cpu()) return 1;

  constexpr Real kMicrocinSecretion = 1.0e-20;
  std::vector<Real> cpu_values;
  Real cpu_total = 0.0;
  if (!capture_cpu_field(kMicrocinSecretion, cpu_values, cpu_total)) {
    std::cout << "  FAIL: CPU continuous CirA reference missing\n";
    return 1;
  }

  std::vector<Real> stronger_cpu_values;
  if (Real stronger_cpu_total = 0.0;
      !capture_cpu_field(2.0 * kMicrocinSecretion, stronger_cpu_values,
                         stronger_cpu_total)
      || stronger_cpu_total <= cpu_total) {
    std::cout << "  FAIL: microcin secretion sensitivity missing\n";
    return 1;
  }

  Simulation sim_gpu = make_qssa_sim(true, kMicrocinSecretion, 77);
  if (!has_continuous_cira_source(sim_gpu)) {
    std::cout << "  FAIL: GPU continuous CirA source missing\n";
    return 1;
  }
  if (!sim_gpu.gpu_active() || !gpu_runtime_enabled()) {
    std::cout << "  FAIL: GPU dispatch inactive before GPU step\n";
    return 1;
  }
  const Int idx_gpu =
      sim_gpu.chemical_field().find(species::BACTERIOCIN_CIRA);
  if (idx_gpu < 0) {
    std::cout << "  FAIL: GPU bacteriocin species missing\n";
    return 1;
  }
  sim_gpu.step(sim_gpu.config().time.bio_dt);

  const auto& chem_gpu = sim_gpu.chemical_field();
  const Int ncells = chem_gpu.ncells();
  if (cpu_values.size() != static_cast<size_t>(ncells)) {
    std::cout << "  FAIL: CPU/GPU field sizes differ\n";
    return 1;
  }

  double max_abs = 0.0;
  double max_rel = 0.0;
  int compared = 0;
  for (Int c = 0; c < ncells; ++c) {
    const double cpu_v = cpu_values[static_cast<size_t>(c)];
    const double gpu_v = chem_gpu.conc(idx_gpu, c);
    if (cpu_v <= 0.0 && gpu_v <= 0.0) continue;
    ++compared;
    const double abs_err = std::abs(cpu_v - gpu_v);
    const double denom = std::max(std::abs(cpu_v), 1.0e-30);
    max_abs = std::max(max_abs, abs_err);
    max_rel = std::max(max_rel, abs_err / denom);
  }

  if (compared < 10) {
    std::cout << "  FAIL: insufficient nonzero cells (" << compared << ")\n";
    return 1;
  }

  constexpr double kAbsTol = 1.0e-12;
  if (constexpr double kRelTol = 1.0e-4;
      max_abs > kAbsTol && max_rel > kRelTol) {
    std::cout << "  FAIL: max_abs=" << max_abs << " max_rel=" << max_rel << "\n";
    return 1;
  }

  std::cout << "  test_qssa_gpu_near_field_parity: PASSED"
            << " (cells=" << compared << " max_rel=" << max_rel << ")\n";
  return 0;
#endif
}
