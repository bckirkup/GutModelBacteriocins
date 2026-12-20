/* -----------------------------------------------------------------------
   GutIBM – Siderophore secretion test (Spec 4 §3)
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "input_parser.h"
#include "fix_metabolism.h"
#include "fix_prophage.h"
#include "species_names.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <utility>

using namespace gutibm;

namespace {

void test_coupled_chelation_exact_regimes() {
  constexpr Real kChel = 100.0;
  constexpr Real kDt = 60.0;
  constexpr std::array<std::pair<Real, Real>, 3> kRegimes = {{
      {1.0e-3, 1.0e-5},
      {1.0e-5, 1.0e-3},
      {1.0e-4, 1.0e-4},
  }};

  for (const auto& [s0, fe0] : kRegimes) {
    const Real delta = coupled_siderophore_chelation_delta(s0, fe0, kChel, kDt);
    const Real s_new = s0 - delta;
    const Real fe_new = fe0 - delta;
    assert(std::isfinite(delta));
    assert(delta >= 0.0);
    assert(delta <= std::min(s0, fe0));
    assert(s_new >= 0.0);
    assert(fe_new >= 0.0);
    const Real residual = std::abs((s_new + kChel * kDt * s_new * fe_new) - s0);
    assert(residual <= 1.0e-12 * s0);
  }

  // Zero and ultra-stiff edge cases must remain exact and nonnegative.
  assert(coupled_siderophore_chelation_delta(0.0, 1.0e-3, kChel, kDt) == 0.0);
  assert(coupled_siderophore_chelation_delta(1.0e-3, 0.0, kChel, kDt) == 0.0);
  const Real stiff_delta =
      coupled_siderophore_chelation_delta(1.0e-4, 1.0e-4, 1.0e8, kDt);
  assert(stiff_delta >= 0.0 && stiff_delta <= 1.0e-4);
}

void test_post_diffusion_siderophore_zero_clip() {
  constexpr std::array<std::pair<Real, Real>, 3> kRegimes = {{
      {1.0e-3, 1.0e-5},
      {1.0e-5, 1.0e-3},
      {1.0e-4, 1.0e-4},
  }};

  for (const auto& [s0, fe0] : kRegimes) {
    SimulationConfig cfg = InputParser::default_config();
    cfg.domain.hi = {30e-6, 30e-6, 15e-6};
    cfg.domain.grid_dx = 5e-6;
    cfg.time.bio_dt = 60.0;
    cfg.time.total_time = 180.0;
    cfg.hdf5.enabled = false;
    cfg.seed = 445;
    cfg.closure.enforce_reaction_clip = true;
    cfg.closure.enforce_delivery_realization = false;
    cfg.vbf.density = 0.0;
    cfg.fixes.metabolism.uptake_limit = "delivery";
    cfg.fixes.metabolism.uptake_limit_mode = UptakeLimitMode::Delivery;
    cfg.chem_env.siderophore.enabled = true;
    cfg.chem_env.siderophore.chelation_rate = 100.0;
    cfg.chem_env.siderophore.secretion_rate = 1.0e-12;
    cfg.initial_strains.clear();
    SimulationConfig::InitialStrain strain;
    strain.type = 1;
    strain.count = 4;
    strain.mu_max = 5e-4;
    cfg.initial_strains = {strain};
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);

    auto& chem = sim.chemical_field();
    const Int i_sid = chem.find(species::SIDEROPHORE);
    const Int i_iron = chem.find(species::IRON);
    const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
    assert(i_sid >= 0 && i_iron >= 0 && i_ferric >= 0);

    auto& sid_c = chem.mutable_species_concentration(i_sid);
    auto& fe_c = chem.mutable_species_concentration(i_iron);
    auto& fec_c = chem.mutable_species_concentration(i_ferric);
    std::ranges::fill(sid_c, s0);
    std::ranges::fill(fe_c, fe0);
    std::ranges::fill(fec_c, 0.0);

    sim.run();

    const auto& flux = chem.flux_accounting();
    assert(flux.reaction_clip_cumulative[static_cast<size_t>(i_sid)]
           + flux.reaction_clip_interval[static_cast<size_t>(i_sid)] == 0.0);
    assert(flux.reaction_clip_cumulative[static_cast<size_t>(i_iron)]
           + flux.reaction_clip_interval[static_cast<size_t>(i_iron)] == 0.0);
    assert(flux.reaction_clip_cumulative[static_cast<size_t>(i_ferric)]
           + flux.reaction_clip_interval[static_cast<size_t>(i_ferric)] == 0.0);

    Real max_ferric = 0.0;
    for (Int c = 0; c < chem.ncells(); ++c) {
      assert(std::isfinite(chem.conc(i_sid, c)) && chem.conc(i_sid, c) >= 0.0);
      assert(std::isfinite(chem.conc(i_iron, c)) && chem.conc(i_iron, c) >= 0.0);
      assert(std::isfinite(chem.conc(i_ferric, c)) && chem.conc(i_ferric, c) >= 0.0);
      max_ferric = std::max(max_ferric, chem.conc(i_ferric, c));
    }
    assert(max_ferric > 0.0);
  }
}

void test_stiff_virion_direct_exponential_closure() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.hi = {30e-6, 30e-6, 15e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 120.0;
  cfg.hdf5.enabled = false;
  cfg.seed = 446;
  cfg.closure.enforce_reaction_clip = true;
  cfg.closure.enforce_delivery_realization = false;
  cfg.enabled_fixes = {"prophage"};
  cfg.prophage.enabled = true;
  cfg.prophage.k_spont = 0.0;
  cfg.prophage.k_max_damage = 0.0;
  cfg.prophage.k_virion_decay = 0.15;  // k_decay * dt = 9.0 >> 1 (stiff)
  cfg.prophage.k_adsorb = 1.0e-15;
  cfg.prophage.D_virion = 0.0;
  cfg.prophage.virion_washout_scale = 0.0;
  cfg.prophage.p_lysogeny = 1.0;  // avoid lysis bursts during ledger check
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 12;
  strain.mu_max = 0.0;
  strain.lysogen_prevalence = 0.0;
  cfg.initial_strains = {strain};
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);

  auto& chem = sim.chemical_field();
  const Int i_virion = chem.find(species::VIRION);
  assert(i_virion >= 0);

  auto& v_conc = chem.mutable_species_concentration(i_virion);
  std::ranges::fill(v_conc, 1.0e17);
  const Real total_before = FixProphage::total_virions_in_field(sim);
  assert(total_before > 0.0);

  for (int step = 0; step < 2; ++step) {
    sim.step(60.0);
  }
  StepEvents ev = sim.cumulative_events();
  ev.add(sim.step_events());

  const auto& flux = chem.flux_accounting();
  const auto vi = static_cast<size_t>(i_virion);
  assert(flux.reaction_clip_cumulative[vi] + flux.reaction_clip_interval[vi] == 0.0);

  for (Int c = 0; c < chem.ncells(); ++c) {
    assert(std::isfinite(chem.conc(i_virion, c)) && chem.conc(i_virion, c) >= 0.0);
  }

  const Real total_after = FixProphage::total_virions_in_field(sim);
  assert(ev.virions_decayed > 0.0);
  assert(ev.virions_adsorbed > 0.0);
  const Real boundary_net =
      flux.boundary_cumulative[vi] + flux.boundary_interval[vi];
  const Real lhs = total_after + ev.virions_decayed + ev.virions_adsorbed;
  const Real rhs = total_before + boundary_net;
  assert(std::abs(lhs - rhs) / total_before < 1.0e-11);
}

}  // namespace

int main() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.hi = {30e-6, 30e-6, 15e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.hdf5.enabled = false;
  cfg.seed = 444;
  cfg.chem_env.siderophore.enabled = true;
  cfg.chem_env.siderophore.secretion_rate = 1.0e-10;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 1;
  strain.mu_max = 5e-4;
  cfg.initial_strains = {strain};
  InputParser::finalize_config(cfg);

  bool has_species = false;
  for (const auto& spec : cfg.chemicals) {
    if (spec.name == species::SIDEROPHORE) has_species = true;
  }
  assert(has_species);

  Simulation sim;
  sim.init(cfg);
  assert(sim.config().chem_env.siderophore.enabled);

  const Int cell = sim.agents()[0].grid_cell;
  assert(cell >= 0);
  const Int i_sid = sim.chemical_field().find(species::SIDEROPHORE);
  const Int i_ferric = sim.chemical_field().find(species::FERRIC_ENTEROBACTIN);
  const Int i_ferrichrome = sim.chemical_field().find(species::FERRICHROME);
  assert(i_sid >= 0);
  assert(i_ferric >= 0);
  assert(i_ferrichrome < 0);

  FixMetabolism metab(sim, sim.config().fixes.metabolism);
  metab.compute(60.0);
  assert(sim.chemical_field().reac(i_sid, cell) > 0.0);

  test_coupled_chelation_exact_regimes();
  test_post_diffusion_siderophore_zero_clip();
  test_stiff_virion_direct_exponential_closure();

  std::cout << "All siderophore depletion and PR-S0-4 closure tests passed.\n";
  return 0;
}
