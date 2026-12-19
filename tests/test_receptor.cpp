/* -----------------------------------------------------------------------
   GutIBM – Unit tests for fix_receptor
   ----------------------------------------------------------------------- */

#include "fix_receptor.h"
#include "fix_metabolism.h"
#include "plasmid.h"
#include "simulation.h"
#include "input_parser.h"
#include "path_utils.h"
#include "species_names.h"
#include "qssa_solver.h"
#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace gutibm;

static Simulation make_empty_sim(uint64_t seed = 42, bool siderophore = false,
                                 bool provenance = false,
                                 std::string_view provenance_file = "") {
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = provenance;
  cfg.hdf5.schedule.provenance = provenance ? 1 : 0;
  if (!provenance_file.empty()) {
    cfg.hdf5.filename = provenance_file;
  }
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.seed = seed;
  cfg.chem_env.siderophore.enabled = siderophore;

  Simulation sim;
  sim.init(cfg);
  return sim;
}

static Agent make_susceptible_agent(Simulation& sim) {
  Vec3 center = {
    0.5 * (sim.domain().lo()[0] + sim.domain().hi()[0]),
    0.5 * (sim.domain().lo()[1] + sim.domain().hi()[1]),
    0.5 * (sim.domain().lo()[2] + sim.domain().hi()[2]),
  };
  Agent a = Agent::create_default(sim.agents().next_tag(), 2, center, 5e-4);
  // Isolate BtuB-mediated killing for colicin E immunity tests.
  a.receptor_expr[to_underlying(ReceptorType::FepA)] = 0.0;
  a.receptor_expr[to_underlying(ReceptorType::CirA)] = 0.0;
  Int ix;
  Int iy;
  Int iz;
  sim.domain().pos_to_grid(a.x, ix, iy, iz);
  a.grid_cell = sim.domain().cell_index(ix, iy, iz);
  return a;
}

static void set_local_chemistry(Simulation& sim, Int cell,
                                Real tox_conc, Real b12_conc) {
  auto& chem = sim.chemical_field();
  Int i_tox = chem.find(species::BACTERIOCIN_BTUB);
  Int i_b12 = chem.find("b12");
  assert(i_tox >= 0 && i_b12 >= 0);
  chem.conc(i_tox, cell) = tox_conc;
  chem.conc(i_b12, cell) = b12_conc;
}

static Real measure_btuB_occupancy(Simulation& sim, Real b12_conc,
                                   Real receptor_expression) {
  Agent agent = make_susceptible_agent(sim);
  agent.receptor_expr[to_underlying(ReceptorType::BtuB)] = receptor_expression;
  agent.receptor_expr_base[to_underlying(ReceptorType::BtuB)] =
      receptor_expression;
  agent.genome.receptor_expression[to_underlying(ReceptorType::BtuB)] =
      receptor_expression;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  const Int cell = agent.grid_cell;
  set_local_chemistry(sim, cell, 1.0e-4, b12_conc);
  const Int i_fepa = sim.chemical_field().find(species::BACTERIOCIN_FEPA);
  assert(i_fepa >= 0);
  sim.chemical_field().conc(i_fepa, cell) = 1.0e-4;
  sim.agents().push_back(std::move(agent));

  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;
  FixReceptor fix(sim, rcfg);
  fix.compute(60.0);

  assert(sim.agents()[0].state == PhenoState::DEAD);
  assert(sim.kill_provenance().size() == 1);
  const auto& event = sim.kill_provenance().front();
  assert(std::isfinite(event.toxin_occupancy[0]));
  assert(std::isfinite(event.toxin_hazard[0]));
  assert(event.toxin_occupancy[0] >= 0.0
         && event.toxin_occupancy[0] <= 1.0);
  assert(event.toxin_hazard[0] >= 0.0);
  if (receptor_expression == 0.0) {
    assert(event.toxin_hazard[0] == 0.0);
  } else {
    assert(event.toxin_hazard[0] > 0.0);
  }
  const Real occupancy = event.toxin_occupancy[0];
  sim.agents().remove(0);
  sim.clear_kill_provenance();
  return occupancy;
}

struct GrowthMeasurement {
  Real mu = 0.0;
  Real monod_b12 = 0.0;
};

static GrowthMeasurement measure_b12_growth(Real b12_conc,
                                            Real receptor_expression) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = false;
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.seed = 9200;

  Simulation sim;
  sim.init(cfg);
  Agent agent = make_susceptible_agent(sim);
  const Int btu_b = to_underlying(ReceptorType::BtuB);
  agent.receptor_expr[btu_b] = receptor_expression;
  agent.receptor_expr_base[btu_b] = receptor_expression;
  agent.genome.receptor_expression[btu_b] = receptor_expression;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  agent.receptor_expr[to_underlying(ReceptorType::CirA)] = 1.0;
  const Int cell = agent.grid_cell;
  auto& chem = sim.chemical_field();
  const Int i_carbon = chem.find(species::CARBON);
  const Int i_iron = chem.find(species::IRON);
  const Int i_b12 = chem.find(species::B12);
  assert(i_carbon >= 0 && i_iron >= 0 && i_b12 >= 0);
  chem.conc(i_carbon, cell) = 1.0;
  chem.conc(i_iron, cell) = 1.0;
  chem.conc(i_b12, cell) = b12_conc;
  const Real effective_expression = std::max(receptor_expression, 0.01);
  const Real ligand_affinity = std::max(
      agent.genome.ligand_affinity[to_underlying(ReceptorType::BtuB)], 0.01);
  const Real km_b12 = agent.km.km_b12
      / (effective_expression * ligand_affinity);
  const Real monod_b12 = b12_conc / (km_b12 + b12_conc);
  sim.agents().push_back(std::move(agent));

  FixMetabolism fix(sim, sim.config().fixes.metabolism);
  fix.compute(1.0);
  const Real growth = sim.agents()[0].mu_realized;
  assert(std::isfinite(growth));
  return {growth, monod_b12};
}

void test_b12_concentration_sensitivity_and_receptor_knockout() {
  auto occupancy_sim = make_empty_sim(9100, false, true);
  const std::array<Real, 3> concentrations = {0.0, 1.0e-5, 1.0e-3};
  std::array<Real, 3> occupancy{};
  std::array<GrowthMeasurement, 3> growth{};
  for (size_t i = 0; i < concentrations.size(); ++i) {
    occupancy[i] = measure_btuB_occupancy(occupancy_sim, concentrations[i], 1.0);
    growth[i] = measure_b12_growth(concentrations[i], 1.0);
  }

  assert(occupancy[0] > occupancy[1]);
  assert(occupancy[1] > occupancy[2]);
  assert(growth[0].monod_b12 < growth[1].monod_b12);
  assert(growth[1].monod_b12 < growth[2].monod_b12);
  assert(growth[0].mu < growth[1].mu);
  assert(growth[1].mu < growth[2].mu);
  for (const Real value : occupancy) {
    assert(std::isfinite(value) && value >= 0.0 && value <= 1.0);
  }
  for (const GrowthMeasurement value : growth) {
    assert(std::isfinite(value.mu));
    assert(std::isfinite(value.monod_b12)
           && value.monod_b12 >= 0.0 && value.monod_b12 <= 1.0);
  }

  const Real wild_type_occupancy = measure_btuB_occupancy(
      occupancy_sim, 1.0e-3, 1.0);
  const Real knockout_occupancy = measure_btuB_occupancy(
      occupancy_sim, 1.0e-3, 0.0);
  assert(wild_type_occupancy > 0.0);
  assert(knockout_occupancy == 0.0);
  const GrowthMeasurement wild_type_growth = measure_b12_growth(1.0e-3, 1.0);
  const GrowthMeasurement knockout_growth = measure_b12_growth(1.0e-3, 0.0);
  assert(knockout_growth.mu < wild_type_growth.mu);
  assert(std::isfinite(knockout_growth.mu));

  std::cout << "  test_b12_concentration_sensitivity_and_receptor_knockout: PASSED\n";
}

void test_high_toxin_kills_susceptible() {
  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;

  auto sim = make_empty_sim(3003);
  Agent a = make_susceptible_agent(sim);
  Int cell = a.grid_cell;
  set_local_chemistry(sim, cell, 1.0e-4, 0.0);
  sim.agents().push_back(std::move(a));

  FixReceptor fix(sim, rcfg);
  fix.compute(60.0);

  assert(sim.agents()[0].state == PhenoState::DEAD);

  std::cout << "  test_high_toxin_kills_susceptible: PASSED\n";
}

void test_immunity_reduces_lethality() {
  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;

  auto sim_immune = make_empty_sim(4004);
  Agent immune = make_susceptible_agent(sim_immune);
  Int cell = immune.grid_cell;
  immune.genome.bi_loci.push_back(PlasmidLibrary::colicin_E1());
  set_local_chemistry(sim_immune, cell, 1.0e-4, 0.0);
  sim_immune.agents().push_back(std::move(immune));

  auto sim_naive = make_empty_sim(4004);
  Agent naive = make_susceptible_agent(sim_naive);
  set_local_chemistry(sim_naive, cell, 1.0e-4, 0.0);
  sim_naive.agents().push_back(std::move(naive));

  FixReceptor fix_immune(sim_immune, rcfg);
  FixReceptor fix_naive(sim_naive, rcfg);
  fix_immune.compute(60.0);
  fix_naive.compute(60.0);

  assert(sim_naive.agents()[0].state == PhenoState::DEAD);
  assert(sim_immune.agents()[0].state != PhenoState::DEAD);

  std::cout << "  test_immunity_reduces_lethality: PASSED\n";
}

void test_ligand_competition_reduces_kill() {
  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;

  auto sim_low_ligand = make_empty_sim(5005);
  Agent a_low = make_susceptible_agent(sim_low_ligand);
  Int cell = a_low.grid_cell;
  set_local_chemistry(sim_low_ligand, cell, 1.0e-4, 0.0);
  sim_low_ligand.agents().push_back(std::move(a_low));

  auto sim_high_ligand = make_empty_sim(5005);
  Agent a_high = make_susceptible_agent(sim_high_ligand);
  set_local_chemistry(sim_high_ligand, cell, 1.0e-4, 1.0);
  sim_high_ligand.agents().push_back(std::move(a_high));

  FixReceptor fix_low(sim_low_ligand, rcfg);
  FixReceptor fix_high(sim_high_ligand, rcfg);
  fix_low.compute(60.0);
  fix_high.compute(60.0);

  assert(sim_low_ligand.agents()[0].state == PhenoState::DEAD);
  assert(sim_high_ligand.agents()[0].state != PhenoState::DEAD);

  std::cout << "  test_ligand_competition_reduces_kill: PASSED\n";
}

void test_partial_resistance_reduces_lethality() {
  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;

  auto sim_resistant = make_empty_sim(6006);
  Agent resistant = make_susceptible_agent(sim_resistant);
  Int cell = resistant.grid_cell;
  resistant.genome.toxin_affinity[to_underlying(ReceptorType::BtuB)] = 1.0e-6;
  set_local_chemistry(sim_resistant, cell, 1.0e-7, 0.0);
  sim_resistant.agents().push_back(std::move(resistant));

  auto sim_wt = make_empty_sim(6006);
  Agent wt = make_susceptible_agent(sim_wt);
  set_local_chemistry(sim_wt, cell, 1.0e-7, 0.0);
  sim_wt.agents().push_back(std::move(wt));

  FixReceptor fix_resistant(sim_resistant, rcfg);
  FixReceptor fix_wt(sim_wt, rcfg);
  fix_resistant.compute(60.0);
  fix_wt.compute(60.0);

  assert(sim_wt.agents()[0].state == PhenoState::DEAD);
  assert(sim_resistant.agents()[0].state != PhenoState::DEAD);

  std::cout << "  test_partial_resistance_reduces_lethality: PASSED\n";
}

void test_cira_uses_ferric_enterobactin_ligand() {
  ReceptorConfig rcfg;
  rcfg.kill_rate_microcin = 1.0;

  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = false;
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.seed = 7010;
  cfg.chem_env.siderophore.enabled = true;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);

  Agent victim = make_susceptible_agent(sim);
  victim.receptor_expr[to_underlying(ReceptorType::BtuB)] = 0.0;
  victim.receptor_expr[to_underlying(ReceptorType::FepA)] = 0.0;
  victim.receptor_expr[to_underlying(ReceptorType::CirA)] = 1.0;
  victim.receptor_expr[to_underlying(ReceptorType::FhuA)] = 0.0;
  Int cell = victim.grid_cell;

  auto& chem = sim.chemical_field();
  Int i_cira = chem.find(species::BACTERIOCIN_CIRA);
  Int i_ferric_enterobactin = chem.find(species::FERRIC_ENTEROBACTIN);
  assert(i_cira >= 0 && i_ferric_enterobactin >= 0);
  chem.conc(i_cira, cell) = 1.0e-4;
  chem.conc(i_ferric_enterobactin, cell) = 1.0e-3;
  sim.agents().push_back(std::move(victim));

  FixReceptor fix(sim, rcfg);
  fix.compute(60.0);
  assert(sim.agents()[0].state == PhenoState::DEAD);

  std::cout << "  test_cira_uses_ferric_enterobactin_ligand: PASSED\n";
}

void test_fepa_uses_ferric_enterobactin_not_iron() {
  using enum ReceptorType;
  ReceptorConfig rcfg;
  rcfg.kill_rate_colicin = 1.0;

  auto sim_fe = make_empty_sim(7020, true);
  Agent fe_agent = make_susceptible_agent(sim_fe);
  fe_agent.receptor_expr[to_underlying(BtuB)] = 0.0;
  fe_agent.receptor_expr[to_underlying(FepA)] = 1.0;
  fe_agent.receptor_expr[to_underlying(CirA)] = 0.0;
  fe_agent.receptor_expr[to_underlying(FhuA)] = 0.0;
  const Int fe_cell = fe_agent.grid_cell;
  auto& fe_chem = sim_fe.chemical_field();
  const Int fe_toxin = fe_chem.find(species::BACTERIOCIN_FEPA);
  const Int fe_ligand = fe_chem.find(species::FERRIC_ENTEROBACTIN);
  const Int fe_iron = fe_chem.find(species::IRON);
  assert(fe_toxin >= 0 && fe_ligand >= 0 && fe_iron >= 0);
  fe_chem.conc(fe_toxin, fe_cell) = 1.0;
  fe_chem.conc(fe_ligand, fe_cell) = 1.0e3;
  fe_chem.conc(fe_iron, fe_cell) = 1.0e3;
  sim_fe.agents().push_back(std::move(fe_agent));

  auto sim_iron = make_empty_sim(7020, true);
  Agent iron_agent = make_susceptible_agent(sim_iron);
  iron_agent.receptor_expr[to_underlying(BtuB)] = 0.0;
  iron_agent.receptor_expr[to_underlying(FepA)] = 1.0;
  iron_agent.receptor_expr[to_underlying(CirA)] = 0.0;
  iron_agent.receptor_expr[to_underlying(FhuA)] = 0.0;
  const Int iron_cell = iron_agent.grid_cell;
  auto& iron_chem = sim_iron.chemical_field();
  const Int iron_toxin = iron_chem.find(species::BACTERIOCIN_FEPA);
  const Int iron_ligand = iron_chem.find(species::FERRIC_ENTEROBACTIN);
  const Int iron_bulk = iron_chem.find(species::IRON);
  assert(iron_toxin >= 0 && iron_ligand >= 0 && iron_bulk >= 0);
  iron_chem.conc(iron_toxin, iron_cell) = 1.0;
  iron_chem.conc(iron_bulk, iron_cell) = 1.0e3;
  sim_iron.agents().push_back(std::move(iron_agent));

  FixReceptor fe_fix(sim_fe, rcfg);
  FixReceptor iron_fix(sim_iron, rcfg);
  fe_fix.compute(60.0);
  iron_fix.compute(60.0);

  assert(sim_fe.agents()[0].state != PhenoState::DEAD);
  assert(sim_iron.agents()[0].state == PhenoState::DEAD);
  std::cout << "  test_fepa_uses_ferric_enterobactin_not_iron: PASSED\n";
}

void test_burst_kills_same_step() {
  // Regression: fix_receptor must see toxin deposited by QSSA in the same step.
  // Before the fix, module_biology ran receptor before module_chemistry, so a
  // newly added burst left the grid at zero during killing.
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {"receptor"};
  cfg.fixes.receptor.kill_rate_colicin = 10.0;
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.seed = 6060;

  Simulation sim;
  sim.init(cfg);

  Agent victim = make_susceptible_agent(sim);
  const Vec3 pos = victim.x;
  const Int cell = victim.grid_cell;
  sim.agents().push_back(std::move(victim));

  const BICluster col_e1 = PlasmidLibrary::colicin_E1();
  ToxinBurstSource burst;
  burst.pos = pos;
  burst.params.diff_coeff = col_e1.diff_coeff;
  burst.params.retardation = col_e1.retardation;
  burst.params.pI = col_e1.pI;
  burst.params.source_rate = sim.config().qssa.colicin_release_rate;
  burst.creation_time = sim.time();
  burst.is_nuclease = col_e1.is_nuclease;
  burst.target = col_e1.target;
  sim.add_toxin_burst(burst);

  Int i_tox = sim.chemical_field().find(species::BACTERIOCIN_BTUB);
  assert(i_tox >= 0);
  assert(sim.chemical_field().conc(i_tox, cell) == 0.0);

  sim.step(60.0);

  assert(sim.agents()[0].state == PhenoState::DEAD);

  std::cout << "  test_burst_kills_same_step: PASSED\n";
}

void test_true_unit_receptor_regression() {
  constexpr Real toxin_at_10_um = 4.421248e-6;
  constexpr Real toxin_at_50_um = 3.676568e-7;
  constexpr Real toxin_at_100_um = 6.137581e-8;

  const SimulationConfig defaults = InputParser::default_config();
  const auto b12_spec = std::ranges::find_if(
      defaults.chemicals,
      [](const ChemicalSpec& s) { return s.name == species::B12; });
  assert(b12_spec != defaults.chemicals.end());
  assert(std::abs(b12_spec->initial_conc - 1.0e-3) < 1.0e-15);

  const ReceptorConfig& receptor = defaults.fixes.receptor;
  const Real b12 = 1.0e-3;
  const Real b12_factor = 1.0 + b12 / receptor.kd_b12_btuB;
  const Real apparent_kd = receptor.kd_colicinE_btuB * b12_factor;
  assert(std::abs(b12_factor - 1001.0) < 1.0e-12);
  assert(std::abs(apparent_kd - 5.005e-4) < 1.0e-12);

  const Real occ_10 = toxin_at_10_um / (apparent_kd + toxin_at_10_um);
  const Real occ_50 = toxin_at_50_um / (apparent_kd + toxin_at_50_um);
  const Real occ_100 = toxin_at_100_um / (apparent_kd + toxin_at_100_um);
  assert(std::abs(occ_10 - 0.00875631) < 1.0e-7);
  assert(std::abs(occ_50 - 0.00073404) < 1.0e-7);
  assert(std::abs(occ_100 - 0.00012261) < 1.0e-7);

  const Real fepa_factor = 1.0 + 1.0e-4 / receptor.kd_enterobactin;
  assert(std::abs(fepa_factor - 101.0) < 1.0e-12);
  const Real old_fepa_factor = 1.0 + 1.0e-4 / 1.0e-9;
  assert(std::abs(old_fepa_factor - 100001.0) < 1.0e-9);

  const Real b12_monod = b12 / (receptor.kd_b12_btuB + b12);
  const Real old_b12_monod = 1.0e-6 / (1.0e-9 + 1.0e-6);
  assert(std::abs(b12_monod - old_b12_monod) < 1.0e-12);

  auto corrected = make_empty_sim(8118);
  Agent corrected_agent = make_susceptible_agent(corrected);
  set_local_chemistry(corrected, corrected_agent.grid_cell, toxin_at_50_um, b12);
  corrected.agents().push_back(std::move(corrected_agent));
  ReceptorConfig corrected_cfg;
  corrected_cfg.kill_rate_colicin = 1.0;
  FixReceptor corrected_fix(corrected, corrected_cfg);
  corrected_fix.compute(60.0);
  assert(corrected.agents()[0].state != PhenoState::DEAD);

  auto legacy = make_empty_sim(8118);
  Agent legacy_agent = make_susceptible_agent(legacy);
  set_local_chemistry(legacy, legacy_agent.grid_cell, toxin_at_50_um, 1.0e-6);
  legacy.agents().push_back(std::move(legacy_agent));
  ReceptorConfig legacy_cfg;
  legacy_cfg.kill_rate_colicin = 1.0;
  legacy_cfg.kd_b12_btuB = 1.0e-9;
  legacy_cfg.kd_colicinE_btuB = 5.0e-10;
  FixReceptor legacy_fix(legacy, legacy_cfg);
  legacy_fix.compute(60.0);
  assert(legacy.agents()[0].state == PhenoState::DEAD);

  std::cout << "  test_true_unit_receptor_regression: PASSED\n";
}

static Real measure_btuB_occupancy_with_config(
    Simulation& sim, Real b12_conc, const ReceptorConfig& rcfg_in) {
  Agent agent = make_susceptible_agent(sim);
  agent.receptor_expr[to_underlying(ReceptorType::BtuB)] = 1.0;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  const Int cell = agent.grid_cell;
  set_local_chemistry(sim, cell, 1.0e-5, b12_conc);
  const Int i_fepa = sim.chemical_field().find(species::BACTERIOCIN_FEPA);
  assert(i_fepa >= 0);
  sim.chemical_field().conc(i_fepa, cell) = 1.0e-4;
  sim.agents().push_back(std::move(agent));

  ReceptorConfig rcfg = rcfg_in;
  rcfg.kill_rate_colicin = 1.0;
  FixReceptor fix(sim, rcfg);
  fix.compute(60.0);

  assert(sim.agents()[0].state == PhenoState::DEAD);
  assert(sim.kill_provenance().size() == 1);
  const Real occupancy = sim.kill_provenance().front().toxin_occupancy[0];
  sim.agents().remove(0);
  sim.clear_kill_provenance();
  return occupancy;
}

static Real measure_growth_with_b12_essentiality(
    Real b12_conc, bool b12_growth_essential, Real btub_expression = 1.0) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = false;
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.seed = 9700;
  cfg.fixes.metabolism.b12_growth_essential = b12_growth_essential;

  Simulation sim;
  sim.init(cfg);
  Agent agent = make_susceptible_agent(sim);
  const Int btu_b = to_underlying(ReceptorType::BtuB);
  agent.receptor_expr[btu_b] = btub_expression;
  agent.receptor_expr_base[btu_b] = btub_expression;
  agent.genome.receptor_expression[btu_b] = btub_expression;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  agent.receptor_expr[to_underlying(ReceptorType::CirA)] = 1.0;
  const Int cell = agent.grid_cell;
  auto& chem = sim.chemical_field();
  chem.conc(chem.find(species::CARBON), cell) = 1.0;
  chem.conc(chem.find(species::IRON), cell) = 1.0;
  chem.conc(chem.find(species::B12), cell) = b12_conc;
  sim.agents().push_back(std::move(agent));

  FixMetabolism fix(sim, sim.config().fixes.metabolism);
  fix.compute(1.0);
  return sim.agents()[0].mu_realized;
}

void test_decoupled_btub_shielding_and_non_essential_b12_growth() {
  SimulationConfig occ_cfg = InputParser::default_config();
  occ_cfg.initial_strains.clear();
  occ_cfg.hdf5.enabled = true;
  occ_cfg.hdf5.filename =
      resolve_test_h5_path("GUTIBM_RECEPTOR_DECOUPLED_H5", "receptor_decoupled");
  occ_cfg.hdf5.schedule.provenance = 1;
  occ_cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  occ_cfg.domain.grid_dx = 5e-6;
  occ_cfg.seed = 9600;
  Simulation occ_sim;
  occ_sim.init(occ_cfg);

  // 1. Explicit receptor.btub_competitor_conc grades BtuB occupancy at fixed
  //    bulk [B12] = 1e-3 mol/m^3 without starving B12-dependent growth.
  const std::array<Real, 3> competitor_levels = {0.0, 1.0e-5, 1.0e-3};
  std::array<Real, 3> occupancies{};
  for (size_t i = 0; i < competitor_levels.size(); ++i) {
    ReceptorConfig rcfg;
    rcfg.btuB_competitor_conc = competitor_levels[i];
    occupancies[i] =
        measure_btuB_occupancy_with_config(occ_sim, 1.0e-3, rcfg);
    assert(std::isfinite(occupancies[i])
           && occupancies[i] > 0.0 && occupancies[i] < 1.0);
  }
  assert(occupancies[0] > occupancies[1]);
  assert(occupancies[1] > occupancies[2]);
  assert(occupancies[0] > 10.0 * occupancies[2]);

  // 2. receptor.b12_free_fraction scales effective BtuB competition at fixed
  //    bulk [B12] = 1e-3 mol/m^3 and matches explicit competitor_conc = frac * [B12].
  {
    ReceptorConfig frac_cfg;
    frac_cfg.b12_free_fraction = 0.01;
    const Real occ_frac =
        measure_btuB_occupancy_with_config(occ_sim, 1.0e-3, frac_cfg);
    assert(std::abs(occ_frac - occupancies[1]) < 1.0e-12);
  }

  // 3. metabolism.b12_growth_essential = false prevents growth arrest when
  //    [B12] is swept to nanomolar/zero, while preserving the MetE penalty on
  //    BtuB-downregulated resistant strains (expr_btuB < 0.5).
  const Real mu_legacy_high = measure_growth_with_b12_essentiality(1.0e-3, true);
  const Real mu_legacy_low = measure_growth_with_b12_essentiality(1.0e-9, true);
  const Real mu_legacy_zero = measure_growth_with_b12_essentiality(0.0, true);
  assert(mu_legacy_low < 0.01 * mu_legacy_high);
  assert(mu_legacy_zero <= 0.0);

  const Real mu_prototroph_high =
      measure_growth_with_b12_essentiality(1.0e-3, false);
  const Real mu_prototroph_low =
      measure_growth_with_b12_essentiality(1.0e-9, false);
  const Real mu_prototroph_zero =
      measure_growth_with_b12_essentiality(0.0, false);
  assert(std::abs(mu_prototroph_high - mu_prototroph_low) < 1.0e-15);
  assert(std::abs(mu_prototroph_high - mu_prototroph_zero) < 1.0e-15);
  assert(mu_prototroph_zero > mu_legacy_high);

  const Real mu_prototroph_btub_ko =
      measure_growth_with_b12_essentiality(1.0e-9, false, 0.0);
  assert(mu_prototroph_btub_ko < mu_prototroph_low);
  assert(mu_prototroph_btub_ko > 0.8 * mu_prototroph_low);

  std::cout << "  test_decoupled_btub_shielding_and_non_essential_b12_growth: PASSED\n";
}

static size_t count_cira_victim_deaths(const BICluster& producer_cluster,
                                       uint64_t seed) {
  assert(producer_cluster.target == ReceptorType::CirA);
  auto sim = make_empty_sim(seed);
  constexpr size_t victim_count = 2000;
  Int shared_cell = -1;
  for (size_t i = 0; i < victim_count; ++i) {
    Agent victim = make_susceptible_agent(sim);
    victim.identity.type = 2;
    victim.receptor_expr.fill(0.0);
    victim.receptor_expr_base.fill(0.0);
    victim.genome.receptor_expression.fill(0.0);
    using enum ReceptorType;
    victim.receptor_expr[to_underlying(CirA)] = 1.0;
    victim.receptor_expr_base[to_underlying(CirA)] = 1.0;
    victim.genome.receptor_expression[to_underlying(CirA)] = 1.0;
    shared_cell = victim.grid_cell;
    sim.agents().push_back(std::move(victim));
  }

  Agent producer = make_susceptible_agent(sim);
  producer.identity.type = 1;
  producer.genome.bi_loci.push_back(producer_cluster);
  sim.agents().push_back(std::move(producer));

  auto& chem = sim.chemical_field();
  const Int i_cira = chem.find(species::BACTERIOCIN_CIRA);
  assert(i_cira >= 0 && shared_cell >= 0);
  // Matched CirA exposure: [toxin] = Kd_ColIa,CirA, victim expression = 1,
  // no competing linearized-enterobactin ligand.  The analytical victim
  // probabilities for one 60 s step are therefore 2.96% for ColIa at
  // kill_rate_colicin and 1.49% for MccV at kill_rate_microcin.
  chem.conc(i_cira, shared_cell) = 3.0e-6;

  FixReceptor fix(sim, ReceptorConfig{});
  fix.compute(60.0);

  size_t deaths = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.identity.type == 2 && agent.state == PhenoState::DEAD) ++deaths;
  }
  return deaths;
}

static Real measure_cira_hazard(const std::vector<BICluster>& producer_clusters,
                                uint64_t seed, const std::string& file_stem) {
  assert(!producer_clusters.empty());
  auto sim = make_empty_sim(
      seed, false, true,
      resolve_test_h5_path("GUTIBM_RECEPTOR_CIRA_H5", "cira_" + file_stem));
  Agent victim = make_susceptible_agent(sim);
  victim.identity.type = 2;
  victim.receptor_expr.fill(0.0);
  victim.receptor_expr[to_underlying(ReceptorType::CirA)] = 1.0;
  const TagID victim_tag = victim.identity.tag;
  const Int cell = victim.grid_cell;
  sim.agents().push_back(std::move(victim));

  Agent producer = make_susceptible_agent(sim);
  producer.identity.type = 1;
  for (const BICluster& cluster : producer_clusters) {
    producer.genome.bi_loci.push_back(cluster);
  }
  sim.agents().push_back(std::move(producer));

  auto& chem = sim.chemical_field();
  const Int i_cira = chem.find(species::BACTERIOCIN_CIRA);
  assert(i_cira >= 0);
  chem.conc(i_cira, cell) = 3.0e-6;

  FixReceptor fix(sim, ReceptorConfig{});
  // The step is deliberately long enough that exp(-hazard) underflows and the
  // Bernoulli kill is deterministic, while the provenance payload retains the
  // unsaturated per-receptor hazard for exact rate verification.
  fix.compute(1.0e9);

  for (const auto& event : sim.kill_provenance()) {
    if (event.victim_id == victim_tag) {
      assert(event.toxin_occupancy[2] > 0.0);
      return event.toxin_hazard[2];
    }
  }
  assert(false && "missing victim CirA kill provenance");
}

void test_cira_hazard_rate_exactly_doubles_for_colicin_ia() {
  constexpr uint64_t seed = 8127;
  const Real colia_hazard = measure_cira_hazard(
      {PlasmidLibrary::colicin_Ia()}, seed, "colia");
  const Real mccv_hazard = measure_cira_hazard(
      {PlasmidLibrary::microcin_V()}, seed, "mccv");
  assert(std::isfinite(colia_hazard) && std::isfinite(mccv_hazard));
  assert(colia_hazard > 0.0 && mccv_hazard > 0.0);
  // At [toxin] = Kd, zero competing ligand, expression = 1, and dt = 1e9 s:
  // hazard_ColIa = 1e-3 * 0.5 * 1e9 and hazard_MccV = 5e-4 * 0.5 * 1e9.
  assert(std::abs(colia_hazard - 5.0e5) <= 5.0e-7);
  assert(std::abs(mccv_hazard - 2.5e5) <= 2.5e-7);
  assert(std::abs(colia_hazard - 2.0 * mccv_hazard)
         <= 1.0e-12 * colia_hazard);

  std::cout << "  test_cira_hazard_rate_exactly_doubles_for_colicin_ia: PASSED\n";
}

void test_mixed_cira_exposure_conservatively_uses_microcin_rate() {
  constexpr uint64_t seed = 8128;
  const Real mixed_hazard = measure_cira_hazard(
      {PlasmidLibrary::colicin_Ia(), PlasmidLibrary::microcin_V()},
      seed, "mixed");
  assert(std::abs(mixed_hazard - 2.5e5) <= 2.5e-7);
  std::cout << "  test_mixed_cira_exposure_conservatively_uses_microcin_rate: PASSED\n";
}

void test_cira_kill_rate_separates_colicin_ia_from_microcin_v() {
  constexpr uint64_t seed = 8126;
  const size_t colia_deaths =
      count_cira_victim_deaths(PlasmidLibrary::colicin_Ia(), seed);
  const size_t mccv_deaths =
      count_cira_victim_deaths(PlasmidLibrary::microcin_V(), seed);

  // Seeded common-random-number paired assay.  The ranges are binomially broad
  // rather than golden counts; the ordering and margin are the behavioral
  // contract.  Expected deaths are ~59 (ColIa) versus ~30 (MccV) out of 2000.
  assert(colia_deaths >= 35 && colia_deaths <= 85);
  assert(mccv_deaths >= 10 && mccv_deaths <= 50);
  assert(colia_deaths > mccv_deaths + 10);

  std::cout << "  test_cira_kill_rate_separates_colicin_ia_from_microcin_v: PASSED"
            << " (ColIa deaths=" << colia_deaths
            << ", MccV deaths=" << mccv_deaths << ")\n";
}


void test_yang_cira_linearized_enterobactin_default() {
  // Labeled literature change-detector: Yang et al. 2024 (PMC11005823),
  // Table 2 EcoCir FeEnt* KD = 7.3 ± 0.4 µM.
  const ReceptorConfig cfg;
  assert(std::abs(cfg.kd_lin_enterobactin - 7.3e-3) < 1e-12);
  std::cout << "  test_yang_cira_linearized_enterobactin_default: PASSED\n";
}

int main() {
  std::cout << "=== Receptor Fix Tests ===\n";
  test_high_toxin_kills_susceptible();
  test_immunity_reduces_lethality();
  test_ligand_competition_reduces_kill();
  test_b12_concentration_sensitivity_and_receptor_knockout();
  test_partial_resistance_reduces_lethality();
  test_cira_uses_ferric_enterobactin_ligand();
  test_yang_cira_linearized_enterobactin_default();
  test_fepa_uses_ferric_enterobactin_not_iron();
  test_burst_kills_same_step();
  test_true_unit_receptor_regression();
  test_decoupled_btub_shielding_and_non_essential_b12_growth();
  test_cira_hazard_rate_exactly_doubles_for_colicin_ia();
  test_mixed_cira_exposure_conservatively_uses_microcin_rate();
  test_cira_kill_rate_separates_colicin_ia_from_microcin_v();
  std::cout << "All receptor fix tests passed.\n";
  return 0;
}
