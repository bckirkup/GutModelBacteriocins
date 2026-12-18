/* -----------------------------------------------------------------------
   GutIBM – Unit tests for Track D / PR-D2:
     1. carbon.bulk_chemostat_mode (exact well-mixed carbon chemostat ODE,
        continuous D > 0 and closed-batch D = 0, zero reaction clip)
     2. initial_population.async_cell_cycle (steady-state p(m) = 2 m0 / m^2
        founder initialization with consistent radii)
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "input_parser.h"
#include "config_json.h"
#include "species_names.h"
#include "path_utils.h"
#include "error.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

using namespace gutibm;

namespace {

std::string write_temp_json(const std::string& name, const std::string& body) {
  const std::string path =
      secure_temp_file("gutibm_test_bulk_chemostat_" + name + "_");
  std::ofstream out(path);
  assert(out.good());
  out << body;
  out.close();
  return path;
}

SimulationConfig make_chemostat_config(Real c_feed, Real c_init,
                                       Real dilution_rate_per_s,
                                       Int n_founders,
                                       bool async_founders,
                                       std::string_view uptake_limit = "delivery",
                                       std::string_view species_subset = "carbon_only") {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;  // 64 cells, volume 1e-12 m^3
  cfg.species_subset = species_subset;
  cfg.carbon_boundary_conc = c_feed;
  cfg.carbon_initial_conc = c_init;
  cfg.carbon_bulk_chemostat_mode = true;
  cfg.culture_dilution_rate = dilution_rate_per_s;
  for (auto& spec : cfg.chemicals) {
    if (spec.name == species::CARBON) {
      spec.z_gradient_enabled = false;
      spec.boundary_conc = c_feed;
      spec.initial_conc = c_init;
      spec.bulk_chemostat_mode = true;
    }
  }
  cfg.vbf.mucin_liberation = 0.0;
  cfg.vbf.carbon_sink_vmax = 0.0;
  cfg.vbf.agent_carbon_coupling = 0.0;
  cfg.vbf.nutrient_sink = 0.0;
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.crypts_enabled = false;
  cfg.advection.peristaltic_enabled = false;
  cfg.fixes.metabolism.uptake_limit = uptake_limit;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.closure.enforce_reaction_clip = true;
  cfg.closure.reaction_clip_tolerance_fraction = 0.0;
  cfg.closure.enforce_delivery_realization = true;
  cfg.dysbiosis_threshold = 0.0;
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {"metabolism"};
  cfg.initial_population.placement = "z_slab";
  cfg.initial_population.z_min = 5.0e-6;
  cfg.initial_population.z_max = 95.0e-6;
  cfg.initial_population.async_cell_cycle = async_founders;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 3600.0;
  cfg.time.output_interval = 3600.0;
  cfg.seed = 20260401;

  SimulationConfig::InitialStrain s;
  s.type = 1;
  s.count = n_founders;
  s.mu_max = 5.5e-4;
  s.plasmids = {};
  cfg.initial_strains = {s};

  InputParser::finalize_config(cfg);
  return cfg;
}

void test_parser_defaults_and_validation() {
  const SimulationConfig def = InputParser::default_config();
  assert(!def.carbon_bulk_chemostat_mode);
  assert(!def.initial_population.async_cell_cycle);
  assert(!def.carbon_initial_conc.has_value());
  for (const auto& spec : def.chemicals) {
    if (spec.name == species::CARBON) {
      assert(!spec.bulk_chemostat_mode);
      assert(spec.diffuses());
    }
  }

  // Flat keys + carbon_z_gradient=false
  {
    const std::string path = write_temp_json("flat", R"({
      "carbon.bulk_chemostat_mode": true,
      "carbon.boundary_conc": 5.0,
      "carbon.initial_conc": 0.005,
      "carbon_z_gradient": false,
      "initial_population.async_cell_cycle": true
    })");
    const SimulationConfig cfg = InputParser::parse(path);
    std::remove(path.c_str());
    assert(cfg.carbon_bulk_chemostat_mode);
    assert(cfg.initial_population.async_cell_cycle);
    assert(cfg.carbon_initial_conc.has_value());
    assert(std::abs(*cfg.carbon_initial_conc - 0.005) < 1e-15);
    assert(std::abs(cfg.carbon_boundary_conc - 5.0) < 1e-15);
    bool saw_carbon = false;
    for (const auto& spec : cfg.chemicals) {
      if (spec.name == species::CARBON) {
        saw_carbon = true;
        assert(spec.bulk_chemostat_mode);
        assert(!spec.diffuses());
        assert(std::abs(spec.initial_conc - 0.005) < 1e-15);
        assert(std::abs(spec.boundary_conc - 5.0) < 1e-15);
      }
    }
    assert(saw_carbon);

    // Round-trip through ConfigJson::serialize_document
    const std::string roundtrip_path =
        write_temp_json("roundtrip", ConfigJson::serialize_document(cfg));
    const SimulationConfig rt = InputParser::parse(roundtrip_path);
    std::remove(roundtrip_path.c_str());
    assert(rt.carbon_bulk_chemostat_mode);
    assert(rt.initial_population.async_cell_cycle);
    assert(rt.carbon_initial_conc.has_value());
    assert(std::abs(*rt.carbon_initial_conc - 0.005) < 1e-12);
  }

  // Nested JSON objects
  {
    const std::string path = write_temp_json("nested", R"({
      "carbon": {
        "bulk_chemostat_mode": true,
        "boundary_conc": 5.0,
        "initial_conc": 0.01
      },
      "carbon_z_gradient": false,
      "initial_population": {
        "async_cell_cycle": true
      }
    })");
    const SimulationConfig cfg = InputParser::parse(path);
    std::remove(path.c_str());
    assert(cfg.carbon_bulk_chemostat_mode);
    assert(cfg.initial_population.async_cell_cycle);
    assert(cfg.carbon_initial_conc.has_value());
    assert(std::abs(*cfg.carbon_initial_conc - 0.01) < 1e-15);
  }

  // Incompatible config: bulk_chemostat_mode=true + carbon_z_gradient=true -> ConfigError
  {
    const std::string path = write_temp_json("conflict", R"({
      "carbon.bulk_chemostat_mode": true,
      "carbon_z_gradient": true
    })");
    bool threw = false;
    try {
      (void)InputParser::parse(path);
    } catch (const ConfigError&) {
      threw = true;
    }
    std::remove(path.c_str());
    assert(threw);
  }

  // Default carbon_z_gradient is true, so bulk_chemostat_mode=true alone must throw
  {
    const std::string path = write_temp_json("conflict_default_grad", R"({
      "carbon.bulk_chemostat_mode": true
    })");
    bool threw = false;
    try {
      (void)InputParser::parse(path);
    } catch (const ConfigError&) {
      threw = true;
    }
    std::remove(path.c_str());
    assert(threw);
  }

  // Spatial uptake ceilings have no well-mixed bulk semantics: refuse them
  // rather than bypassing their non-carbon caps while still charging uptake.
  for (const char* mode : {"voxel", "sherwood"}) {
    const std::string body = std::string(
        "{\n"
        "  \"carbon.bulk_chemostat_mode\": true,\n"
        "  \"carbon_z_gradient\": false,\n"
        "  \"metabolism.uptake_limit\": \"") + mode + "\"\n}\n";
    const std::string path = write_temp_json(
        std::string("conflict_uptake_") + mode, body);
    bool threw = false;
    try {
      (void)InputParser::parse(path);
    } catch (const ConfigError&) {
      threw = true;
    }
    std::remove(path.c_str());
    assert(threw);
  }

  std::cout << "  test_parser_defaults_and_validation: PASSED\n";
}

void verify_chemostat_mass_balance_for_dilution(Real dilution_per_h,
                                                const char* label) {
  const Real c_feed = 5.0;  // 5.0 mM = 5.0 mol/m^3
  const Real d_s = dilution_per_h / 3600.0;
  SimulationConfig cfg =
      make_chemostat_config(c_feed, 0.05, d_s, 1200, true, "delivery");

  Simulation sim;
  sim.init(cfg);
  const Int i_carbon = sim.chemical_field().find(species::CARBON);
  assert(i_carbon >= 0);
  const Real total_vol =
      sim.domain().cell_volume() * static_cast<Real>(sim.domain().ncells());

  Real max_rel_residual = 0.0;
  std::vector<Real> c_series;
  for (int step = 0; step < 30; ++step) {
    const Real c_before = sim.chemical_field().conc(i_carbon, 0);
    sim.step(60.0);
    const auto& chem = sim.chemical_field();
    const auto& flux = chem.flux_accounting();

    // Spatial uniformity check across every cell
    Real c_min = std::numeric_limits<Real>::infinity();
    Real c_max = -std::numeric_limits<Real>::infinity();
    for (Int c = 0; c < chem.ncells(); ++c) {
      const Real v = chem.conc(i_carbon, c);
      c_min = std::min(c_min, v);
      c_max = std::max(c_max, v);
    }
    assert(c_min >= 0.0);
    assert(std::abs(c_max - c_min) <= 1e-15);

    // Exact zero reaction clip
    assert(flux.reaction_clip_for_step(i_carbon) == 0.0);

    // Exact discrete mass conservation:
    // V * (C_after - C_before) == boundary + vbf_source - vbf_sink - agent_uptake - maintenance
    const Real c_after = c_min;
    const Real delta_moles = total_vol * (c_after - c_before);
    const Real net_flux = flux.boundary_for_step(i_carbon)
        + flux.vbf_source_for_step(i_carbon)
        - flux.vbf_sink_for_step(i_carbon)
        - flux.agent_uptake_for_step(i_carbon)
        - flux.maintenance_last_step[static_cast<size_t>(i_carbon)];
    const Real scale = std::max(total_vol * c_feed, 1e-18);
    const Real rel_res = std::abs(delta_moles - net_flux) / scale;
    max_rel_residual = std::max(max_rel_residual, rel_res);
    assert(rel_res < 1e-12);
    c_series.push_back(c_after);
  }

  // Verify no delivery sawtooth: after initial relaxation (steps 5..29),
  // step-to-step relative swings are small and smooth (no alternating zero/spike).
  for (size_t i = 5; i < c_series.size(); ++i) {
    assert(c_series[i] > 0.0);
    const Real ratio = c_series[i] / c_series[i - 1];
    assert(ratio > 0.5 && ratio < 2.0);
  }

  std::cout << "  verify_chemostat_mass_balance (" << label
            << "): PASSED (max_rel_residual=" << max_rel_residual
            << ", C_final=" << c_series.back() << " mM)\n";
}

void test_closed_batch_stoichiometric_exhaustion() {
  // Exact stoichiometry check with D = 0.0, C_0 = 10.0 mM, maintenance_rate = 0.0
  const Real c0 = 10.0;
  SimulationConfig cfg =
      make_chemostat_config(c0, c0, 0.0, 1000, false, "none");
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const Int i_carbon = sim.chemical_field().find(species::CARBON);
  assert(i_carbon >= 0);
  const Real total_vol =
      sim.domain().cell_volume() * static_cast<Real>(sim.domain().ncells());
  const Real yield_c = cfg.fixes.metabolism.yield_carbon;

  auto total_biomass = [&]() {
    Real sum = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
        sum += a.biomass;
      }
    }
    return sum;
  };

  const Real m_initial = total_biomass();
  Real c_prev = sim.chemical_field().conc(i_carbon, 0);
  assert(std::abs(c_prev - c0) < 1e-15);

  // Run 120 steps (2 h): enough for 1,000 cells to consume 10 mM in 1e-12 m^3
  for (int step = 0; step < 120; ++step) {
    sim.step(60.0);
    const auto& chem = sim.chemical_field();
    const auto& flux = chem.flux_accounting();
    const Real c_now = chem.conc(i_carbon, 0);
    assert(c_now >= 0.0);
    assert(c_now <= c_prev + 1e-15);  // strictly non-increasing in closed batch
    assert(flux.reaction_clip_for_step(i_carbon) == 0.0);
    assert(std::abs(flux.boundary_for_step(i_carbon)) < 1e-30);
    c_prev = c_now;
  }

  const Real c_final = sim.chemical_field().conc(i_carbon, 0);
  const Real m_final = total_biomass();
  const Real expected_delta_m = total_vol * (c0 - c_final) / yield_c;
  const Real actual_delta_m = m_final - m_initial;
  const Real stoich_rel_err =
      std::abs(actual_delta_m - expected_delta_m) / expected_delta_m;

  // Glucose should be nearly exhausted (< 1e-3 mM) and biomass gain exact
  assert(c_final < 1.0e-3);
  assert(stoich_rel_err < 1.0e-11);

  std::cout << "  test_closed_batch_stoichiometric_exhaustion: PASSED"
            << " (C_final=" << c_final
            << " mM, stoich_rel_err=" << stoich_rel_err
            << ", N_final=" << sim.agents().size() << ")\n";
}

void test_zero_km_vbf_sink_mass_closure() {
  constexpr Real c0 = 1.0e-3;
  struct Case {
    Real vmax;
    Real expected_final_c;
    Real expected_sink_conc;
  };
  const std::vector<Case> cases = {
      {0.0, c0, 0.0},
      {5.0e-4, 5.0e-4, 5.0e-4},
      {2.0e-3, 0.0, c0},
  };

  std::vector<Real> final_cs;
  std::vector<Real> sink_concs;
  for (const auto& test_case : cases) {
    SimulationConfig cfg =
        make_chemostat_config(0.0, c0, 0.0, 0, false, "none");
    cfg.fixes.metabolism.maintenance_rate = 0.0;
    cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
    cfg.vbf.carbon_sink_vmax = test_case.vmax;
    cfg.vbf.carbon_sink_km = 0.0;
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    sim.step(1.0);

    const auto& chem = sim.chemical_field();
    const Int i_carbon = chem.find(species::CARBON);
    assert(i_carbon >= 0);
    const Real c_final = chem.conc(i_carbon, 0);
    const Real total_vol =
        sim.domain().cell_volume() * static_cast<Real>(sim.domain().ncells());
    const Real vbf_sink_mol =
        chem.flux_accounting().vbf_sink_for_step(i_carbon);
    const Real sink_conc = vbf_sink_mol / total_vol;

    assert(c_final >= 0.0);
    assert(std::abs(c_final - test_case.expected_final_c) < 1e-12);
    assert(std::abs(sink_conc - test_case.expected_sink_conc) < 1e-12);
    assert(chem.flux_accounting().reaction_clip_for_step(i_carbon) == 0.0);
    const Real mass_residual = total_vol * (c_final - c0) + vbf_sink_mol;
    assert(std::abs(mass_residual) < 1e-12 * total_vol * c0);
    final_cs.push_back(c_final);
    sink_concs.push_back(sink_conc);
  }

  assert(final_cs[0] > final_cs[1]);
  assert(final_cs[1] > final_cs[2]);
  assert(sink_concs[0] < sink_concs[1]);
  assert(sink_concs[1] < sink_concs[2]);

  std::cout << "  test_zero_km_vbf_sink_mass_closure: PASSED\n";
}

void test_nonuniform_inventory_seed_uses_global_mean() {
  SimulationConfig cfg =
      make_chemostat_config(0.0, 1.0, 0.0, 0, false, "none");
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const Int i_carbon = sim.chemical_field().find(species::CARBON);
  assert(i_carbon >= 0);
  auto& carbon = sim.chemical_field().mutable_species_concentration(i_carbon);
  const Int ncells = sim.chemical_field().ncells();
  for (Int cell = 0; cell < ncells; ++cell) {
    carbon[static_cast<size_t>(cell)] = cell < ncells / 2 ? 5.0 : 1.0;
  }

  sim.step(60.0);

  const auto& chem = sim.chemical_field();
  for (Int cell = 0; cell < ncells; ++cell) {
    assert(std::abs(chem.conc(i_carbon, cell) - 3.0) < 1e-14);
  }
  const auto& flux = chem.flux_accounting();
  assert(flux.reaction_clip_for_step(i_carbon) == 0.0);
  assert(std::abs(flux.boundary_for_step(i_carbon)) < 1e-30);
  assert(std::abs(flux.vbf_sink_for_step(i_carbon)) < 1e-30);
  assert(std::abs(flux.agent_uptake_for_step(i_carbon)) < 1e-30);

  std::cout << "  test_nonuniform_inventory_seed_uses_global_mean: PASSED\n";
}

void test_bulk_division_keeps_delivery_oxygen_on_requester() {
  SimulationConfig cfg = make_chemostat_config(
      5.0, 5.0, 0.0, 1, false, "delivery", "nutrient_only");
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.chem_env.oxygen.enabled = true;
  cfg.chem_env.oxygen.delivery_uptake_enabled = true;
  cfg.chem_env.oxygen.respiration_driver = "funded";
  cfg.chem_env.oxygen.metabolic_switch_enabled = true;
  cfg.chem_env.oxygen.tau_metabolic_switch = 1.0;
  cfg.chem_env.oxygen.epithelial_conc = 1.0;
  cfg.chem_env.oxygen.q_consumption = 1.0e-13;
  cfg.chem_env.oxygen.q_maintenance = 0.0;
  cfg.chem_env.oxygen.vbf_sink = 0.0;
  cfg.oxygen_z_gradient_enabled = false;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 1);
  Agent& founder = sim.agents()[0];
  founder.x = {37.5e-6, 37.5e-6, 37.5e-6};
  founder.grid_cell = 21;
  founder.biomass *= 1.95;
  founder.mass = founder.biomass;
  const Real volume = founder.biomass / CELL_DENSITY_DEFAULT;
  founder.radius = std::cbrt(3.0 * volume / (4.0 * PI));
  founder.outer_radius = founder.radius * 1.05;

  sim.step(60.0);

  assert(sim.agents().size() == 2);
  Int respiring_count = 0;
  Real max_fermentation = 0.0;
  for (const Agent& agent : sim.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    if (agent.respired_oxygen_rate > 0.0) ++respiring_count;
    max_fermentation = std::max(
        max_fermentation, agent.realized_fermentation_fraction);
  }
  std::cerr << "    respiring_count=" << respiring_count
            << " max_fermentation=" << max_fermentation << "\n";
  assert(respiring_count == 1);
  assert(max_fermentation < 1.0e-6);

  std::cout << "  test_bulk_division_keeps_delivery_oxygen_on_requester: PASSED\n";
}

void test_async_cell_cycle_distribution() {
  const Real m0 = sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
  const Real expected_mean = 2.0 * std::log(2.0) * m0;
  const Int n_founders = 4000;

  // 1. async_cell_cycle = true
  SimulationConfig cfg_async =
      make_chemostat_config(5.0, 5.0, 0.0, n_founders, true, "none");
  Simulation sim1;
  sim1.init(cfg_async);
  assert(sim1.agents().size() == n_founders);

  Real sum_m = 0.0;
  Real min_m = std::numeric_limits<Real>::infinity();
  Real max_m = 0.0;
  std::vector<Real> masses_1;
  masses_1.reserve(static_cast<size_t>(n_founders));
  for (const Agent& a : sim1.agents()) {
    assert(a.biomass >= m0);
    assert(a.biomass < 2.0 * m0);
    assert(std::abs(a.mass - a.biomass) <= 1e-30);
    const Real r_expected =
        std::cbrt(3.0 * (a.biomass / CELL_DENSITY_DEFAULT) / (4.0 * PI));
    assert(std::abs(a.radius - r_expected) / r_expected < 1e-12);
    assert(std::abs(a.outer_radius - a.radius * 1.05) / a.outer_radius < 1e-12);
    sum_m += a.biomass;
    min_m = std::min(min_m, a.biomass);
    max_m = std::max(max_m, a.biomass);
    masses_1.push_back(a.biomass);
  }
  const Real sample_mean = sum_m / static_cast<Real>(n_founders);
  const Real rel_err = std::abs(sample_mean - expected_mean) / expected_mean;
  assert(rel_err < 0.02);
  assert(min_m < 1.05 * m0);
  assert(max_m > 1.95 * m0);

  // 2. Deterministic reproducibility for fixed seed
  Simulation sim2;
  sim2.init(cfg_async);
  assert(sim2.agents().size() == n_founders);
  for (Int i = 0; i < n_founders; ++i) {
    assert(sim2.agents()[i].biomass == masses_1[static_cast<size_t>(i)]);
    assert(sim2.agents()[i].radius == sim1.agents()[i].radius);
  }

  // 3. Default-off (async_cell_cycle = false) exact m0 parity
  SimulationConfig cfg_sync =
      make_chemostat_config(5.0, 5.0, 0.0, 200, false, "none");
  Simulation sim_sync;
  sim_sync.init(cfg_sync);
  assert(sim_sync.agents().size() == 200);
  for (const Agent& a : sim_sync.agents()) {
    assert(a.biomass == m0);
    assert(a.mass == m0);
    assert(a.radius == CELL_RADIUS_DEFAULT);
    assert(a.outer_radius == CELL_RADIUS_DEFAULT * 1.05);
  }

  std::cout << "  test_async_cell_cycle_distribution: PASSED"
            << " (mean/m0=" << (sample_mean / m0)
            << " vs 2*ln(2)=" << (2.0 * std::log(2.0))
            << ", rel_err=" << rel_err << ")\n";
}

}  // namespace

int main() {
  std::cout << "=== Bulk Chemostat & Async Founder Unit Tests ===\n";
  test_parser_defaults_and_validation();
  verify_chemostat_mass_balance_for_dilution(0.0333, "D=0.0333/h");
  verify_chemostat_mass_balance_for_dilution(0.60, "D=0.60/h");
  test_closed_batch_stoichiometric_exhaustion();
  test_zero_km_vbf_sink_mass_closure();
  test_nonuniform_inventory_seed_uses_global_mean();
  test_bulk_division_keeps_delivery_oxygen_on_requester();
  test_async_cell_cycle_distribution();
  std::cout << "All bulk chemostat & async founder tests passed.\n";
  return 0;
}
